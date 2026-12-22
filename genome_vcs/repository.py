"""The repository: one SQLite file holding every version of one annotation.

Objects are immutable and named by their SHA-1, as in git: a *blob* is the text of one
unit (a gene with its transcripts and parts), a *commit* records its parents, author,
time, message and the units it changed against its first parent. A *branch* is a name
pointing at a commit. The *working file* is the GFF3 the curator edits; ``commit`` reads
it, ``switch``, ``merge`` and ``restore`` write it. Schema and rules: SPEC.md.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import shutil
import sqlite3
import tempfile
import zlib
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote

from genome_vcs import diff as df
from genome_vcs import merge as mg
from genome_vcs import serialization as ser
from genome_vcs import team_files as tf

FORMAT = "1"
# the history database beside an annotation (qian 2026-12-05: was <file>.gvcs, and the
# team's shared file <stem>.team.gvcs); old names are renamed the first time they are met
SUFFIX = "_history_db.sqlite"
SHARED_SUFFIX = "_team_history_db.sqlite"
OLD_SUFFIX = ".gvcs"
OLD_SHARED_SUFFIX = ".team.gvcs"
_SIDES = ("", "-journal", "-wal", "-shm")      # SQLite's own files beside a database
SHARED = "shared/"               # branches as last seen in the shared copy
SNAPSHOT_EVERY = 100             # a full list of units every so many commits, for speed

SCHEMA = """
CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS config(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS blobs(hash TEXT PRIMARY KEY, body BLOB NOT NULL);
CREATE TABLE IF NOT EXISTS commits(
    id TEXT PRIMARY KEY, parent TEXT, parent2 TEXT, author TEXT NOT NULL,
    time TEXT NOT NULL, message TEXT NOT NULL, depth INTEGER NOT NULL);
CREATE TABLE IF NOT EXISTS changes(
    commit_id TEXT NOT NULL, unit TEXT NOT NULL, hash TEXT,
    PRIMARY KEY(commit_id, unit));
CREATE INDEX IF NOT EXISTS changes_unit ON changes(unit);
CREATE TABLE IF NOT EXISTS snapshots(
    commit_id TEXT NOT NULL, unit TEXT NOT NULL, hash TEXT NOT NULL,
    PRIMARY KEY(commit_id, unit));
CREATE TABLE IF NOT EXISTS refs(name TEXT PRIMARY KEY, commit_id TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS merge_state(key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS conflicts(
    unit TEXT PRIMARY KEY, base TEXT, ours TEXT, theirs TEXT);
CREATE TABLE IF NOT EXISTS team_files(
    path TEXT PRIMARY KEY, body BLOB, at TEXT NOT NULL, gone INTEGER NOT NULL DEFAULT 0);
"""


def change_kind(detail: str) -> str:
    """The kind of one line of ``diff.describe``: what a curator changed in a gene."""
    if ": status " in detail:
        return "status"
    if detail.startswith("transcript "):
        return "transcripts added or removed"
    if " exon " in detail:
        return "exons"
    if ": CDS " in detail:
        return "CDS"
    if ": strand " in detail:
        return "strand"
    return "names and notes"


class VCSError(RuntimeError):
    """A step that cannot be done; the message says why, for the curator."""


@dataclass(frozen=True)
class Commit:
    id: str
    parent: str | None
    parent2: str | None
    author: str
    time: str
    message: str
    depth: int

    @property
    def short(self) -> str:
        return self.id[:8]


@dataclass
class Conflict:
    unit: str
    base: str | None            # the unit's text in each version (None: not there)
    ours: str | None
    theirs: str | None

    @property
    def place(self) -> tuple[str, int, int, str]:
        return ser.unit_place(self.ours or self.theirs or self.base or "")


@dataclass
class MergeResult:
    branch: str
    kind: str                   # "up to date", "fast-forward", "merged", "conflicts"
    commit: str | None = None
    merged: int = 0             # units taken from the other side or merged
    conflicts: list[Conflict] | None = None
    warnings: list[str] | None = None
    two: list[str] | None = None    # genes now kept in two versions (never a stop)
    near: list[str] | None = None   # the same model, only the ends apart: one kept


@dataclass
class Review:
    """A manager's word on a gene: "confirmed" or "returned" (with a note)."""
    unit: str
    state: str
    by: str
    at: str
    note: str
    current: bool               # still about the gene as it is now (not changed since)


@dataclass
class TwoVersions:
    """A gene two curators changed differently: one version is shown (it is in the
    annotation), the other is kept beside it until they settle which stays."""
    unit: str
    shown_by: str
    kept_by: str
    ask: str                    # who asked a manager ("" when no one)
    base: str | None            # the unit's text in each version (None: not there)
    shown: str | None
    kept: str | None
    since: str = ""             # when the two versions met
    both: bool = False          # both are in the gene, as separate transcripts

    @property
    def place(self) -> tuple[str, int, int, str]:
        return ser.unit_place(self.shown or self.kept or self.base or "")


def check_file(path: Path) -> str:
    """"" when ``path`` is a sound genome_vcs repository file, else what is wrong with
    it (missing, not a repository, or damaged). Read only."""
    path = Path(path)
    if not path.is_file():
        return f"{path.name} is missing."
    try:
        db = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True, timeout=10)
        try:
            ok = db.execute("PRAGMA quick_check").fetchone()
            if not ok or ok[0] != "ok":
                return f"{path.name} is damaged ({ok[0] if ok else 'no answer'})."
            tables = {r[0] for r in db.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")}
            if not {"meta", "refs"} <= tables:
                return f"{path.name} is not a genome_vcs repository."
            row = db.execute("SELECT value FROM meta WHERE key='format'").fetchone()
            if not row or row[0] != FORMAT:
                return f"{path.name} is not a genome_vcs repository."
            db.execute("SELECT count(*) FROM refs").fetchone()
        finally:
            db.close()
    except sqlite3.Error as exc:
        return f"{path.name} cannot be read: {exc}."
    return ""


def _swap_in(side: Path, remote: Path) -> None:
    """``side`` replaces ``remote`` in one step. Windows refuses to replace a file that
    is open (an SQLite connection of this or another program, a virus scanner): try
    again for a moment, then copy the rows over through SQLite (one transaction, so
    still never half written) and drop ``side``."""
    import sys
    import time

    for attempt in range(8 if sys.platform == "win32" else 1):
        try:
            os.replace(side, remote)
            return
        except PermissionError:
            if sys.platform != "win32":
                raise
            if attempt == 0:
                import gc

                gc.collect()                   # unreferenced connections close now
            time.sleep(0.05 * (attempt + 1))
    src = sqlite3.connect(str(side))
    try:
        dst = sqlite3.connect(str(remote), timeout=30)
        try:
            src.backup(dst)
        finally:
            dst.close()
    finally:
        src.close()
    try:
        side.unlink()
    except OSError:
        pass


def write_whole(remote: Path, work, tries: int = 3) -> None:
    """Change the repository file ``remote`` (in a shared folder) without ever writing
    into it in place: a copy is made on this computer, ``work(copy_path)`` changes the
    copy, the copy is checked, and it replaces ``remote`` in one step. No half-written
    file and no journal file appear in the shared folder (Dropbox and the like). When
    ``remote`` changed meanwhile (someone else wrote), it starts again."""
    remote = Path(remote)
    for _ in range(max(1, tries)):
        st = remote.stat()
        before = (st.st_mtime_ns, st.st_size)
        bad = check_file(remote)
        if bad:
            raise VCSError(f"The shared database {bad} Nothing was written to it.")
        with tempfile.TemporaryDirectory(prefix="gvcs-") as td:
            copy = Path(td) / remote.name
            src = sqlite3.connect(f"file:{remote.as_posix()}?mode=ro", uri=True, timeout=30)
            dst = sqlite3.connect(str(copy))
            try:
                src.backup(dst)
            finally:
                dst.close()
                src.close()
            work(copy)
            bad = check_file(copy)
            if bad:
                raise VCSError(f"Writing the shared database went wrong ({bad}); "
                               "it was left as it was.")
            st = remote.stat()
            if (st.st_mtime_ns, st.st_size) != before:
                continue                      # someone wrote meanwhile: again, from theirs
            side = remote.with_name(f".{remote.name}.{os.getpid()}.tmp")
            shutil.copyfile(copy, side)
            _swap_in(side, remote)
            return
    raise VCSError("The shared database kept changing while sharing (someone else was "
                   "syncing): try again in a moment.")


def _now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat()


def clean_name(name: str) -> str:
    keep = "".join(c if c.isalnum() or c in "-_." else "_" for c in name.strip())
    return keep.strip("._") or "curator"


def new_name(path: str | Path) -> Path:
    """The name a history database has now: ``x.gvcs`` → ``x_history_db.sqlite``,
    ``t.team.gvcs`` → ``t_team_history_db.sqlite``; other names stay as they are."""
    path = Path(path)
    n = path.name
    if n.endswith(OLD_SHARED_SUFFIX):
        return path.with_name(n[: -len(OLD_SHARED_SUFFIX)] + SHARED_SUFFIX)
    if n.endswith(OLD_SUFFIX):
        return path.with_name(n[: -len(OLD_SUFFIX)] + SUFFIX)
    return path


def is_history_name(name: str | Path) -> bool:
    n = Path(name).name
    return n.endswith((SUFFIX, OLD_SUFFIX))


def is_shared_name(name: str | Path) -> bool:
    n = Path(name).name
    return n.endswith((SHARED_SUFFIX, OLD_SHARED_SUFFIX))


def strip_history_suffix(name: str) -> str:
    """The annotation's (or team's) name in a history database's file name."""
    for end in (SHARED_SUFFIX, OLD_SHARED_SUFFIX, SUFFIX, OLD_SUFFIX):
        if name.endswith(end):
            return name[: -len(end)]
    return name


def move_to_new_name(old: str | Path) -> Path:
    """Rename an old-named history database (and SQLite's side files) to its new
    name, once. Never overwrites: when the new name is taken the old file is left
    alone. Not while a Sync holds the old file's lock. The path to use."""
    old = Path(old)
    new = new_name(old)
    if new == old or not old.is_file():
        return new if new.is_file() else old
    if new.exists() or old.with_name(old.name + ".lock").exists():
        return new if new.is_file() else old
    try:
        os.replace(old, new)
    except OSError:
        return old
    for side in _SIDES[1:]:
        a = old.with_name(old.name + side)
        b = new.with_name(new.name + side)
        if a.exists() and not b.exists():
            try:
                os.replace(a, b)
            except OSError:
                pass
    return new


def history_path(working: str | Path) -> Path:
    """``<working>_history_db.sqlite``; an old ``<working>.gvcs`` there is renamed to
    it first (qian 2026-12-05)."""
    working = Path(working)
    new = working.with_name(working.name + SUFFIX)
    if not new.exists():
        old = working.with_name(working.name + OLD_SUFFIX)
        if old.is_file():
            move_to_new_name(old)
    return new


def _history_only(path: Path) -> bool:
    """A curator's edit history file (``<annotation>.gvcs`` with only the edit rows
    of gene_models.EditLog; qian 2026-11-30): it becomes the repository, the edit
    history kept in it."""
    try:
        con = sqlite3.connect(str(path), timeout=30)
        try:
            names = {r[0] for r in con.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")}
            if "meta" in names and con.execute(
                    "SELECT value FROM meta WHERE key='format'").fetchone():
                return False
            return bool(names) and names <= {"edit_log", "edit_log_aside",
                                             "sqlite_sequence", "meta", "config",
                                             "blobs", "commits", "changes", "snapshots",
                                             "refs", "merge_state", "conflicts",
                                             "team_files"}
        finally:
            con.close()
    except sqlite3.Error:
        return False


class Repository:
    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self.db = sqlite3.connect(str(self.path), timeout=30, isolation_level=None)
        self.db.execute("PRAGMA journal_mode=DELETE")    # WAL breaks on network drives
        self.db.executescript(SCHEMA)
        self._blobs: OrderedDict[str, str] = OrderedDict()
        self._states: OrderedDict[str, dict[str, str]] = OrderedDict()

    # opening ---------------------------------------------------------------

    @staticmethod
    def path_for(working: Path) -> Path:
        return history_path(working)

    @classmethod
    def create(cls, path: Path, name: str = "") -> "Repository":
        path = Path(path)
        if path.exists() and not _history_only(path):
            raise VCSError(f"{path} exists already.")
        path.parent.mkdir(parents=True, exist_ok=True)
        repo = cls(path)
        repo._set("meta", "format", FORMAT)
        repo._set("meta", "name", name or path.stem)
        repo._set("meta", "created", _now())
        return repo

    @classmethod
    def open(cls, path: Path) -> "Repository":
        path = Path(path)
        if not path.is_file():
            raise VCSError(f"There is no annotation repository at {path}.")
        repo = cls(path)
        fmt = repo._get("meta", "format")
        if fmt != FORMAT:
            repo.close()
            raise VCSError(f"{path} is not a genome_vcs repository (format {fmt}).")
        return repo

    @classmethod
    def find(cls, working: Path) -> "Repository | None":
        p = cls.path_for(working)
        return cls.open(p) if p.is_file() else None

    @classmethod
    def init(cls, working: Path, user: str, branch: str = "main",
             message: str = "Start curation", file_name: str = "") -> "Repository":
        """A repository for the annotation ``working``, next to it, with a first commit
        of the file as it is. ``file_name``: the team's name of the annotation when the
        local file carries the member's name (bgh.Anna.eb_curated.gff3)."""
        working = Path(working)
        repo = cls.create(cls.path_for(working), name=file_name or working.name)
        repo._set("meta", "file_name", file_name or working.name)
        repo.working = working
        repo.user = user
        repo._set("config", "head", branch)
        repo.commit(message)
        return repo

    def close(self) -> None:
        self.db.close()

    # settings --------------------------------------------------------------

    def _get(self, table: str, key: str, default: str = "") -> str:
        row = self.db.execute(f"SELECT value FROM {table} WHERE key=?", (key,)).fetchone()
        return row[0] if row and row[0] is not None else default

    def _set(self, table: str, key: str, value: str | None) -> None:
        if value is None:
            self.db.execute(f"DELETE FROM {table} WHERE key=?", (key,))
        else:
            self.db.execute(f"INSERT OR REPLACE INTO {table} VALUES (?, ?)", (key, value))

    @property
    def user(self) -> str:
        return self._get("config", "user")

    @user.setter
    def user(self, name: str) -> None:
        self._set("config", "user", name.strip())

    @property
    def head(self) -> str:
        return self._get("config", "head", "main")

    @property
    def remote(self) -> str:
        r = self._get("config", "remote")
        if r and r.endswith(OLD_SUFFIX) and not Path(r).exists():
            moved = new_name(r)              # a teammate renamed the old shared file
            if moved.is_file():
                self._set("config", "remote", str(moved))
                return str(moved)
        return r

    def move_shared_to_new_name(self) -> str:
        """The shared file still has its old name (<stem>.team.gvcs): rename it in
        the shared folder and use the new name (qian 2026-12-05)."""
        r = self.remote
        if r and r.endswith(OLD_SUFFIX) and Path(r).is_file():
            moved = move_to_new_name(r)
            if moved != Path(r):
                old_dir = tf.legacy_folder(r)
                self._set("config", "remote", str(moved))
                if old_dir.is_dir() and not tf.legacy_folder(moved).exists():
                    try:
                        os.replace(old_dir, tf.legacy_folder(moved))
                    except OSError:
                        pass
                return str(moved)
        return r

    @remote.setter
    def remote(self, path: str) -> None:
        self._set("config", "remote", str(path) if path else None)

    @property
    def working(self) -> Path:
        w = self._get("config", "working")
        if not w:
            return self.path.with_name(self._get("meta", "file_name", "annotation.gff3"))
        p = Path(w)
        return p if p.is_absolute() else self.path.parent / p

    @working.setter
    def working(self, path: Path) -> None:
        path = Path(path).resolve()
        try:
            text = str(path.relative_to(self.path.parent.resolve()))
        except ValueError:
            text = str(path)
        self._set("config", "working", text)

    # objects ---------------------------------------------------------------

    def put_blob(self, text: str) -> str:
        h = ser.digest(text)
        self.db.execute("INSERT OR IGNORE INTO blobs VALUES (?, ?)",
                        (h, zlib.compress(text.encode("utf-8"), 6)))
        return h

    def blob(self, h: str) -> str:
        got = self._blobs.get(h)
        if got is None:
            row = self.db.execute("SELECT body FROM blobs WHERE hash=?", (h,)).fetchone()
            if row is None:
                raise VCSError(f"The repository is missing data ({h[:8]}).")
            got = zlib.decompress(row[0]).decode("utf-8")
            self._blobs[h] = got
            if len(self._blobs) > 50_000:
                self._blobs.popitem(last=False)
        return got

    def get_commit(self, cid: str) -> Commit:
        row = self.db.execute("SELECT * FROM commits WHERE id=?", (cid,)).fetchone()
        if row is None:
            raise VCSError(f"No commit {cid[:8]}.")
        return Commit(*row)

    def _graph(self) -> dict[str, tuple[str | None, str | None, int]]:
        return {r[0]: (r[1], r[2], r[3]) for r in
                self.db.execute("SELECT id, parent, parent2, depth FROM commits")}

    def ref(self, name: str) -> str | None:
        row = self.db.execute("SELECT commit_id FROM refs WHERE name=?", (name,)).fetchone()
        return row[0] if row else None

    def _set_ref(self, name: str, cid: str) -> None:
        self.db.execute("INSERT OR REPLACE INTO refs VALUES (?, ?)", (name, cid))

    def resolve_ref(self, what: str) -> str:
        """A branch, a shared branch, or a commit id (or its first 6+ letters)."""
        for name in (what, SHARED + what):
            cid = self.ref(name)
            if cid:
                return cid
        if len(what) >= 6:
            rows = self.db.execute("SELECT id FROM commits WHERE id LIKE ?",
                                   (what + "%",)).fetchall()
            if len(rows) == 1:
                return rows[0][0]
        raise VCSError(f"No branch or commit called {what}.")

    def head_commit(self) -> str | None:
        return self.ref(self.head)

    def state(self, cid: str | None) -> dict[str, str]:
        """The units of a commit: unit -> blob hash."""
        if cid is None:
            return {}
        got = self._states.get(cid)
        if got is not None:
            self._states.move_to_end(cid)
            return dict(got)
        chain = []
        cur: str | None = cid
        base: dict[str, str] = {}
        while cur is not None:
            if cur in self._states:
                base = dict(self._states[cur])
                break
            snap = self.db.execute("SELECT unit, hash FROM snapshots WHERE commit_id=?",
                                   (cur,)).fetchall()
            if snap:
                base = dict(snap)
                break
            chain.append(cur)
            row = self.db.execute("SELECT parent FROM commits WHERE id=?", (cur,)).fetchone()
            if row is None:
                raise VCSError(f"The repository is missing commit {cur[:8]}.")
            cur = row[0]
        for c in reversed(chain):
            for unit, h in self.db.execute("SELECT unit, hash FROM changes WHERE commit_id=?",
                                           (c,)):
                if h is None:
                    base.pop(unit, None)
                else:
                    base[unit] = h
        self._states[cid] = dict(base)
        if len(self._states) > 8:
            self._states.popitem(last=False)
        return base

    # the working file ------------------------------------------------------

    def read_working(self) -> dict[str, str]:
        path = self.working
        if not path.is_file():
            raise VCSError(f"The annotation file {path} is missing.")
        raw = path.read_bytes()
        key = hashlib.sha1(raw).hexdigest()
        cached = self.__dict__.get("_working_cache")
        if cached is not None and cached[0] == key:
            out = dict(cached[1])       # the same text as last time: no new split
        else:
            units = ser.split_units(raw.decode("utf-8"))
            self.db.execute("BEGIN")
            try:
                out = {k: self.put_blob(v) for k, v in units.items()}
                self.db.execute("COMMIT")
            except Exception:
                self.db.execute("ROLLBACK")
                raise
            self._working_cache = (key, dict(out))
        # the kept second versions are not in the file: they stay as they are
        out.update({k: h for k, h in self.state(self.head_commit()).items()
                    if ser.is_extra(k)})
        # a Sync conflict shown as two transcripts is over once one version's
        # transcripts are gone (anyone may delete them; qian 2026-11-26)
        for k in [k for k in out if k.startswith(ser.TWO)]:
            unit = k[len(ser.TWO):]
            info, _kept = ser.two_parse(self.blob(out[k]))
            if info.get("both") == "1" and (
                    unit not in out or len(_conflict_names(self.blob(out[unit]))) < 2):
                del out[k]
        return out

    def write_working(self, state: dict[str, str]) -> None:
        import os

        text = ser.join_units({k: self.blob(h) for k, h in state.items()})
        path = self.working
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(text, encoding="utf-8")
        os.replace(tmp, path)

    def status(self) -> list[df.Change]:
        """What changed in the working file since the last commit."""
        return df.diff_states(self.state(self.head_commit()), self.read_working(), self.blob)

    def dirty(self) -> bool:
        return bool(self.status())

    # commits ---------------------------------------------------------------

    def commit(self, message: str = "", author: str | None = None, *,
               state: dict[str, str] | None = None, parent2: str | None = None) -> str | None:
        """Record the working file (or ``state``) as a new commit on the current branch.
        None when nothing changed (stamps and line order do not count)."""
        author = (author or self.user or "unknown").strip()
        parent = self.head_commit()
        say = message
        state = self.read_working() if state is None else state
        before = self.state(parent)
        changes = {k: h for k, h in state.items() if before.get(k) != h}
        changes.update({k: None for k in before if k not in state})
        if parent2 is None and parent is not None:
            if not df.diff_states(before, state, self.blob):
                return None
        if callable(say):
            message = say(sorted(changes))   # a note written from what changed
        graph = self._graph()
        depth = 1 + max([graph[p][2] for p in (parent, parent2) if p in graph] or [0])
        when = _now()
        body = json.dumps([parent, parent2, author, when, message,
                           sorted(changes.items(), key=lambda kv: kv[0])])
        cid = hashlib.sha1(body.encode("utf-8")).hexdigest()
        if self.db.execute("SELECT 1 FROM commits WHERE id=?", (cid,)).fetchone():
            # the very same save point exists already (made again within the same
            # second, e.g. a Sync redone right after Undo last Sync): just point to it
            self._set_ref(self.head, cid)
            return cid
        self.db.execute("BEGIN")
        try:
            self.db.execute("INSERT INTO commits VALUES (?,?,?,?,?,?,?)",
                            (cid, parent, parent2, author, when, message or "(no message)",
                             depth))
            self.db.executemany("INSERT INTO changes VALUES (?,?,?)",
                                [(cid, k, h) for k, h in changes.items()])
            if depth % SNAPSHOT_EVERY == 0:
                self.db.executemany("INSERT INTO snapshots VALUES (?,?,?)",
                                    [(cid, k, h) for k, h in state.items()])
            self._set_ref(self.head, cid)
            self.db.execute("COMMIT")
        except Exception:
            self.db.execute("ROLLBACK")
            raise
        self._states[cid] = dict(state)
        return cid

    def start_units(self) -> int:
        """How many units (genes) the first commit of the team had."""
        row = self.db.execute(
            "SELECT id FROM commits WHERE parent IS NULL ORDER BY time, id LIMIT 1").fetchone()
        if row is None:
            return 0
        got = self.db.execute(
            "SELECT COUNT(*) FROM changes WHERE commit_id=? AND hash IS NOT NULL "
            "AND unit NOT LIKE '#%'", (row[0],)).fetchone()
        return int(got[0]) if got else 0

    def start_places(self) -> dict[str, tuple[str, int, int, str]]:
        """Where each gene of the first commit was: unit -> (seqid, start, end, strand)."""
        row = self.db.execute(
            "SELECT id FROM commits WHERE parent IS NULL ORDER BY time, id LIMIT 1").fetchone()
        if row is None:
            return {}
        return {unit: ser.unit_place(self.blob(h)) for unit, h in self.state(row[0]).items()
                if not unit.startswith("#")}

    def contributions(self, ref: str | None = None, working: bool = False) -> dict[str, dict]:
        """Who did what since the team started: for each curator the genes they
        approved without changing them, modified (and what), created and deleted.

        The version of ``ref`` (default: this branch; ``working``: the file as it is)
        is compared, gene by gene, with the first save point. A gene is credited to the
        curator stamped on it (the last one who edited it), else to the author of the
        last save point that changed it. ``{name: {"approved", "modified", "new",
        "deleted", "marked": counts, "what": {kind: count}, "genes": [(gene, kind,
        [details])]}}``."""
        row = self.db.execute(
            "SELECT id FROM commits WHERE parent IS NULL ORDER BY time, id LIMIT 1").fetchone()
        if row is None:
            return {}
        start = self.state(row[0])
        if working:
            now = self.read_working()
        else:
            now = self.state(self.resolve_ref(ref) if ref else self.head_commit())
        out: dict[str, dict] = {}

        def person(name: str) -> dict:
            return out.setdefault(name or "no name", {
                "approved": 0, "modified": 0, "new": 0, "deleted": 0, "marked": 0,
                "what": {}, "genes": []})

        def last_author(unit: str) -> str:
            got = self.db.execute(
                "SELECT c.author FROM changes x JOIN commits c ON c.id = x.commit_id "
                "WHERE x.unit=? AND c.parent2 IS NULL ORDER BY c.time DESC, c.depth DESC "
                "LIMIT 1", (unit,)).fetchone()
            return got[0] if got else ""

        def who(unit: str, text: str | None) -> str:
            if text:
                top = next((f for f in ser.features(text) if not f.parents), None)
                name = unquote(top.attr("last_curator")) if top is not None else ""
                if name:
                    return name
            return last_author(unit)

        for unit in set(start) | set(now):
            if unit.startswith("#"):
                continue
            ha, hb = start.get(unit), now.get(unit)
            if ha == hb:
                continue
            ta = self.blob(ha) if ha is not None else None
            tb = self.blob(hb) if hb is not None else None
            if ta is not None and tb is not None and ser.semantic(ta) == ser.semantic(tb):
                continue
            if tb is None:
                p = person(last_author(unit))
                p["deleted"] += 1
                p["genes"].append((unit, "deleted", []))
                continue
            p = person(who(unit, tb))
            if ta is None:
                p["new"] += 1
                p["genes"].append((unit, "new", []))
                continue
            details = df.describe(ta, tb)
            kinds = {change_kind(d) for d in details}
            if kinds <= {"status"}:
                done = any(d.endswith(("-> Approved", "-> Finished")) for d in details)
                key = "approved" if done else "marked"
                p[key] += 1
                p["genes"].append((unit, "approved, unchanged" if done else "marked", details))
                continue
            p["modified"] += 1
            for k in sorted(kinds - {"status"}):
                p["what"][k] = p["what"].get(k, 0) + 1
            p["genes"].append((unit, "modified", details))
        for p in out.values():
            p["genes"].sort()
        return out

    def log(self, ref: str | None = None, n: int = 200) -> list[Commit]:
        """The commits behind a branch, newest first."""
        cid = self.resolve_ref(ref) if ref else self.head_commit()
        seen = self.ancestors(cid) if cid else set()
        commits = [self.get_commit(c) for c in seen]
        commits.sort(key=lambda c: (c.time, c.depth), reverse=True)
        return commits[:n]

    def history(self, unit: str, ref: str | None = None) -> list[tuple[Commit, str | None]]:
        """The commits behind a branch that changed one gene, newest first, with the
        gene's text after each (None: deleted)."""
        cid = self.resolve_ref(ref) if ref else self.head_commit()
        mine = self.ancestors(cid) if cid else set()
        out = []
        for c, h in self.db.execute("SELECT commit_id, hash FROM changes WHERE unit=?",
                                    (unit,)).fetchall():
            if c in mine:
                out.append((self.get_commit(c), self.blob(h) if h else None))
        out.sort(key=lambda x: (x[0].time, x[0].depth), reverse=True)
        return out

    def diff(self, a: str | None, b: str | None = None) -> list[df.Change]:
        """Feature-level differences from ``a`` to ``b`` (branches or commits; None:
        the working file)."""
        sa = self.read_working() if a is None else self.state(self.resolve_ref(a))
        sb = self.read_working() if b is None else self.state(self.resolve_ref(b))
        return df.diff_states(sa, sb, self.blob)

    # branches --------------------------------------------------------------

    def branches(self, shared: bool = False) -> list[str]:
        rows = [r[0] for r in self.db.execute("SELECT name FROM refs ORDER BY name")]
        return [r for r in rows if r.startswith(SHARED) == shared]

    def create_branch(self, name: str, start: str | None = None) -> str:
        if self.ref(name):
            raise VCSError(f"The branch {name} exists already.")
        cid = self.resolve_ref(start) if start else self.head_commit()
        if cid is None:
            raise VCSError("There is nothing to branch from yet.")
        self._set_ref(name, cid)
        return name

    def switch(self, name: str) -> None:
        """Work on another branch: the working file becomes its version."""
        self._need_clean("switching branch")
        cid = self.ref(name) or self.ref(SHARED + name)
        if cid is None:
            raise VCSError(f"No branch {name}.")
        if not self.ref(name):
            self._set_ref(name, cid)          # a shared branch: a branch of one's own now
        self._set("config", "head", name)
        self.write_working(self.state(cid))

    def _need_clean(self, doing: str) -> None:
        if self.merging():
            raise VCSError(f"Finish the merge before {doing}.")
        if self.dirty():
            raise VCSError(f"Commit your changes before {doing}.")

    # merging ---------------------------------------------------------------

    def ancestors(self, cid: str, graph=None) -> set[str]:
        graph = graph or self._graph()
        seen, todo = set(), [cid]
        while todo:
            c = todo.pop()
            if c is None or c in seen or c not in graph:
                continue
            seen.add(c)
            todo += [graph[c][0], graph[c][1]]
        return seen

    def merge_base(self, a: str, b: str) -> str | None:
        graph = self._graph()
        common = self.ancestors(a, graph) & self.ancestors(b, graph)
        if not common:
            return None
        return max(common, key=lambda c: (graph[c][2], c))

    def merging(self) -> bool:
        return bool(self._get("merge_state", "theirs"))

    def merge(self, branch: str, author: str | None = None, prefer=None,
              tolerance: int = 0) -> MergeResult:
        """Merge another branch into this one, gene by gene. Without conflicts this makes
        the merge commit; with conflicts the working file keeps our version of those
        genes until ``resolve`` and ``finish_merge``.

        With ``prefer`` (see ``merge.merge_states``) the merge never stops: a gene both
        sides changed differently keeps both versions (``two_versions``). ``tolerance``:
        the same model with transcript ends this many bp apart is no conflict."""
        self._need_clean("merging")
        theirs = self.resolve_ref(branch)
        ours = self.head_commit()
        if ours is None:
            self._set_ref(self.head, theirs)
            self.write_working(self.state(theirs))
            return MergeResult(branch, "fast-forward", theirs)
        graph = self._graph()
        if theirs in self.ancestors(ours, graph):
            return MergeResult(branch, "up to date", ours)
        if ours in self.ancestors(theirs, graph):
            n = len(self.diff(ours, theirs))
            self._set_ref(self.head, theirs)
            self.write_working(self.state(theirs))
            return MergeResult(branch, "fast-forward", theirs, merged=n)
        base = self.merge_base(ours, theirs)
        other = branch.split("/")[-1]
        sm = mg.merge_states(self.state(base), self.state(ours), self.state(theirs), self.blob,
                             prefer, (self.head.split("/")[-1], other), tolerance)
        for text in sm.new_blobs.values():
            self.put_blob(text)
        n = sum(1 for how in sm.auto.values() if how != "ours")
        if not sm.conflicts:
            note = f"Merge {branch}" + (
                f" (two versions kept: {', '.join(sm.two[:5])}"
                f"{', …' if len(sm.two) > 5 else ''})" if sm.two else "")
            cid = self.commit(note, author, state=sm.merged, parent2=theirs)
            self.write_working(sm.merged)
            return MergeResult(branch, "merged", cid, n, [], sm.warnings, sm.two, sm.near)
        self.db.execute("BEGIN")
        self._set("merge_state", "theirs", theirs)
        self._set("merge_state", "branch", branch)
        self._set("merge_state", "warnings", json.dumps(sm.warnings))
        self.db.executemany("INSERT OR REPLACE INTO conflicts VALUES (?,?,?,?)", sm.conflicts)
        self.db.execute("COMMIT")
        self.write_working(sm.merged)
        return MergeResult(branch, "conflicts", None, n, self.conflicts(), sm.warnings,
                           near=sm.near)

    def conflicts(self) -> list[Conflict]:
        out = []
        for unit, b, o, t in self.db.execute("SELECT * FROM conflicts ORDER BY unit"):
            out.append(Conflict(unit, *(self.blob(h) if h else None for h in (b, o, t))))
        return out

    def resolve(self, choices: dict[str, str]) -> int:
        """Settle conflicts: unit -> "ours", "theirs" or "base". The working file gets
        the chosen versions. Returns the number still open."""
        rows = {r[0]: r[1:] for r in self.db.execute("SELECT * FROM conflicts")}
        state = self.read_working()
        for unit, side in choices.items():
            if unit not in rows:
                continue
            h = rows[unit][("base", "ours", "theirs").index(side)]
            if h is None:
                state.pop(unit, None)
            else:
                state[unit] = h
            self.db.execute("DELETE FROM conflicts WHERE unit=?", (unit,))
        self.write_working(state)
        return self.db.execute("SELECT COUNT(*) FROM conflicts").fetchone()[0]

    def finish_merge(self, author: str | None = None) -> str:
        if not self.merging():
            raise VCSError("No merge is waiting.")
        left = self.db.execute("SELECT COUNT(*) FROM conflicts").fetchone()[0]
        if left:
            raise VCSError(f"{left} conflict(s) are not settled yet.")
        theirs = self._get("merge_state", "theirs")
        branch = self._get("merge_state", "branch")
        cid = self.commit(f"Merge {branch}", author, parent2=theirs)
        self.db.execute("DELETE FROM merge_state")
        return cid

    # two versions of a gene ---------------------------------------------------

    def two_versions(self, ref: str | None = None) -> list[TwoVersions]:
        """The genes kept in two versions, on this branch (or ``ref``)."""
        state = self.state(self.resolve_ref(ref) if ref else self.head_commit())
        out = []
        for key in sorted(k for k in state if k.startswith(ser.TWO)):
            unit = key[len(ser.TWO):]
            info, kept = ser.two_parse(self.blob(state[key]))
            base = info.get("base") or None
            try:
                base_text = self.blob(base) if base else None
            except VCSError:
                base_text = None
            when = self.db.execute(
                "SELECT MIN(c.time) FROM changes x JOIN commits c ON c.id = x.commit_id "
                "WHERE x.unit=? AND x.hash=?", (key, state[key])).fetchone()
            out.append(TwoVersions(
                unit, info.get("shown", ""), info.get("kept", ""), info.get("ask", ""),
                base_text, self.blob(state[unit]) if unit in state else None, kept,
                (when[0] if when else "") or "", info.get("both") == "1"))
        return out

    def settle(self, unit: str, keep: str = "shown", author: str | None = None) -> str | None:
        """Settle a gene kept in two versions: ``keep`` "shown" (the gene as it is in
        the file now, with any edit made since) or "kept" (the other version comes
        back). The version not chosen stays in the history."""
        key = ser.TWO + unit
        state = self.read_working()
        if key not in state:
            raise VCSError(f"{unit} is not kept in two versions.")
        info, kept = ser.two_parse(self.blob(state[key]))
        if info.get("both") == "1" and unit in state:
            # both are in the gene: keep one curator's transcripts (qian 2026-11-26)
            from genome_vcs import merge as mg

            who = info.get("kept" if keep == "kept" else "shown") or ""
            state[unit] = self.put_blob(mg.keep_one(self.blob(state[unit]), who))
        elif keep == "kept":
            if kept is None:
                state.pop(unit, None)
            else:
                state[unit] = self.put_blob(kept)
        del state[key]
        whose = info.get("kept" if keep == "kept" else "shown") or "?"
        cid = self.commit(f"Settled {unit}: {whose}'s version stays", author, state=state)
        self.write_working(state)
        return cid

    def show_old_twos(self, author: str | None = None) -> list[str]:
        """Sync conflicts kept the old way (the other version hidden) put into the gene
        as separate transcripts, like new ones (qian 2026-11-26: both always on the
        track). One save point; the genes changed."""
        from genome_vcs import merge as mg

        state = self.read_working()
        done = []
        for key in sorted(k for k in state if k.startswith(ser.TWO)):
            unit = key[len(ser.TWO):]
            info, kept = ser.two_parse(self.blob(state[key]))
            if info.get("both") == "1" or unit not in state or kept is None:
                continue
            both = mg.show_both(self.blob(state[unit]), kept, info.get("shown", "") or "?",
                                info.get("kept", "") or "?")
            if both is None:
                continue
            state[unit] = self.put_blob(both)
            state[key] = self.put_blob(ser.two_text(
                info.get("shown", ""), info.get("kept", ""), info.get("base") or None,
                kept, info.get("ask", ""), "1"))
            done.append(unit)
        if done:
            self.commit(f"Sync conflicts shown as two transcripts ({', '.join(done[:5])})",
                        author, state=state)
            self.write_working(state)
        return done

    def ask_manager(self, unit: str, who: str) -> str | None:
        """Hand a gene kept in two versions to the managers (``who`` asks)."""
        key = ser.TWO + unit
        state = self.read_working()
        if key not in state:
            raise VCSError(f"{unit} is not kept in two versions.")
        info, kept = ser.two_parse(self.blob(state[key]))
        text = ser.two_text(info.get("shown", ""), info.get("kept", ""),
                            info.get("base") or None, kept, who, info.get("both", ""))
        state[key] = self.put_blob(text)
        return self.commit(f"{who} asked a manager about {unit}", who, state=state)

    # the managers' approval ------------------------------------------------------

    def reviews(self, ref: str | None = None, working: bool = False) -> dict[str, Review]:
        """The managers' word on each gene that has one (``working``: against the file
        as it is now, so an edit not yet in a save point already counts as a change)."""
        if working:
            state = self.read_working()
        else:
            state = self.state(self.resolve_ref(ref) if ref else self.head_commit())
        out = {}
        for key, h in state.items():
            if not key.startswith(ser.REVIEW):
                continue
            unit = key[len(ser.REVIEW):]
            info = ser.review_parse(self.blob(h))
            now = ser.unit_sum(self.blob(state[unit]) if unit in state else None)
            out[unit] = Review(unit, info.get("state", ""), info.get("by", ""),
                               info.get("at", ""), info.get("note", ""),
                               info.get("sum", "") == now)
        return out

    def review(self, units: list[str], state: str, by: str, note: str = "") -> str | None:
        """A manager confirms genes as they are now, or returns them to their curator
        with a note ("": the word is taken back). One save point."""
        now = self.read_working()
        when = _now()
        for unit in units:
            key = ser.REVIEW + unit
            if not state:
                now.pop(key, None)
                continue
            about = ser.unit_sum(self.blob(now[unit]) if unit in now else None)
            now[key] = self.put_blob(ser.review_text(state, by, when, about, note))
        word = {ser.CONFIRMED: "confirmed", ser.RETURNED: "returned"}.get(state, "took back")
        n = len(units)
        names = ", ".join(units[:3]) + (", …" if n > 3 else "")
        return self.commit(f"{by} {word} {n} gene{'' if n == 1 else 's'} ({names})"
                           + (f": {note}" if note else ""), by, state=now)

    def confirmed_state(self, ref: str | None = None) -> tuple[dict[str, str], int]:
        """The official result: every gene a manager confirmed, as confirmed; every
        other gene as it was when the team started (a new gene not confirmed yet is
        not in it). Returns the state and the number of confirmed genes."""
        row = self.db.execute(
            "SELECT id FROM commits WHERE parent IS NULL ORDER BY time, id LIMIT 1").fetchone()
        start = self.state(row[0]) if row else {}
        state = self.state(self.resolve_ref(ref) if ref else self.head_commit())
        out = {k: h for k, h in start.items() if not ser.is_extra(k)}
        n = 0
        for unit, r in self.reviews(ref).items():
            if r.state != ser.CONFIRMED or not r.current:
                continue
            n += 1
            if unit in state:
                out[unit] = state[unit]
            else:
                out.pop(unit, None)
        return out, n

    def abort_merge(self) -> None:
        self.db.execute("DELETE FROM merge_state")
        self.db.execute("DELETE FROM conflicts")
        self.write_working(self.state(self.head_commit()))

    # going back ------------------------------------------------------------

    def revert(self, commit: str, author: str | None = None) -> tuple[str | None, list[str]]:
        """Undo one commit with a new commit. Genes changed again since are left as they
        are and returned."""
        self._need_clean("reverting")
        cid = self.resolve_ref(commit)
        c = self.get_commit(cid)
        before, after = self.state(c.parent), self.state(cid)
        now = self.state(self.head_commit())
        skipped = []
        for unit in set(before) | set(after):
            if before.get(unit) == after.get(unit):
                continue
            if now.get(unit) != after.get(unit):
                skipped.append(unit)
                continue
            if unit in before:
                now[unit] = before[unit]
            else:
                now.pop(unit, None)
        new = self.commit(f"Revert {c.short}: {c.message}", author, state=now)
        if new:
            self.write_working(now)
        return new, sorted(skipped)

    def restore(self, commit: str, units: list[str] | None = None,
                author: str | None = None) -> str | None:
        """Bring back the version of a commit, of everything or of some genes, as a new
        commit."""
        self._need_clean("restoring")
        cid = self.resolve_ref(commit)
        old = self.state(cid)
        now = self.state(self.head_commit())
        if units is None:
            now = old
        else:
            for u in units:
                if u in old:
                    now[u] = old[u]
                else:
                    now.pop(u, None)
        what = "everything" if units is None else ", ".join(units[:5])
        new = self.commit(f"Restore {what} from {cid[:8]}", author, state=now)
        if new:
            self.write_working(now)
        return new

    # sharing ---------------------------------------------------------------

    def _copy_to(self, other: Path, cids: set[str]) -> None:
        """Copy commits (and the blobs they need) into the repository file ``other``."""
        self.db.execute("ATTACH DATABASE ? AS r", (str(other),))
        try:
            self.db.execute("BEGIN IMMEDIATE")
            have = {r[0] for r in self.db.execute("SELECT id FROM r.commits")}
            new = [c for c in cids if c not in have]
            self.db.execute("CREATE TEMP TABLE IF NOT EXISTS moving(id TEXT PRIMARY KEY)")
            self.db.execute("DELETE FROM moving")
            self.db.executemany("INSERT INTO moving VALUES (?)", [(c,) for c in new])
            self.db.execute("INSERT OR IGNORE INTO r.commits SELECT * FROM main.commits "
                            "WHERE id IN (SELECT id FROM moving)")
            self.db.execute("INSERT OR IGNORE INTO r.changes SELECT * FROM main.changes "
                            "WHERE commit_id IN (SELECT id FROM moving)")
            self.db.execute("INSERT OR IGNORE INTO r.snapshots SELECT * FROM main.snapshots "
                            "WHERE commit_id IN (SELECT id FROM moving)")
            self.db.execute("INSERT OR IGNORE INTO r.blobs SELECT * FROM main.blobs WHERE "
                            "hash IN (SELECT hash FROM main.changes WHERE commit_id IN "
                            "(SELECT id FROM moving) UNION SELECT hash FROM main.snapshots "
                            "WHERE commit_id IN (SELECT id FROM moving))")
            self.db.execute("COMMIT")
        except Exception:
            self.db.execute("ROLLBACK")
            raise
        finally:
            self.db.execute("DETACH DATABASE r")

    def push(self, remote: str | Path | None = None, branch: str | None = None) -> str:
        """Send a branch (the current one) to the shared copy. Refused when the shared
        copy has commits on that branch this copy has not merged."""
        remote = Path(remote or self.remote or "")
        if not str(remote) or str(remote) == ".":
            raise VCSError("There is no shared copy yet.")
        branch = branch or self.head
        cid = self.ref(branch)
        if cid is None:
            raise VCSError(f"The branch {branch} has no commits.")
        self.set_shared_ref(remote, branch, cid)
        return branch

    def set_shared_ref(self, remote: str | Path, branch: str, cid: str, *,
                       force: bool = False) -> None:
        """Put ``branch`` at ``cid`` in the shared copy (with the commits it needs),
        written whole (``write_whole``). Refused when the shared copy has newer work on
        that branch, unless ``force`` (taking one's own branch back, Undo last Sync)."""
        def work(path: Path) -> None:
            other = Repository.open(path)
            try:
                there = other.ref(branch)
                if not force and there and there != cid and \
                        there not in self.ancestors(cid):
                    raise VCSError(f"The shared copy has newer work on {branch}: "
                                   "get it first (merge it), then share again.")
            finally:
                other.close()
            self._copy_to(path, self.ancestors(cid))
            other = Repository.open(path)
            try:
                other._set_ref(branch, cid)
                # the team's records (names, blocks, comments, points) go along
                tf.import_legacy(remote, other.db)
                tf.merge_rows(self.db, other.db)
            finally:
                other.close()
        write_whole(Path(remote), work)
        tf.retire_legacy(remote)
        self._set_ref(SHARED + branch, cid)

    def rows_to_share(self, remote: str | Path | None = None) -> bool:
        """This copy has team records (``team_files``) newer than the shared copy."""
        remote = Path(remote or self.remote or "")
        if not str(remote) or str(remote) == "." or not remote.is_file():
            return False
        mine = dict(self.db.execute("SELECT path, at FROM team_files"))
        if not mine:
            return False
        try:
            con = sqlite3.connect(f"file:{remote.as_posix()}?mode=ro", uri=True, timeout=30)
            try:
                there = dict(con.execute("SELECT path, at FROM team_files")) \
                    if tf._has_table(con) else {}
            finally:
                con.close()
        except sqlite3.Error:
            return False
        return any(p not in there or str(a) > str(there[p]) for p, a in mine.items())

    def share_rows(self, remote: str | Path | None = None) -> bool:
        """Only the team's records into the shared copy (after a Sync made a restore
        point, a restore, a named version). False when there was nothing new."""
        remote = Path(remote or self.remote or "")
        if not self.rows_to_share(remote):
            return False

        def work(path: Path) -> None:
            con = sqlite3.connect(str(path), isolation_level=None)
            try:
                tf.merge_rows(self.db, con)
            finally:
                con.close()
        write_whole(remote, work)
        return True

    def fetch(self, remote: str | Path | None = None) -> list[str]:
        """Bring every branch of the shared copy here (as ``shared/<name>``)."""
        if remote is None:
            self.move_shared_to_new_name()
        remote = Path(remote or self.remote or "")
        if not str(remote) or str(remote) == ".":
            raise VCSError("There is no shared copy yet.")
        bad = check_file(remote)
        if bad:
            raise VCSError(f"The shared database {bad} Your own copy is fine; a manager "
                           "can rebuild the shared one from theirs (Change shared "
                           "database… > Make a new one).")
        # read from a snapshot made on this computer: the shared file is never opened
        # for writing, and a file Dropbox is still bringing in is not read half-way
        with tempfile.TemporaryDirectory(prefix="gvcs-") as td:
            copy = Path(td) / remote.name
            src = sqlite3.connect(f"file:{remote.as_posix()}?mode=ro", uri=True, timeout=30)
            dst = sqlite3.connect(str(copy))
            try:
                src.backup(dst)
            finally:
                dst.close()
                src.close()
            other = Repository.open(copy)
            try:
                refs = dict(other.db.execute("SELECT name, commit_id FROM refs"))
                refs = {k: v for k, v in refs.items() if not k.startswith(SHARED)}
                need: set[str] = set()
                for cid in refs.values():
                    need |= other.ancestors(cid)
                other._copy_to(self.path, need)
                tf.merge_rows(other.db, self.db)      # the team's records, newest win
            finally:
                other.close()
        tf.import_legacy(remote, self.db)             # a team made before 24 Nov 2026
        for name, cid in refs.items():
            self._set_ref(SHARED + name, cid)
        return sorted(refs)

    def make_shared(self, path: Path) -> Path:
        """A shared copy at ``path`` (a file in a shared folder) with this copy's
        branches; it becomes this copy's remote."""
        path = Path(path)
        shared = Repository.create(path, name=self._get("meta", "name"))
        shared._set("meta", "file_name", self._get("meta", "file_name"))
        shared._set("meta", "shared", "1")
        tf.merge_rows(self.db, shared.db)            # names, blocks, comments, points
        shared.close()
        self.remote = str(path)
        for b in self.branches():
            self.push(path, b)
        # teammates' branches as last fetched: a new shared copy made after the old
        # one was lost still carries everyone's work this copy has seen
        mine = set(self.branches())
        for name in self.branches(shared=True):
            branch, cid = name[len(SHARED):], self.ref(name)
            if branch in mine or not cid:
                continue
            self._copy_to(path, self.ancestors(cid))
            other = Repository.open(path)
            try:
                if not other.ref(branch):
                    other._set_ref(branch, cid)
            finally:
                other.close()
        return path

    @classmethod
    def clone(cls, remote: Path, folder: Path, user: str,
              branch: str | None = None, working_name: str = "") -> "Repository":
        """A copy of the shared repository in ``folder``, with the annotation file
        written there (as ``working_name`` when given: the member's own file name);
        the curator works on ``branch`` (default: main)."""
        remote, folder = Path(remote), Path(folder)
        src = cls.open(remote)
        name = src._get("meta", "file_name") or "annotation.gff3"
        working = folder / (working_name or name)
        target = cls.path_for(working)
        if target.exists() or working.exists():
            src.close()
            raise VCSError(f"{working} exists already: choose another folder.")
        folder.mkdir(parents=True, exist_ok=True)
        dst = sqlite3.connect(str(target))
        src.db.backup(dst)
        dst.close()
        src.close()
        repo = cls(target)
        for table in ("config", "merge_state", "conflicts", "refs"):
            repo.db.execute(f"DELETE FROM {table}")
        repo._set("meta", "shared", None)
        repo.remote = str(remote.resolve())
        repo.user = user
        repo.working = working
        repo.fetch()
        names = repo.branches(shared=True)
        pick = branch or ("main" if SHARED + "main" in names else
                          (names[0][len(SHARED):] if names else "main"))
        repo._set("config", "head", pick)
        cid = repo.ref(SHARED + pick)
        if cid:
            repo._set_ref(pick, cid)
        repo.write_working(repo.state(cid))
        return repo


def _conflict_names(text: str) -> set[str]:
    from genome_vcs import merge as mg

    return mg.conflict_names(text)
