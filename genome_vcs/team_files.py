"""The team's small records (who is in the team, what each curator holds, comments,
photos, restore points), kept as rows INSIDE the repository databases (qian
2026-11-24: one file in the shared folder, nothing beside it).

Each record is one row of the table ``team_files`` (``path``, ``body``, ``at``,
``gone``), named like the files it replaces::

    team.json                 settings and the list of names (managers)
    people/Alice.json         Alice's computers and the blocks she holds (Alice)
    comments/Alice.jsonl      Alice's comments and replies, one per line (Alice)
    photos/Alice.png          Alice's photo (Alice or a manager)
    points/Alice.jsonl        restore points Alice's Syncs made (Alice)
    points/files/<id>/…       team.json and people/*.json as they were at a point

Every person works on the rows in their OWN copy (``TeamFolder(shared, local)``);
Sync carries them both ways with the genes, the newest row of each path winning
(``merge_rows``; each path has one writer, so this never loses work). Only the
managers' ``team.json`` is also written straight into the shared database, so a
member they add can join at once. ``TeamFolder(shared)`` alone reads the shared
database (read only) and writes into it whole (``write_whole``).

A team made before this kept the records as files in ``<shared>.team/``; the first
Sync moves them into the databases (``import_legacy``).
"""

from __future__ import annotations

import datetime as _dt
import json
import os
import re
import sqlite3
from pathlib import Path

SUFFIX = ".team"                  # the old folder beside the shared database
MANAGER = "manager"
CURATOR = "curator"
TABLE_SQL = ("CREATE TABLE IF NOT EXISTS team_files(path TEXT PRIMARY KEY, body BLOB, "
             "at TEXT NOT NULL, gone INTEGER NOT NULL DEFAULT 0)")
LEGACY_DONE = " (moved into the database)"


def now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def stamp() -> str:
    """A row's time, to the microsecond (the newest row of a path wins)."""
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def file_name(name: str) -> str:
    """A person's name as a file name (the same cleaning as their branch name)."""
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip()).strip("_") or "curator"


def _loads(body) -> dict:
    if body is None:
        return {}
    try:
        got = json.loads(bytes(body).decode("utf-8"))
    except (ValueError, UnicodeDecodeError):
        return {}
    return got if isinstance(got, dict) else {}


def _dumps(data: dict) -> bytes:
    return json.dumps(data, indent=1, sort_keys=True).encode("utf-8")


def _read(path: Path) -> dict:
    """A JSON file (the Sync lock, an old team folder's files)."""
    try:
        got = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return got if isinstance(got, dict) else {}


def pid_alive(pid: int) -> bool | None:
    """True when process ``pid`` runs on this computer, False when it does not, None
    when that cannot be told. Not os.kill(pid, 0) on Windows: there signal 0 is
    CTRL_C_EVENT, which sends Ctrl+C to the whole console group instead of asking."""
    import sys

    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return None
    if sys.platform == "win32":
        import ctypes

        k32 = ctypes.windll.kernel32
        h = k32.OpenProcess(0x1000, False, pid)          # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return True if k32.GetLastError() == 5 else False   # 5: access denied, runs
        try:
            code = ctypes.c_ulong()
            if not k32.GetExitCodeProcess(h, ctypes.byref(code)):
                return None
            return code.value == 259                      # STILL_ACTIVE
        finally:
            k32.CloseHandle(h)
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return None
    return True


def _dead_here(holder: dict) -> bool:
    """The lock's holder ran on this computer and is not running any more."""
    import socket

    pid = holder.get("pid")
    if not pid or holder.get("machine") != socket.gethostname() or pid == os.getpid():
        return False
    return pid_alive(pid) is False


def conflicted_copies(shared: str | Path) -> list[Path]:
    """Copies a synced folder made when two computers wrote the shared database at
    once, e.g. "ann.team (Alice's conflicted copy 2026-11-24).gvcs" (Dropbox): files
    that start with the database's own name and say "conflict" (or "Konflikt")."""
    shared = Path(shared)
    stem, suffix = shared.stem, shared.suffix
    out = []
    try:
        names = list(shared.parent.iterdir())
    except OSError:
        return out
    for p in names:
        n = p.name
        if p == shared or not n.startswith(stem) or not n.endswith(suffix):
            continue
        middle = n[len(stem):len(n) - len(suffix)].lower()
        if "conflict" in middle or "konflikt" in middle:
            out.append(p)
    return sorted(out)


def _write(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(data, indent=1, sort_keys=True), encoding="utf-8")
    os.replace(tmp, path)


# -- rows: the records in a database -------------------------------------------------

def ensure_table(db: sqlite3.Connection) -> None:
    db.execute(TABLE_SQL)


def _has_table(db: sqlite3.Connection) -> bool:
    return db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND "
                      "name='team_files'").fetchone() is not None


def merge_rows(src: sqlite3.Connection, dst: sqlite3.Connection) -> int:
    """Every row of ``src`` that ``dst`` lacks or has older goes into ``dst``. How
    many rows moved."""
    if not _has_table(src):
        return 0
    ensure_table(dst)
    have = dict(dst.execute("SELECT path, at FROM team_files"))
    moved = [r for r in src.execute("SELECT path, body, at, gone FROM team_files")
             if r[0] not in have or str(r[2]) > str(have[r[0]])]
    if moved:
        dst.executemany("INSERT OR REPLACE INTO team_files(path, body, at, gone) "
                        "VALUES (?, ?, ?, ?)", moved)
    return len(moved)


def legacy_folder(shared: str | Path) -> Path:
    shared = Path(shared)
    return shared.with_name(shared.name + SUFFIX)


def import_legacy(shared: str | Path, dst: sqlite3.Connection) -> int:
    """The files of a team folder made before the records moved into the database
    (``<shared>.team/``) as rows of ``dst``, where it has none of that path. How many."""
    root = legacy_folder(shared)
    if not root.is_dir():
        return 0
    ensure_table(dst)
    have = {r[0] for r in dst.execute("SELECT path FROM team_files")}
    rows = []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or any(x.startswith(".") for x in p.relative_to(root).parts):
            continue
        rel = p.relative_to(root).as_posix()
        if rel == "sync.lock" or rel.startswith("old/") or rel in have:
            continue
        try:
            body = p.read_bytes()
            when = _dt.datetime.fromtimestamp(p.stat().st_mtime, _dt.timezone.utc)
        except OSError:
            continue
        rows.append((rel, body, when.strftime("%Y-%m-%dT%H:%M:%S.%fZ"), 0))
    if rows:
        dst.executemany("INSERT OR REPLACE INTO team_files(path, body, at, gone) "
                        "VALUES (?, ?, ?, ?)", rows)
    return len(rows)


def retire_legacy(shared: str | Path) -> None:
    """After its files went into the shared database: the old folder is renamed (not
    deleted) so nobody reads it any more."""
    root = legacy_folder(shared)
    if root.is_dir():
        try:
            root.rename(root.with_name(root.name + LEGACY_DONE))
        except OSError:
            pass


class _Rows:
    """The ``team_files`` rows of one database file. ``shared``: read it read only and
    write it whole (it is in a synced folder); else an ordinary local database."""

    def __init__(self, db: Path, shared: bool) -> None:
        self.db = Path(db)
        self.shared = shared

    def _ro(self):
        if not self.db.is_file():
            return None
        try:
            con = sqlite3.connect(f"file:{self.db.as_posix()}?mode=ro", uri=True, timeout=10)
        except sqlite3.Error:
            return None
        try:
            if not _has_table(con):
                con.close()
                return None
        except sqlite3.Error:
            con.close()
            return None
        return con

    def _rw(self):
        con = sqlite3.connect(str(self.db), timeout=30, isolation_level=None)
        ensure_table(con)
        return con

    def get(self, rel: str):
        con = self._rw() if not self.shared else self._ro()
        if con is None:
            return None
        try:
            row = con.execute("SELECT body, gone FROM team_files WHERE path = ?",
                              (rel,)).fetchone()
        except sqlite3.Error:
            row = None
        finally:
            con.close()
        return None if row is None or row[1] else row[0]

    def items(self, prefix: str) -> list[tuple[str, bytes]]:
        con = self._rw() if not self.shared else self._ro()
        if con is None:
            return []
        try:
            got = con.execute("SELECT path, body FROM team_files WHERE gone = 0 AND "
                              "substr(path, 1, ?) = ? ORDER BY path",
                              (len(prefix), prefix)).fetchall()
        except sqlite3.Error:
            got = []
        finally:
            con.close()
        return [(p, b) for p, b in got]

    def all_at(self, prefix: str = "") -> dict[str, tuple]:
        """{path: (body, at, gone)} of the rows whose path starts with ``prefix``."""
        con = self._rw() if not self.shared else self._ro()
        if con is None:
            return {}
        try:
            got = con.execute("SELECT path, body, at, gone FROM team_files WHERE "
                              "substr(path, 1, ?) = ?", (len(prefix), prefix)).fetchall()
        except sqlite3.Error:
            got = []
        finally:
            con.close()
        return {p: (b, str(a), int(g or 0)) for p, b, a, g in got}

    def put_many(self, rows: list[tuple[str, bytes | None]]) -> None:
        """Write rows (body None: the record is gone)."""
        at = stamp()
        vals = [(rel, body, at, 1 if body is None else 0) for rel, body in rows]

        def write(con) -> None:
            ensure_table(con)
            con.executemany("INSERT OR REPLACE INTO team_files(path, body, at, gone) "
                            "VALUES (?, ?, ?, ?)", vals)

        if not self.shared:
            con = self._rw()
            try:
                write(con)
            finally:
                con.close()
            return
        from genome_vcs.repository import Repository, write_whole

        if not self.db.is_file():
            Repository.create(self.db).close()

        def work(path: Path) -> None:
            con = sqlite3.connect(str(path), isolation_level=None)
            try:
                write(con)
            finally:
                con.close()
        write_whole(self.db, work)

    def put(self, rel: str, body: bytes | None) -> None:
        self.put_many([(rel, body)])


_SHARED_SEEN: dict[str, tuple] = {}      # shared database: (stat, its rows)


def shared_rows(db: Path) -> dict[str, tuple]:
    """The shared database's rows (not the points' copies of the team), read again
    only when the file changed: what others shared, seen without a Sync."""
    db = Path(db)
    try:
        st = db.stat()
    except OSError:
        return {}
    sig = (st.st_mtime_ns, st.st_size)
    have = _SHARED_SEEN.get(str(db))
    if have is not None and have[0] == sig:
        return have[1]
    got = {p: r for p, r in _Rows(db, True).all_at().items()
           if not p.startswith("points/files/")}
    _SHARED_SEEN[str(db)] = (sig, got)
    return got


class TeamFolder:
    """The team's records: in your own copy (``local``, the repository file of your
    copy) or, without one, in the shared database itself."""

    def __init__(self, shared: str | Path, local: str | Path | None = None) -> None:
        self.shared = Path(shared)
        self.local = Path(local) if local else None
        self.rows = _Rows(self.local, False) if self.local else _Rows(self.shared, True)
        self.lock_path = self.shared.with_name(self.shared.name + ".lock")
        self.old_dir = self.shared.with_name(self.shared.name + ".old")

    def shared_view(self) -> "TeamFolder":
        """The same team as the shared database has it now (read only use)."""
        return TeamFolder(self.shared)

    # reading: your own copy's row, or the shared database's when that is newer (what
    # others shared since your last Sync); writing: your own copy (``_put``)

    def _get(self, rel: str):
        if self.local is None:
            return self.rows.get(rel)
        mine = self.rows.all_at(rel).get(rel)
        there = shared_rows(self.shared).get(rel)
        row = there if there is not None and (mine is None or there[1] > mine[1]) else mine
        return None if row is None or row[2] else row[0]

    def _items(self, prefix: str) -> list[tuple[str, bytes]]:
        if self.local is None:
            return self.rows.items(prefix)
        got = self.rows.all_at(prefix)
        for rel, row in shared_rows(self.shared).items():
            if rel.startswith(prefix) and (rel not in got or row[1] > got[rel][1]):
                got[rel] = row
        return [(rel, row[0]) for rel, row in sorted(got.items()) if not row[2]]

    def _put(self, rel: str, body: bytes | None, share: bool = False) -> None:
        """Into your own copy; ``share``: into the shared database too, at once (a
        click that others must see before your next Sync: a manager's settings, a
        block taken or given back, a comment, a photo)."""
        self.rows.put(rel, body)
        if share and self.local is not None and self.shared.is_file():
            try:
                _Rows(self.shared, True).put(rel, body)
            except Exception:     # noqa: BLE001 - away or busy: the next Sync takes it
                pass

    def exists(self) -> bool:
        return self._get("team.json") is not None

    def reachable(self) -> bool:
        return self.shared.parent.is_dir()

    def _json(self, rel: str) -> dict:
        return _loads(self._get(rel))

    # settings and names -----------------------------------------------------

    def settings(self) -> dict:
        """``{"block_genes": int, "members": {name: {"role", "added", "by"}}}``."""
        got = self._json("team.json")
        got.setdefault("members", {})
        return got

    def save_settings(self, data: dict) -> None:
        for m in (data.get("members") or {}).values():
            if isinstance(m, dict):
                m.pop("pw", None)       # passwords were tried for a day (23 Nov 2026)
        # a manager's word reaches everyone at once (a member added can join now)
        self._put("team.json", _dumps(data), share=True)

    def members(self) -> dict[str, dict]:
        return dict(self.settings()["members"])

    def role(self, name: str) -> str:
        """"manager", "curator", or "" for a name that is not in the list."""
        return str(self.members().get(name, {}).get("role", ""))

    def managers(self) -> list[str]:
        return sorted(n for n, m in self.members().items() if m.get("role") == MANAGER)

    def is_manager(self, name: str) -> bool:
        """Managers, and anyone while the team has no list yet (teams made before
        there were roles) or no manager left."""
        members = self.members()
        if not members or not any(m.get("role") == MANAGER for m in members.values()):
            return True
        return members.get(name, {}).get("role") == MANAGER

    def add_member(self, name: str, role: str = CURATOR, by: str = "") -> None:
        data = self.settings()
        same = next((n for n in data["members"] if n.lower() == name.lower()), None)
        if same is not None and same != name:
            raise ValueError(f"The name \"{same}\" is in the team already.")
        entry = data["members"].setdefault(name, {"added": now(), "by": by})
        entry["role"] = role
        self.save_settings(data)

    def remove_member(self, name: str, by: str = "") -> None:
        """Take a name off the list. Their work stays; the blocks they held are free
        again (kept as "removed", so a claim in their own file no longer counts). The
        Team page never offers it for oneself, so a team keeps its last manager."""
        data = self.settings()
        self._managers_only(data, by, "take a member off the team")
        was = data["members"].pop(name, None) or {}
        data.setdefault("removed", {})[name] = {
            "at": now(), "by": by, "role": was.get("role", CURATOR),
            "added": was.get("added", "")}
        self.save_settings(data)

    @staticmethod
    def _managers_only(data: dict, by: str, what: str) -> None:
        """Members are a manager's business (qian 2026-11-23). No ``by``: an internal
        step; a team with no manager yet lets anyone."""
        members = data.get("members") or {}
        if by and any(m.get("role") == MANAGER for m in members.values()) \
                and members.get(by, {}).get("role") != MANAGER:
            raise ValueError(f"Only a manager can {what}.")

    def removed_members(self) -> dict[str, dict]:
        """Names taken off the team (and not added again): ``{name: {"at", "by",
        "role"}}``. Their edits, save points, approvals and comments are all kept."""
        data = self.settings()
        got = data.get("removed") or {}
        return {n: dict(v) for n, v in got.items() if n not in data["members"]}

    def restore_member(self, name: str, by: str = "") -> None:
        """Undo a removal: the name is back with the role it had. The blocks they held
        were set free by the removal and stay free (``since``), so nobody who took one
        meanwhile loses it; they take blocks again themselves."""
        data = self.settings()
        self._managers_only(data, by, "bring a member back")
        was = (data.get("removed") or {}).pop(name, None)
        if was is None or name in data["members"]:
            raise ValueError(f"\"{name}\" was not removed.")
        data["members"][name] = {"added": was.get("added") or now(), "by": by,
                                 "role": was.get("role") or CURATOR, "since": now()}
        self.save_settings(data)

    def set_role(self, name: str, role: str, by: str = "") -> None:
        """Make someone a manager or a curator; the last manager cannot become a
        curator, so a team always has one."""
        data = self.settings()
        self._managers_only(data, by, "change a role")
        if name not in data["members"]:
            raise ValueError(f"\"{name}\" is not in the team.")
        managers = [n for n, m in data["members"].items() if m.get("role") == MANAGER]
        if role != MANAGER and managers == [name]:
            raise ValueError("The team's last manager stays a manager: make someone else "
                             "a manager first.")
        data["members"][name]["role"] = role
        data["members"][name]["role_by"] = by
        self.save_settings(data)

    def removed(self) -> set[str]:
        got = self.settings().get("removed") or {}
        members = self.members()
        return {n for n in got if n not in members}

    def utr_tolerance(self) -> int:
        """bp the transcript ends of the same model may differ in a merge (default 30;
        0: every difference is two versions)."""
        from genome_vcs.merge import UTR_TOLERANCE

        try:
            return max(0, min(100, int(self.settings().get("utr_tolerance", UTR_TOLERANCE))))
        except (TypeError, ValueError):
            return UTR_TOLERANCE

    def team_evidence(self) -> list[str]:
        """Evidence tracks (paths relative to the shared folder, or absolute) the
        managers ask everyone to load."""
        got = self.settings().get("evidence") or []
        return [str(x) for x in got if str(x).strip()]

    def set_value(self, key: str, value) -> None:
        data = self.settings()
        data[key] = value
        self.save_settings(data)

    # each person's own file ---------------------------------------------------

    @staticmethod
    def _person_key(name: str) -> str:
        return "people/" + file_name(name) + ".json"

    def person(self, name: str) -> dict:
        """``{"name", "computers": {id: {"host", "first", "last"}}, "blocks": {…}}``."""
        got = self._json(self._person_key(name))
        got.setdefault("name", name)
        got.setdefault("computers", {})
        return got

    def save_person(self, name: str, data: dict, share: bool = False) -> None:
        data["name"] = name
        self._put(self._person_key(name), _dumps(data), share)

    # photos ---------------------------------------------------------------------

    @staticmethod
    def _photo_key(name: str) -> str:
        return "photos/" + file_name(name) + ".png"

    @staticmethod
    def _photo_file(body: bytes) -> Path:
        """A photo as a file on this computer (Qt reads pictures from files)."""
        import hashlib
        import tempfile

        d = Path(tempfile.gettempdir()) / "editbrowser-photos"
        p = d / (hashlib.sha1(body).hexdigest()[:20] + ".png")
        if not p.is_file():
            d.mkdir(parents=True, exist_ok=True)
            tmp = p.with_name(f".{p.name}.{os.getpid()}.tmp")
            tmp.write_bytes(body)
            os.replace(tmp, p)
        return p

    def photo(self, name: str) -> Path | None:
        body = self._get(self._photo_key(name))
        return self._photo_file(bytes(body)) if body else None

    def set_photo(self, name: str, png: bytes | None) -> None:
        """Save ``name``'s photo (PNG bytes, already small and square); None removes it."""
        self._put(self._photo_key(name), png, share=True)

    def photos(self) -> dict[str, Path]:
        """{file name of a person (lower case): their photo}."""
        out = {}
        for rel, body in self._items("photos/"):
            if body:
                out[Path(rel).stem.lower()] = self._photo_file(bytes(body))
        return out

    def everyone(self) -> dict[str, dict]:
        out = {}
        for _rel, body in self._items("people/"):
            got = _loads(body)
            if got.get("name"):
                got.setdefault("computers", {})
                out[got["name"]] = got
        return out

    def seen(self, name: str, computer: str, host: str, share: bool = False,
             login: str = "", local: str = "") -> list[dict]:
        """Note that ``name`` works from this computer now; the *other* computers
        that use the same name are returned (``[{"id", "host", "first", "last"}]``,
        with "login" and "folder" when known: the computer's account and the member's
        own folder there). ``share``: into the shared database at once (joining,
        switching name)."""
        data = self.person(name)
        stamp = now()
        mine = data["computers"].setdefault(computer, {"host": host, "first": stamp})
        mine["host"] = host
        mine["last"] = stamp
        if login:
            mine["login"] = login
        if local:
            mine["folder"] = local
        self.save_person(name, data, share)
        return [dict(v, id=k) for k, v in sorted(data["computers"].items())
                if k != computer]

    def computers(self, name: str) -> list[dict]:
        return [dict(v, id=k) for k, v in sorted(self.person(name)["computers"].items())]

    # blocks: who works where ------------------------------------------------------
    #
    # The annotation the team started from is cut into blocks of ``block_genes`` genes
    # in genome order. A curator takes a block by writing it into their own file; no
    # one else writes that file, so nothing is ever overwritten. When two curators take
    # the same block before they see each other's file, the earlier one holds it.

    def block_size(self) -> int:
        try:
            return max(0, int(self.settings().get("block_genes") or 0))
        except (TypeError, ValueError):
            return 0

    def block_layout(self) -> list | None:
        """The blocks as a manager re-cut them (``[[number, first gene, genes], …]`` in
        genome order), or None: plain blocks of ``block_size`` genes. See ``recut``."""
        got = self.settings().get("block_layout")
        return got if isinstance(got, list) and got else None

    def block_setup(self) -> tuple[int, list | None]:
        """(block size, layout) in one read of team.json."""
        data = self.settings()
        try:
            size = max(0, int(data.get("block_genes") or 0))
        except (TypeError, ValueError):
            size = 0
        got = data.get("block_layout")
        return size, (got if isinstance(got, list) and got else None)

    def resize_free_blocks(self, places: dict, size: int) -> tuple[int, int]:
        """A new block size while blocks are taken (qian 2026-11-23): the blocks someone
        holds keep their genes and their number; the genes of the free blocks between
        them are cut again into blocks of ``size`` genes, which get new numbers (a
        number is never used for other genes, so a claim made on an old free block by
        someone who has not seen the change yet cannot land on the wrong genes).
        With nothing taken it is a plain new size. Returns (blocks kept, free blocks)."""
        size = max(1, int(size))
        data = self.settings()
        taken = set(self.claims())
        old_size, old_layout = self.block_setup()
        if not taken or not old_size:
            data["block_genes"] = size
            data.pop("block_layout", None)
            self.save_settings(data)
            return 0, len(Blocks(places, size))
        blocks = Blocks(places, old_size, old_layout)
        last = max([int(data.get("block_last") or 0)] + [b.number for b in blocks.blocks])
        layout, run, at, kept = [], 0, 0, 0

        def cut(first: int, n: int) -> None:
            nonlocal last
            parts = [size] * (n // size)
            rest = n - size * len(parts)
            if rest and parts and rest * 2 < size:
                parts[-1] += rest             # a short tail joins the block before it
            elif rest:
                parts.append(rest)
            for count in parts:
                last += 1
                layout.append([last, first, count])
                first += count

        for b in blocks.blocks:
            n = len(b.genes)
            if b.number in taken:
                if run:
                    cut(at - run, run)
                    run = 0
                layout.append([b.number, at, n])
                kept += 1
            else:
                run += n
            at += n
        if run:
            cut(at - run, run)
        data["block_genes"] = size
        data["block_layout"] = layout
        data["block_last"] = last
        self.save_settings(data)
        return kept, len(layout) - kept

    def claims(self) -> dict[int, dict]:
        """``{block number: {"name", "taken", "done", "also": [names who lost it]}}``."""
        out: dict[int, dict] = {}
        gone = self.removed()
        members = self.members()
        for name, data in self.everyone().items():
            if name in gone:
                continue
            since = str(members.get(name, {}).get("since", ""))   # removed, then restored
            for key, info in (data.get("blocks") or {}).items():
                try:
                    k = int(key)
                except ValueError:
                    continue
                if not info.get("taken"):
                    continue             # only a finish mark on a block a manager gave
                if since and str(info.get("taken", "")) < since:
                    continue             # set free when they were removed
                mine = {"name": name, "taken": str(info.get("taken", "")),
                        "done": str(info.get("done", "") or ""), "also": []}
                have = out.get(k)
                if have is None:
                    out[k] = mine
                elif (mine["taken"], name) < (have["taken"], have["name"]):
                    mine["also"] = have["also"] + [have["name"]]
                    out[k] = mine
                else:
                    have["also"].append(name)
        # a manager's word (team.json) holds over every claim made before it
        everyone = None
        for key, a in self.assigned().items():
            try:
                k = int(key)
            except ValueError:
                continue
            at, who = str(a.get("at", "")), str(a.get("name", ""))
            have = out.get(k)
            if have is not None and have["taken"] > at:
                continue                 # taken after the manager's word: it stands
            if not who or who in gone:
                out.pop(k, None)
                continue
            if everyone is None:
                everyone = self.everyone()
            data = everyone.get(who) or {}
            if str((data.get("released") or {}).get(key, "")) > at:
                out.pop(k, None)         # they gave it back after it was given to them
                continue
            own = (data.get("blocks") or {}).get(key) or {}
            out[k] = {"name": who, "taken": at, "done": str(own.get("done", "") or ""),
                      "also": [], "by": str(a.get("by", ""))}
        return out

    def assigned(self) -> dict[str, dict]:
        """The managers' word on blocks: ``{"12": {"name", "by", "at"}}``; name ""
        means the manager cleared the block."""
        got = self.settings().get("assigned") or {}
        return got if isinstance(got, dict) else {}

    def assign(self, block: int, name: str, by: str) -> None:
        """A manager gives a block to ``name`` ("" clears it: Not assigned)."""
        if not self.is_manager(by):
            raise ValueError("Only a manager gives blocks to others or clears them.")
        data = self.settings()
        got = dict(data.get("assigned") or {})
        got[str(block)] = {"name": name, "by": by, "at": now()}
        data["assigned"] = got
        self.save_settings(data)

    def take(self, name: str, block: int) -> bool:
        """Take a free block under your own name. False when someone holds it."""
        held = self.claims().get(block)
        if held is not None and held["name"] != name:
            return False
        if held is not None:
            return True                  # yours already
        data = self.person(name)
        data.setdefault("blocks", {})[str(block)] = {"taken": now(), "done": ""}
        (data.get("released") or {}).pop(str(block), None)
        self.save_person(name, data, share=True)
        return True

    def give_back(self, name: str, block: int) -> None:
        data = self.person(name)
        (data.get("blocks") or {}).pop(str(block), None)
        data.setdefault("released", {})[str(block)] = now()
        self.save_person(name, data, share=True)

    def set_done(self, name: str, block: int, done: bool = True) -> None:
        data = self.person(name)
        info = data.setdefault("blocks", {}).get(str(block))
        if info is None:
            # a block a manager gave: the finish mark goes into the curator's own file
            info = data["blocks"][str(block)] = {"taken": "", "done": ""}
        info["done"] = now() if done else ""
        self.save_person(name, data, share=True)


    # live numbers and what each person did lately (their own file) ---------------

    def save_progress(self, name: str, progress: dict) -> None:
        """``progress``: {"genes", "confirmed", "transcripts", "bp", "at", …} as counted
        on that person's computer, so everyone sees it without a Sync."""
        data = self.person(name)
        data["progress"] = dict(progress, at=now())
        self.save_person(name, data)

    EVENTS_KEPT = 60

    def add_event(self, name: str, text: str, where: str = "", kind: str = "",
                  blocks=(), share: bool = False) -> None:
        """One line of what ``name`` did ("took block 15", "shared 12 genes …");
        ``blocks``: the blocks it touched (a change in someone's region shows amber)."""
        data = self.person(name)
        ev = list(data.get("events") or [])
        ev.append({"at": now(), "text": text, "where": where, "kind": kind,
                   "blocks": sorted({int(b) for b in blocks})})
        data["events"] = ev[-self.EVENTS_KEPT:]
        self.save_person(name, data, share)

    SHARES_KEPT = 500

    def add_share(self, name: str, commit: str, genes: int, words: int = 0,
                  kinds: dict | None = None) -> None:
        """A Sync of ``name`` brought new work to the team: the save point it shared
        and how many genes (and managers' words) it carried (qian 2026-11-25), and
        of those genes how many were new, modified and deleted (``kinds``: {"added",
        "changed", "deleted"}; qian 2026-11-26)."""
        data = self.person(name)
        got = list(data.get("shares") or [])
        row = {"commit": commit, "at": now(), "genes": int(genes), "words": int(words)}
        for k in ("added", "changed", "deleted"):
            if kinds and kinds.get(k):
                row[k] = int(kinds[k])
        got.append(row)
        data["shares"] = got[-self.SHARES_KEPT:]
        self.save_person(name, data)

    def shares(self) -> dict[str, dict]:
        """Every member's shares by save point: {commit: {"name", "at", "genes",
        "words"}}."""
        out: dict[str, dict] = {}
        for name, data in self.everyone().items():
            for x in data.get("shares") or []:
                if isinstance(x, dict) and x.get("commit"):
                    out[x["commit"]] = dict(x, name=name)
        return out

    def activity(self, limit: int = 100) -> list[dict]:
        """Everyone's recent lines, newest first: {"name", "at", "text", "where"}."""
        out = []
        for name, data in self.everyone().items():
            for e in data.get("events") or []:
                if isinstance(e, dict) and e.get("text"):
                    out.append(dict(e, name=name))
        out.sort(key=lambda e: (e.get("at", ""), e["name"]), reverse=True)
        return out[:limit]

    # comments: each person appends to their own file ------------------------------

    @staticmethod
    def _comments_key(name: str) -> str:
        return "comments/" + file_name(name) + ".jsonl"

    def add_comment(self, name: str, text: str, to: str = "", about: dict | None = None,
                    reply_to: str = "") -> dict:
        """A comment (or a reply, ``reply_to`` its thread's id) by ``name``. ``to``: a
        name, "Managers" or "Everyone". ``about``: {"kind": "gene" | "block" | "person",
        "id", "where"}."""
        import uuid

        entry = {"id": uuid.uuid4().hex[:12], "by": name, "at": now(), "text": text,
                 "to": to or "Everyone", "about": dict(about or {}), "reply_to": reply_to}
        self._append(name, entry)
        return entry

    def edit_comment(self, name: str, comment: str, text: str) -> None:
        """New text for a comment or reply ``name`` wrote (only the author's edit
        counts when the threads are read)."""
        self._append(name, {"edit": comment, "by": name, "at": now(), "text": text})

    def mark_done(self, name: str, thread: str, done: bool = True) -> None:
        self._append(name, {"done": thread, "by": name, "at": now(), "on": bool(done)})

    def _append(self, name: str, entry: dict) -> None:
        key = self._comments_key(name)
        old = bytes(self._get(key) or b"")
        self._put(key, old + (json.dumps(entry, sort_keys=True) + "\n").encode("utf-8"),
                  share=True)

    def threads(self) -> list[dict]:
        """Every comment thread, newest activity first: the first comment's fields plus
        "replies" (oldest first), "done" (bool), "last" (time of the newest line)."""
        lines: list[dict] = []
        for _rel, body in self._items("comments/"):
            text = bytes(body or b"").decode("utf-8", "replace")
            for ln in text.splitlines():
                try:
                    got = json.loads(ln)
                except ValueError:
                    continue
                if isinstance(got, dict):
                    lines.append(got)
        lines.sort(key=lambda e: (e.get("at", ""), e.get("id", "")))
        heads: dict[str, dict] = {}
        # edits: the newest by the line's own author wins
        edits: dict[str, dict] = {}
        for e in lines:
            if "edit" in e:
                edits.setdefault(e["edit"], []).append(e)
        lines = [e for e in lines if "edit" not in e]
        for e in lines:
            for x in edits.get(e.get("id", ""), ()):
                if x.get("by") == e.get("by"):
                    e["text"] = x.get("text", e.get("text", ""))
                    e["edited"] = x.get("at", "")
        for e in lines:
            if "done" in e:
                continue
            if not e.get("reply_to"):
                heads[e["id"]] = dict(e, replies=[], done=False, last=e.get("at", ""))
        for e in lines:
            if "done" in e:
                h = heads.get(e["done"])
                if h is not None:
                    h["done"] = bool(e.get("on", True))
                    h["done_by"] = e.get("by", "")
                    h["last"] = max(h["last"], e.get("at", ""))
            elif e.get("reply_to") in heads:
                h = heads[e["reply_to"]]
                h["replies"].append(e)
                h["last"] = max(h["last"], e.get("at", ""))
        return sorted(heads.values(), key=lambda h: h["last"], reverse=True)

    # what changed in the folder ------------------------------------------------------

    def signature(self) -> dict[str, tuple[int, int]]:
        """{file: (mtime_ns, size)} of the shared database: compared between two looks
        to see whether someone shared something."""
        out: dict[str, tuple[int, int]] = {}
        try:
            st = self.shared.stat()
        except OSError:
            return out
        out[str(self.shared)] = (st.st_mtime_ns, st.st_size)
        return out

    # Sync lock: one Sync at a time --------------------------------------------------

    LOCK = "sync.lock"
    LOCK_STALE_S = 180          # a lock older than this was left by a Sync that died

    def lock_holder(self) -> dict | None:
        """Who is syncing now: ``{"name", "host", "at", "token"}``, or None (none, or a
        stale lock)."""
        path = self.lock_path
        try:
            age = _dt.datetime.now().timestamp() - path.stat().st_mtime
        except OSError:
            return None
        if age > self.LOCK_STALE_S:
            return None
        got = _read(path)
        if got and _dead_here(got):
            return None                  # left by a EditBrowser that crashed here
        return got or {"name": "someone", "host": "", "at": "", "token": ""}

    def try_lock(self, name: str, host: str = "") -> str:
        """Take the Sync lock; its token, or "" when someone else holds it."""
        import secrets

        path = self.lock_path
        token = secrets.token_hex(8)
        import socket

        data = json.dumps({"name": name, "host": host, "at": now(), "token": token,
                           "pid": os.getpid(), "machine": socket.gethostname()})
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            if self.lock_holder() is not None:
                return ""
            # stale: take it over, then make sure it is ours (two may try at once)
            _write(path, json.loads(data))
            return token if _read(path).get("token") == token else ""
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(data)
        return token

    def unlock(self, token: str) -> None:
        path = self.lock_path
        if token and _read(path).get("token") == token:
            try:
                path.unlink()
            except OSError:
                pass

    # restore points: the whole team at one moment ----------------------------------
    #
    # points/<name>.jsonl            one line per point that name made (one writer)
    # points/files/<id>/team.json    the team's settings then
    # points/files/<id>/people/…     each person's record then
    # The genes of a point are a save point in the shared repository (``commit``).

    POINTS = "points"
    KEEP_SYNC_POINTS = 300      # per person (one per Sync that shared new work);
    # daily, named and before-restore points stay

    @staticmethod
    def _points_key(name: str) -> str:
        return "points/" + file_name(name) + ".jsonl"

    @staticmethod
    def point_key(pid: str) -> str:
        return "points/files/" + file_name(pid) + "/"

    def add_point(self, by: str, kind: str, commit: str, name: str = "",
                  host: str = "") -> dict:
        """A restore point: ``kind`` is "sync", "daily", "named" or "undo" (made
        before a restore, so the restore can be taken back)."""
        import secrets

        pid = _dt.datetime.now(_dt.timezone.utc).strftime("%Y%m%d%H%M%S") + \
            "-" + secrets.token_hex(3)
        base = self.point_key(pid)
        rows: list[tuple[str, bytes | None]] = []
        team = self._get("team.json")
        if team is not None:
            rows.append((base + "team.json", bytes(team)))
            for rel, body in self._items("people/"):
                rows.append((base + rel, bytes(body)))
        entry = {"id": pid, "kind": kind, "name": name, "by": by, "host": host,
                 "at": now(), "commit": commit}
        mine = self._read_points(by)
        sync = [p for p in mine + [entry] if p.get("kind") == "sync"]
        drop = {p["id"] for p in sync[:-self.KEEP_SYNC_POINTS]} if \
            len(sync) > self.KEEP_SYNC_POINTS else set()
        keep = [p for p in mine + [entry] if p["id"] not in drop]
        rows.append((self._points_key(by), "".join(
            json.dumps(p, sort_keys=True) + "\n" for p in keep).encode("utf-8")))
        for old in drop:
            for rel, _b in self.rows.items(self.point_key(old)):
                rows.append((rel, None))
        self.rows.put_many(rows)
        return entry

    @staticmethod
    def _parse_points(body) -> list[dict]:
        out = []
        for ln in bytes(body or b"").decode("utf-8", "replace").splitlines():
            try:
                got = json.loads(ln)
            except ValueError:
                continue
            if isinstance(got, dict) and got.get("id") and got.get("commit"):
                out.append(got)
        return out

    def _read_points(self, by: str) -> list[dict]:
        return self._parse_points(self._get(self._points_key(by)))

    def points(self) -> list[dict]:
        """Every restore point of the team, newest first (the versions managers named
        before restore points existed are named points too)."""
        out = []
        for rel, body in self._items("points/"):
            if rel.count("/") == 1 and rel.endswith(".jsonl"):
                out += self._parse_points(body)
        seen = {(p.get("kind"), p.get("name")) for p in out}
        for who, data in self.everyone().items():
            for name, v in (data.get("versions") or {}).items():
                if ("named", name) not in seen and v.get("commit"):
                    out.append({"id": "v-" + file_name(name), "kind": "named",
                                "name": name, "by": v.get("by", who), "host": "",
                                "at": v.get("at", ""), "commit": v["commit"]})
        out.sort(key=lambda p: p.get("at", ""), reverse=True)
        return out

    def point_team(self, pid: str) -> tuple[dict, dict[str, dict]] | None:
        """(team.json, {name: person record}) of a point; None when it kept none."""
        base = self.point_key(pid)
        rows = self.rows
        team = rows.get(base + "team.json")
        if team is None and self.local is not None:
            rows = _Rows(self.shared, True)     # a point made since your last Sync
            team = rows.get(base + "team.json")
        if team is None:
            return None
        people = {}
        for rel, body in rows.items(base + "people/"):
            got = _loads(body)
            people[str(got.get("name") or Path(rel).stem)] = got
        return _loads(team), people

    PLACE_KEYS = ("blocks", "released", "assigned")   # what a restore puts back per person

    def restore_point_files(self, pid: str) -> bool:
        """Names, roles, settings and who holds which block as they were at the point.
        Each person's computers, photos, activity and comments stay as they are."""
        got = self.point_team(pid)
        if got is None:
            return False
        team, people = got
        team.setdefault("members", {})
        self.save_settings(team)
        names = set(people) | set(self.everyone())
        for name in names:
            cur = self.person(name)
            old = people.get(name, {})
            changed = False
            for key in self.PLACE_KEYS:
                if cur.get(key) != old.get(key):
                    changed = True
                    if key in old:
                        cur[key] = old[key]
                    else:
                        cur.pop(key, None)
            if changed:
                self.save_person(name, cur)
        return True


class Block:
    """``size`` genes next to each other in the starting annotation."""

    __slots__ = ("number", "genes", "spans")

    def __init__(self, number: int) -> None:
        self.number = number
        self.genes: list[str] = []
        self.spans: list[list] = []          # [seqid, start, end] (1-based, as in GFF3)

    def where(self) -> str:
        seqid, start, end = self.spans[0]
        more = f" (+{len(self.spans) - 1} more)" if len(self.spans) > 1 else ""
        return f"{seqid}:{start:,}-{end:,}{more}"


def _natural(s: str):
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", s)]


class Blocks:
    """The blocks of an annotation: ``places`` is ``{gene: (seqid, start, end, strand)}``
    of the version the team started from. Everyone computes the same blocks from it."""

    def __init__(self, places: dict[str, tuple], size: int,
                 layout: list | None = None) -> None:
        self.size = max(1, int(size))
        self.blocks: list[Block] = []
        self.of_gene: dict[str, int] = {}
        order = sorted(places, key=lambda g: (_natural(places[g][0]), places[g][1], g))
        # a manager's re-cut (TeamFolder.resize_free_blocks): each block's number and
        # how many genes it holds, in genome order; used only when it fits the genes
        starts: dict[int, int] = {}
        try:
            at = 0
            for number, first, count in layout or []:
                if int(first) != at or int(count) < 1 or int(number) in starts.values():
                    raise ValueError
                starts[at] = int(number)
                at += int(count)
            if at != len(order):
                starts = {}
        except (TypeError, ValueError):
            starts = {}
        self.layout = bool(starts)
        for i, gene in enumerate(order):
            if starts:
                if i in starts:
                    self.blocks.append(Block(starts[i]))
            elif i % self.size == 0:
                self.blocks.append(Block(len(self.blocks) + 1))
            b = self.blocks[-1]
            seqid, start, end = places[gene][:3]
            b.genes.append(gene)
            self.of_gene[gene] = b.number
            if b.spans and b.spans[-1][0] == seqid:
                b.spans[-1][2] = max(b.spans[-1][2], end)
            else:
                b.spans.append([seqid, start, end])
        self._by_seqid: dict[str, list[tuple[int, int, int]]] = {}
        for b in self.blocks:
            for seqid, start, end in b.spans:
                self._by_seqid.setdefault(seqid, []).append((start, end, b.number))
        for spans in self._by_seqid.values():
            spans.sort()
        self._by_number = {b.number: b for b in self.blocks}

    def __len__(self) -> int:
        return len(self.blocks)

    def get(self, number: int) -> Block | None:
        return self._by_number.get(number)

    def at(self, seqid: str, pos: int) -> int:
        """The block at a place (the nearest one on the sequence); 0 when none."""
        spans = self._by_seqid.get(seqid)
        if not spans:
            return 0
        best = min(spans, key=lambda s: 0 if s[0] <= pos <= s[1]
                   else min(abs(pos - s[0]), abs(pos - s[1])))
        return best[2]

    def of(self, gene: str, place: tuple | None = None) -> int:
        """A gene's block: where it was at the start, else (a new gene) by its place."""
        k = self.of_gene.get(gene, 0)
        if not k and place and place[0]:
            k = self.at(place[0], (place[1] + place[2]) // 2)
        return k

    def order_for(self, name: str) -> list[int]:
        """The order in which ``name`` is offered free blocks: everyone starts at a
        different place of the genome and goes on from there, so two curators who take
        "the next block" at the same moment rarely meet."""
        n = len(self.blocks)
        if not n:
            return []
        import hashlib

        first = int(hashlib.sha1(name.lower().encode("utf-8")).hexdigest(), 16) % n
        return [self.blocks[(first + i) % n].number for i in range(n)]

    def next_free(self, name: str, claims: dict[int, dict]) -> int:
        return next((k for k in self.order_for(name) if k not in claims), 0)
