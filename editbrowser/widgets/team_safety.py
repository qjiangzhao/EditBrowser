"""Team curation, made robust the git way (qian 2026-11-23, "apply all"):

* **Sync lock**: one Sync at a time in the shared folder (``<shared>.lock``; a second
  person waits a few seconds, a lock left by a Sync that died times out);
* **health check**: the shared database is checked before and after a Sync, and it is
  never written in place: a copy is changed on this computer and swapped in whole
  (``genome_vcs.repository.write_whole``);
* **preview**: what a Sync will share, get and maybe keep in two versions, before it
  does it (git fetch + diff);
* **undo last Sync**: your copy back to just before it (git reset ORIG_HEAD);
* **the team's records** (names, roles, blocks, comments, photos, restore points) are
  rows inside every copy (``team_files``), so a shared copy made again from yours has
  them; no separate backup;
* **protected confirmed genes**: only a manager deletes a gene a manager confirmed;
* **named versions** (git tags): a manager names the team's version now; anyone exports
  it, a manager brings it back;
* **who changed each exon** (git blame), in Exons and history.

``TeamSafety`` is a mixin of ``team_more.TeamMore`` (so of ``team_ui.TeamMenu``).
"""

from __future__ import annotations

import json
import sqlite3
import time
from pathlib import Path

from PySide6.QtCore import QSettings, Qt
from PySide6.QtGui import QColor, QGuiApplication
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QDialog,
    QHeaderView,
    QInputDialog,
    QLabel,
    QTableWidget,
    QTableWidgetItem,
)

from genome_vcs import VCSError
from genome_vcs import serialization as vser
from genome_vcs import team_files as tf
from genome_vcs.repository import SHARED, check_file, clean_name
from editbrowser.widgets import rail_style as rs

PREVIEW_KEY = "team/sync_preview"     # no longer read: the preview is always shown
BIG_CHANGE = 20                       # more deletions than this: always previewed
LOCK_WAIT_S = 15                      # how long a Sync waits for someone else's
_LAST_SYNC = "last_sync"              # repo config: {before, after, branch, at, got}
CONFIRMED_BY = "manager_confirmed_by"   # GFF3 gene attributes: a manager's confirmation,
CONFIRMED_AT = "manager_confirmed_at"   # kept in exports so a new team starts with it


def gene_label(g, most: int = 3) -> str:
    """How a gene is named in team windows: its transcripts' names, as the track
    labels them ("BLGH_02316-mRNA-1"; qian 2026-11-26: a gene's own Name may be an
    old tool's model name), else the gene's name or ID."""
    names = [tr.name or tr.id for tr in (getattr(g, "transcripts", None) or [])]
    names = [n for n in dict.fromkeys(names) if n]
    if not names:
        return g.name or g.id
    more = len(names) - most
    return ", ".join(names[:most]) + (f" +{more}" if more > 0 else "")


def gene_title(g) -> str:
    """A gene in the Sync and restore lists (qian 2026-11-26): its transcripts
    first, then the gene's own name ("BLGH_02480-mRNA-1 (bghG0000520)"). A Sync
    conflict's second copy ("<id>.<Name>") is the same transcript, so it is left out."""
    if g is None:
        return ""
    names = [tr.name or tr.id for tr in (getattr(g, "transcripts", None) or [])]
    names = [n for n in dict.fromkeys(names) if n]
    names = [n for n in names if not any(n.startswith(m + ".") for m in names if m != n)]
    own = g.name or g.id
    if not names:
        return own
    return ", ".join(names) + (f" ({own})" if own and own not in names else "")


def _point_when(p: dict) -> str:
    """When a restore point was made: "23 Nov 2026 19:35"."""
    from editbrowser.widgets.team_ui import _when

    return _when(p.get("at", ""), full=True)


def _genes(units) -> list[str]:
    return sorted(u for u in units if not u.startswith("#"))


# the Sync window's dots (qian 2026-11-26): blue for what you share, green for what
# teammates bring, grey for nothing; blue and green stay apart for colour-blind eyes
MINE, THEIRS = rs.ACCENT, rs.GREEN

_WORD_TEXT = {vser.CONFIRMED: "confirmed", vser.RETURNED: "returned"}


def _words(repo, a: dict, b: dict) -> list[tuple[str, str]]:
    """Managers' words that differ from state ``a`` to state ``b``: (gene, "confirmed",
    "returned" or "confirm taken back"), so a Sync shows them too (qian 2026-11-25)."""
    out = []
    for key in sorted(k for k in set(a) | set(b)
                      if k.startswith(vser.REVIEW) and a.get(k) != b.get(k)):
        word = "confirm taken back"
        if b.get(key):
            try:
                state = vser.review_parse(repo.blob(b[key])).get("state", "")
            except (VCSError, OSError, KeyError, ValueError):
                state = ""
            word = _WORD_TEXT.get(state, "confirm taken back")
        out.append((key[len(vser.REVIEW):], word))
    return out


def _word_parts(words) -> str:
    """"2 confirmed, 1 returned"."""
    n: dict[str, int] = {}
    for _u, w in words:
        n[w] = n.get(w, 0) + 1
    return ", ".join(f"{k} {w}" for w, k in n.items())


def _changed(a: dict, b: dict) -> tuple[list[str], list[str], list[str]]:
    """Genes added, changed and deleted from state ``a`` to state ``b``."""
    ga, gb = set(_genes(a)), set(_genes(b))
    added = sorted(gb - ga)
    deleted = sorted(ga - gb)
    changed = sorted(u for u in ga & gb if a[u] != b[u])
    return added, changed, deleted


def _exons_of(text: str | None, tid: str) -> set[tuple[int, int]]:
    if not text:
        return set()
    return {(f.start - 1, f.end) for f in vser.features(text)
            if f.type == "exon" and tid in f.parents}


def clean(name: str) -> str:
    return tf.file_name(name or "").lower()


def _gene_line_index(lines: list[str]) -> int:
    for i, ln in enumerate(lines):
        if ln and not ln.startswith("#") and ln.count("\t") >= 8 and \
                "Parent=" not in ln.split("\t")[8]:
            return i
    return -1


def _set_gene_attrs(text: str, attrs: dict) -> str:
    from urllib.parse import quote

    lines = text.split("\n")
    i = _gene_line_index(lines)
    if i < 0:
        return text
    cols = lines[i].split("\t")
    kept = [a for a in cols[8].split(";") if a and a.split("=", 1)[0] not in attrs]
    kept += [f"{k}={quote(str(v), safe=' :-_.')}" for k, v in attrs.items() if v]
    cols[8] = ";".join(kept)
    lines[i] = "\t".join(cols)
    return "\n".join(lines)


def _take_gene_attrs(text: str, keys: tuple[str, str]) -> tuple[str, str, str]:
    """(value of keys[0], value of keys[1], the text without both) from the gene line."""
    from urllib.parse import unquote

    lines = text.split("\n")
    i = _gene_line_index(lines)
    if i < 0:
        return "", "", text
    cols = lines[i].split("\t")
    got = {}
    kept = []
    for a in cols[8].split(";"):
        k, _eq, v = a.partition("=")
        if k in keys:
            got[k] = unquote(v)
        elif a:
            kept.append(a)
    cols[8] = ";".join(kept)
    lines[i] = "\t".join(cols)
    return got.get(keys[0], ""), got.get(keys[1], ""), "\n".join(lines)


class TeamSafety:
    """Mixin: see the module."""

    # ------------------------------------------------------------------ helpers

    def _gene_name(self, unit: str) -> str:
        t = self.editor.track()
        g = t.doc.genes.get(unit) if t is not None else None
        return gene_label(g) if g is not None else unit

    def _gene_title(self, unit: str) -> str:
        t = self.editor.track()
        g = t.doc.genes.get(unit) if t is not None else None
        return gene_title(g) if g is not None else unit

    def _names(self, units, n: int = 8) -> str:
        names = [self._gene_name(u) for u in units[:n]]
        return ", ".join(names) + (f" and {len(units) - n} more" if len(units) > n else "")

    # ------------------------------------------------------------------ protected genes

    def confirmed_units(self, repo, ref: str | None = None, working: bool = False) -> set:
        try:
            return {u for u, r in repo.reviews(ref, working=working).items()
                    if r.state == vser.CONFIRMED and r.current}
        except (VCSError, OSError, KeyError):
            return set()

    def protected(self, t, gene_ids) -> list[str]:
        """Of ``gene_ids``, the genes a manager confirmed, which only a manager may
        delete (none when you are a manager, or not in a team)."""
        repo = self.repo(t) if t is not None else None
        if repo is None or not repo.remote or self.is_manager(repo):
            return []
        sure = self.confirmed_units(repo, working=True)
        return [g for g in gene_ids if g in sure]

    def say_protected(self, units) -> None:
        self._say(f"{self._names(list(units))} {'is' if len(units) == 1 else 'are'} "
                  "confirmed by a manager, so only a manager can delete "
                  f"{'it' if len(units) == 1 else 'them'}. You can still edit "
                  f"{'it' if len(units) == 1 else 'them'}, or leave a comment for the "
                  "manager (right-click > Add comment…).", True)

    def protected_pending(self, repo) -> list[str]:
        """Confirmed genes your copy has deleted since the team last saw your work
        (a curator cannot share that)."""
        if not repo.remote or self.is_manager(repo):
            return []
        base = repo.ref(SHARED + repo.head) or repo.head_commit()
        if not base:
            return []
        try:
            work = repo.read_working()
        except (VCSError, OSError):
            return []
        return sorted(u for u in self.confirmed_units(repo, base) if u not in work)

    def _put_back(self, t, repo, units) -> None:
        base = repo.ref(SHARED + repo.head) or repo.head_commit()
        self._commit_pending(t, repo)
        repo.restore(base, list(units), repo.user)
        self._reload(t)

    def _check_protected(self, t, repo, quiet: bool) -> bool:
        """False (and, unless quiet, a word and Put them back) when a Sync would
        share the deletion of confirmed genes by a curator."""
        gone = self.protected_pending(repo)
        if not gone:
            return True
        if quiet:
            return False
        if self.ask_choice(
                "Confirmed genes deleted",
                f"You deleted {len(gone)} gene{'' if len(gone) == 1 else 's'} a manager "
                f"confirmed: {self._names(gone)}.",
                "Only a manager can delete a confirmed gene, so this Sync stops. Put "
                "them back, then Sync again (or ask a manager in a comment).",
                "Put them back"):
            _n, err = self._busy(lambda: self._put_back(t, repo, gone))
            if err:
                self._say(err, True)
            else:
                self._say(f"Put back: {self._names(gone)}. Sync again to share your work.")
        return False

    # ------------------------------------------------------------------ the lock

    def _take_lock(self, folder, repo, quiet: bool) -> str:
        """The Sync lock's token; "" (said, unless quiet) when someone else keeps it
        longer than LOCK_WAIT_S."""
        from editbrowser.widgets.team_ui import this_computer

        _cid, host = this_computer()
        try:
            token = folder.try_lock(repo.user, host)
        except OSError:
            return "-"                       # a read-only folder: go on without the lock
        if token or quiet:
            return token
        end = time.monotonic() + LOCK_WAIT_S
        from editbrowser.ui.busy_cursor import busy_cursor
        QGuiApplication.setOverrideCursor(busy_cursor())
        try:
            while not token and time.monotonic() < end:
                QApplication.processEvents()
                time.sleep(0.25)
                token = folder.try_lock(repo.user, host)
        finally:
            QGuiApplication.restoreOverrideCursor()
        if not token:
            who = folder.lock_holder() or {}
            self._say(f"{who.get('name') or 'Someone'} is syncing right now"
                      + (f" (on {who['host']})" if who.get("host") else "")
                      + ". Try again in a moment.", True)
        return token

    # ------------------------------------------------------------------ health

    def _shared_problem(self, repo, tries: int = 3) -> str:
        """"" when the shared database is sound. A synced folder may be writing it
        right now (busy, half downloaded): it is looked at again before it is called
        damaged."""
        if not repo.remote:
            return ""
        bad = ""
        for k in range(max(1, tries)):
            bad = check_file(Path(repo.remote))
            if not bad or "missing" in bad:
                return bad
            if k + 1 < tries:
                end = time.monotonic() + 1.0
                while time.monotonic() < end:
                    QApplication.processEvents()
                    time.sleep(0.1)
        return bad

    def tidy_conflicted(self, repo) -> int:
        """Copies of the shared database a synced folder made when two computers wrote
        it at once (Dropbox: "… conflicted copy …"): moved into ``<shared>.old/``,
        out of the way (the folder is only made when there is one). Nothing is lost: every save point in them came
        from someone's own copy, which shares it again at its next Sync."""
        if not repo.remote:
            return 0
        folder = self.folder(repo)
        if folder is None:
            return 0
        moved = 0
        for p in tf.conflicted_copies(repo.remote):
            dest = folder.old_dir / p.name
            try:
                dest.parent.mkdir(parents=True, exist_ok=True)
                p.replace(dest)
                moved += 1
            except OSError:
                continue
        if moved:
            try:
                folder.add_event(repo.user, f"moved {moved} conflicted cop"
                                 f"{'y' if moved == 1 else 'ies'} of the shared database "
                                 f"into {folder.old_dir.name}", kind="tidy")
            except OSError:
                pass
        return moved

    def _say_damaged(self, repo, bad: str) -> None:
        boss = self.is_manager(repo)
        self._say(f"The team's shared database has a problem: {bad}\n\nNothing of yours "
                  "is lost: your own copy holds your work and everyone's work as you last "
                  "synced it. " + (
                      "Team › Team settings…, Shared team database, Change…, Make a new "
                      "one from my copy rebuilds it from your copy, with the team's names, blocks and comments (they are "
                      "inside your copy too)." if boss else
                      "Ask a manager to rebuild it from their copy (Team › Team "
                      "settings…, Shared team database, Change…)."), True)

    # ------------------------------------------------------------------ Sync

    def safe_sync(self, quiet: bool = False) -> bool:
        """Sync with team, the safe way: preview (unless quiet or turned off), the
        confirmed-genes check, the health check, the lock, then the Sync itself
        (``_sync``), then the check again and the restore point. Undo last
        Sync takes it back."""
        t = self.editor.track()
        repo = self.repo(t) if t is not None else None
        if repo is None or not repo.remote or not Path(repo.remote).is_file():
            return self._sync(quiet)          # no team (yet), or away: as before
        if repo.merging():
            return self._sync(quiet)
        self.editor.save_track(t)
        if not self._check_protected(t, repo, quiet):
            return False
        bad = self._shared_problem(repo)
        if bad:
            if not quiet:
                self._say_damaged(repo, bad)
            return False
        nothing = False
        if not quiet:
            self._hold_auto = False             # a Sync by hand: merging by itself again
            info, err = self._busy(lambda: self.sync_preview(repo))
            if err:
                self._say(err, True)
                return False
            if not getattr(self, "_preview_skip", False) and \
                    self._preview_wanted(info) and not self.ask_sync_preview(info):
                return False
            nothing = not (any(info["out"]) or info["inc"] or info.get("words_out")
                           or info.get("words_in"))
        folder = self.folder(repo)
        token = self._take_lock(folder, repo, quiet) if folder is not None else "-"
        if not token:
            return False
        before = repo.head_commit()
        sent_before = repo.ref(SHARED + repo.head)
        try:
            ok = self._sync(quiet)
        finally:
            if folder is not None and token != "-":
                folder.unlock(token)
        after = repo.head_commit()
        if ok and before and after and after != before:
            before = self._own_part(repo, before, after)
            got = _changed(repo.state(before), repo.state(after))
            repo._set("config", _LAST_SYNC, json.dumps(
                {"before": before, "after": after, "branch": repo.head,
                 "at": time.strftime("%H:%M"), "got": sum(len(x) for x in got)}))
        if ok:
            self.note_here(repo)                # this computer works as my name
            bad = self._shared_problem(repo)
            if bad and not quiet:
                self._say_damaged(repo, bad)
            # every Sync that brings your new work to the team is a team restore
            # point (qian 2026-11-25)
            self.auto_point(repo, shared=self.note_share(repo, sent_before))
            self.share_rows(repo)               # this computer's note, the point
            self.tidy_conflicted(repo)
            try:                                # older conflicts drawn as two too
                self.show_old_conflicts(t)
            except Exception:                   # noqa: BLE001 - never stops a Sync
                pass
            if nothing:
                # a click that changed nothing still says so (qian 2026-11-26)
                self._say("Nothing to sync. You have no new changes to share, and the "
                          "team has nothing new for you.")
        return ok

    def note_share(self, repo, sent_before: str | None) -> bool:
        """When this Sync brought new work of yours to the team, note it: History
        shows that save point as a share (qian 2026-11-25: a Sync that only takes
        from the team is not one)."""
        folder = self.folder(repo)
        head = repo.ref(SHARED + repo.head)
        if folder is None or not head or head == sent_before:
            return False
        try:
            old = repo.ancestors(sent_before) if sent_before else set()
            me = (repo.user or "").strip().lower()
            mine = [c for c in repo.ancestors(head) - old
                    if (repo.get_commit(c).author or "").strip().lower() == me
                    and not repo.get_commit(c).parent2]
            if not mine:
                return False
            units = set()
            for i in range(0, len(mine), 400):
                part = mine[i:i + 400]
                units |= {u for (u,) in repo.db.execute(
                    "SELECT DISTINCT unit FROM changes WHERE commit_id IN (%s)"
                    % ",".join("?" * len(part)), part)}
            words = sum(1 for u in units if u.startswith(vser.REVIEW))
            # what each gene became, from what the team had before this Sync
            if not sent_before:              # a first Sync: from where the team started
                row = repo.db.execute("SELECT id FROM commits WHERE parent IS NULL "
                                      "ORDER BY time, id LIMIT 1").fetchone()
                sent_before = row[0] if row else None
            s0 = repo.state(sent_before) if sent_before else {}
            s1 = repo.state(head)
            kinds = {"added": 0, "changed": 0, "deleted": 0}
            for u in units:
                if vser.is_extra(u) or u.startswith("#") or s0.get(u) == s1.get(u):
                    continue
                kinds["added" if u not in s0 else "deleted" if u not in s1
                      else "changed"] += 1
            genes = sum(kinds.values())
            if genes or words:
                folder.add_share(repo.user, head, genes, words, kinds)
                return True
        except (VCSError, OSError, sqlite3.Error):
            pass
        return False

    def share_detail(self, repo, sh: dict, shares: dict | None = None) -> dict | None:
        """What one member's Sync shared, read from its save points (qian 2026-11-26):
        {"added", "changed", "deleted": counts, "changes": the gene changes}. From
        that member's previous share (or the start) to this one, only their own save
        points. None when this copy does not have that save point yet."""
        from genome_vcs import diff as df

        commit = sh.get("commit")
        try:
            if not commit or repo.get_commit(commit) is None:
                return None
            prev = None
            for c, x in (shares or {}).items():
                if x.get("name") == sh.get("name") and x.get("at", "") < sh.get("at", "") \
                        and (prev is None or x.get("at", "") > prev[1]):
                    prev = (c, x.get("at", ""))
            base = prev[0] if prev else None
            if base is not None:
                try:
                    repo.get_commit(base)
                except VCSError:
                    base = None
            if base is None:
                row = repo.db.execute("SELECT id FROM commits WHERE parent IS NULL "
                                      "ORDER BY time, id LIMIT 1").fetchone()
                base = row[0] if row else None
            old = repo.ancestors(base) if base else set()
            who = clean_name(sh.get("name", "")).lower()
            theirs = [repo.get_commit(c) for c in repo.ancestors(commit) - old]
            theirs = sorted((c for c in theirs
                             if clean_name(c.author or "").lower() == who),
                            key=lambda c: (c.time, c.id))
            mine = [c.id for c in theirs if not c.parent2]
            units: set = set()
            for i in range(0, len(mine), 400):
                part = mine[i:i + 400]
                units |= {u for (u,) in repo.db.execute(
                    "SELECT DISTINCT unit FROM changes WHERE commit_id IN (%s)"
                    % ",".join("?" * len(part)), part)}
            s0 = repo.state(base) if base else {}
            s1 = repo.state(commit)
            genes = {u for u in units if not u.startswith("#") and s0.get(u) != s1.get(u)}
            out = {"added": 0, "changed": 0, "deleted": 0}
            for u in genes:
                out["added" if u not in s0 else "deleted" if u not in s1 else "changed"] += 1
            out["changes"] = df.diff_states({u: s0[u] for u in genes if u in s0},
                                            {u: s1[u] for u in genes if u in s1},
                                            repo.blob)
            # every save point of theirs this Sync carried, oldest first (History
            # folds them into the Sync's row; qian 2026-11-26)
            out["commits"] = theirs
            return out
        except (VCSError, OSError, sqlite3.Error, KeyError):
            return None

    @staticmethod
    def _own_part(repo, before: str, after: str) -> str:
        """Where Undo last Sync goes back to: the save point the Sync made of your own
        edits (so they stay), else where you were before it."""
        try:
            cid = after
            for _ in range(10000):
                c = repo.get_commit(cid)
                if c.parent == before:
                    return cid if c.parent2 is None else before
                if c.parent is None or cid == before:
                    break
                cid = c.parent
        except (VCSError, KeyError, TypeError):
            pass
        return before

    def share_rows(self, repo) -> bool:
        """The team records written after a Sync's push (this computer's note, a
        restore point) into the shared database too, so others see them now."""
        if repo is None or not repo.remote:
            return False
        try:
            done = repo.share_rows()
        except (VCSError, OSError, sqlite3.Error):
            return False
        if done:
            self._absorb()
        return done

    def share_locked(self, repo, push) -> bool:
        """``push()`` (sharing your work only) under the Sync lock; False when someone
        else is syncing or a confirmed gene would go."""
        if self.protected_pending(repo):
            return False
        folder = self.folder(repo)
        token = self._take_lock(folder, repo, True) if folder is not None else "-"
        if not token:
            return False
        try:
            push()
        finally:
            if folder is not None and token != "-":
                folder.unlock(token)
        return True

    # ------------------------------------------------------------------ preview

    def sync_preview(self, repo) -> dict:
        """What a Sync would do now (after a fetch): {"out": (added, changed,
        deleted), "inc": [(who, added, changed, deleted)], "both": [genes changed on
        both sides, differently], "confirm": confirmations coming in}."""
        t = self.editor.track()
        if t is not None and self.repo(t) is repo:
            self.editor.save_track(t)          # edits in the window count too
        repo.fetch()
        self._fetched(repo)
        work = repo.read_working()
        mine = repo.ref(SHARED + repo.head) or repo.head_commit()
        sent = repo.state(mine) if mine else {}
        out = _changed(sent, work)
        words_out = _words(repo, sent, work)
        head = repo.head_commit()
        graph = repo._graph()
        have = repo.ancestors(head, graph) if head else set()
        inc, both, confirm, words_in = [], set(), 0, []
        sources = [(repo.head, repo.ref(SHARED + repo.head))]
        sources += [(n, self._tip(repo, n)[0]) for n in self.teammates(repo)]
        for name, tip in sources:
            if not tip or tip in have:
                continue
            s0, s1 = self._incoming_states(repo, head, tip)
            a, c, d = _changed(s0, s1)
            confirm += sum(1 for u in s1 if u.startswith(vser.REVIEW) and s0.get(u) != s1[u])
            from editbrowser.widgets.team_ui import _who

            who = "you, on another computer" if name == repo.head else _who(name)
            words = _words(repo, s0, s1)
            words_in += [(u, w, who) for u, w in words]
            if words:
                have |= repo.ancestors(tip, graph)
            if not (a or c or d):
                continue
            inc.append((who, a, c, d))
            mine_now = set(sum(_changed(s0, work), []))
            both |= {u for u in set(a + c + d) & mine_now if s1.get(u) != work.get(u)}
            have |= repo.ancestors(tip, graph)
        return {"out": out, "inc": inc, "both": sorted(both), "confirm": confirm,
                "words_out": words_out, "words_in": words_in}

    @staticmethod
    def _incoming_states(repo, head, tip) -> tuple[dict, dict]:
        """The states a Sync compares for one teammate: where the two lines met, and
        their newest save point."""
        base = repo.merge_base(head, tip) if head else None
        return (repo.state(base) if base else {}), repo.state(tip)

    def incoming_genes(self, repo, tip, head=None) -> tuple[list, list, list]:
        """Genes a Sync would bring from one teammate's save point ``tip``: added,
        changed, deleted (the same count the Sync preview shows)."""
        head = head or repo.head_commit()
        s0, s1 = self._incoming_states(repo, head, tip)
        return _changed(s0, s1)

    @staticmethod
    def _preview_wanted(info: dict) -> bool:
        if not (any(info["out"]) or info["inc"] or info.get("words_out")
                or info.get("words_in")):
            return False                       # nothing to share, nothing to get
        return True          # always shown; it has no "show this" tick (qian 2026-11-27)

    def ask_sync_preview(self, info: dict) -> bool:
        """The preview window; True: go on with the Sync."""
        d = SyncPreviewDialog(self.owner, info, self._gene_title)
        return d.exec() == QDialog.DialogCode.Accepted

    def preview_sync(self) -> None:
        """Team ⋯ > Preview Sync…: what Sync would do, without doing it."""
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return
        info, err = self._busy(lambda: self.sync_preview(repo))
        if err:
            return self._say(err, True)
        d = SyncPreviewDialog(self.owner, info, self._gene_title, go_text="Sync now")
        if d.exec() == QDialog.DialogCode.Accepted:
            self._preview_skip = True          # just seen: no second preview
            try:
                self.sync()
            finally:
                self._preview_skip = False

    # ------------------------------------------------------------------ undo last Sync

    def last_sync(self, repo) -> dict:
        try:
            got = json.loads(repo._get("config", _LAST_SYNC) or "{}")
        except ValueError:
            return {}
        if got.get("branch") != repo.head or got.get("after") != repo.head_commit():
            return {}                            # changed since: History is the way
        return got

    def undo_last_sync(self) -> bool:
        """Your copy back to just before the last Sync (what it brought in goes out
        again; your own edits stay). Teammates' work comes back at the next Sync,
        which you can preview first; merging by itself waits until then."""
        t, repo = self._ready()
        if repo is None:
            return False
        rec = self.last_sync(repo)
        if not rec:
            self._say("There is no Sync to undo: Undo last Sync works right after a Sync, "
                      "before new edits. To take back one save point, use History.")
            return False
        if repo.dirty():
            self._say("You have edited since the last Sync, so it cannot be undone as a "
                      "whole any more. Use History to take back single save points.")
            return False
        before, after, branch = rec["before"], rec["after"], rec["branch"]
        a, c, d = _changed(repo.state(before), repo.state(after))
        n = len(a) + len(c) + len(d)
        if not self.ask_choice(
                "Undo last Sync",
                f"Undo the Sync of {rec.get('at', '')}?",
                f"Your copy goes back to how it was just before it: the {n} gene"
                f"{'' if n == 1 else 's'} it brought in go back to how they were, and "
                "the team's copy of your work too. Your own edits stay. Teammates' work "
                "comes in again at your next Sync (use Preview Sync to look first).",
                "Undo"):
            return False

        def work():
            repo._set_ref(branch, before)
            repo.write_working(repo.state(before))
            folder = self.folder(repo)
            if repo.remote and Path(repo.remote).is_file() and \
                    repo.ref(SHARED + branch) == after:
                token = self._take_lock(folder, repo, False) if folder is not None else "-"
                if not token:
                    return False
                try:
                    repo.set_shared_ref(repo.remote, branch, before, force=True)
                finally:
                    if folder is not None and token != "-":
                        folder.unlock(token)
            elif repo.ref(SHARED + branch) == after:
                repo._set_ref(SHARED + branch, before)
            repo._set("config", _LAST_SYNC, None)
            return True

        ok, err = self._busy(work)
        self._reload(t)
        if err:
            self._say(err, True)
            return False
        self._hold_auto = True               # no merging by itself until a Sync by hand
        self._overview_key = None
        self._say("The last Sync is undone. Teammates' work comes in again at your next "
                  "Sync.")
        return bool(ok)

    # ------------------------------------------------------------------ restore points

    POINT_WORDS = {"named": "", "daily": "Start of the day", "sync": "After {by}'s Sync",
                   "undo": "{name}"}

    def point_label(self, p: dict) -> str:
        """How a restore point is called in the list."""
        if p.get("kind") == "named":
            return f"★ {p.get('name', '')}"
        word = self.POINT_WORDS.get(p.get("kind", ""), "{by}")
        name = p.get("name", "") or "Before a restore"
        # older points named "Before restore to Before restore to …": once
        # (qian 2026-11-26)
        while name.startswith("Before restore to Before restore to "):
            name = name[len("Before restore to "):]
        return word.format(by=p.get("by", "?"), name=name)

    def restore_points(self, repo) -> list[dict]:
        folder = self.folder(repo)
        try:
            return folder.points() if folder is not None and folder.exists() else []
        except OSError:
            return []

    def auto_point(self, repo, shared: bool = False) -> dict | None:
        """After a Sync: a restore point of the whole team as it is now (genes as this
        Sync left them, members, roles, blocks). Every Sync that brought your new work
        to the team (``shared``) makes one (qian 2026-11-25: each push of every member
        is a team restore point); one that only took from the team makes one only as
        the first of the day. The first of each day is kept for good; the others, the
        last TeamFolder.KEEP_SYNC_POINTS per person."""
        folder = self.folder(repo)
        head = repo.head_commit()
        if folder is None or not head or repo.ref(SHARED + repo.head) != head:
            return None                          # not shared yet: no point
        try:
            points = folder.points()
        except OSError:
            return None
        if points and points[0].get("commit") == head:
            return None                          # nothing changed since the last one
        today = tf.now()[:10]
        if not any(p.get("at", "")[:10] == today for p in points):
            kind = "daily"
        elif shared:
            kind = "sync"
        else:
            return None                          # took only: nothing new of yours
        from editbrowser.widgets.team_ui import this_computer

        try:
            return folder.add_point(repo.user, kind, head, host=this_computer()[1])
        except OSError:
            return None

    def named_versions(self, repo) -> list[dict]:
        """The named restore points: {"name", "commit", "by", "at", "id"}, newest first."""
        return [p for p in self.restore_points(repo) if p.get("kind") == "named"]

    def name_version(self, name: str | None = None) -> bool:
        """A manager names the team as it is now (after a Sync), like a git tag: a
        restore point that is kept for good."""
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return False
        if not self.is_manager(repo):
            self._say("Only a manager names a version.", True)
            return False
        if name is None:
            name, ok = QInputDialog.getText(
                self.owner, "Name this version",
                "A name for the team as it is now (it is synced first), e.g. Release 1:")
            if not ok:
                return False
        name = (name or "").strip()
        if not name:
            return False
        if any(v["name"].lower() == name.lower() for v in self.named_versions(repo)):
            self._say(f"There is a version named {name} already.", True)
            return False
        if not self.sync(quiet=True):
            self._say("Could not sync just now (someone else may be syncing): try again "
                      "in a moment.", True)
            return False
        from editbrowser.widgets.team_ui import this_computer

        def work():
            folder = self.folder(repo)
            cid = repo.head_commit()
            folder.add_point(repo.user, "named", cid, name, this_computer()[1])
            folder.add_event(repo.user, f"named the version {name}", kind="version")
            repo.share_rows()
            return cid

        cid, err = self._busy(work)
        if err:
            self._say(err, True)
            return False
        self._overview_key = None
        self._say(f"Named the team's version {name}. It is a team restore point in "
                  "Team › History…, where a manager can restore it.")
        return True

    def restore_points_dialog(self) -> None:
        """Team ⋯ > Restore points…: the whole team at earlier moments. Anyone exports
        one as GFF3; a manager restores one."""
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return
        rows = self.restore_points(repo)
        if not rows:
            self._say("There is no restore point yet. One is made at the first Sync of "
                      "each day and at every Sync that shares new work.")
            return
        d = RestorePointsDialog(self.owner, rows, self.is_manager(repo), self.point_label)
        d.exec()
        if d.choice and d.picked is not None:
            p = rows[d.picked]
            if d.choice == "export":
                self.export_point(p)
            elif d.choice == "restore":
                self.restore_point(p)

    # older names, kept for menus and tests
    versions_dialog = restore_points_dialog

    def _have_commit(self, repo, cid: str) -> bool:
        try:
            repo.get_commit(cid)
            return True
        except VCSError:
            pass
        self._busy(repo.fetch)
        try:
            repo.get_commit(cid)
            return True
        except VCSError:
            self._say("That restore point is not in the shared database yet (whoever made "
                      "it has not synced since): try again later.", True)
            return False

    def export_point(self, p: dict) -> bool:
        t, repo = self._ready()
        if repo is None or not self._have_commit(repo, p["commit"]):
            return False
        return self.export_version(p["commit"], p.get("name") or p.get("at", "")[:10])

    export_named = export_point

    def team_files_point(self, repo, p: dict) -> dict | None:
        """The restore point whose members, roles and blocks go with ``p``: ``p``
        itself when it kept them, else the nearest restore point at or before it
        that did (a synced save point with no point of its own, qian 2026-11-25),
        so blocks never stay as they are now while genes go back."""
        folder = self.folder(repo)
        if folder is None:
            return None
        if p.get("id") and folder.point_team(p["id"]) is not None:
            return p
        from editbrowser.widgets.team_ui import _entry_time

        when = _entry_time(p)
        if not when:
            return None
        for q in self.restore_points(repo):          # newest first
            if q.get("id") and q is not p and 0 < _entry_time(q) <= when \
                    and folder.point_team(q["id"]) is not None:
                return q
        return None

    def restore_info(self, repo, p: dict) -> dict:
        """What restoring ``p`` would change, against this copy as it is now."""
        now, old = repo.state(repo.head_commit()), repo.state(p["commit"])
        genes = _changed({k: v for k, v in now.items() if not vser.is_extra(k)},
                         {k: v for k, v in old.items() if not vser.is_extra(k)})
        words = sum(1 for k in set(now) | set(old)
                    if k.startswith(vser.REVIEW) and now.get(k) != old.get(k))
        two = sum(1 for k in set(now) | set(old)
                  if k.startswith(vser.TWO) and now.get(k) != old.get(k))
        team: list[str] = []
        folder = self.folder(repo)
        fp = self.team_files_point(repo, p)
        got = folder.point_team(fp["id"]) if fp is not None else None
        if got is not None:
            was, people = got
            cur = folder.members()
            was_m = was.get("members") or {}
            for n in sorted(set(cur) - set(was_m)):
                team.append(f"{n} leaves the members list")
            for n in sorted(set(was_m) - set(cur)):
                team.append(f"{n} comes back as a member")
            for n in sorted(set(cur) & set(was_m)):
                if cur[n].get("role") != was_m[n].get("role"):
                    team.append(f"{n} becomes {was_m[n].get('role', 'curator')} again")
            if was.get("block_genes") != folder.settings().get("block_genes"):
                team.append(f"block size back to {was.get('block_genes') or 'none'}")
            moved = 0
            for n, data in folder.everyone().items():
                if (data.get("blocks") or {}) != ((people.get(n) or {}).get("blocks") or {}):
                    moved += 1
            if moved:
                team.append(f"blocks of {moved} member{'' if moved == 1 else 's'} as they were")
        return {"genes": genes, "words": words, "two": two, "team": team,
                "files": got is not None,
                "files_from": (self.point_label(fp) + ", " + _point_when(fp))
                if fp is not None and fp is not p else ""}

    def restore_point(self, p: dict) -> bool:
        """A manager restores the whole team to a point: every gene, the managers'
        confirmations, the open Two versions, the members, roles and blocks as they
        were. It is one new save point that reaches everyone at their next Sync, and
        a point made just before it takes it back."""
        t, repo = self._ready()
        if repo is None or not self._remote_ok(repo):
            return False
        if not self.is_manager(repo):
            self._say("Only a manager restores the team to a restore point.", True)
            return False
        if repo.merging():
            self._say("Two versions are still being settled: finish that first.", True)
            return False
        if not self.sync(quiet=True):
            self._say("Could not sync just now (someone else may be syncing): try again "
                      "in a moment. A restore starts from everyone's newest work.", True)
            return False
        if not self._have_commit(repo, p["commit"]):
            return False
        label = self.point_label(p)
        fp = self.team_files_point(repo, p)
        info, err = self._busy(lambda: self.restore_info(repo, p))
        if err:
            self._say(err, True)
            return False
        d = RestorePreviewDialog(self.owner, label, p, info, self._gene_title)
        if d.exec() != QDialog.DialogCode.Accepted:
            return False
        folder = self.folder(repo)
        from editbrowser.widgets.team_ui import this_computer

        token = self._take_lock(folder, repo, False)
        if not token:
            return False

        def work():
            self._commit_pending(t, repo)
            repo.push()
            # a short name, never "Before restore to Before restore to …"
            target = (f"the point of {_point_when(p)}" if p.get("kind") == "undo"
                      else label)
            undo = folder.add_point(repo.user, "undo", repo.head_commit(),
                                    f"Before restore to {target}", this_computer()[1])
            repo.restore(p["commit"], None, repo.user)
            repo.push()
            if fp is not None:              # members and blocks: p's or the nearest before
                folder.restore_point_files(fp["id"])
            folder.add_event(repo.user, f"restored the team to {label}", kind="restore")
            repo.share_rows()
            return undo

        try:
            _undo, err = self._busy(work)
        finally:
            if token != "-":
                folder.unlock(token)
        self._reload(t)
        self._overview_key = None
        self._claims_key = None
        self._blocks_sig = None
        if err:
            self._say(err, True)
            return False
        self._say(f"The team is restored to {label}. Everyone gets it at their next Sync. "
                  "To take it back: Restore points… > “Before restore to "
                  f"{label}”.")
        return True

    # ------------------------------------------------------------------ who changed what

    def exon_authors(self, t, gene_id: str, tid: str) -> dict | None:
        """``{(start, end): (who, when, at_start)}`` for each exon of transcript
        ``tid`` as it is now: the save point that made the exon as it is (git blame,
        per exon). None outside a team."""
        repo = self.repo(t) if t is not None else None
        if repo is None:
            return None
        head = repo.head_commit()
        key = (str(repo.path), head, gene_id, tid)
        cache = self.__dict__.setdefault("_blame_cache", {})
        if key in cache:
            return cache[key]
        out: dict = {}
        try:
            for c, text in repo.history(gene_id):         # newest first
                if text is None or c.parent2:
                    continue                    # a merge only carries others' work
                prev_h = repo.state(c.parent).get(gene_id) if c.parent else None
                cur = _exons_of(text, tid)
                prev = _exons_of(repo.blob(prev_h) if prev_h else None, tid)
                for x in cur - prev:
                    out.setdefault(x, (c.author, c.time, c.parent is None))
        except (VCSError, OSError):
            return None
        if len(cache) > 200:
            cache.clear()
        cache[key] = out
        return out


    # ------------------------------------------------------------------ one window per copy

    @staticmethod
    def _edit_mark(path) -> Path:
        p = Path(path)
        return p.with_name(f".{p.name}.editing")

    def claim_edit(self, path) -> bool:
        """This EditBrowser edits ``path``: a small mark beside it says so. False (and
        a warning, once) when another EditBrowser on this computer edits it already;
        both would save the whole file and overwrite each other's edits."""
        import os
        import socket

        seen = self.__dict__.setdefault("_edit_claims", {})
        key = str(Path(path))
        if key in seen:
            return seen[key]
        mark = self._edit_mark(path)
        me = {"pid": os.getpid(), "host": socket.gethostname()}
        other = tf._read(mark)
        held = False
        if other and other.get("host") == me["host"] and other.get("pid") != me["pid"]:
            held = tf.pid_alive(other["pid"]) is True     # that EditBrowser still runs
        if not held:
            try:
                tf._write(mark, {**me, "at": tf.now()})
            except OSError:
                pass
        seen[key] = not held
        if held:
            self._say(f"{Path(path).name} is open for editing in another EditBrowser "
                      "window too. Edit it in one window only: each window saves the whole "
                      "file, so one would overwrite the other's edits, and each would "
                      "show the other's Sync as new work. Close this window (or the "
                      "other) before editing.", True)
        return not held

    def release_edits(self) -> None:
        import os

        for key, mine in (self.__dict__.get("_edit_claims") or {}).items():
            mark = self._edit_mark(key)
            if mine and tf._read(mark).get("pid") == os.getpid():
                try:
                    mark.unlink()
                except OSError:
                    pass

    def shared_has_news(self, repo) -> bool:
        """The shared copy holds a save point this copy has not got (read only, cheap):
        a push by another window of this same copy is no news."""
        import sqlite3

        try:
            db = sqlite3.connect(f"file:{Path(repo.remote).as_posix()}?mode=ro", uri=True,
                                 timeout=5)
            try:
                tips = {r[0] for r in db.execute("SELECT commit_id FROM refs")}
            finally:
                db.close()
        except (sqlite3.Error, OSError, TypeError):
            return True                         # cannot tell: Sync looks
        have = repo.db.execute
        return any(c and not have("SELECT 1 FROM commits WHERE id=?", (c,)).fetchone()
                   for c in tips)

    # ------------------------------------------------------------------ curation marks in GFF3

    @staticmethod
    def with_confirmations(repo, state: dict, cid: str | None = None) -> dict:
        """``{unit: text}`` for an export: each gene a manager confirmed (and not changed
        since) carries manager_confirmed_by / _at on its gene line, so a new team made
        from the file starts with the confirmations."""
        texts = {k: repo.blob(h) for k, h in state.items()}
        try:
            reviews = repo.reviews(cid) if cid else repo.reviews()
        except VCSError:
            return texts
        for unit, r in reviews.items():
            if r.state != vser.CONFIRMED or not r.current or unit not in texts:
                continue
            texts[unit] = _set_gene_attrs(texts[unit], {CONFIRMED_BY: r.by,
                                                        CONFIRMED_AT: r.at})
        return texts

    def carry_confirmations(self, t, repo) -> int:
        """A new team project from a GFF3 exported by an earlier team: the managers'
        confirmations in it become confirmations again (by the same names). The two
        attributes leave the file. Returns how many."""
        try:
            units = vser.split_units(Path(repo.working).read_text(encoding="utf-8"))
        except OSError:
            return 0
        found: dict[str, list[str]] = {}
        for unit, text in units.items():
            if vser.is_extra(unit) or CONFIRMED_BY not in text:
                continue
            by, _at, clean_text = _take_gene_attrs(text, (CONFIRMED_BY, CONFIRMED_AT))
            if not by:
                continue
            units[unit] = clean_text
            found.setdefault(by, []).append(unit)
        if not found:
            return 0
        Path(repo.working).write_text(vser.join_units(units), encoding="utf-8")
        repo.commit("Start curation: the earlier team's confirmations carried over")
        n = 0
        for by, us in found.items():
            repo.review(us, vser.CONFIRMED, by, note="carried over from the earlier team")
            n += len(us)
        return n


PREVIEW_ROWS = 12            # the Sync preview's gene list: taller lists scroll


def _natural_key(text: str):
    """"BLGH_2" before "BLGH_10"."""
    import re

    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", str(text))]


def group_rows(rows, name_of) -> list[tuple[str, str, str]]:
    """One row per gene and person, in the order of the genes' names: "changed,
    confirmed" for a gene changed and confirmed (qian 2026-11-26: the same transcript
    together)."""
    got: dict[tuple[str, str], list[str]] = {}
    for u, what, who in rows:
        whats = got.setdefault((u, who), [])
        if what not in whats:
            whats.append(what)
    out = [(u, ", ".join(whats), who) for (u, who), whats in got.items()]
    return sorted(out, key=lambda x: (_natural_key(name_of(x[0])), x[2] != "you"))


def join_both(rows, both: set) -> list[tuple[str, str, str]]:
    """A gene changed by you and a teammate is one row, "changed by both" with
    "you, Anna" (qian 2026-11-26: not the same gene twice)."""
    out, seen = [], {}
    for u, what, who in rows:
        if u not in both:
            out.append((u, what, who))
            continue
        if u not in seen:
            seen[u] = len(out)
            out.append((u, [], []))
        _u, whats, whos = out[seen[u]]
        for w in what.split(", "):
            w = "changed by both" if w == "changed" else w
            if w not in whats:
                whats.append(w)
        if who not in whos:
            whos.append(who)
    return [(u, ", ".join(w), ", ".join(sorted(p, key=lambda n: n != "you")))
            if isinstance(w, list) else (u, w, p) for u, w, p in out]


class SyncPreviewDialog(QDialog):
    """What a Sync will do: your genes going out, teammates' genes coming in, genes
    changed on both sides (merged piece by piece, or kept as two versions)."""



    def __init__(self, parent, info: dict, name_of, go_text: str = "Sync") -> None:
        super().__init__(parent)
        from editbrowser.widgets import team_live as tl

        self.setWindowTitle("Sync with team")
        body, foot, c = tl._help_frame(self, "Sync with team", "")   # no subtitle (qian)
        muted = c["muted"].name()
        added, changed, deleted = info["out"]
        rows: list[tuple[str, str, str]] = []        # (gene, what, who)

        def line(dot: str, text: str, warn: bool = False) -> None:
            lab = QLabel(f"<span style='color:{dot}'>●</span>&nbsp; {text}", self)
            lab.setWordWrap(True)
            if warn:
                lab.setStyleSheet(f"color: {rs.AMBER};")
            body.addWidget(lab)

        n_out = len(added) + len(changed) + len(deleted)
        if n_out:
            parts = [f"{len(x)} {w}" for x, w in ((changed, "changed"), (added, "new"),
                                                   (deleted, "deleted")) if x]
            line(MINE, f"<b>Share {n_out} of your gene{'' if n_out == 1 else 's'}</b>"
                            f" ({', '.join(parts)})")
            rows += [(u, "changed", "you") for u in changed]
            rows += [(u, "new", "you") for u in added]
            rows += [(u, "deleted", "you") for u in deleted]
        words_out = info.get("words_out") or []
        if words_out:
            k = len(words_out)
            line(MINE, f"<b>Share {k} manager's decision{'' if k == 1 else 's'}</b> "
                            f"({_word_parts(words_out)})")
            rows += [(u, w, "you") for u, w in words_out]
        if not n_out and not words_out:
            line(muted, "Nothing of yours to share")
        for who, a, ch, d in info["inc"]:
            n = len(a) + len(ch) + len(d)
            parts = [f"{len(x)} {w}" for x, w in ((ch, "changed"), (a, "new"),
                                                   (d, "deleted")) if x]
            line(THEIRS, f"<b>Get {n} gene{'' if n == 1 else 's'} from {who}</b>"
                           f" ({', '.join(parts)})")
            rows += [(u, "changed", who) for u in ch]
            rows += [(u, "new", who) for u in a]
            rows += [(u, "deleted", who) for u in d]
        words_in = info.get("words_in") or []
        by_who: dict[str, list] = {}
        for u, w, who in words_in:
            by_who.setdefault(who, []).append((u, w))
        for who, words in by_who.items():
            k = len(words)
            line(THEIRS, f"<b>Get {k} manager's decision{'' if k == 1 else 's'} from {who}"
                           f"</b> ({_word_parts(words)})")
            rows += [(u, w, who) for u, w in words]
        if not info["inc"] and not words_in:
            line(muted, "Nothing new from the team")
        if info.get("confirm") and "words_in" not in info:
            k = info["confirm"]
            line(THEIRS, f"{k} manager's decision{'' if k == 1 else 's'} (confirm or return) "
                           "coming in")
        both = info["both"]
        if both:
            line(rs.AMBER, f"<b>{len(both)} gene{'' if len(both) == 1 else 's'} changed by "
                           "you and a teammate</b>: merged piece by piece where they do not "
                           "touch, else both versions show as separate transcripts (a Sync conflict)")
        big = len(deleted) > BIG_CHANGE or any(len(x[3]) > BIG_CHANGE for x in info["inc"])
        if big:
            line(rs.RED, "<b>Many genes are deleted in this Sync.</b> Look at the list "
                         "before you go on; Undo last Sync takes it back.", True)
        both_set = set(both)
        rows = join_both(group_rows(rows, name_of), both_set)
        self.table = QTableWidget(len(rows), 3, self)
        self.table.setHorizontalHeaderLabels(["Gene", "What", "Who"])
        rs.flat_table(self.table)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        for r, (u, what, who) in enumerate(rows):
            for col, text in enumerate((name_of(u), what, who)):
                item = QTableWidgetItem(text)
                if col == 2:                 # who: the colour of its dot above
                    item.setForeground(QColor(rs.AMBER if u in both_set else
                                              MINE if who == "you" else THEIRS))
                elif "deleted" in what.split(", "):
                    item.setForeground(QColor(rs.RED))
                elif u in both_set:
                    item.setForeground(QColor(rs.AMBER))
                self.table.setItem(r, col, item)
        self.table.setVisible(bool(rows))
        # as tall as its rows, up to MAX_ROWS; more scroll (qian 2026-11-24). One
        # tight line per gene (qian 2026-11-26): no wrapping, long names cut at the end
        self.table.setWordWrap(False)
        self.table.setTextElideMode(Qt.TextElideMode.ElideRight)
        row_h = max(self.table.fontMetrics().height() + 6, 20)
        vh = self.table.verticalHeader()
        vh.setSectionResizeMode(QHeaderView.ResizeMode.Fixed)
        vh.setDefaultSectionSize(row_h)
        shown = min(len(rows), PREVIEW_ROWS)
        self.table.setFixedHeight(self.table.horizontalHeader().sizeHint().height()
                                  + shown * row_h + 2 * self.table.frameWidth() + 2)
        self.table.setVerticalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAsNeeded if len(rows) > PREVIEW_ROWS
            else Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        body.addWidget(self.table)
        # no "Show this before every Sync" tick: always shown (qian 2026-11-27)
        foot.addStretch(1)
        cancel = tl._help_button("Cancel", self, c)
        cancel.clicked.connect(self.reject)
        self.go = tl._help_button(go_text, self, c)
        self.go.clicked.connect(self.accept)
        foot.addWidget(cancel)
        foot.addWidget(self.go)
        self.rows = rows
        from editbrowser.widgets.dialogs import fit_height

        fit_height(self, 560)


class RestorePointsDialog(QDialog):
    """The team's restore points: when, what, who. Export GFF3 for anyone, Restore…
    for a manager."""

    def __init__(self, parent, rows: list[dict], boss: bool, label_of) -> None:
        super().__init__(parent)
        from editbrowser.widgets import team_live as tl
        from editbrowser.widgets.team_ui import _ago

        self.setWindowTitle("Restore points")
        body, foot, c = tl._help_frame(
            self, "Restore points",
            "The whole team at earlier moments: genes, confirmations, members and blocks")
        self.table = QTableWidget(len(rows), 3, self)
        self.table.setHorizontalHeaderLabels(["When", "Point", "By"])
        rs.flat_table(self.table)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        for col in (0, 2):
            head.setSectionResizeMode(col, QHeaderView.ResizeMode.ResizeToContents)
        for r, p in enumerate(rows):
            when = _ago(p.get("at", "")) + (f"  ({p['at'][:16].replace('T', ' ')} UTC)"
                                            if p.get("at") else "")
            for col, text in enumerate((when, label_of(p), p.get("by", ""))):
                item = QTableWidgetItem(text)
                if p.get("kind") == "named" and col == 1:
                    f = item.font()
                    f.setBold(True)
                    item.setFont(f)
                item.setToolTip(f"{label_of(p)}, {p.get('by', '')}"
                                + (f" on {p['host']}" if p.get("host") else "")
                                + f", save point {p.get('commit', '')[:8]}")
                self.table.setItem(r, col, item)
        if rows:
            self.table.selectRow(0)
        body.addWidget(self.table, 1)
        note = QLabel("A point is made at the first Sync of each day, at every Sync "
                      "that shares new work, and when a manager names a version. A "
                      "restore makes a "
                      "point first, so it can be taken back." if boss else
                      "Only a manager restores the team; anyone can export a point as "
                      "GFF3.", self)
        note.setWordWrap(True)
        note.setStyleSheet(f"color: {c['muted'].name()};")
        body.addWidget(note)
        self.choice, self.picked = "", None
        self.export = tl._help_button("Export GFF3…", self, c)
        self.export.clicked.connect(lambda: self._end("export"))
        foot.addWidget(self.export)
        foot.addStretch(1)
        close = tl._help_button("Close", self, c)
        close.clicked.connect(self.reject)
        foot.addWidget(close)
        self.restore = tl._help_button("Restore…", self, c)
        self.restore.clicked.connect(lambda: self._end("restore"))
        self.restore.setVisible(boss)
        foot.addWidget(self.restore)
        self.resize(620, 420)

    def _end(self, choice: str) -> None:
        r = self.table.currentRow()
        if r < 0:
            return
        self.choice, self.picked = choice, r
        self.accept()


class RestorePreviewDialog(QDialog):
    """What a restore will change, before it does it."""

    def __init__(self, parent, label: str, p: dict, info: dict, name_of) -> None:
        super().__init__(parent)
        from editbrowser.widgets import team_live as tl

        self.setWindowTitle("Restore the team")
        body, foot, c = tl._help_frame(self, f"Restore the team to {label}",
                                       "Everyone gets it at their next Sync")
        added, changed, deleted = info["genes"]
        rows: list[tuple[str, str]] = []

        def line(dot: str, text: str) -> None:
            lab = QLabel(f"<span style='color:{dot}'>●</span>&nbsp; {text}", self)
            lab.setWordWrap(True)
            body.addWidget(lab)

        n = len(added) + len(changed) + len(deleted)
        if n:
            # the point's view: genes made since go away, deleted ones come back
            parts = [f"{len(x)} {w}" for x, w in ((changed, "go back to how they were"),
                                                   (deleted, "made since are removed"),
                                                   (added, "deleted since come back")) if x]
            line(rs.ACCENT, f"<b>{n} gene{'' if n == 1 else 's'}</b>: " + ", ".join(parts))
            rows += [(u, "back to how it was") for u in changed]
            rows += [(u, "removed (made since)") for u in deleted]
            rows += [(u, "comes back") for u in added]
        else:
            line(c["muted"].name(), "Genes: as they are now")
        if info["words"]:
            line(rs.GREEN, f"{info['words']} manager's decision{'' if info['words'] == 1 else 's'}"
                           " (confirm or return) as they were")
        if info["two"]:
            line(rs.AMBER, f"{info['two']} Two versions as they were")
        for x in info["team"]:
            line(rs.VIOLET, x)
        if not info["files"]:
            line(c["muted"].name(), "Members and blocks stay as they are (no restore "
                                    "point before this one kept them)")
        elif info.get("files_from"):
            line(c["muted"].name(), "Members and blocks as at the nearest restore point "
                                    f"before it: {info['files_from']}")
        line(c["muted"].name(), "Comments, photos and activity stay. Work a teammate has "
                                "not synced yet stays theirs.")
        rows = sorted(rows, key=lambda x: _natural_key(name_of(x[0])))
        self.table = QTableWidget(len(rows), 2, self)
        self.table.setHorizontalHeaderLabels(["Gene", "Becomes"])
        rs.flat_table(self.table)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(
            1, QHeaderView.ResizeMode.ResizeToContents)
        for r, (u, what) in enumerate(rows):
            self.table.setItem(r, 0, QTableWidgetItem(name_of(u)))
            self.table.setItem(r, 1, QTableWidgetItem(what))
        self.table.setVisible(bool(rows))
        # as tall as its rows, up to MAX_ROWS; more scroll. One tight line per gene
        # (qian 2026-11-26): no wrapping, long names cut at the end
        self.table.setWordWrap(False)
        self.table.setTextElideMode(Qt.TextElideMode.ElideRight)
        row_h = max(self.table.fontMetrics().height() + 6, 20)
        vh = self.table.verticalHeader()
        vh.setSectionResizeMode(QHeaderView.ResizeMode.Fixed)
        vh.setDefaultSectionSize(row_h)
        shown = min(len(rows), PREVIEW_ROWS)
        self.table.setFixedHeight(self.table.horizontalHeader().sizeHint().height()
                                  + shown * row_h + 2 * self.table.frameWidth() + 2)
        self.table.setVerticalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAsNeeded if len(rows) > PREVIEW_ROWS
            else Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        body.addWidget(self.table)
        self.rows = rows
        foot.addStretch(1)
        cancel = tl._help_button("Cancel", self, c)
        cancel.clicked.connect(self.reject)
        self.go = tl._help_button("Restore", self, c)
        self.go.clicked.connect(self.accept)
        foot.addWidget(cancel)
        foot.addWidget(self.go)
        self.resize(560, 260 + min(10, len(rows)) * 22 if rows else 300)
