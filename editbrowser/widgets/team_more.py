"""Team curation v3 (plan of 2026-11-22), the parts of the Team menu added then:

* live: the shared folder is watched; teammates' work, blocks, numbers and comments
  show within seconds (``team_live``), merged by itself after 20 s idle;
* ✓ (a curator approved) and ✓✓ (a manager confirmed); a manager's Approve is both;
* everyone's progress (genes, transcripts, genome share), counted on their computer;
* my region: the next unchecked gene in my blocks (⌥M), a person's block on a click;
* comments on genes, blocks and people, both ways;
* one edit track, and Copy to edit track from any other GFF;
* evidence: RNA tracks used for the gene checks, the team's evidence list, and which
  tracks were in use when a gene was approved;
* special cases: a team started from solo work, own earlier work brought in on
  join, the same name open on two computers, a genome that does not match.

``TeamMore`` is a mixin of ``team_ui.TeamMenu``.
"""

from __future__ import annotations

import sqlite3
import time
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QSettings, Qt, QTimer
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QSpinBox,
    QWidget,
)

from genome_vcs import VCSError
from genome_vcs import serialization as vser
from genome_vcs import team_files as tf
from genome_vcs.repository import clean_name
from editbrowser.widgets import rail_style as rs
from editbrowser.widgets import team_live as tl
from editbrowser.widgets.team_safety import TeamSafety

# the Gene editor list's team entries: (menu text, key, noun after "N genes")
TEAM_SHOW = (("My region", "mine", "in my region"),
             ("Waiting for confirm", "confirm", "waiting for confirm"),
             ("With comments", "comments", "with comments"),
             ("Sync conflicts", "conflicts", "in a Sync conflict"))
IDLE_S = 20               # teammates' work is merged by itself after this long idle
SHARE_S = 120             # (no longer used: genes move only on Sync, qian 2026-11-24)
HEARTBEAT_S = 300         # "works from this computer now", for the two-computer warning
TWO_PC_S = 3 * 3600       # a computer that opened or Synced this name in the last 3 h
_AUTO_KEY = "team/auto_merge"
GREEN_DARK = "#137a43"


CONFIRM_WAIT_MS = 2500      # a manager's confirms are recorded once the clicks pause

def _now() -> str:
    return tf.now()


def _named_chip(chip, word: str, who: str, gap: str = " ") -> str:
    """"Approved  Anna" on one line: a name too long for the card is shortened in
    the middle ("Jiang…Qian"), never wrapped (qian 2026-11-25); the full name is in
    the chip's hover."""
    if not who:
        chip.setToolTip("")
        return word
    from PySide6.QtGui import QFontMetrics

    card = chip.parentWidget()
    room = (card.width() if card is not None else 0) - 28
    fm = QFontMetrics(chip.font())
    head = word + gap
    if room > 80 and fm.horizontalAdvance(head + who) > room:
        least = fm.horizontalAdvance("Ab…yz")
        who_ = fm.elidedText(who, Qt.TextElideMode.ElideMiddle,
                             max(least, room - fm.horizontalAdvance(head)))
        chip.setToolTip(f"{word} {who}")
        return head + who_
    chip.setToolTip("")
    return head + who


def _curated_end(name: str) -> str:
    """The working copy ending of ``name`` (.gb_curated.gff3 or the old one); ""."""
    from editbrowser.backends import gene_models as gm

    for end in (gm.CURATED_SUFFIX, *gm.OLD_CURATED_SUFFIXES):
        if name.endswith(end):
            return end
    return ""


class TeamMore(TeamSafety):
    """Mixin of ``TeamMenu``: see the module."""

    # ------------------------------------------------------------------ set up

    def more_init(self) -> None:
        self._live = None              # (key, FolderWatcher)
        self._strip = None             # (old floating note; news never covers the tracks)
        self._news: list[str] = []     # teammates' news, shown by the Team tab + panel
        self._news_amber = False       # some of it is in my region
        self._news_get = False         # new work in the shared copy to get
        self._seen_at = _now()
        self._remote_new = False
        self._last_rev = None
        self._last_edit = time.monotonic()
        self._last_share = time.monotonic()
        self._share_due = False
        # a manager's Approve is also the confirm (✓✓); recording it means a save
        # point of the whole file, so it waits until the clicks pause, then goes in
        # one for all the genes approved meanwhile (shown as confirmed already)
        self._confirm_due: set[str] = set()
        self._confirm_timer = QTimer(self.owner)
        self._confirm_timer.setSingleShot(True)
        self._confirm_timer.setInterval(CONFIRM_WAIT_MS)
        self._confirm_timer.timeout.connect(self._safe(self.flush_confirms))
        self._progress_sent = None
        self._beat = 0.0
        self._other_pcs: list[dict] = []
        self._threads_key = None
        self._threads: list[dict] = []
        self._timers_on = False
        # no "Next unchecked gene in my region" (Alt+M) any more (qian 2026-11-25)

    def team_on(self, t=None) -> bool:
        t = t or self.editor.track()
        repo = self.repo(t) if t is not None else None
        return repo is not None and bool(repo.remote)

    def me(self, repo=None) -> str:
        repo = repo or self.repo()
        return repo.user if repo is not None else ""

    def color_of(self, name: str, repo=None) -> str:
        """Each person keeps one colour: People list, Blocks track, progress."""
        from editbrowser.widgets.team_ui import _BLOCK_COLORS

        folder = self.folder(repo or self.repo())
        names = set()
        if folder is not None:
            try:
                names = set(folder.members()) | {c["name"] for c in folder.claims().values()}
            except OSError:
                names = set()
        names.add(name)
        order = sorted(names, key=str.lower)
        return _BLOCK_COLORS[order.index(name) % len(_BLOCK_COLORS)]

    def tolerance(self, repo) -> int:
        folder = self.folder(repo)
        if folder is None:
            return 0
        try:
            return folder.utr_tolerance()
        except OSError:
            from genome_vcs.merge import UTR_TOLERANCE

            return UTR_TOLERANCE

    # ------------------------------------------------------------------ live

    def live_start(self, repo=None) -> None:
        """Watch the team folder of this copy (again when the shared copy changed)."""
        repo = repo or self.repo()
        if repo is not None:
            try:
                repo.move_shared_to_new_name()     # <stem>.team.gvcs: renamed once
            except (OSError, sqlite3.Error, VCSError):
                pass
        folder = self.folder(repo)
        key = (str(repo.path), str(repo.remote)) if folder is not None else None
        if self._live is not None and self._live[0] == key:
            return
        if self._live is not None:
            self._live[1].stop()
            self._live[1].deleteLater()
            self._live = None
        if key is None or not folder.reachable():
            return
        w = tl.FolderWatcher(folder, self.owner)
        w.changed.connect(self._arrived)
        self._live = (key, w)
        if not self._timers_on:
            self._timers_on = True
            beat = QTimer(self.owner)
            beat.setInterval(30_000)
            beat.timeout.connect(self._safe(self._heartbeat))
            beat.start()
            idle = QTimer(self.owner)
            idle.setInterval(5_000)
            idle.timeout.connect(self._safe(self._idle_check))
            idle.start()
            app = QCoreApplication.instance()
            if app is not None:
                app.aboutToQuit.connect(self._safe(self._on_quit))
        self.note_here(repo)
        self._heartbeat(force=True)
        self._update_badge()

    @staticmethod
    def _safe(fn):
        """A timer's slot never raises (PySide 6.12 crashes on a raising Qt handler)."""
        def run(*_a):
            try:
                fn()
            except (RuntimeError, OSError, VCSError, AttributeError, ValueError):
                pass
        return run

    def watcher(self):
        return self._live[1] if self._live is not None else None

    def _absorb(self) -> None:
        w = self.watcher()
        if w is not None:
            w.absorb()

    def event(self, text: str, where: str = "", kind: str = "", blocks=()) -> None:
        """A line in the team's Activity list (this person's own file)."""
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None or not repo.user:
            return
        try:
            # what others must see before your next Sync goes to the shared database
            # with the click itself (blocks, comments, names); the rest waits for Sync
            folder.add_event(repo.user, text, where, kind, blocks,
                             share=kind in ("block", "comment", "role"))
        except OSError:
            pass

    def _arrived(self, paths: list) -> None:
        """Files of the team folder changed (someone else's): show what they did."""
        try:
            self._arrived_now(paths)
        except (RuntimeError, OSError, VCSError) as exc:     # never raise in a Qt slot
            self.last_result = f"Could not read the team folder: {exc}"

    def _arrived_now(self, paths: list) -> None:
        t = self.editor.track()
        repo = self.repo(t) if t is not None else None
        folder = self.folder(repo)
        if folder is None:
            return
        if str(folder.shared) in paths and self.shared_has_news(repo):
            self._remote_new = True             # not when it was only our own push
            self._overview_key = None
            try:
                # read their save points (genes stay as they are until you Sync), so
                # each member's row can say how many genes a Sync would bring
                repo.fetch()
                self._fetched(repo)
            except (VCSError, OSError, sqlite3.Error):
                pass
        self.claims(repo, fresh=True)
        self._threads_key = None
        lines, amber = self.arrival_lines(repo)
        if lines or self._remote_new:
            self.set_news(lines or ["New work in the shared copy"], amber,
                          can_get=self._remote_new, refresh=False)
        self.refresh_claims()
        self._update_badge()
        panel = getattr(self.editor, "team_panel", None)
        if panel is not None and panel.isVisible():
            panel.refresh()

    def arrival_lines(self, repo) -> tuple[list[str], bool]:
        """What others did since the strip was last read, one line per person."""
        from editbrowser.widgets.team_ui import _ago

        folder = self.folder(repo)
        me = clean_name(repo.user).lower()
        mine = set(self.my_blocks(repo)) if self.blocks(repo) is not None else set()
        per: dict[str, list[dict]] = {}
        try:
            # what others did, as the shared database has it now (not yet synced here)
            events = folder.shared_view().activity(200)
        except (OSError, sqlite3.Error):
            events = []
        for e in events:
            if e.get("at", "") <= self._seen_at or clean_name(e["name"]).lower() == me:
                continue
            per.setdefault(e["name"], []).append(e)
        lines, amber = [], False
        for name, evs in sorted(per.items(), key=lambda kv: kv[1][0]["at"], reverse=True):
            texts = [e["text"] for e in evs[:2]]
            more = len(evs) - len(texts)
            inside = any(set(e.get("blocks") or ()) & mine for e in evs)
            amber |= inside
            lines.append(f"{name}: " + "; ".join(texts) + (f" (+{more})" if more else "")
                         + (" (in your region)" if inside else "")
                         + f", {_ago(evs[0]['at'])}")
        return lines, amber

    def set_news(self, lines: list[str], amber: bool = False, can_get: bool = False,
                 refresh: bool = True) -> None:
        """Teammates' news, kept out of the track area (qian 2026-11-24: a note over
        the tracks stopped her curating). The Team tab does not count these lines
        (nothing in the panel lists them); it counts ``unread_news()``."""
        self._news = list(lines)
        self._news_amber = bool(amber)
        self._news_get = bool(can_get)
        self._update_badge()
        panel = getattr(self.editor, "team_panel", None)
        if refresh and panel is not None and panel.isVisible():
            panel.refresh()

    def news(self) -> list[str]:
        return list(self._news)

    def news_dialog(self) -> None:
        """The news list, with Get now when there is new work in the shared copy."""
        if not self._news:
            return
        box = QMessageBox(self.owner)
        box.setWindowTitle("New from teammates")
        box.setText("New from teammates" + (" (some in your region)"
                                            if self._news_amber else ""))
        box.setInformativeText("\n".join("\u2022 " + x for x in self._news[:12])
                               + (f"\n… and {len(self._news) - 12} more"
                                  if len(self._news) > 12 else ""))
        get = box.addButton("Get now", QMessageBox.ButtonRole.AcceptRole) \
            if self._news_get else None
        ok = box.addButton("OK", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(ok)
        box.exec()
        if get is not None and box.clickedButton() is get:
            self.get_now()
        else:
            self.ack_arrivals()

    def mate_news_dialog(self, mate: dict) -> None:
        """A member's "N new genes" line: which genes, and Get now (a Sync)."""
        t = self.editor.track()
        repo = self.repo(t) if t is not None else None
        if repo is None:
            return
        self.news_read(mate)             # opened: the Team tab stops counting it
        tip, _ref = self._tip(repo, mate["branch"])
        try:
            a, c, d = self.incoming_genes(repo, tip) if tip else ([], [], [])
        except VCSError:
            a, c, d = [], [], []
        n = len(a) + len(c) + len(d)
        name = mate["name"]
        box = QMessageBox(self.owner)
        box.setWindowTitle(f"New work from {name}")
        box.setText(f"{name} shared {n} gene{'' if n == 1 else 's'} that you do not "
                    f"have yet" + (f" (synced {mate['when']})." if mate.get("when") else "."))
        parts = [f"{len(x)} {w}" for x, w in ((c, "changed"), (a, "new"), (d, "deleted"))
                 if x]
        genes = [self._gene_name(u) for u in (c + a + d)[:12]]
        more = n - len(genes)
        box.setInformativeText(", ".join(parts).capitalize() + ":\n"
                               + "\n".join("\u2022 " + g for g in genes)
                               + (f"\n… and {more} more" if more > 0 else "")
                               + "\n\nSync with team brings them into your copy."
                               if n else "Nothing new to get.")
        get = box.addButton("Get now", QMessageBox.ButtonRole.AcceptRole) if n else None
        close = box.addButton("Close", QMessageBox.ButtonRole.RejectRole)
        box.setDefaultButton(get or close)
        box.exec()
        if get is not None and box.clickedButton() is get:
            self.get_now()

    def ack_arrivals(self) -> None:
        self._seen_at = _now()
        self._news = []
        self._news_amber = self._news_get = False
        if self._strip is not None:
            self._strip.hide()
        self._update_badge()

    def get_now(self) -> None:
        self.sync()
        self._remote_new = False
        self.ack_arrivals()

    def show_team_page(self) -> None:
        rail = getattr(self.owner, "_rail", None)
        if rail is not None:
            rail.show_page("team")
        self.ack_arrivals()

    def _update_badge(self) -> None:
        """The Team tab of the rail shows how many things wait for you."""
        rail = getattr(self.owner, "_rail", None)
        tabs = getattr(rail, "side_tabs", None)
        if tabs is None:
            return
        try:
            i = rail.page_keys().index("team")
        except ValueError:
            return
        # members whose new genes you have not opened yet (qian 2026-11-25: the number
        # rises with each new one and goes once it is read); comments are not counted
        # (qian 2026-11-24)
        n = len(self.unread_news())
        name = "Team" + (f" ({n})" if n else "")
        if tabs.names[i] != name:
            tabs.names[i] = name
            tabs.updateGeometry()
            tabs.update()

    def badge_follows_track(self) -> None:
        """No number on the Team tab unless the edited track is in a team (qian
        2026-11-30: "Team (2)" stayed after switching to a copy with no team). Cheap:
        called on every refresh of the editor; the count itself is _update_badge."""
        try:
            t = self.editor.track()
            repo = self.repo(t) if t is not None else None
            if repo is not None and repo.remote:
                return
            rail = getattr(self.owner, "_rail", None)
            tabs = getattr(rail, "side_tabs", None)
            if tabs is None:
                return
            i = rail.page_keys().index("team")
            if tabs.names[i] != "Team":
                tabs.names[i] = "Team"
                tabs.updateGeometry()
                tabs.update()
        except (VCSError, OSError, sqlite3.Error, ValueError, AttributeError,
                RuntimeError):
            pass

    def _news_seen_key(self, repo) -> str:
        return f"team/news_seen/{repo.path}"

    def _news_seen(self, repo) -> dict:
        import json

        try:
            got = json.loads(str(QSettings().value(self._news_seen_key(repo), "") or "{}"))
        except ValueError:
            got = {}
        return got if isinstance(got, dict) else {}

    def unread_news(self) -> list[dict]:
        """The members with new genes for you (what a Sync would bring, the violet
        line under their name) that you have not opened yet. The Team tab counts
        them. Read = you opened that member's line; a Sync takes the genes, so
        nothing is left to read then. A later save point of theirs is new again."""
        try:
            t = self.editor.track()
            repo = self.repo(t) if t is not None else None
            if repo is None or not repo.remote:
                return []
            from editbrowser.widgets.team_ui import BRANCH_PREFIX

            seen = self._news_seen(repo)
            return [m for m in self.overview()["mates"]
                    if m.get("genes") and m["branch"].startswith(BRANCH_PREFIX)
                    and str(m.get("at", "")) > str(seen.get(m["branch"], ""))]
        except (VCSError, OSError, sqlite3.Error, KeyError, AttributeError, RuntimeError):
            return []

    def news_read(self, mate: dict | None = None) -> None:
        """Mark a member's new genes as read (``None``: every member's)."""
        import json

        try:
            t = self.editor.track()
            repo = self.repo(t) if t is not None else None
            if repo is None:
                return
            mates = [mate] if mate is not None else self.unread_news()
            seen = self._news_seen(repo)
            for m in mates:
                if m.get("branch") and str(m.get("at", "")) > str(seen.get(m["branch"], "")):
                    seen[m["branch"]] = str(m.get("at", ""))
            QSettings().setValue(self._news_seen_key(repo), json.dumps(seen))
        except (VCSError, OSError, KeyError, AttributeError, RuntimeError):
            pass
        self._update_badge()

    def _heartbeat(self, force: bool = False) -> None:
        """Every 30 s, READ only (qian 2026-11-24: no timed writes to the team folder,
        and genes move only when someone Syncs): which other computers use my name."""
        t = self.editor.track()
        repo = self.repo(t) if t is not None else None
        folder = self.folder(repo)
        if folder is None or not folder.reachable() or not repo.user:
            return
        now = time.monotonic()
        if force or now - self._beat > HEARTBEAT_S:
            self._beat = now
            from editbrowser.widgets.team_ui import this_computer

            cid, _host = this_computer()
            try:
                others = [c for c in folder.shared_view().computers(repo.user)
                          if c["id"] != cid]
            except (OSError, sqlite3.Error):
                others = []
            self._other_pcs = [o for o in others if _age_s(o.get("last", "")) < TWO_PC_S]
        if t.revision != self._last_rev:
            self._last_rev = t.revision
            self._last_edit = now
            self._edited = True

    def note_here(self, repo=None) -> None:
        """This computer works as my name: written when the app opens the team and at
        each Sync (never on a timer)."""
        repo = repo or self.repo()
        folder = self.folder(repo)
        if folder is None or not repo.user:
            return
        from editbrowser.widgets.team_ui import login_name, this_computer

        cid, host = this_computer()
        try:
            others = folder.seen(repo.user, cid, host, login=login_name(),
                                 local=str(Path(repo.path).parent))
        except OSError:
            return
        self._other_pcs = [o for o in others if _age_s(o.get("last", "")) < TWO_PC_S]

    def _idle_check(self) -> None:
        t = self.editor.track()
        if t is None:
            return
        now = time.monotonic()
        if t.revision != self._last_rev:
            self._last_rev = t.revision
            self._last_edit = now
            self._edited = True
            return
        if not self._remote_new or not self.auto_merge() or getattr(self, "_hold_auto", False):
            return
        if now - self._last_edit < IDLE_S or t.doc.unsaved or \
                QApplication.activeModalWidget() is not None:
            return
        repo = self.repo(t)
        before = repo.head_commit() if repo is not None else None
        if self.sync(quiet=True):
            self._remote_new = False
            got = repo is not None and repo.head_commit() != before
            if got:
                self.set_news(self._news + ["Teammates' new work is merged into your copy"],
                              self._news_amber, can_get=False)
            elif self._news_get:
                self.set_news(self._news, self._news_amber, can_get=False)

    @staticmethod
    def auto_merge() -> bool:
        """Merge teammates' work by itself when idle: off unless turned on (qian
        2026-11-24: genes move only when someone Syncs)."""
        return str(QSettings().value(_AUTO_KEY, "false")).lower() == "true"

    def quiet_share(self) -> bool:
        """My work into the shared copy, no questions (after an approval, every 2 min
        while editing, on quit). Nothing when a merge waits or the folder is away."""
        self._share_due = False
        self.flush_confirms()
        t = self.editor.track()
        repo = self.repo(t) if t is not None else None
        if repo is None or not repo.remote or not Path(repo.remote).is_file() or repo.merging():
            return False
        self._last_share = time.monotonic()
        self._edited = False
        try:
            self.editor.save_track(t)
            units: list[str] = []
            say = self._note(repo)

            def note(changed):
                units[:] = [u for u in changed if not u.startswith("#")]
                return say(changed)
            made = repo.commit(note)
            if not made and not self._maybe_dirty(t, repo):
                pass
            if not self.share_locked(repo, repo.push):
                self._share_due = True       # someone is syncing, or a confirmed gene would go
                return False
        except (VCSError, OSError):
            self._remote_new = True      # the shared copy moved on: Sync brings it in
            return False
        self._mark_clean(t)
        self._overview_key = None
        if units:
            self.share_event(repo, units)
        self._absorb()
        return True

    def share_event(self, repo, units: list[str]) -> None:
        n = len(units)
        blocks = self.blocks(repo)
        ks = sorted({blocks.of(u) for u in units if blocks.of(u)}) if blocks else []
        where = ", ".join(units[:3]) + (", …" if n > 3 else "")
        text = f"shared {n} gene{'' if n == 1 else 's'}" + (
            f" in block{'' if len(ks) == 1 else 's'} {', '.join(map(str, ks[:4]))}"
            if ks else f" ({where})")
        self.event(text, where, "share", ks)

    def _on_quit(self) -> None:
        self.release_edits()
        if self.team_on():
            self.flush_confirms()          # recorded in this copy; Sync shares them

    def flush_confirms(self) -> None:
        """Record the confirms waiting since a manager's last Approve clicks."""
        self._confirm_timer.stop()
        units = sorted(self._confirm_due)
        self._confirm_due.clear()
        if not units:
            return
        t = self.editor.track()
        if t is None:
            return
        units = [u for u in units if u in t.doc.genes and tl.gene_done(t.doc.genes[u])]
        if units and self.review_genes(units, vser.CONFIRMED):
            self._share_due = True

    # ------------------------------------------------------------------ progress

    def genome_bp(self) -> int:
        fai = getattr(self.owner, "_fai", None) or {}
        try:
            return sum(int(e.length) for e in fai.values())
        except (AttributeError, TypeError, ValueError):
            return 0

    def _progress_of(self, t, repo, name: str, claims: dict) -> dict:
        """A person's numbers, counted on this copy (everyone's work up to the last
        Sync); nothing is written to the team folder for it (qian 2026-11-24)."""
        if t is None:
            return {}
        blocks = self.blocks(repo)
        key = (id(t.doc), t.revision, repo.head_commit(), repr(sorted(claims.items())))
        cache = self.__dict__.get("_prog_cache")
        if cache is None or cache[0] != key:
            cache = (key, {})
            self.__dict__["_prog_cache"] = cache
        got = cache[1].get(name)
        if got is None:
            held = sorted(k for k, c in claims.items() if c["name"] == name)
            confirmed = set(self.approval(t, repo)["confirmed"])
            got = tl.count_progress(t.doc, name, confirmed=confirmed, blocks=blocks,
                                    mine=held if blocks is not None else [],
                                    genome_bp=self.genome_bp())
            cache[1][name] = got
        return dict(got)

    def my_progress(self, t, repo) -> dict:
        blocks = self.blocks(repo)
        mine = self.my_blocks(repo) if blocks is not None else []
        confirmed = set(self.approval(t, repo)["confirmed"])
        return tl.count_progress(t.doc, repo.user, confirmed=confirmed, blocks=blocks,
                                 mine=mine, genome_bp=self.genome_bp())

    def people(self, repo) -> list[dict]:
        """Everyone in the team: name, role, their numbers, blocks, last active, new
        save points for me. Managers first."""
        from editbrowser.widgets.team_ui import _who

        folder = self.folder(repo)
        if folder is None:
            return []
        try:
            members = folder.members()
            files = folder.everyone()
            gone = folder.removed()
        except OSError:
            return []
        claims = self.claims(repo)
        names = (set(members) | set(files)) - gone
        if repo.user:
            names.add(repo.user)
        t = self.editor.track()
        new_by = {}
        try:
            for m in self.overview()["mates"]:
                new_by[clean_name(m["name"]).lower()] = m["new"]
        except (VCSError, OSError, KeyError, AttributeError):
            pass
        out = []
        for name in names:
            data = files.get(name, {})
            mine = clean_name(name).lower() == clean_name(repo.user).lower()
            prog = self._progress_of(t, repo, name, claims)
            stamps = [c.get("last", "") for c in (data.get("computers") or {}).values()]
            stamps += [e.get("at", "") for e in data.get("events") or []]
            held = sorted(k for k, c in claims.items() if c["name"] == name)
            out.append({"name": name, "role": members.get(name, {}).get("role", tf.CURATOR),
                        "progress": prog, "blocks": held,
                        "open": [k for k in held if not claims[k]["done"]],
                        "last": max(stamps) if any(stamps) else "",
                        "me": mine, "new": new_by.get(clean_name(name).lower(), 0),
                        "joined": bool(data.get("computers")),
                        "computers": dict(data.get("computers") or {})})
            _who  # noqa: B018
        out.sort(key=lambda p: (p["role"] != tf.MANAGER, not p["me"], p["name"].lower()))
        return out

    def team_total(self, repo) -> str:
        t = self.editor.track()
        if t is None:
            return ""
        d = tl.team_done(t.doc)
        blocks = self.blocks(repo)
        conf = len(self.approval(t, repo)["confirmed"])
        out = (f"Team: {d['genes']:,} of {d['genes_all']:,} genes ✓ ({conf:,} ✓✓); "
               f"{d['transcripts']:,} of {d['transcripts_all']:,} transcripts")
        if blocks is not None:
            claims = self.claims(repo)
            out += f"; {len(claims)} of {len(blocks)} blocks taken"
        return out

    def progress_rows(self, repo) -> list[list[str]]:
        from editbrowser.widgets.team_ui import _ago

        rows = []
        total = self.genome_bp()
        for p in self.people(repo):
            g = p["progress"] or {}
            bp = int(g.get("bp", 0))
            rows.append([p["name"] + (" (manager)" if p["role"] == tf.MANAGER else ""),
                         f"{g.get('genes', 0):,}", f"{g.get('transcripts', 0):,}",
                         f"{g.get('confirmed', 0):,}",
                         (f"{tl.mb(bp)} ({100 * bp / total:.1f} %)" if total else tl.mb(bp)),
                         f"{len(p['blocks'])} block{'' if len(p['blocks']) == 1 else 's'}",
                         "now" if p["me"] else (_ago(p["last"]) if p["last"] else "")])
        t = self.editor.track()
        if t is not None:
            d = tl.team_done(t.doc)
            conf = len(self.approval(t, repo)["confirmed"])
            blocks = self.blocks(repo)
            done_bp = sum(int((p['progress'] or {}).get('bp', 0))
                          for p in self.people(repo))
            rows.append(["Team", f"{d['genes']:,} of {d['genes_all']:,}",
                         f"{d['transcripts']:,} of {d['transcripts_all']:,}", f"{conf:,}",
                         (f"{tl.mb(done_bp)} ({100 * done_bp / total:.1f} %)" if total
                          else tl.mb(done_bp)),
                         (f"{len(self.claims(repo))} of {len(blocks)} blocks"
                          if blocks is not None else ""), ""])
        return rows

    def progress_dialog(self) -> None:
        """One Progress window: plots and the table (qian 2026-11-25)."""
        _t, repo = self._ready()
        if repo is None:
            return
        from editbrowser.widgets.team_panel import open_report

        open_report(self)

    def person_menu(self, p: dict, pos, parent) -> None:
        """Right-click on a person: go to their block, comment, their work; managers
        also change their role or take their name off the list."""
        from editbrowser.widgets.team_ui import BRANCH_PREFIX

        repo = self.repo()
        if repo is None:
            return
        name = p["name"]
        menu = QMenu(parent)
        menu.addAction(f"Go to {'my' if p['me'] else name + chr(39) + 's'} block",
                       lambda: self.go_to_person(name)).setEnabled(bool(p["blocks"]))
        if not p["me"]:
            menu.addAction(f"Comment to {name}…",
                           lambda: self.comment_on("person", name, "", to=name))
            branch = BRANCH_PREFIX + clean_name(name)
            if repo.ref(branch) or repo.ref("shared/" + branch):
                menu.addSeparator()
                menu.addAction(f"Get {name}'s work", lambda: (self.merge_one(branch),
                                                             self.editor.refresh()))
                menu.addAction(f"{name}'s save points…", lambda: self.history(branch))
                menu.addAction(f"Export {name}'s version as GFF3…",
                               lambda: self.export_version(branch, name))
        if repo.remote and (p["me"] or self.is_manager(repo)):
            menu.addSeparator()
            whose = "my" if p["me"] else name + "'s"
            menu.addAction(f"Set {whose} photo…", lambda: self.my_photo(name))
            folder = self.folder(repo)
            if folder is not None and folder.photo(name) is not None:
                menu.addAction(f"Remove {whose} photo", lambda: self.remove_photo(name))
        if self.is_manager(repo) and repo.remote:
            menu.addSeparator()
            boss = p["role"] == tf.MANAGER
            menu.addAction("Make curator" if boss else "Make manager",
                           lambda: self.set_role(name, tf.CURATOR if boss else tf.MANAGER))
            if not p["me"]:
                menu.addAction(f"Remove {name} from the team…", lambda: self.remove_name(name))
            menu.addAction("Add a member…", self.add_name)
        menu.exec(pos)

    PHOTO_PX = 160          # photos are kept small: a 160 px square PNG

    def my_photo(self, name: str | None = None) -> bool:
        """Choose a photo for yourself (or, a manager, for ``name``); it is cut to a
        square, made small and put in the team folder, so everyone sees it."""
        from PySide6.QtCore import QBuffer, QIODevice
        from PySide6.QtGui import QImage
        from PySide6.QtWidgets import QFileDialog

        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            return False
        name = name or repo.user
        if clean_name(name).lower() != clean_name(repo.user or "").lower() \
                and not self.is_manager(repo):
            return False
        path, _f = QFileDialog.getOpenFileName(
            self.owner, f"Photo of {name}", "",
            "Pictures (*.png *.jpg *.jpeg *.heic *.bmp *.gif *.webp)")
        if not path:
            return False
        img = QImage(path)
        if img.isNull():
            self._say(f"This picture can't be read:\n{path}", True)
            return False
        side = min(img.width(), img.height())
        img = img.copy((img.width() - side) // 2, (img.height() - side) // 2, side, side)
        img = img.scaled(self.PHOTO_PX, self.PHOTO_PX, Qt.AspectRatioMode.IgnoreAspectRatio,
                         Qt.TransformationMode.SmoothTransformation)
        buf = QBuffer()
        buf.open(QIODevice.OpenModeFlag.WriteOnly)
        img.save(buf, "PNG")
        try:
            folder.set_photo(name, bytes(buf.data()))
        except OSError as exc:
            self._say(str(exc), True)
            return False
        self.editor.refresh()
        return True

    def remove_photo(self, name: str) -> None:
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            return
        try:
            folder.set_photo(name, None)
        except OSError as exc:
            self._say(str(exc), True)
        self.editor.refresh()

    def set_role(self, name: str, role: str) -> bool:
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None or not self.is_manager(repo):
            return False
        try:
            folder.set_role(name, role, by=repo.user)
        except (ValueError, OSError) as exc:
            self._say(str(exc), True)
            return False
        self.event(f"made {name} a {'manager' if role == tf.MANAGER else 'curator'}",
                   kind="role")
        self.editor.refresh()
        return True

    def add_name(self) -> str:
        from PySide6.QtWidgets import QInputDialog

        repo = self.repo()
        folder = self.folder(repo)
        if folder is None or not self.is_manager(repo):
            return ""
        name, ok = QInputDialog.getText(self.owner, "Add a member", "The curator's name:")
        name = name.strip() if ok else ""
        if not name:
            return ""
        if clean_name(name).lower() in {clean_name(n).lower() for n in folder.members()}:
            self._say(f"The name \"{name}\" is in the team already.", True)
            return ""
        try:
            folder.add_member(name, tf.CURATOR, by=repo.user)
        except (ValueError, OSError) as exc:
            self._say(str(exc), True)
            return ""
        self.event(f"added {name} to the team", kind="role")
        self.editor.refresh()
        return name

    def remove_name(self, name: str, ask: bool = True) -> bool:
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None or not self.is_manager(repo):
            return False
        if ask and not self.ask_yes(
                "Remove from the team",
                f"Take {name} off the team? Their work and approvals stay; the blocks "
                "they hold become free."):
            return False
        try:
            folder.remove_member(name, by=repo.user)
        except (ValueError, OSError) as exc:
            self._say(str(exc), True)
            return False
        self.event(f"took {name} off the team", kind="role")
        self.claims(repo, fresh=True)
        self.refresh_claims()
        self.editor.refresh()
        return True

    # ------------------------------------------------------------------ my region

    def go_to_person(self, name: str) -> None:
        repo = self.repo()
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is None:
            return
        claims = self.claims(repo)
        held = sorted(k for k, c in claims.items() if c["name"] == name)
        if not held:
            return
        k = next((k for k in held if not claims[k]["done"]), held[0])
        self._go_to_block(blocks.get(k))

    def next_unchecked_gene(self) -> bool:
        """⌥M: the next gene in my blocks that is not done yet (after the selected
        one), across blocks and sequences."""
        t = self.editor.track()
        repo = self.repo(t) if t is not None else None
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is None:
            self.last_result = "Take a block first (Team: Take next block)."
            return False
        claims = self.claims(repo)
        mine = self.my_blocks(repo)
        mine = [k for k in mine if not claims[k]["done"]] + \
            [k for k in mine if claims[k]["done"]]
        genes = [gid for k in mine for gid in blocks.get(k).genes]
        if not genes:
            self.last_result = "You hold no block yet: Take next block."
            return False
        here = t.genes_sel[0] if t.genes_sel else (t.primary()[0].id if t.primary() else "")
        start = genes.index(here) + 1 if here in genes else 0
        for gid in genes[start:] + genes[:start]:
            g = t.doc.genes.get(gid)
            if g is not None and g.transcripts and not tl.gene_done(g):
                tid = next(x.id for x in g.transcripts if x.tag not in tl.DONE_TAGS)
                self.editor.go_to_transcript(tid)
                return True
        self.last_result = "Every gene in your region is done. Take next block for more."
        self.editor.refresh()
        return False

    # ------------------------------------------------------------------ ✓ and ✓✓

    def set_tag(self, t, tid: str, tag: str) -> None:
        """The transcript's status; in a team an approval also says who approved it,
        when, and with which RNA tracks in use (the credit, and New evidence)."""
        from editbrowser.backends import gene_models as gm

        if not self.team_on(t):
            return t.doc.set_tag(tid, tag)
        change = self.tag_change(t, tag)
        t.doc._in_transcript(f"Tag: {tag}" if tag else "Remove tag", tid, change)
        # a manager's approval is the confirm too: marked now, so the card shows
        # Approved and Confirmed together on the same click (recorded a moment later)
        g = t.doc.genes.get(t.doc.tx_gene.get(tid, ""))
        if g is not None:
            if tag == "Approved" and tl.gene_done(g) and self.is_manager(self.repo(t)):
                self._confirm_due.add(g.id)
                self._confirm_timer.start()
            elif tag != "Approved":
                self._confirm_due.discard(g.id)

    def tag_change(self, t, tag: str):
        """change(transcript) that gives it the status ``tag`` (in a team with who
        approved it, when, and with which RNA tracks); for one edit over many."""
        from editbrowser.backends import gene_models as gm

        if not self.team_on(t):
            def plain(tr) -> None:
                if tag:
                    tr.attrs[gm.TAG_KEY] = gm.escape(tag)
                else:
                    tr.attrs.pop(gm.TAG_KEY, None)
            return plain
        repo = self.repo(t)
        who = gm.escape(repo.user or "")
        when = _now()
        used = gm.escape(",".join(tl.evidence_names(self.editor.canvas)))

        def change(tr) -> None:
            if tag:
                tr.attrs[gm.TAG_KEY] = gm.escape(tag)
            else:
                tr.attrs.pop(gm.TAG_KEY, None)
            if tag in tl.DONE_TAGS:
                # approved again after another person's change: the first approver
                # keeps the credit (qian 2026-11-25)
                tr.attrs[tl.APPROVED_BY] = tr.attrs.get(tl.APPROVED_BY) or who
                tr.attrs[tl.APPROVED_AT] = when
                tr.attrs.pop(gm.EDITED_BY, None)
                if used:
                    tr.attrs[tl.APPROVED_WITH] = used
                else:
                    tr.attrs.pop(tl.APPROVED_WITH, None)
            else:
                for k in (tl.APPROVED_BY, tl.APPROVED_AT, tl.APPROVED_WITH, gm.EDITED_BY):
                    tr.attrs.pop(k, None)
        return change

    def confirmed_now(self, t, gid: str) -> bool:
        repo = self.repo(t)
        if repo is None:
            return False
        if gid in self._confirm_due:
            return True
        rv = self.approval(t, repo)["reviews"].get(gid)
        return rv is not None and rv.state == vser.CONFIRMED and rv.current

    def approve_click(self, t, g, tr) -> bool:
        """A manager's click on a gene a curator approved confirms it (✓✓); True when
        that is what the click did."""
        if not self.team_on(t) or not self.is_manager(self.repo(t)):
            return False
        if tr.tag == "Approved" and tl.gene_done(g) and not self.confirmed_now(t, g.id):
            self.review_genes([g.id], vser.CONFIRMED)
            self.event(f"confirmed {g.name or g.id}", g.id, "confirm",
                       self._blocks_of([g.id]))
            return True
        if tr.tag == "Approved" and self.confirmed_now(t, g.id):
            # a click on a confirmed gene takes the confirm back (qian 2026-11-24):
            # approved by a curator → back to "Approved by <curator>" (True: the
            # approval stays); approved by this manager too → both go (False: the
            # editor then takes the approval back as well)
            me = clean_name(self.repo(t).user or "").lower()
            by = {clean_name(self.approved_by(g, x)).lower()
                  for x in g.transcripts if x.tag in tl.DONE_TAGS} - {""}
            self.take_back_confirm(t, g)
            return bool(by - {me})
        return False

    def take_back_confirm(self, t, g) -> None:
        """The manager's confirm of ``g`` is undone (recorded or still due)."""
        if g.id in self._confirm_due:
            self._confirm_due.discard(g.id)   # not recorded yet: nothing to undo
            return
        if self.review_genes([g.id], ""):
            self.event(f"took back the confirm of {g.name or g.id}", g.id, "confirm",
                       self._blocks_of([g.id]))

    def after_approve(self, t, gid: str, tag: str) -> None:
        """After Approve: a manager's approval is also the confirm (✓✓, once the whole
        gene is approved); the work is shared soon."""
        if not self.team_on(t):
            return
        if tag != "Approved":
            self._confirm_due.discard(gid)      # taken back before it was recorded
            return
        self._share_due = True
        g = t.doc.genes.get(gid)
        if g is None:
            return
        if self.is_manager(self.repo(t)) and tl.gene_done(g):
            self._confirm_due.add(gid)
            self._confirm_timer.start()
        # comments stay as they are: approving never asks to mark them done (qian
        # 2026-11-24)

    def gene_word(self, t, g, tr=None, ap: dict | None = None) -> tuple[str, str] | None:
        """In a team, the approval of a transcript (or gene) in words with its mark and
        colour: "Confirmed ✓✓", "Approved ✓", "Returned ↩", "Changed after confirm"."""
        if ap is None:
            repo = self.repo(t)
            if repo is None or not repo.remote:
                return None
            ap = self.approval(t, repo)
        rv = ap["reviews"].get(g.id)
        tag = tr.tag if tr is not None else ("Approved" if tl.gene_done(g) else "")
        if g.id in self._confirm_due and tag in tl.DONE_TAGS:
            return "Confirmed ✓✓", GREEN_DARK
        if rv is not None and rv.state == vser.RETURNED and rv.current:
            return "Returned ↩", rs.AMBER
        edited = self.edited_by(g, tr) if tag not in tl.DONE_TAGS else ""
        if edited:
            # approved, then changed by another person: no longer approved
            return f"Edited by {edited}", rs.AMBER
        if rv is not None and rv.state == vser.CONFIRMED:
            if rv.current and tag in tl.DONE_TAGS:
                return "Confirmed ✓✓", GREEN_DARK
            if not rv.current:
                return ("Changed after confirm" + (" ✓" if tag in tl.DONE_TAGS else ""),
                        rs.AMBER)
        if tag in tl.DONE_TAGS:
            return f"{tag} ✓", rs.GREEN
        return None

    def confirmed_by(self, t, gid: str, ap: dict | None = None) -> str:
        repo = self.repo(t)
        if repo is not None and gid in self._confirm_due:
            return repo.user
        if ap is None and repo is not None:
            ap = self.approval(t, repo)
        rv = ap["reviews"].get(gid) if ap is not None else None
        return rv.by if rv is not None and rv.state == vser.CONFIRMED else ""

    @staticmethod
    def approved_by(g, tr) -> str:
        from editbrowser.backends import gene_models as gm

        by = tr.attrs.get(tl.APPROVED_BY) or g.attrs.get("last_curator") or ""
        return gm.unescape(by)

    @staticmethod
    def edited_by(g, tr=None) -> str:
        """Who changed the transcript (else any of the gene's) after another person
        approved it, while nobody approved it again ("" when no one)."""
        from editbrowser.backends import gene_models as gm

        for x in ([tr] if tr is not None else []) + list(g.transcripts):
            if x.tag not in tl.DONE_TAGS and x.attrs.get(gm.EDITED_BY):
                return gm.unescape(x.attrs[gm.EDITED_BY])
        return ""

    def responsible(self, t, g) -> str:
        """Who a gene belongs to in the team: the holder of its block ("" when the
        block is free, or the team has no blocks)."""
        repo = self.repo(t)
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is None:
            return ""
        k = blocks.of(g.id, (g.seqid, g.start + 1, g.end, g.strand))
        got = self.claims(repo).get(k) if k else None
        return got["name"] if got else ""

    def _returnable(self, t, g) -> bool:
        """A manager may return a gene someone else approved (not yet returned)."""
        repo = self.repo(t)
        if repo is None or not self.is_manager(repo) or not tl.gene_done(g):
            return False
        if g.id in self._confirm_due:
            return False                 # the manager's own approval of a moment ago
        rv = self.approval(t, repo)["reviews"].get(g.id)
        if rv is not None and rv.state == vser.RETURNED and rv.current:
            return False
        who = {clean_name(x.attrs.get(tl.APPROVED_BY, "") or "").lower()
               for x in g.transcripts}
        return who != {clean_name(repo.user).lower()}

    def confirm_state(self, t, got) -> tuple[bool, bool, bool]:
        """Status menu: (in a team, Confirm can be clicked, Return… can be clicked).
        Confirm shows to everyone in a team and is grey but for a manager on a gene
        a curator approved and nobody confirmed yet."""
        if t is None or got is None or not self.team_on(t):
            return False, False, False
        g, tr = got
        repo = self.repo(t)
        can = bool(self.is_manager(repo) and tr.tag == "Approved" and tl.gene_done(g)
                   and not self.confirmed_now(t, g.id))
        return True, can, self._returnable(t, g)

    def later_click(self) -> bool:
        """Later on the card: for a manager on a curator's approved gene, Return… (True
        when that is what it did)."""
        got = self.editor._selected()
        if got is None:
            return False
        t, g, _tr = got
        if not self.team_on(t) or not self._returnable(t, g):
            return False
        self.review_genes([g.id], vser.RETURNED)
        return True

    def dress_owner(self, panel, g) -> None:
        """Under the gene's name: its curator's name (small), or Not assigned."""

        row = getattr(panel, "owner_row", None)
        if row is None:
            return
        t = self.editor.track()
        if t is None or not self.team_on(t):
            row.hide()
            return
        who = self.responsible(t, g)
        lay = panel.owner_icon
        while lay.count():
            w = lay.takeAt(0).widget()
            if w is not None:
                w.setParent(None)
                w.deleteLater()
        if who:
            # the name only, no letter circle (qian 2026-11-23)
            panel.owner_label.setText(who)
            panel.owner_label.setStyleSheet("")
        else:
            panel.owner_label.setText("Not assigned")
            panel.owner_label.setStyleSheet(f"color: {rs.muted(panel)};")
        panel.hints.bind(panel.owner_label, "Whose gene",
                         f"{who} holds the block this gene is in" if who else
                         "No one holds the block this gene is in yet (Team: Take next "
                         "block)")
        row.show()

    def dress_approve(self, panel, g, tr) -> None:
        """The Curate card in a team: the chip says ✓ / ✓✓; a manager's button reads
        Confirm on a gene a curator approved."""
        t = self.editor.track()
        self.dress_owner(panel, g)
        if t is None or not self.team_on(t):
            return
        got = self.gene_word(t, g, tr)
        chip2 = getattr(panel, "state_chip2", None)

        def named(chip, word: str, who: str, color: str) -> None:
            gap = " " if word == "Edited by" else "  "
            rs.set_chip(chip, _named_chip(chip, word, who, gap), color)

        if got is not None:
            if got[0].startswith("Confirmed"):
                # two lines: who approved (✓), then the manager who confirmed (✓✓)
                named(panel.state_chip, tr.tag, self.approved_by(g, tr), rs.GREEN)
                if chip2 is not None:
                    named(chip2, "Confirmed", self.confirmed_by(t, g.id), got[1])
            elif got[0].startswith("Edited by") and tr.attrs.get(tl.APPROVED_BY):
                # the first approval stays in sight, the edit on the line below
                # (qian 2026-11-25); the gene waits to be approved again
                named(panel.state_chip, "Approved", self.approved_by(g, tr), rs.GREEN)
                if chip2 is not None:
                    named(chip2, "Edited by", self.edited_by(g, tr), got[1])
            elif got[0].startswith("Edited by"):
                named(panel.state_chip, "Edited by", self.edited_by(g, tr), got[1])
            elif got[0].endswith("✓") and tr.tag in tl.DONE_TAGS:
                named(panel.state_chip, tr.tag, self.approved_by(g, tr), got[1])
            else:
                rs.set_chip(panel.state_chip, got[0], got[1])
        if self.is_manager(self.repo(t)) and tr.tag == "Approved":
            if self.confirmed_now(t, g.id):
                panel.approve.setText("Confirmed")
            elif tl.gene_done(g):
                panel.approve.setText("Confirm")
                panel.approve.setChecked(False)

    def mode_genes(self, t, mode: str) -> set[str]:
        """The genes of a team list of the Gene editor."""
        repo = self.repo(t)
        if repo is None:
            return set(t.doc.genes) if mode != "comments" else set()
        if mode == "mine":
            blocks = self.blocks(repo)
            if blocks is None:
                return set(t.doc.genes)
            mine = set(self.my_blocks(repo))
            return {gid for gid, g in t.doc.genes.items()
                    if blocks.of(gid, (g.seqid, g.start + 1, g.end, g.strand)) in mine}
        if mode == "confirm":
            return set(self.approval(t, repo)["waiting"])
        if mode == "evidence":
            now = set(tl.evidence_names(self.editor.canvas))
            flagged = self.editor.review.flags
            out = set()
            for gid, fl in flagged.items():
                g = t.doc.genes.get(gid)
                if g is None:
                    continue
                for f in fl:
                    tr = next((x for x in g.transcripts if x.id == f.tid), None)
                    if tr is None or tr.tag not in tl.DONE_TAGS:
                        continue
                    used = set(filter(None, tl.unescape(
                        tr.attrs.get(tl.APPROVED_WITH, "")).split(",")))
                    if now - used:
                        out.add(gid)
            return out
        if mode.startswith("block:"):
            blocks = self.blocks(repo)
            b = blocks.get(int(mode[6:])) if blocks is not None and \
                mode[6:].isdigit() else None
            return set(b.genes) & set(t.doc.genes) if b is not None else set()
        if mode == "conflicts":
            # genes in a Sync conflict (qian 2026-11-26)
            return {x.unit for x in self.two_versions(repo)} & set(t.doc.genes)
        if mode == "comments":
            return {h["about"].get("id", "") for h in self.threads()
                    if (h.get("about") or {}).get("kind") == "gene" and not h.get("done")}
        return set(t.doc.genes)

    def list_rows(self, t, rows: list[tuple], mode: str) -> list[tuple]:
        """The Gene editor's rows in a team: ✓ / ✓✓ in the status, a comment mark, and
        the team lists filtered."""
        if t is None or not self.team_on(t):
            return rows
        keep = self.mode_genes(t, mode) if mode in {k for _t, k, _n in TEAM_SHOW} \
            or mode.startswith("block:") else None
        talked = self.mode_genes(t, "comments")
        repo = self.repo(t)
        ap = self.approval(t, repo)          # once for the whole list
        out = []
        for row in rows:
            name, where, note, dot, note_c, tid, tip = row
            got = t.doc.find(tid) if tid in t.doc.tx_gene else None
            if got is None:
                out.append(row)
                continue
            g, tr = got
            if keep is not None and g.id not in keep:
                continue
            word = self.gene_word(t, g, tr, ap)
            if word is not None:
                note, note_c = word
                if note.startswith("Confirmed"):
                    # who confirmed, after a tab: the list shows it only when it fits
                    by = self.confirmed_by(t, g.id, ap)
                    if by:
                        note += "\t" + by
            if g.id in talked:
                note += " (comment)"
            out.append((name, where, note, dot, note_c, tid, tip))
        return out

    def _blocks_of(self, units) -> list[int]:
        repo = self.repo()
        blocks = self.blocks(repo) if repo is not None else None
        if blocks is None:
            return []
        return sorted({blocks.of(u) for u in units if blocks.of(u)})

    # ------------------------------------------------------------------ comments

    def threads(self) -> list[dict]:
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            return []
        try:
            # comments: rows of your own copy and of the shared database
            key = tuple((st.st_mtime_ns, st.st_size) for st in
                        (Path(repo.path).stat(), Path(repo.remote).stat()))
        except OSError:
            key = None
        if key is None or key != self._threads_key:
            try:
                self._threads = folder.threads()
            except OSError:
                self._threads = []
            self._threads_key = key
        return self._threads

    def threads_about(self, kind: str, ident: str) -> list[dict]:
        return [h for h in self.threads() if (h.get("about") or {}).get("kind") == kind
                and str((h.get("about") or {}).get("id", "")) == str(ident)]

    def threads_for_me(self, which: str = "me") -> list[dict]:
        repo = self.repo()
        if repo is None:
            return []
        boss = self.is_manager(repo)
        me = clean_name(repo.user).lower()
        out = []
        for h in self.threads():
            if which == "me" and (h.get("done") or not tl.thread_is_for(h, repo.user, boss)):
                continue
            if which == "mine" and clean_name(h.get("by", "")).lower() != me:
                continue
            out.append(h)
        return out

    def _seen_key(self, repo) -> str:
        return f"team/comments_seen/{repo.path}"

    def unread_count(self) -> int:
        repo = self.repo()
        if repo is None or not repo.remote:
            return 0
        seen = str(QSettings().value(self._seen_key(repo), "") or "")
        return tl.unread(self.threads(), repo.user, self.is_manager(repo), seen)

    def comments_seen(self, threads: list[dict] | None = None) -> None:
        """Mark read every line of ``threads`` (default: the ones for me). The mark
        is the time of the newest line shown, never "now", so a comment written in
        the same second as the mark still counts as new."""
        repo = self.repo()
        if repo is None:
            return
        if threads is None:
            threads = self.threads_for_me()
        newest = max((e.get("at", "") for h in threads
                      for e in [h] + h.get("replies", [])), default="")
        key = self._seen_key(repo)
        if newest > str(QSettings().value(key, "") or ""):
            QSettings().setValue(key, newest)
        self._update_badge()

    def names(self, repo) -> list[str]:
        folder = self.folder(repo)
        try:
            return sorted((n for n in folder.members() if n != repo.user), key=str.lower) \
                if folder is not None else []
        except OSError:
            return []

    def comment_on(self, kind: str, ident: str, where: str = "", to: str = "",
                   text: str | None = None) -> dict | None:
        """A new comment on a gene, a block or for a person."""
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            self._say("Comments go through the team's shared folder: Sync once first.")
            return None
        about = {"gene": f"On gene {ident}" + (f" ({where})" if where else ""),
                 "block": f"On block {ident}" + (f" ({where})" if where else ""),
                 }.get(kind, "")
        if text is None and kind in ("gene", "block"):
            old = self.threads_about(kind, str(ident))
            if old:                       # one conversation: reply there instead
                self.open_thread(old[0])
                return None
        if text is None:
            if not to and kind in ("gene", "block"):
                to = self._curator_of(kind, ident, repo) or "Managers"
            d = tl.CommentDialog(self.owner, "Comment", about, self.names(repo), to)
            if d.exec() != QDialog.DialogCode.Accepted:
                return None
            _to, text = d.values()
            # a comment on a gene or a block is for everyone (qian 2026-11-23)
            to = "Everyone" if kind in ("gene", "block") else _to
        if not text:
            return None
        try:
            h = folder.add_comment(repo.user, text, to,
                                   {"kind": kind, "id": ident, "where": where})
        except OSError as exc:
            self._say(str(exc), True)
            return None
        self._threads_key = None
        self._absorb()
        self.event(f"commented on {kind} {ident}" if kind in ("gene", "block")
                   else f"wrote to {to}", ident if kind == "gene" else "", "comment",
                   [int(ident)] if kind == "block" and str(ident).isdigit()
                   else self._blocks_of([ident]) if kind == "gene" else [])
        self.editor.refresh()
        return h

    def _curator_of(self, kind: str, ident: str, repo) -> str:
        """Who a comment on a gene or block goes to by default: who holds its block."""
        blocks = self.blocks(repo)
        if blocks is None:
            return ""
        k = int(ident) if kind == "block" and str(ident).isdigit() else blocks.of(ident)
        held = self.claims(repo).get(k)
        if held and clean_name(held["name"]).lower() != clean_name(repo.user).lower():
            return held["name"]
        return ""

    def new_comment(self) -> None:
        t = self.editor.track()
        if t is not None and (t.genes_sel or t.primary()):
            gid = t.genes_sel[0] if t.genes_sel else t.primary()[0].id
            g = t.doc.genes.get(gid)
            where = f"{g.seqid}:{g.start + 1:,}" if g is not None else ""
            self.comment_on("gene", gid, where)
        else:
            self.comment_on("person", "", "", to="Managers")

    def reply(self, h: dict, text: str) -> bool:
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None or not text:
            return False
        try:
            folder.add_comment(repo.user, text, h.get("by", ""), h.get("about"), h["id"])
        except OSError:
            return False
        self._threads_key = None
        self._absorb()
        self.event(f"replied to {h.get('by', '?')}", "", "comment")
        return True

    def mark_thread(self, h: dict, done: bool) -> None:
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            return
        try:
            folder.mark_done(repo.user, h["id"], done)
        except OSError:
            return
        self._threads_key = None
        self._absorb()

    @staticmethod
    def _later(fn) -> None:
        """Run a window opened from a menu once the menu has closed: a modal
        window run inside a macOS menu's action lost its clicks (Close did
        nothing) and Mark done took the app down (qian 2026-11-23)."""
        from PySide6.QtCore import QTimer

        QTimer.singleShot(0, fn)

    def open_thread(self, h: dict) -> None:
        """The conversation in its window: on a gene, every comment on it as one
        conversation (qian 2026-11-23); reply (to the newest), mark done, go there,
        and one's own lines edited. A Qt handler must never raise (PySide 6.12 ends
        the app), so a failure is said."""
        try:
            a = h.get("about") or {}
            hs = self.threads_about(a.get("kind", ""), str(a.get("id", ""))) \
                if a.get("kind") in ("gene", "block") else []
            hs = hs or [h]
            repo = self.repo()
            d = tl.ThreadDialog(self.owner, hs[0], tl.comment_where(hs[0]),
                                repo.user if repo is not None else "", hs)
            ok = d.exec() == QDialog.DialogCode.Accepted
            changed = self.edit_comments(d.edits)
            if ok and d.choice == "reply":
                self.reply(hs[0], d.text())        # the newest: they come newest first
            elif ok and d.choice == "done":
                done = not all(x.get("done") for x in hs)
                for x in hs:
                    if bool(x.get("done")) != done:
                        self.mark_thread(x, done)
            elif ok and d.choice == "go":
                self.go_to_comment(hs[0])
            if ok or changed:
                self.comments_seen()
                self.editor.refresh()
        except Exception as exc:          # noqa: BLE001
            self._say(f"The comment could not be changed: {exc}", True)

    def edit_comments(self, edits: dict) -> bool:
        """Save new texts of one's own comments ({id: text})."""
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None or not edits:
            return False
        try:
            for cid, text in edits.items():
                folder.edit_comment(repo.user, cid, text)
        except OSError:
            return False
        self._threads_key = None
        self._absorb()
        return True

    def go_to_comment(self, h: dict) -> None:
        a = h.get("about") or {}
        t = self.editor.track()
        if a.get("kind") == "gene" and t is not None and a.get("id") in t.doc.genes:
            g = t.doc.genes[a["id"]]
            if g.transcripts:
                self.editor.go_to_transcript(g.transcripts[0].id)
        elif a.get("kind") == "block":
            repo = self.repo()
            blocks = self.blocks(repo) if repo is not None else None
            b = blocks.get(int(a["id"])) if blocks is not None and str(a.get("id")).isdigit() \
                else None
            if b is not None:
                self._go_to_block(b)

    def fill_comment_entries(self, menu, t, gid) -> None:
        """Right-click on a gene of the edit track: Comment…, and its comments."""
        if not gid or not self.team_on(t):
            return
        g = t.doc.genes.get(gid)
        where = f"{g.seqid}:{g.start + 1:,}" if g is not None else ""
        threads = self.threads_about("gene", gid)
        # "Add comment…" (qian 2026-11-23); with comments it opens the gene's one
        # conversation, the new line going under them
        if threads:
            menu.addAction("Add comment…", lambda: self._later(
                lambda: self.open_thread(threads[0])))
        else:
            menu.addAction("Add comment…", lambda: self._later(
                lambda: self.comment_on("gene", gid, where)))

    def dress_comments(self, panel, g, tr) -> None:
        """The card's 💬 row in a team: "Comment…" with none, else "N comments"
        (open ones) and the newest open one under it."""
        try:
            t = self.editor.track()
            on = t is not None and self.team_on(t)
            panel.comment_btn.setVisible(False)
            panel.comment_note.setVisible(False)
            panel._comment_gene = (g.id, tr.name) if on else None
            if not on:
                return
            threads = self.threads_about("gene", g.id)
            # no comments: no 💬 row (qian 2026-11-23: Add comment… is in the
            # right-click menus)
            panel.comment_btn.setVisible(bool(threads))
            open_ = [h for h in threads if not h.get("done")]
            # the conversation's lines: comments and their replies
            n = sum(1 + len(h.get("replies") or []) for h in open_)
            n_all = sum(1 + len(h.get("replies") or []) for h in threads)
            panel.comment_btn.setText(
                f"💬 {n} comment{'s' if n != 1 else ''}" if n else
                f"💬 Comments ({n_all})" if threads else "💬 Comment…")
            panel.comment_btn.setToolTip(
                "Comments on this gene, to the manager or its curator: click to read, "
                "reply or write a new one" if threads else
                "Write a comment on this gene to the manager or its curator; it "
                "reaches them through the team folder")
            if open_:
                h = open_[0]                       # newest activity first
                last = (h.get("replies") or [h])[-1]
                text = last.get("text", "").replace("\n", " ")
                panel.comment_note.setText(
                    f"{last.get('by', '?')}: {text[:90]}{'…' if len(text) > 90 else ''}")
                panel.comment_note.setVisible(True)
        except Exception:          # noqa: BLE001 - never break the card over comments
            return

    def comment_click(self, panel) -> None:
        """💬 on the card: no comments yet → write one; else a menu of them (open one
        to read, reply or mark done) and New comment…."""
        try:
            got = getattr(panel, "_comment_gene", None)
            t = self.editor.track()
            if not got or t is None:
                return
            gid, tname = got
            g = t.doc.genes.get(gid)
            where = (f"{tname}, {g.seqid}:{g.start + 1:,}" if g is not None else tname)
            threads = self.threads_about("gene", gid)
            # one conversation per gene: with comments, open it (reply there)
            self._later(lambda: self.open_thread(threads[0]) if threads else
                        self.comment_on("gene", gid, where))
        except Exception:          # noqa: BLE001 - a Qt handler must not raise
            return

    def comment_rows(self, t, gid) -> list[tuple[str, str]]:
        """Hover card rows: the open comments on a gene."""
        open_ = [h for h in self.threads_about("gene", gid) if not h.get("done")]
        if not open_:
            return []
        h = open_[0]
        text = h.get("text", "").replace("\n", " ")
        return [("Comments", f"{len(open_)} open; {h.get('by', '?')}: "
                             f"{text[:60]}{'…' if len(text) > 60 else ''}")]

    # ------------------------------------------------------------------ tracks

    def fill_block_menu(self, menu, t) -> None:
        """Right-click on the edited track in a team with blocks: the block at that
        place (take it, give it back, managers: give it to someone or clear it), and
        Show blocks."""
        repo = self.repo(t)
        blocks = self.blocks(repo) if repo is not None and repo.remote else None
        if blocks is None:
            return
        canvas = self.editor.canvas
        bp = getattr(canvas, "track_menu_bp", None)
        ref = getattr(getattr(canvas, "model", None), "ref_id", None)
        k = blocks.at(ref, int(bp) + 1) if bp is not None and ref else 0
        if k and self.blocks_shown():
            held = self.claims(repo).get(k)
            sub = menu.addMenu(f"Block {k} (" + (held["name"] if held else "Not assigned")
                               + ")")
            self.fill_block_entries(sub, k)
            sub.addAction(f"Comment on block {k}…",
                          lambda: self.comment_on("block", str(k), ""))
        act = menu.addAction("Show blocks")
        act.setCheckable(True)
        act.setChecked(self.blocks_shown())
        act.toggled.connect(lambda on: self.set_blocks_shown(on))
        menu.addSeparator()

    SHOW_BLOCKS_MAX = 300          # rows in Show > Blocks (a long list scrolls)

    def fill_show_blocks(self, menu, current: str, pick) -> bool:
        """Show ▾ > Blocks of the Gene editor: every block, its place in grey and at
        its right the round mark of whoever holds it (no name; none when Not
        assigned). ``pick(key)`` gets "block:N". False when there are no blocks."""
        from PySide6.QtWidgets import QWidgetAction

        from editbrowser.widgets.team_ui import avatar_pixmap

        menu.clear()
        t = self._track()
        repo = self.repo(t) if t is not None else None
        blocks = self.blocks(repo) if repo is not None and repo.remote else None
        if not blocks:
            return False
        claims = self.claims(repo)
        colors: dict[str, str] = {}
        marks: dict[str, object] = {}

        def mark(name: str):
            if name not in marks:
                if name not in colors:
                    colors[name] = self.color_of(name, repo)
                marks[name] = avatar_pixmap(name, 16, colors[name])
            return marks[name]

        for b in blocks.blocks[:self.SHOW_BLOCKS_MAX]:
            held = claims.get(b.number)
            act = QWidgetAction(menu)
            key = f"block:{b.number}"
            row = _BlockRow(menu, act, f"Block {b.number}", b.where(),
                            mark(held["name"]) if held else None, key == current)
            n = len(b.genes)
            state = ("Finished" if held["done"] else "In progress") if held else \
                "Free to take"
            row.tip_lines = [f"Block {b.number}",
                             held["name"] if held else "Not assigned",
                             f"{n:,} gene{'' if n == 1 else 's'}; {state}",
                             b.where()]
            if held and held.get("by"):
                row.tip_lines.append(f"Given by {held['by']}")
            act.setDefaultWidget(row)
            act.triggered.connect(lambda _c=False, k=key: pick(k))
            menu.addAction(act)
        more = len(blocks) - self.SHOW_BLOCKS_MAX
        if more > 0:
            menu.addAction(f"… {more:,} more blocks: right-click the track").setEnabled(False)
        return True

    def fill_track_entries(self, menu, t) -> None:
        """A track's own menu: an RNA track can be left out of the gene checks; the
        edited track in a team: Show blocks."""
        from editbrowser.backends import genome_tracks as gt

        if getattr(t, "editable", False):
            repo = self.repo(t)
            # not a second time: inside the track's right-click menu, the menu above
            # this "Track" submenu has Show blocks already (qian 2026-11-27)
            outer = menu.parentWidget()
            twice = outer is not None and hasattr(outer, "actions") and any(
                a.text() == "Show blocks" for a in outer.actions())
            if repo is not None and repo.remote and self.blocks(repo) is not None \
                    and not twice:
                act = menu.addAction("Show blocks")
                act.setCheckable(True)
                act.setChecked(self.blocks_shown())
                act.toggled.connect(lambda on: self.set_blocks_shown(on))
            return
        if t.kind != gt.KIND_ALIGNMENT:
            return
        act = menu.addAction("Use for gene checks")
        act.setCheckable(True)
        act.setChecked(t.settings.get("gene_checks") is not False)
        act.setToolTip("Its splice junctions count in the gene checks and isoform "
                       "suggestions")

        def flip(on: bool) -> None:
            t.settings["gene_checks"] = bool(on)
            self.editor.review.schedule()
            self.editor.refresh()
        act.toggled.connect(flip)

    def one_edit_track(self, source) -> bool:
        """Only one track is edited at a time. True when ``source`` may be opened for
        editing (the one edited before is closed, its edits saved)."""
        tracks = self.editor.tracks()
        if not tracks:
            return True
        src = Path(source)
        mine = [x for x in tracks if Path(x.path) == src or
                Path(x.path).name.startswith(src.name.removesuffix(".gff3"))]
        if mine and len(mine) == len(tracks):
            return True            # the same annotation again
        old = tracks[0]
        # the track's own name, without the " (editing)" the track list adds
        old_name = old.name.removesuffix(" (editing)")
        if self.repo(old) is not None:
            self._say(f"Only one track can be edited at a time.\n\n{old_name} is the "
                      "team's edit track. Other annotations stay as evidence. To use one "
                      "of their genes, right-click it and choose Copy to edit track.")
            return False
        if not self.ask_choice(
                "Edit gene models", "Only one track can be edited at a time.",
                f"Switch to editing {src.name}? Your edits to {old_name} are "
                "saved.\n\nTo copy only some genes from another annotation, right-click "
                "a gene there and choose Copy to edit track.", f"Edit {src.name}"):
            return False
        for x in tracks:
            self.editor.save_track(x)
        canvas = self.editor.canvas
        canvas.remove_tracks([i for i, x in enumerate(canvas.tracks) if x in tracks])
        return True

    def edit_copy(self, source, target):
        """The file "View and edit" opens for ``source``. The working copy that is
        there is used again, but one that belongs to a team is never opened without
        asking (qian 2026-11-30: an old team copy in the folder put the window into
        that team). The question offers a new copy of your own, named by the user
        (qian 2026-12-17: no automatic ".solo" name); None: cancelled."""
        source, target = Path(source), Path(target)
        team = self._team_copy(target)
        if team is None:
            return target
        user, remote = team
        box = QMessageBox(self.owner)
        box.setWindowTitle("Load annotation")
        box.setText(f"{target.name} belongs to a team")
        box.setInformativeText(
            f"This folder already holds a working copy from team work (member "
            f"{user or '?'}, shared file {Path(remote).name}). Opening it continues "
            "in that team.\n\n"
            "To edit on your own, make a new copy with another name. The team copy "
            "is not changed.")
        own = box.addButton("Edit a new copy", QMessageBox.ButtonRole.AcceptRole)
        old = box.addButton("Open the team copy", QMessageBox.ButtonRole.ActionRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        got = box.clickedButton()
        if got is own:
            return self.ask_copy_name(target)
        if got is old:
            return target
        return None

    @staticmethod
    def _team_copy(target: Path):
        """(member, shared file) when ``target`` is a local copy of a team."""
        from editbrowser.widgets.team_ui import TeamMenu

        try:
            if not Path(target).exists():
                return None
            for path, user, remote in TeamMenu._copies_in(Path(target).parent):
                if path == Path(target) and remote:
                    return user, remote
        except (OSError, VCSError, sqlite3.Error):
            pass
        return None

    @staticmethod
    def copy_name_taken(path: Path) -> bool:
        """A file, or a history database, already has this working copy's name."""
        from editbrowser.backends import gene_models as gm

        return Path(path).exists() or gm.has_history(path)

    @classmethod
    def free_copy_name(cls, target: Path) -> Path:
        """A free working copy name beside ``target``, filled in for the user:
        ann.gb_curated.gff3 gives ann_2.gb_curated.gff3 (then _3, _4)."""
        from editbrowser.backends import gene_models as gm

        target = Path(target)
        stem = gm.curated_stem(target.name)
        n = 2
        while True:
            p = target.with_name(f"{stem}_{n}{gm.CURATED_SUFFIX}")
            if not cls.copy_name_taken(p):
                return p
            n += 1

    @classmethod
    def copy_path_for(cls, folder: Path, name: str) -> tuple[Path | None, str]:
        """(the new copy's path, "") for the ``name`` typed, or (None, why not).
        The curated ending is added when it is left out, so the file stays a
        working copy; a name that is taken is refused (qian 2026-12-17)."""
        from editbrowser.backends import gene_models as gm

        name = name.strip()
        if not name:
            return None, "Type a name."
        if name.startswith(".") or any(ch in name for ch in '/\\:*?"<>|'):
            return None, 'A name can\'t start with a dot or hold / \\ : * ? " < > |'
        if not gm.is_curated_name(name):
            for end in (".gff3", ".gff"):
                if name.lower().endswith(end):
                    name = name[: -len(end)]
                    break
            name += gm.CURATED_SUFFIX
        path = Path(folder) / name
        if cls.copy_name_taken(path):
            return None, f"{name} already exists. Choose another name."
        return path, ""

    def ask_copy_name(self, target: Path) -> Path | None:
        """The name of a new working copy beside ``target``, asked in the app's own
        dialog with a free name filled in. OK with a taken name shows why in red
        and keeps the dialog open. None: cancelled."""
        from PySide6.QtWidgets import QLineEdit

        from editbrowser.widgets import dialogs

        target = Path(target)
        team = self

        class _NameDialog(dialogs.InputDialog):
            path = None

            def accept(self) -> None:
                path, why = team.copy_path_for(target.parent, self.field.text())
                if path is None:
                    self.warn.setText(why)
                    self.warn.show()
                    self.fit()
                    return
                self.path = path
                super().accept()

        suggest = self.free_copy_name(target).name
        field = QLineEdit(suggest)
        d = _NameDialog(self.owner, "New copy",
                        "Name of your own copy. The team copy is not changed.", field)
        d.warn = QLabel("", d)
        d.warn.setObjectName("copyNameWarning")
        d.warn.setWordWrap(True)
        d.warn.setStyleSheet("color: #c0392b; font-size: 12px;")
        d.warn.hide()
        d.body.addWidget(d.warn)
        field.setSelection(0, len(suggest) - len(_curated_end(suggest)))   # the stem
        field.textEdited.connect(lambda _t: d.warn.hide())
        field.returnPressed.connect(d.accept)
        self._copy_name_dialog = d          # tests reach the open dialog here
        ok = d.exec() == QDialog.DialogCode.Accepted
        path = d.path if ok else None
        self._copy_name_dialog = None
        d.deleteLater()
        return path

    def fill_copy_entries(self, menu, t, item) -> None:
        """Right-click on a gene of another GFF track: Copy to edit track (as a new
        gene, as an isoform of the gene there, or in its place); on a team block:
        Comment on the block."""
        if getattr(t, "team_blocks", False):
            k = (getattr(item, "info", None) or {}).get("Block", "")
            if k and self.team_on():
                self.fill_block_entries(menu, int(k))
                menu.addAction(f"Comment on block {k}…",
                               lambda: self.comment_on("block", str(k), ""))
                menu.addSeparator()
            return
        target = self.editor.track()
        if target is None or getattr(t, "editable", False):
            return
        from editbrowser.backends import gene_copy

        try:
            got = gene_copy.source_gene(t, item)
        except Exception:            # noqa: BLE001 — an odd file: no copy entry
            got = None
        if got is None:
            return
        gene, tr = got
        sub = menu.addMenu("Copy to edit track")
        what = tr.id if tr is not None else gene.id
        sub.addAction(f"As a new gene ({what})",
                      lambda: self.copy_gene(t, gene, tr, "new"))
        over = gene_copy.overlapping(target.doc, target.seqid_for(gene.seqid)
                                     if hasattr(target, "seqid_for") else gene.seqid,
                                     gene)
        sel = target.primary()
        if tr is not None and sel is not None and sel[1].strand == tr.strand and \
                any(og.id == sel[0].id for og in over):
            sub.addAction(f"In place of {sel[1].name}",
                          lambda tid=sel[1].id: self.copy_gene(t, gene, tr, "replace_tx", tid))
        for og in over[:3]:
            label = og.name or og.id
            sub.addAction(f"As an isoform of {label}",
                          lambda og=og: self.copy_gene(t, gene, tr, "isoform", og.id))
            sub.addAction(f"In place of {label}",
                          lambda og=og: self.copy_gene(t, gene, tr, "replace", og.id))
        menu.addSeparator()

    # ------------------------------------------------------------------ blocks

    def fill_block_entries(self, menu, k: int) -> None:
        """Right-click on a block: take it (free ones, under your own name only); give
        it back or mark it finished (yours); managers give it to anyone or clear it."""
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            return
        held = self.claims(repo, fresh=True).get(k)
        mine = held is not None and clean_name(held["name"]).lower() == \
            clean_name(repo.user).lower()
        if held is None:
            menu.addAction(f"Take block {k}", lambda: (self._take(k), self.editor.refresh()))
        elif mine:
            menu.addAction(f"Mark block {k} finished" if not held["done"]
                           else f"Open block {k} again",
                           lambda: (self.block_done(k, not held["done"]),
                                    self.editor.refresh()))
            menu.addAction(f"Give back block {k}",
                           lambda: (self.block_give_back(k), self.editor.refresh()))
        else:
            a = menu.addAction(f"Block {k} is {held['name']}'s")
            a.setEnabled(False)
        if self.is_manager(repo):
            sub = menu.addMenu(f"Give block {k} to")
            try:
                gone = folder.removed()
                names = sorted((n for n in folder.members() if n not in gone),
                               key=str.lower)
            except OSError:
                names = []
            for n in names:
                act = sub.addAction(n, lambda n=n: (self.assign_block(k, n),
                                                     self.editor.refresh()))
                if held is not None and held["name"] == n:
                    act.setEnabled(False)
            if held is not None:
                menu.addAction(f"Clear block {k} (Not assigned)",
                               lambda: (self.assign_block(k, ""), self.editor.refresh()))
        menu.addSeparator()

    def _block_redraw(self, repo) -> None:
        t = self.editor.track()
        blocks = self.blocks(repo)
        if t is not None and blocks is not None:
            self.show_blocks(t, repo, blocks, self.claims(repo, fresh=True))
        self._absorb()

    def assign_block(self, k: int, name: str) -> bool:
        """A manager gives block ``k`` to ``name``, or clears it ("")."""
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            return False
        try:
            folder.assign(k, name, repo.user)
        except (OSError, ValueError) as exc:
            self._say(str(exc), True)
            return False
        self.event(f"gave block {k} to {name}" if name else f"cleared block {k}", "",
                   "block", [k])
        self._block_redraw(repo)
        return True

    def block_give_back(self, k: int) -> None:
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            return
        try:
            folder.give_back(repo.user, k)
        except OSError as exc:
            return self._say(str(exc), True)
        self.event(f"gave back block {k}", "", "block", [k])
        self._block_redraw(repo)

    def block_done(self, k: int, done: bool) -> None:
        repo = self.repo()
        folder = self.folder(repo)
        if folder is None:
            return
        try:
            folder.set_done(repo.user, k, done)
        except OSError as exc:
            return self._say(str(exc), True)
        self.event(f"finished block {k}" if done else f"opened block {k} again", "",
                   "block", [k])
        self._block_redraw(repo)

    def copy_gene(self, source_track, gene, tr, mode: str, other: str = "") -> list[str]:
        from editbrowser.backends import gene_copy

        t = self.editor.track()
        if t is None:
            return []
        warn = gene_copy.warning(t.doc, gene, tr, mode, other)
        if warn and not self.ask_yes("Copy to edit track", warn + "\n\nCopy anyway?"):
            return []
        src = Path(source_track.path).name
        got = self.editor.run(lambda: gene_copy.copy_into(
            t.doc, gene, tr, mode, other, src, seqid=t.seqid_for(gene.seqid)
            if hasattr(t, "seqid_for") else gene.seqid), t) or []
        if got:
            self.editor._select(t, got[0])
        return got

    # ------------------------------------------------------------------ evidence

    def team_evidence_paths(self, repo) -> list[Path]:
        folder = self.folder(repo)
        if folder is None:
            return []
        try:
            got = folder.team_evidence()
        except OSError:
            return []
        base = folder.shared.parent
        return [Path(p) if Path(p).is_absolute() else base / p for p in got]

    def missing_evidence(self, repo) -> list[Path]:
        from editbrowser.backends import genome_tracks as gt

        have = {Path(x.path).name for x in self.editor.canvas.tracks
                if x.kind == gt.KIND_ALIGNMENT}
        return [p for p in self.team_evidence_paths(repo) if p.name not in have]

    def add_team_evidence(self) -> None:
        repo = self.repo()
        if repo is None:
            return
        want = []
        for p in self.missing_evidence(repo):
            if not p.is_file():
                got, _f = QFileDialog.getOpenFileName(
                    self.owner, f"Where is {p.name} on this computer?", "",
                    "Alignments (*.bam *.cram *.sam)")
                if not got:
                    continue
                p = Path(got)
            want.append(p)
        if want:
            self.owner._load_tracks(want)

    def team_settings(self) -> None:
        """Team ⋯ > Team settings: the UTR tolerance and the team's evidence tracks
        (managers), and whether teammates' work is merged by itself (each person)."""
        from editbrowser.backends import genome_tracks as gt

        t, repo = self._ready()
        if repo is None:
            return
        folder = self.folder(repo)
        boss = self.is_manager(repo) and folder is not None
        from editbrowser.widgets import dialogs

        d = QDialog(self.owner)
        d.setWindowTitle("Merging and evidence")
        box, foot, _c = dialogs.frame(d, "Merging and evidence")
        box.addWidget(QLabel("UTR tolerance for merging (bp): the same model with the "
                             "transcript ends this close is kept once, not as two versions",
                             d, wordWrap=True))
        tol = QSpinBox(d)
        tol.setRange(0, 100)
        tol.setValue(self.tolerance(repo))
        tol.setEnabled(boss)
        box.addWidget(tol)
        box.addWidget(QLabel("Team evidence (everyone is asked to load these RNA tracks):",
                             d, wordWrap=True))
        ev = QListWidget(d)
        have = {p.name for p in self.team_evidence_paths(repo)}
        for x in self.editor.canvas.tracks:
            if x.kind != gt.KIND_ALIGNMENT:
                continue
            it = QListWidgetItem(Path(x.path).name, ev)
            it.setData(256, str(x.path))
            it.setCheckState(Qt.CheckState.Checked if Path(x.path).name in have
                             else Qt.CheckState.Unchecked)
        ev.setEnabled(boss)
        box.addWidget(ev)
        auto = QCheckBox("Merge teammates' work by itself after 20 s idle", d)
        auto.setChecked(self.auto_merge())
        box.addWidget(auto)
        if not boss:
            box.addWidget(rs.note("A manager sets the tolerance and the team's evidence.", d))
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                              | QDialogButtonBox.StandardButton.Cancel, d)
        bb.accepted.connect(d.accept)
        bb.rejected.connect(d.reject)
        dialogs.footer(d, foot, bb)
        if d.exec() != QDialog.DialogCode.Accepted:
            return
        QSettings().setValue(_AUTO_KEY, "true" if auto.isChecked() else "false")
        if boss:
            base = folder.shared.parent
            paths = []
            for i in range(ev.count()):
                it = ev.item(i)
                if it.checkState() == Qt.CheckState.Checked:
                    p = Path(it.data(256))
                    try:
                        paths.append(str(p.resolve().relative_to(base.resolve())))
                    except ValueError:
                        paths.append(str(p))
            folder.set_value("utr_tolerance", int(tol.value()))
            folder.set_value("evidence", paths)
            self._absorb()
        self.editor.refresh()

    # ------------------------------------------------------------------ special cases

    def solo_to_team(self, t, repo) -> str:
        """A manager who curated alone starts a team: genes approved before can count
        as confirmed (asked once), and the blocks done then are theirs."""
        approved = [gid for gid, g in t.doc.genes.items() if tl.gene_done(g)]
        out = []
        if approved and self.ask_yes(
                "Start a team",
                f"You approved {len(approved):,} gene{'' if len(approved) == 1 else 's'} on "
                "your own. Count them as confirmed by a manager (✓✓)?"):
            if self.review_genes(approved, vser.CONFIRMED):
                out.append(f"{len(approved):,} genes you approved before count as ✓✓.")
        blocks = self.blocks(repo)
        folder = self.folder(repo)
        if blocks is not None and folder is not None and approved:
            done_ids = set(approved)
            k_done = k_part = 0
            for b in blocks.blocks:
                n = sum(1 for gid in b.genes if gid in done_ids)
                if not n:
                    continue
                try:
                    folder.take(repo.user, b.number)
                    if n == len(b.genes):
                        folder.set_done(repo.user, b.number, True)
                        k_done += 1
                    else:
                        k_part += 1
                except OSError:
                    break
            if k_done or k_part:
                out.append(f"Blocks with your earlier work are yours: {k_done} finished, "
                           f"{k_part} under way.")
            self.claims(repo, fresh=True)
        return " ".join(out)

    def check_genome(self, path: Path) -> str:
        """Join: does the team's annotation fit the genome open here? A warning, or ""."""
        fai = getattr(self.owner, "_fai", None) or {}
        if not fai:
            return ""
        seqids = set()
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                for ln in fh:
                    if ln and not ln.startswith("#"):
                        seqids.add(ln.split("\t", 1)[0])
                    if len(seqids) > 2000:
                        break
        except OSError:
            return ""
        if not seqids:
            return ""
        from editbrowser.backends import genome_tracks as gt

        names = list(fai)
        hit = sum(1 for s in seqids if s in fai or gt.match_chrom(names, s))
        if hit * 2 >= len(seqids):
            return ""
        return (f"The team's annotation names {len(seqids)} sequences and only {hit} of "
                "them are in the genome open here. Open the team's genome first, or the "
                "genes will not show.")

    def bring_own_work(self, repo, path: Path) -> int:
        """Join: genes this curator curated alone before (in ``path``) go onto their
        branch, gene by gene against the team's start. Returns how many came in."""
        from genome_vcs import serialization as ser

        text = Path(path).read_text(encoding="utf-8")
        mine = ser.split_units(text)
        row = repo.db.execute("SELECT id FROM commits WHERE parent IS NULL "
                              "ORDER BY time, id LIMIT 1").fetchone()
        start = repo.state(row[0]) if row else {}
        genes = {k for k in start if not ser.is_extra(k)}
        if not genes or len(genes & set(mine)) * 2 < len(genes):
            raise VCSError(f"{Path(path).name} does not come from the annotation the team "
                           "started from, so its genes cannot be matched up.")
        state = repo.read_working()
        n = 0
        for unit, utext in mine.items():
            if ser.is_extra(unit):
                continue
            h = start.get(unit)
            if h is not None and ser.semantic(repo.blob(h)) == ser.semantic(utext):
                continue
            state[unit] = repo.put_blob(utext)
            n += 1
        if n:
            repo.commit(f"{repo.user} brought in own earlier work ({n} genes)", repo.user,
                        state=state)
            repo.write_working(state)
        return n

    def bring_own_dialog(self) -> None:
        """Team ⋯ > Bring in my earlier work: a GFF3 curated alone before joining."""
        t, repo = self._ready()
        if repo is None:
            return
        own, _f = QFileDialog.getOpenFileName(
            self.owner, "Your earlier curated annotation", "", "GFF3 (*.gff3 *.gff)")
        if not own:
            return
        n, err = self._busy(lambda: (self._commit_pending(t, repo),
                                     self.bring_own_work(repo, Path(own)))[1])
        if err:
            return self._say(err, True)
        self._reload(t)
        self._say(f"{n:,} gene{'' if n == 1 else 's'} of your earlier work are on your "
                  "branch now; Sync shares them." if n else
                  "Your earlier work has nothing the team's copy does not have already.")

    def ask_choice(self, title: str, text: str, more: str, yes: str) -> bool:
        box = QMessageBox(self.owner)
        box.setWindowTitle(title)
        box.setText(text)
        box.setInformativeText(more)
        ok = box.addButton(yes, QMessageBox.ButtonRole.AcceptRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        return box.clickedButton() is ok

    def ask_yes(self, title: str, text: str) -> bool:
        return QMessageBox.question(self.owner, title, text) == QMessageBox.StandardButton.Yes

    def two_pc_line(self) -> str:
        if not self._other_pcs:
            return ""
        o = self._other_pcs[0]
        from editbrowser.widgets.team_ui import _ago

        return (f"Your name is also open on {o.get('host', 'another computer')} "
                f"({_ago(o.get('last', ''))}): Sync there first, or carry on and merge later")


def _age_s(stamp: str) -> float:
    import datetime as dt

    try:
        when = dt.datetime.fromisoformat(stamp.replace("Z", "+00:00"))
    except (ValueError, AttributeError):
        return 1e12
    if when.tzinfo is None:
        when = when.replace(tzinfo=dt.timezone.utc)
    return (dt.datetime.now(dt.timezone.utc) - when).total_seconds()


class _BlockRow(QWidget):
    """One row of Show ▾ > Blocks: a menu item drawn by hand so the holder's round
    mark can sit at its right end."""

    _tip = None              # set before any event can come (hideEvent during set up)
    tip_lines: list = []

    def __init__(self, menu, action, title: str, where: str, mark, checked: bool):
        super().__init__(menu)
        self._menu, self._action = menu, action
        self._title, self._where, self._mark, self._checked = title, where, mark, checked
        self._hover = False
        self._tip = None
        self.tip_lines: list[str] = []
        self.setMouseTracking(True)
        self.setAttribute(Qt.WidgetAttribute.WA_Hover, True)
        fm = self.fontMetrics()
        self.setMinimumWidth(28 + fm.horizontalAdvance(title) + 12
                             + fm.horizontalAdvance(where) + 36)
        self.setFixedHeight(max(24, fm.height() + 8))

    def enterEvent(self, e) -> None:  # noqa: N802
        self._hover = True
        self.update()
        super().enterEvent(e)

    def leaveEvent(self, e) -> None:  # noqa: N802
        self._hover = False
        self._hide_tip()
        self.update()
        super().leaveEvent(e)

    def hideEvent(self, e) -> None:  # noqa: N802
        self._hide_tip()
        super().hideEvent(e)

    def event(self, e) -> bool:
        from PySide6.QtCore import QEvent

        if e.type() == QEvent.Type.ToolTip:
            self._show_tip()
            return True
        return super().event(e)

    def _show_tip(self) -> None:
        """The app's rounded hover card, beside the row (a menu has no room for it
        inside, and the system box looked out of place: qian)."""
        from PySide6.QtCore import QPoint

        from editbrowser.widgets.track_item_popup import HoverCard

        if not self.tip_lines or self._tip is not None:
            return
        tip = HoverCard(lines=list(self.tip_lines), parent=self, compact=True)
        tip.setWindowFlags(
            Qt.WindowType.ToolTip | Qt.WindowType.FramelessWindowHint
            | Qt.WindowType.WindowDoesNotAcceptFocus
            | Qt.WindowType.WindowTransparentForInput)
        tip.setAttribute(Qt.WidgetAttribute.WA_ShowWithoutActivating, True)
        tip.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground, True)
        self._tip = tip
        tip.show_at(self.mapToGlobal(QPoint(self.width() - 4, -12)))

    def _hide_tip(self) -> None:
        tip, self._tip = getattr(self, "_tip", None), None
        if tip is not None:
            tip.hide()
            tip.deleteLater()

    def mouseReleaseEvent(self, e) -> None:  # noqa: N802
        if e.button() == Qt.MouseButton.LeftButton:
            m = self._menu
            while m is not None:              # close the whole menu, as an item does
                m.hide()
                m = m.parent() if isinstance(m.parent(), QMenu) else None
            self._action.trigger()

    def paintEvent(self, _e) -> None:  # noqa: N802
        from PySide6.QtCore import QRectF
        from PySide6.QtGui import QColor, QPainter

        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        r = self.rect()
        pal = self.palette()
        if self._hover:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(pal.highlight())
            p.drawRoundedRect(QRectF(r.adjusted(4, 1, -4, -1)), 4, 4)
        text = pal.highlightedText().color() if self._hover else pal.text().color()
        fm = self.fontMetrics()
        y = (r.height() + fm.ascent() - fm.descent()) // 2
        p.setPen(text)
        if self._checked:
            p.drawText(10, y, "✓")
        x = 28
        p.drawText(x, y, self._title)
        x += fm.horizontalAdvance(self._title) + 12
        grey = QColor(text)
        grey.setAlphaF(0.55)
        p.setPen(grey)
        room = r.width() - 36 - x
        p.drawText(x, y, fm.elidedText(self._where, Qt.TextElideMode.ElideRight, room))
        if self._mark is not None:
            side = 16
            p.drawPixmap(QRectF(r.width() - side - 12, (r.height() - side) / 2, side, side),
                         self._mark, QRectF(self._mark.rect()))
        p.end()
