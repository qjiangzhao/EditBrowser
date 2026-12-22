"""The browser window: reference FASTAs with annotation and alignment tracks.

Several genomes can be open in one window, one tab each (``Csat_v2 | Ccart_v1``);
every tab is one genome with its own session file. A genome tab can be split into up
to six sides (View > Split, ⌘\\, or the split button after the dot plot button): each
side shows the same genome again with its own place and zoom, to compare places of
one genome; the sides belong to the tab (they come and go with it; × closes one,
View > Unsplit all of them). Different genomes are compared in tabs or windows, not
sides (qian 2026-12-16); the synteny ribbons show two genome tabs one above the
other while they are on. The sides can follow each other's place (View > Link
navigation). The views of one genome share its working copy (gene edits, undo).

Tabs that are not in view for a while are unloaded to free memory: their session file
keeps the tracks, the place and the bookmarks, and the tab loads again when it is
shown. Unloaded tabs have grey titles."""

from __future__ import annotations

import gc
import json
import re
import sys
import time
from pathlib import Path

from PySide6.QtCore import QEventLoop, QObject, QPoint, QSettings, Qt, QThread, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QGuiApplication, QKeySequence
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QLabel,
    QHBoxLayout,
    QMainWindow,
    QMenu,
    QMessageBox,
    QSplitter,
    QTabBar,
    QTabWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from editbrowser.widgets.contig_view import ContigViewPanel
from editbrowser.widgets.common import menu_name

_GEOMETRY_KEY = "genome_browser/geometry"
RECENT_KEY = "genome_browser/recent"        # session files, last used first
LAYOUT_KEY = "genome_browser/open_tabs"     # the tabs of each side when last closed
_LINK_KEY = "genome_browser/link_sides"     # the two sides follow each other
_UNLOAD_KEY = "genome_browser/unload_hidden"  # unload tabs hidden for a while
MAX_RECENT = 100                            # the Sessions list scrolls after 30
UNLOAD_AFTER_S = 10 * 60                    # a tab hidden this long is unloaded
_UNLOAD_CHECK_MS = 60 * 1000

# open a genome / session: in place of the tab in front, in a new tab, or on the
# other side of the split
# ("side" was the other side of a split window; it opens a tab now); ``window``: a
# window of its own (Sessions > Open in new window)
WHERE_REPLACE, WHERE_TAB, WHERE_SIDE, WHERE_WINDOW = "replace", "tab", "side", "window"
MAX_SIDES = 6                               # qian 2026-12-16: "maximum it can be 6"


def _settings() -> QSettings:
    return QSettings()



def _shown_name(path) -> str:
    """A genome's name on its tab: a web genome's label (Ensembl's genome files are
    all called "unmasked"), else the file name."""
    try:
        from editbrowser.backends import web_files as wf

        return wf.shown_name(path)
    except Exception:  # noqa: BLE001
        return Path(path).name

class _RecentSessions(QObject):
    """Tells every window's Sessions list when the recent sessions change, so the
    lists stay the same in all windows and tabs."""

    changed = Signal()


_recent_hub: _RecentSessions | None = None


def recent_sessions_hub() -> _RecentSessions:
    global _recent_hub
    if _recent_hub is None:
        _recent_hub = _RecentSessions()
    return _recent_hub


def _set_recent(keep: list[str]) -> None:
    _settings().setValue(RECENT_KEY, keep)
    recent_sessions_hub().changed.emit()



# File menu genome lists: this many lines each, the rest in a "More" submenu (qian
# 2026-12-11: nine open and twelve recent genomes made the menu run off the screen)
MENU_LIST_MAX = 5


def _genome_key(ref: Path):
    """One key per genome: its web address for a downloaded genome (the same genome
    can sit in two cache folders), else the resolved file path."""
    try:
        from editbrowser.backends import web_files as _wf

        url = _wf.url_of(ref) if _wf.is_web_path(ref) else None
    except Exception:  # noqa: BLE001 - a menu must still open
        url = None
    if url:
        return url
    try:
        return Path(ref).resolve()
    except OSError:
        return Path(ref)


def _genome_labels(refs: list[Path], sessions: list[Path] | None = None) -> list[str]:
    """Menu text per genome: the file name, plus a short note in brackets where two
    lines share a name, so they can be told apart: "online" or the folder for two
    different files, the session name for one genome open twice, else a number."""
    names = [Path(r).name for r in refs]
    out = list(names)
    for i, r in enumerate(refs):
        if names.count(names[i]) < 2:
            continue
        same_file = sum(1 for q in refs if q == r) > 1
        if same_file:
            sess = sessions[i] if sessions else None
            note = sess.stem if sess is not None and not is_working_session(sess) else ""
        else:
            try:
                from editbrowser.backends import web_files as _wf

                web = _wf.is_web_path(r)
            except Exception:  # noqa: BLE001 - a menu must still open
                web = False
            note = "online" if web else Path(r).parent.name
        out[i] = f"{names[i]} ({note})" if note else names[i]
    count: dict[str, int] = {}
    for i, label in enumerate(list(out)):
        if out.count(label) > 1:
            count[label] = count.get(label, 0) + 1
            n = count[label]
            if n > 1:
                out[i] = f"{label[:-1]}, {n})" if label.endswith(")") else f"{label} ({n})"
    return out


def _add_short_list(menu: QMenu, items: list, more_text: str) -> None:
    """Add genome lines to ``menu``: the first MENU_LIST_MAX, the rest in a submenu
    "<more_text> (N)". items: (label, slot, tooltip, checked or None, keep_shown);
    a keep_shown line (the genome in front) is always among the lines shown."""
    keep = list(range(len(items)))
    if len(items) > MENU_LIST_MAX:
        keep = keep[:MENU_LIST_MAX]
        top = next((i for i, it in enumerate(items) if it[4]), None)
        if top is not None and top not in keep:
            keep = sorted(keep[:MENU_LIST_MAX - 1] + [top])

    def put(target: QMenu, it) -> None:
        label, slot, tip, checked, _keep = it
        a = target.addAction(menu_name(target, label), slot)
        a.setToolTip(tip)
        if checked is not None:
            a.setCheckable(True)
            a.setChecked(bool(checked))

    for i in keep:
        put(menu, items[i])
    extra = [it for i, it in enumerate(items) if i not in keep]
    if extra:
        sub = menu.addMenu(f"{more_text} ({len(extra)})")
        sub.setToolTipsVisible(True)
        for it in extra:
            put(sub, it)


def recent_sessions() -> list[Path]:
    """Genome browser sessions opened before, last used first (existing ones only)."""
    raw = _settings().value(RECENT_KEY) or []
    if isinstance(raw, str):
        raw = [raw]
    return [Path(p) for p in raw if p and Path(p).is_file()]


def remember_session(session: Path) -> None:
    keep = [str(session)] + [str(p) for p in recent_sessions() if p != Path(session)]
    _set_recent(keep[:MAX_RECENT])


def forget_session(session: Path) -> None:
    """Off the recent list (the file is left alone)."""
    keep = [str(p) for p in recent_sessions() if p != Path(session)]
    _set_recent(keep)


def rename_recent_session(old: Path, new: Path) -> None:
    """A session file was renamed: its place in the recent list goes with it."""
    raw = _settings().value(RECENT_KEY) or []
    if isinstance(raw, str):
        raw = [raw]
    keep = [str(new) if Path(p) == Path(old) else str(p) for p in raw if p]
    if str(new) not in keep:
        keep.insert(0, str(new))
    _set_recent(keep[:MAX_RECENT])


def session_reference(session: Path) -> Path | None:
    """The reference FASTA a session opens, when it still exists."""
    from editbrowser.backends import genome_tracks as gt

    try:
        ref = gt.read_session(Path(session)).get("reference")
    except gt.TrackError:
        return None
    return Path(ref) if ref and Path(ref).is_file() else None


# files that are never a genome, though an older version let one be opened as one
_NOT_GENOMES = (".npz", ".bam", ".bai", ".bw", ".bigwig", ".bb", ".bigbed", ".vcf",
                ".vcf.gz", ".gff", ".gff3", ".gtf", ".bed", ".rvgb", ".rvmap", ".xml",
                ".ebgb", ".ebsession", ".jbrowse", ".json")


def is_working_session(path: Path) -> bool:
    """The genome's own ``<fasta>_browser.rvgb``: the file a genome opened on its own
    keeps its tracks in while it is open, not a session the user saved (the Sessions
    list leaves it out)."""
    import re

    from editbrowser.backends import genome_tracks as gt

    name = Path(path).name
    if re.fullmatch(r".+_browser(_\d+)?(" + "|".join(re.escape(s) for s in gt.SESSION_SUFFIXES)
                    + ")", name):
        return True
    # an online session an earlier version made by itself on opening a web genome
    from editbrowser.backends import web_sessions as wsx

    return wsx.is_auto_session(Path(path))


def session_for(path: Path, parent: QWidget | None = None,
                is_open=None) -> tuple[Path, Path]:
    """``(session, reference)`` for a session file or a reference FASTA. A FASTA opens
    on its own: its ``<fasta>_browser.rvgb`` starts empty, so the tracks of an earlier
    visit do not come back (a session loads only when one is chosen; qian), unless
    ``is_open(session)`` says that genome is open already. Raises TrackError / OSError
    when it cannot be opened, and IndexCancelled when indexing is cancelled."""
    from editbrowser.backends import genome_tracks as gt

    path = Path(path).expanduser()
    if gt.is_session_path(path):        # .rvgb, or a session IGV saved (.xml)
        ref = session_reference(path)
        if ref is None:
            # an online session: its genome is opened from the web again (web_sessions)
            from editbrowser.widgets.web_open import reopen_session_genome

            ref = reopen_session_genome(path, parent)
        if ref is None:
            raise gt.TrackError(f"The reference of {path.name} cannot be found.")
        index_reference(ref, parent)
        return path, ref
    # gzipped FASTA (a bgzip or plain copy), GenBank (its FASTA + itself as a track)
    from editbrowser.widgets.genome_files import prepare_genome

    path, first_tracks = prepare_genome(path, parent)
    index_reference(path, parent)
    session = path.with_name(path.name + "_browser" + gt.SESSION_SUFFIX)
    if not (is_open is not None and session.is_file() and is_open(session)):
        gt.write_session(session, path, first_tracks)
    return session, path


def index_reference(path: Path, parent: QWidget | None = None) -> None:
    """Build ``<fasta>.fai`` when it is missing or older than the FASTA.

    An up-to-date index is read with no dialog. Building one shows the same progress
    window the browser uses for coverage. pysam is not used."""
    from editbrowser.backends import genome_tracks as gt

    path = Path(path)
    if gt.fai_is_current(path):
        gt.fasta_index(path)
        return
    if QApplication.instance() is None:
        gt.fasta_index(path)
        return
    _index_with_dialog(path, parent)


def _index_with_dialog(path: Path, parent: QWidget | None) -> None:
    from editbrowser.backends import genome_tracks as gt

    from editbrowser.widgets.dialogs import ProgressDialog

    dlg = ProgressDialog(parent, "Index reference", "Indexing the genome")
    dlg.set_file(Path(path).name)
    dlg.set_status("Reading the FASTA…")
    bar, pct, status, cancel_btn = dlg._bar, dlg._pct_lbl, dlg._chrom_lbl, dlg._cancel_btn
    cancel_btn.clicked.disconnect()

    class _Job(QThread):
        tick = Signal(int)
        failed = Signal(str)

        def __init__(self, fasta: Path) -> None:
            super().__init__()
            self.fasta = fasta
            self._cancel = False

        def run(self) -> None:
            try:
                def on_progress(done: int, total: int) -> None:
                    if self._cancel:
                        raise gt.IndexCancelled("Indexing cancelled.")
                    self.tick.emit(0 if total <= 0 else int(done * 1000 / total))

                gt.fasta_index(self.fasta, progress=on_progress,
                               cancel=lambda: self._cancel)
            except gt.IndexCancelled:
                self.failed.emit("")
            except (gt.TrackError, OSError, ValueError) as exc:
                self.failed.emit(str(exc))

    job = _Job(Path(path))
    loop = QEventLoop()
    outcome: dict[str, str | None] = {"error": None}

    def on_tick(value: int) -> None:
        bar.setValue(max(0, min(1000, value)))
        pct.setText(f"{value // 10}%")

    def on_failed(message: str) -> None:
        outcome["error"] = message
        loop.quit()

    def on_finished() -> None:
        loop.quit()

    def on_cancel() -> None:
        job._cancel = True
        cancel_btn.setEnabled(False)
        status.setText("Cancelling…")

    job.tick.connect(on_tick)
    job.failed.connect(on_failed)
    job.finished.connect(on_finished)
    cancel_btn.clicked.connect(on_cancel)
    dlg.show()
    QApplication.processEvents()
    job.start()
    loop.exec()
    job.wait()
    dlg.close()
    error = outcome["error"]
    if error is None and job._cancel:
        raise gt.IndexCancelled("Indexing cancelled.")
    if error == "":
        raise gt.IndexCancelled("Indexing cancelled.")
    if error:
        raise gt.TrackError(error)


def saved_layout() -> dict:
    """The tabs open when the window was last closed: ``{"sides": [[session, …], …],
    "current": [index per side], "active": side}`` (existing sessions only)."""
    raw = _settings().value(LAYOUT_KEY)
    try:
        data = json.loads(raw) if isinstance(raw, str) and raw else {}
    except ValueError:
        data = {}
    sides = []
    current = []
    for k, side in enumerate(data.get("sides", [])[:MAX_SIDES] if isinstance(data, dict)
                             else []):
        kept = [Path(p) for p in side if p and Path(p).is_file()
                and session_reference(Path(p)) is not None]
        if kept:
            sides.append(kept)
            cur = (data.get("current") or [0, 0])
            i = cur[k] if k < len(cur) and isinstance(cur[k], int) else 0
            current.append(max(0, min(i, len(kept) - 1)))
    active = data.get("active", 0) if isinstance(data, dict) else 0
    return {"sides": sides, "current": current,
            "active": active if isinstance(active, int) and 0 <= active < len(sides) else 0}


def _busy(panel: ContigViewPanel) -> bool:
    """A track loader, indexer or coverage job of the view still running."""
    for value in vars(panel).values():
        items = value if isinstance(value, (list, tuple)) else (value,)
        for item in items:
            if isinstance(item, QThread):
                try:
                    if item.isRunning():
                        return True
                except RuntimeError:        # already deleted
                    continue
    return False


class _GenomeTab:
    """One genome of the window. ``holder`` stays in the tab bar for the tab's whole
    life; the view inside it (``panel``) is made when the tab is first shown and
    dropped again when the tab is unloaded."""

    __slots__ = ("holder", "panel", "placeholder", "session", "reference", "loaded",
                 "hidden_since", "blank", "conns", "mirror", "start_at", "cell", "box",
                 "header", "sides", "owner", "grid", "front")

    def __init__(self, holder: QWidget, session: Path, reference: Path,
                 blank: bool = False) -> None:
        self.blank = blank        # the window started with no genome: the view, empty
        self.holder = holder
        self.panel: ContigViewPanel | None = None
        self.placeholder: QLabel | None = None
        self.session = Path(session)
        self.reference = Path(reference)
        self.loaded = False
        self.hidden_since: float | None = time.monotonic()
        self.conns: list = []     # the view's links to the window it is in
        # a second view of a genome open in another tab (a split side): it reads the
        # session but never writes it; ``start_at``: the tab whose place it shows first
        self.mirror = False
        self.start_at: _GenomeTab | None = None
        # the view's own place: ``cell`` holds a header (shown while the genome is
        # split) over ``box``, which holds the view. A genome tab's sides are more
        # views of the same genome (``sides``, each with ``owner`` = this tab) in a
        # grid in the tab's page (``grid``); ``front``: the side the menus act on
        # (qian 2026-12-16: sides inside the genome tab, up to 6)
        self.cell = QWidget(holder)
        lay = QVBoxLayout(self.cell)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        self.header = _SideHeader(self)
        self.header.hide()
        lay.addWidget(self.header)
        self.box = QWidget(self.cell)
        inner = QVBoxLayout(self.box)
        inner.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.box, 1)
        holder.layout().addWidget(self.cell)
        self.sides: list[_GenomeTab] = []
        self.owner: _GenomeTab | None = None
        self.grid: QSplitter | None = None
        self.front: _GenomeTab | None = None

    @property
    def asleep(self) -> bool:
        return self.panel is None


class _SideHeader(QWidget):
    """The thin line over each side of a split genome: its number and genome, the
    side the menus act on in the accent colour, and × on the sides added (the first
    side is the tab itself). A click makes it the side in use."""

    def __init__(self, view: _GenomeTab) -> None:
        super().__init__(view.cell)
        self.setObjectName("SideHeader")
        self.view = view
        self.active = False
        self.setFixedHeight(20)
        row = QHBoxLayout(self)
        row.setContentsMargins(8, 0, 2, 0)
        row.setSpacing(4)
        self.label = QLabel(self)
        row.addWidget(self.label, 1)
        self.close_btn = QToolButton(self)
        self.close_btn.setObjectName("SideClose")
        self.close_btn.setText("×")
        self.close_btn.setAutoRaise(True)
        self.close_btn.setFixedSize(18, 18)
        self.close_btn.setToolTip("Close this side")
        self.close_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.close_btn.clicked.connect(self._close)
        row.addWidget(self.close_btn)

    def set_text(self, k: int, name: str, active: bool, closable: bool) -> None:
        self.label.setText(f"Side {k} · {name}")
        self.label.setToolTip("The side the menus act on" if active else
                              "Click to make this the side the menus act on")
        self.close_btn.setVisible(closable)
        self.active = active
        pal = self.palette()
        col = self._accent() if active else pal.color(pal.ColorRole.PlaceholderText)
        f = self.label.font()
        f.setBold(active)
        self.label.setFont(f)
        self.label.setStyleSheet(f"color: {col.name()}; font-size: 11px;")
        self.update()

    def paintEvent(self, event) -> None:  # noqa: N802
        try:
            from PySide6.QtGui import QPainter

            pal = self.palette()
            p = QPainter(self)
            p.fillRect(self.rect(), pal.color(pal.ColorRole.Window))
            line = self._accent() if self.active else pal.color(pal.ColorRole.Mid)
            p.fillRect(0, self.height() - (2 if self.active else 1), self.width(),
                       2 if self.active else 1, line)
            p.end()
        except Exception:  # noqa: BLE001, S110 - a Qt handler must not raise
            pass

    def _accent(self) -> QColor:
        """The app's accent (the colour of the side panel tab in front)."""
        try:
            from editbrowser.ui.theme_mode import load_accent_color

            c = QColor(load_accent_color())
            if c.isValid():
                return c
        except Exception:  # noqa: BLE001, S110 - the palette's then
            pass
        return self.palette().color(self.palette().ColorRole.Highlight)

    def _win(self):
        w = self.window()
        return w if hasattr(w, "focus_view") else None

    def mousePressEvent(self, event) -> None:  # noqa: N802
        win = self._win()
        if win is not None:
            win.focus_view(self.view)
        super().mousePressEvent(event)

    def _close(self) -> None:
        win = self._win()
        if win is not None:
            win.close_side(self.view)


def _ask_three(win, title: str, text: str, first: tuple[str, str] | None,
               save: bool = True) -> str:
    """A question in the app's dialog look: ``first`` (text, answer) on the left,
    Cancel, then Save session as… (the default). Returns the answer, "save" or
    "cancel"."""
    from editbrowser.widgets.dialogs import Dialog

    d = Dialog(win, title)
    d.text(text)
    got = {"v": "cancel"}

    def pick(v: str) -> None:
        got["v"] = v
        d.accept()

    if first is not None:
        d.button(first[0], lambda: pick(first[1]), left=True, default=not save)
    d.button("Cancel", d.reject)
    if save:
        d.button("Save session as…", lambda: pick("save"), default=True)
    d.exec()
    return got["v"]


def ask_close_tab(win, name: str, can_save: bool = True) -> str:
    """Before a genome tab closes (qian 2026-12-16): "close", "save" or "cancel"."""
    if can_save:
        text = (f"Close {name}? To open this view again later (its tracks, place and "
                "bookmarks), save it as a session first.")
    else:
        text = f"Close {name}?"
    return _ask_three(win, "Close genome?" if can_save else "Close tabs?", text,
                      ("Close", "close"), save=can_save)


def ask_replace_view(win, name: str) -> str:
    """Before a session opens in place of a view that is not saved: "open", "save" or
    "cancel" (qian 2026-12-16)."""
    return _ask_three(
        win, "Save this view first?",
        f"The tracks and place of {name} are not saved as a session. Opening the other "
        "session here replaces them.", ("Open without saving", "open"))


# a genome tab on its way to another side or window (Chrome-like): the drop records
# where it goes, the window it comes from moves it once the drag is over
TAB_MIME = "application/x-editbrowser-tab"
_TAB_DRAG: dict = {}
_WINDOWS: list = []        # the browser windows open (a tab can go to any of them)


def browser_windows(exclude=None) -> list:
    """The browser windows open now (shown, not closing), oldest first."""
    try:
        from shiboken6 import isValid
    except ImportError:          # pragma: no cover
        def isValid(_w):  # noqa: N802
            return True
    keep = []
    for w in _WINDOWS:
        try:
            if isValid(w) and not w._closing:
                keep.append(w)
        except RuntimeError:
            continue
    _WINDOWS[:] = keep
    return [w for w in keep if w is not exclude and w.isVisible()]


def _all_windows() -> list:
    """Every browser window not closing (shown or not)."""
    browser_windows()                       # drops the closed ones
    return [w for w in _WINDOWS if not w._closing]


def _original_open(session: Path) -> bool:
    """The genome's own tab (not a second view of it) is open in some window."""
    return any(w._tab_of_session(session) is not None for w in _all_windows())


def _promote_a_mirror(session: Path) -> None:
    """A genome's own tab closed: a second view of it left open takes its place (it
    saves the session from now on)."""
    if _original_open(session):
        return
    for w in _all_windows():
        for t in w.genome_tabs():
            if t.mirror and t.session == Path(session):
                t.mirror = False
                if t.panel is not None:
                    t.panel.session_readonly = False
                w._label_tab(t)
                return


def _activate_a_window() -> None:
    """The browser window used last comes to the front (after another one closed)."""
    rest = browser_windows()
    if not rest:
        return
    try:
        w = rest[-1]
        w.raise_()
        w.activateWindow()
    except RuntimeError:
        pass


def _refresh_tab_rows() -> None:
    """Every window's tab row: shown while another window is open (Chrome-like, so
    a window with one genome has a tab to drag back or right-click)."""
    for w in browser_windows():
        try:
            w._update_tab_bars()
        except RuntimeError:
            pass


_FOLLOW: list = []         # the window following the pointer (a tab pulled out)


def _bar_under(pos, exclude=None):
    """(window, side, tab bar) whose tab row is under the global point ``pos``
    (a little above and below counts), not of window ``exclude``."""
    for w in reversed(browser_windows(exclude=exclude)):
        if not w.isVisible() or w.isMinimized():
            continue
        for pane in w._panes:
            bar = pane.tabBar()
            if not bar.isVisible():
                continue
            p = bar.mapFromGlobal(pos)
            if bar.rect().adjusted(0, -12, 0, 12).contains(p):
                return w, pane, bar
    return None


class _WindowFollow(QObject):
    """A window following the pointer while a tab is pulled about (Chrome): over
    another window's tab row a line shows where the tab goes; let go there and the
    tab joins that row (this window, then empty, closes)."""

    def __init__(self, win, tab) -> None:
        super().__init__(None)
        self.win = win
        self.tab = tab
        self.off = getattr(win, "_follow_offset", None) or win.tab_anchor()
        self.target = None
        self.timer = QTimer(self)
        self.timer.setInterval(8)
        self.timer.timeout.connect(self._tick)

    def start(self) -> None:
        _FOLLOW.append(self)
        QApplication.instance().installEventFilter(self)
        self.timer.start()

    def eventFilter(self, obj, event):  # noqa: N802
        from PySide6.QtCore import QEvent

        if event.type() == QEvent.Type.MouseButtonRelease:
            QTimer.singleShot(0, self.finish)
        return False

    def _alive(self) -> bool:
        try:
            from shiboken6 import isValid

            return isValid(self.win) and not self.win._closing
        except Exception:  # noqa: BLE001
            return False

    def _tick(self) -> None:
        from PySide6.QtGui import QCursor

        try:
            if not self._alive():
                self.finish()
                return
            if not QGuiApplication.mouseButtons() & Qt.MouseButton.LeftButton:
                self.finish()
                return
            self.move_to(QCursor.pos())
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            self.finish()

    def move_to(self, pos) -> None:
        self.win.move(pos - self.off)
        hit = _bar_under(pos, exclude=self.win)
        old = self.target
        if old is not None and (hit is None or hit[2] is not old[2]):
            old[2].drop_x = None
            old[2].update()
        self.target = hit
        if hit is not None:
            bar = hit[2]
            bar.drop_x = bar._insert_at(bar.mapFromGlobal(pos).x())[1]
            bar.update()
        self.win.setWindowOpacity(0.55 if hit is not None else 1.0)

    def finish(self, pos=None) -> None:
        from PySide6.QtGui import QCursor

        if self not in _FOLLOW:
            return
        _FOLLOW.remove(self)
        self.timer.stop()
        app = QApplication.instance()
        if app is not None:
            app.removeEventFilter(self)
        pos = QCursor.pos() if pos is None else pos
        hit = _bar_under(pos, exclude=self.win) if self._alive() else None
        if self.target is not None:
            self.target[2].drop_x = None
            self.target[2].update()
        if not self._alive():
            return
        self.win.setWindowOpacity(1.0)
        if hit is not None:
            w, pane, bar = hit
            index = bar._insert_at(bar.mapFromGlobal(pos).x())[0]
            w.adopt_tab(self.win, self.tab, pane, index)
        self.deleteLater()


class _GenomeTabBar(QTabBar):
    """Genome tabs with a small grey × on every tab (the same on every tab, never the
    platform's red one) and a + just after the last tab, both on the tabs' centre line
    (as a corner widget the + sat above the tabs at the window's far right)."""

    PLUS_W, PLUS_H = 22, 20
    MIN_TAB_W = 64          # narrowest a tab gets before the bar scrolls
    MAX_TAB_W = 260         # widest a tab gets: a longer name is shortened in the middle
    TAB_H = 28              # tab row height (Chrome-like, qian 2026-12-14; was 32, too tall)
    TOP_GAP = 5             # strip showing above the selected tab
    TOP_R = 8               # selected tab: radius of its top corners
    FOOT_R = 7              # and of the outward curves where it meets the bar below

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.lead = 0               # room kept before the first tab (window buttons)
        self._shifting = False
        self.active = True          # this side's tab in front is the one menus act on
        self._hover = -1            # tab under the mouse (a light rounded fill)
        self.setMouseTracking(True)
        self.setDrawBase(False)
        self.plus = QToolButton(self)
        self.plus.setObjectName("GenomeTabPlus")
        self.plus.setText("+")
        self.plus.setFixedSize(self.PLUS_W, self.PLUS_H)
        self.plus.setCursor(Qt.CursorShape.PointingHandCursor)
        self.plus.setToolTip("New tab")
        # Chrome-like dragging (qian 2026-12-16): the tab slides under the pointer and
        # the others move aside; pulled off the row it leaves for another window
        self._press = None      # (index, point) of a left press on a tab
        self._drag = None       # index of the tab sliding under the pointer
        self._drag_dx = 0       # how far it is drawn from its place
        self._grab_x = 0        # pointer x the slide is measured from
        self._offs: dict[int, float] = {}   # tabs making room: drawn this far off
        self._offs0: dict[int, float] = {}
        self._anim = None
        self.drop_x = None      # insert mark while a tab from elsewhere is over the bar
        self.setAcceptDrops(True)
        self._restyle()

    def _room(self) -> int:
        """Width the tabs may take: the side's width less the + after them."""
        host = self.parentWidget()
        w = host.width() if host is not None else self.width()
        return max(0, w - self.lead - self.PLUS_W - 14)

    def tabSizeHint(self, index: int):  # noqa: N802
        """Many tabs share the width (names shortened in the middle) so the + always
        fits after the last one; before, the tabs ran under the + and the scroll arrows."""
        hint = super().tabSizeHint(index)
        # Chrome-like tabs (qian 2026-12-14): room above for the selected tab's
        # rounded top and at the sides for its curved foot; the width is the name
        # (bold, as in front) + a small gap + the × (the style's own width left a
        # wide gap before the ×)
        hint.setHeight(self.TAB_H)
        hint.setWidth(self._own_width(index))
        # a long file name no longer makes a very wide tab (… in the middle, the full
        # name on the hover card)
        hint.setWidth(min(hint.width(), self.MAX_TAB_W))
        n = self.count()
        if n < 2:
            return hint
        natural = [min(self._own_width(i), self.MAX_TAB_W) for i in range(n)]
        room = self._room()
        if sum(natural) <= room:
            return hint
        # widest tabs give way first: one cap for all, small tabs keep their size
        cap = room // n
        small = [w_ for w_ in natural if w_ <= cap]
        rest = n - len(small)
        if rest:
            cap = max(cap, (room - sum(small)) // rest)
        hint.setWidth(max(self.MIN_TAB_W, min(hint.width(), cap)))
        return hint

    TEXT_PAD = 12           # tab body edge to the name
    CLOSE_GAP = 6           # name to the ×
    CLOSE_PAD = 6           # × to the tab body edge

    def _own_width(self, index: int) -> int:
        from PySide6.QtGui import QFontMetrics

        f = self.font()
        f.setWeight(f.Weight.DemiBold)
        w = QFontMetrics(f).horizontalAdvance(self.tabText(index))
        return 2 * self.FOOT_R + self.TEXT_PAD + w + self.CLOSE_GAP + 16 + self.CLOSE_PAD

    def _close_x(self, index: int) -> int:
        r = self._draw_rect(index)
        return r.right() + 1 - self.FOOT_R - self.CLOSE_PAD - 16

    def eventFilter(self, obj, event):  # noqa: N802
        from PySide6.QtCore import QEvent

        if isinstance(obj, QToolButton) and obj.objectName() == "GenomeTabClose":
            if event.type() == QEvent.Type.Move:
                # Qt puts the × where the style wants it on every layout: keep it a
                # small gap after the name instead (qian 2026-12-14)
                for i in range(self.count()):
                    if self.tabButton(i, QTabBar.ButtonPosition.RightSide) is obj:
                        x = self._close_x(i)
                        if obj.x() != x:
                            obj.move(x, obj.y())
                        break
            return False
        if obj is self.parentWidget() and event.type() == QEvent.Type.Resize:
            self.setIconSize(self.iconSize())    # lay the tabs out again for the width
        return super().eventFilter(obj, event)

    def _watch_host(self) -> None:
        host = self.parentWidget()
        if host is not None and getattr(self, "_host", None) is not host:
            self._host = host
            host.installEventFilter(self)

    # the bar keeps room for the + after the tabs
    def sizeHint(self):  # noqa: N802
        hint = super().sizeHint()
        hint.setWidth(hint.width() + self.PLUS_W + 10)
        return hint

    def minimumSizeHint(self):  # noqa: N802
        hint = super().minimumSizeHint()
        hint.setWidth(hint.width() + self.PLUS_W + 10)
        return hint

    def tabInserted(self, index: int) -> None:  # noqa: N802
        self._watch_host()
        super().tabInserted(index)
        btn = QToolButton(self)
        btn.setObjectName("GenomeTabClose")
        btn.setText("×")
        # Qt centres the button on the whole tab and moves it back there on every
        # layout, so the margins (top: the strip gap, right: the curved foot) put the
        # 16 px × on the tab body's centre line without moving it by hand (a moved ×
        # jumped back up when the window first showed, qian 2026-12-14)
        btn.setFixedSize(16, 16 + self.TOP_GAP)
        btn.installEventFilter(self)
        btn.setCursor(Qt.CursorShape.PointingHandCursor)
        btn.setToolTip("Close this genome")
        btn.setStyleSheet(self._close_qss())
        btn.clicked.connect(lambda _c=False, b=btn: self._close_clicked(b))
        self.setTabButton(index, QTabBar.ButtonPosition.RightSide, btn)
        self._place_plus()

    def tabRemoved(self, index: int) -> None:  # noqa: N802
        super().tabRemoved(index)
        self._place_plus()

    def tabLayoutChange(self) -> None:  # noqa: N802
        super().tabLayoutChange()
        self._place_plus()

    def set_lead(self, lead: int) -> None:
        """Keep ``lead`` px free before the first tab (the window buttons, with the tabs
        in the title bar). The tab widget puts its bar at the left edge on every layout
        (the macOS style ignores a left corner widget), so the bar moves itself."""
        if lead == self.lead:
            return
        old, self.lead = self.lead, lead
        g = self.geometry()
        g.setLeft(g.left() - old)
        self._apply_lead(g)
        self.setIconSize(self.iconSize())          # lay the tabs out for the new width

    def _apply_lead(self, g=None) -> None:
        if self._shifting:
            return
        g = self.geometry() if g is None else g
        host = self.parentWidget()
        if host is None:
            return
        want = max(g.left(), self.lead)
        right = min(g.right(), host.width() - 1)
        if want == self.x() and right == self.geometry().right():
            return
        self._shifting = True
        try:
            self.setGeometry(want, g.top(), max(1, right - want + 1), g.height())
        finally:
            self._shifting = False

    def moveEvent(self, event) -> None:  # noqa: N802
        super().moveEvent(event)
        if self.lead and self.x() < self.lead:
            self._apply_lead()

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        if self.lead and self.x() < self.lead:
            self._apply_lead()
        self._place_plus()

    def showEvent(self, event) -> None:  # noqa: N802
        self._watch_host()
        super().showEvent(event)
        self._place_plus()

    def changeEvent(self, event) -> None:  # noqa: N802
        from PySide6.QtCore import QEvent

        super().changeEvent(event)
        if event.type() in (QEvent.Type.PaletteChange, QEvent.Type.ApplicationPaletteChange):
            self._restyle()

    # ---------------------------------------------------------------- painting

    @staticmethod
    def colours() -> tuple[QColor, QColor]:
        """(strip, tab in front): the tab in front has the colour of the bar under it
        (the window colour); the strip has the colour of the normal macOS title bar,
        so one genome (system title bar) and several (tabs in it) look the same
        (qian 2026-12-14; was a blue-grey tint)."""
        pal = QApplication.palette()
        win = pal.color(pal.ColorRole.Window)
        dark = win.lightness() < 128
        strip = QColor("#2c2c2c" if dark else "#f6f6f5")
        if strip == win:                       # keep the tab in front visible
            strip = win.darker(106) if not dark else win.lighter(125)
        return strip, QColor(win)

    def _base_y(self) -> int:
        """Where the page under the tabs starts, in the bar's own coordinates. On
        macOS (document mode) the page reaches a pixel or two up under the bar, so the
        strip stops there, level with the strip the side paints left of the bar."""
        try:
            pane = self.parentWidget()
            page = pane.currentWidget() if isinstance(pane, QTabWidget) else None
            if page is not None and page.isVisible():
                y = page.mapTo(self.window(), page.rect().topLeft()).y() - \
                    self.mapTo(self.window(), self.rect().topLeft()).y()
                if 0 < y < self.height():
                    return int(y)
        except RuntimeError:
            pass
        return self.height()

    def _tab_shape(self, r):
        """The tab in front: rounded top corners, and at its foot two small curves
        that turn outwards into the bar below (Chrome's tab)."""
        from PySide6.QtCore import QRectF
        from PySide6.QtGui import QPainterPath

        R, F = float(self.TOP_R), float(self.FOOT_R)
        left, right = r.left() + F, r.right() + 1 - F
        top, bot = float(r.top() + self.TOP_GAP), float(self._base_y())
        path = QPainterPath()
        path.moveTo(left - F, bot)
        path.arcTo(QRectF(left - 2 * F, bot - 2 * F, 2 * F, 2 * F), 270, 90)
        path.lineTo(left, top + R)
        path.arcTo(QRectF(left, top, 2 * R, 2 * R), 180, -90)
        path.lineTo(right - R, top)
        path.arcTo(QRectF(right - 2 * R, top, 2 * R, 2 * R), 90, -90)
        path.lineTo(right, bot - F)
        path.arcTo(QRectF(right, bot - 2 * F, 2 * F, 2 * F), 180, 90)
        path.closeSubpath()
        return path

    def _paint_front(self, p, r, front: QColor, dark: bool) -> None:
        """The tab in front (and a dragged tab): its rounded shape joined to the bar."""
        from PySide6.QtCore import QRectF
        from PySide6.QtGui import QPen

        shape = self._tab_shape(r)
        p.fillPath(shape, front)
        # a faint edge: the strip is close to the tab's colour
        edge = QColor("#ffffff" if dark else "#000000")
        edge.setAlphaF(0.12 if dark else 0.10)
        p.strokePath(shape, QPen(edge, 1))
        p.fillRect(QRectF(r.left(), self._base_y() - 0.5, r.width(), 2), front)

    def paintEvent(self, event) -> None:  # noqa: N802
        """Drawn by hand: a tinted strip, the tab in front as a rounded shape of the
        bar's colour joined to the bar below, the others flat on the strip with a thin
        line between them, a light rounded fill on the one under the mouse."""
        from PySide6.QtCore import QRectF
        from PySide6.QtGui import QPainter
        from PySide6.QtWidgets import QStyle, QStyleOptionTab

        try:
            strip, front = self.colours()
            dark = front.lightness() < 128
            p = QPainter(self)
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            base = self._base_y()
            p.fillRect(0, 0, self.width(), base, strip)
            if base < self.height():          # the page below reaches up under the bar
                p.fillRect(0, base, self.width(), self.height() - base, front)
            cur = self.currentIndex()
            n = self.count()
            sep = QColor(front)
            sep.setAlphaF(0.0)
            line = QColor("#ffffff" if dark else "#000000")
            line.setAlphaF(0.16 if dark else 0.14)
            for i in self._paint_order():
                r = self._draw_rect(i)
                if not r.isValid() or r.right() < 0 or r.left() > self.width():
                    continue
                if i == self._drag:
                    continue                   # drawn last, whole, over the others
                if i == cur:
                    self._paint_front(p, r, front, dark)
                elif i == self._hover:
                    hov = QColor(front)
                    hov.setAlphaF(0.55)
                    p.setPen(Qt.PenStyle.NoPen)
                    p.setBrush(hov)
                    p.drawRoundedRect(QRectF(r.left() + self.FOOT_R, r.top() + self.TOP_GAP
                                             + 2, r.width() - 2 * self.FOOT_R,
                                             r.height() - self.TOP_GAP - 6), 7, 7)
                # a thin line after a tab, unless the one in front or under the mouse
                # is on either side of it
                if i < n - 1 and cur not in (i, i + 1) and self._hover not in (i, i + 1) \
                        and self._drag is None and not self._offs:
                    x = r.right() + 0.5
                    mid = r.top() + self.TOP_GAP + (r.height() - self.TOP_GAP) / 2
                    p.setPen(line)
                    p.drawLine(QRectF(x, mid - 8, 0, 16).topLeft(),
                               QRectF(x, mid - 8, 0, 16).bottomLeft())
            if self.drop_x is not None:
                # where a tab dragged in from elsewhere would go
                accent = self.palette().color(self.palette().ColorRole.Highlight)
                p.fillRect(QRectF(self.drop_x - 1, self.TOP_GAP + 3, 2,
                                  self.height() - self.TOP_GAP - 8), accent)
            p.setRenderHint(QPainter.RenderHint.Antialiasing, False)
            for i in self._paint_order():
                r = self._draw_rect(i)
                if not r.isValid():
                    continue
                if i == self._drag:
                    p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
                    self._paint_front(p, r, front, dark)
                    p.setRenderHint(QPainter.RenderHint.Antialiasing, False)
                opt = QStyleOptionTab()
                self.initStyleOption(opt, i)
                opt.rect = r.adjusted(self.FOOT_R, self.TOP_GAP, -self.FOOT_R, 0)
                f = self.font()
                f.setWeight(f.Weight.DemiBold if (i == cur and self.active)
                            else f.Weight.Normal)
                p.setFont(f)
                fm = p.fontMetrics()
                tr = self.style().subElementRect(QStyle.SubElement.SE_TabBarTabText,
                                                 opt, self)
                b = self.tabButton(i, QTabBar.ButtonPosition.RightSide)
                left = opt.rect.left() + self.TEXT_PAD
                right = (self._close_x(i) - self.CLOSE_GAP + 2) \
                    if b is not None and b.isVisible() else opt.rect.right() - 8
                text = fm.elidedText(self.tabText(i), Qt.TextElideMode.ElideMiddle,
                                     max(0, right - left))
                ink = self.palette().color(self.palette().ColorRole.WindowText)
                if i != cur:
                    ink.setAlphaF(0.78)
                p.setPen(ink)
                p.drawText(QRectF(left, opt.rect.top(), max(0, right - left),
                                  opt.rect.height()),
                           int(Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft),
                           text)
            p.end()
        except Exception:      # a paint handler must never raise (PySide 6 aborts)
            import traceback

            traceback.print_exc()

    def set_active(self, on: bool) -> None:
        if on != self.active:
            self.active = on
            self.update()

    # ------------------------------------------------- dragging (Chrome-like)

    DETACH_PX = 36          # pointer this far above or below the row: the tab leaves it
    SLIDE_MS = 150          # tabs making room slide this long

    def _draw_rect(self, i: int):
        """Where tab ``i`` is drawn: its place, moved by a slide in progress."""
        r = self.tabRect(i)
        if i == self._drag:
            return r.translated(int(self._drag_dx), 0)
        off = self._offs.get(i)
        return r.translated(int(round(off)), 0) if off else r

    def _paint_order(self) -> list[int]:
        """The sliding tab is drawn last, over its neighbours."""
        order = [i for i in range(self.count()) if i != self._drag]
        if self._drag is not None and 0 <= self._drag < self.count():
            order.append(self._drag)
        return order

    def _place_buttons(self) -> None:
        """Each × with its tab (also a sliding one)."""
        for i in range(self.count()):
            b = self.tabButton(i, QTabBar.ButtonPosition.RightSide)
            if b is not None:
                x = self._close_x(i)
                if b.x() != x:
                    b.move(x, b.y())
                if i == self._drag:
                    b.raise_()
                # a × the dragged tab passes over is hidden (it sits on top otherwise)
                under = self._drag is not None and i != self._drag and \
                    self._draw_rect(self._drag).adjusted(self.FOOT_R, 0, -self.FOOT_R, 0) \
                    .intersects(b.geometry())
                if b.isHidden() != under:
                    b.setVisible(not under)

    def _start_slide_back(self) -> None:
        """Animate every offset in ``_offs`` back to 0."""
        from PySide6.QtCore import QEasingCurve, QVariantAnimation

        if self._anim is not None:
            self._anim.stop()
        self._offs0 = dict(self._offs)
        if not self._offs0:
            return
        anim = QVariantAnimation(self)
        anim.setStartValue(0.0)
        anim.setEndValue(1.0)
        anim.setDuration(self.SLIDE_MS)
        anim.setEasingCurve(QEasingCurve.Type.OutCubic)

        def step(v):
            try:
                k = 1.0 - float(v)
                self._offs = {i: o * k for i, o in self._offs0.items()}
                self._place_buttons()
                self.update()
            except Exception:  # noqa: BLE001, S110 - a Qt handler must not raise
                pass

        def done():
            self._offs = {}
            self._offs0 = {}
            self._anim = None
            try:
                self._place_buttons()
                self.update()
            except Exception:  # noqa: BLE001, S110
                pass
        anim.valueChanged.connect(step)
        anim.finished.connect(done)
        self._anim = anim
        anim.start()

    def _slide(self, x: int) -> None:
        """The dragged tab follows the pointer along the row; past the middle of a
        neighbour the two change places and the neighbour slides over."""
        i = self._drag
        r = self.tabRect(i)
        last = self.tabRect(self.count() - 1)
        dx = max(-r.left(), min(x - self._grab_x, last.right() - r.right()))
        while True:
            j = None
            if dx > 0 and i + 1 < self.count() and \
                    r.right() + dx > self.tabRect(i + 1).center().x():
                j = i + 1
            elif dx < 0 and i > 0 and r.left() + dx < self.tabRect(i - 1).center().x():
                j = i - 1
            if j is None:
                break
            other_left = self.tabRect(j).left() + self._offs.get(j, 0)
            offs = [self._offs.get(k, 0.0) for k in range(self.count())]
            offs.insert(j, offs.pop(i))
            self.moveTab(i, j)            # the page moves with it (QTabWidget)
            self.setCurrentIndex(j)
            nr = self.tabRect(j)
            self._grab_x += nr.left() - r.left()
            offs[i] = other_left - self.tabRect(i).left()
            self._offs = {k: o for k, o in enumerate(offs) if o}
            i, r = j, nr
            self._drag = i
            dx = x - self._grab_x
            self._start_slide_back()
        self._drag_dx = max(-r.left(), min(dx, self.tabRect(self.count() - 1).right()
                                           - r.right()))
        self._place_buttons()
        self.update()

    def _leaving(self, pos) -> bool:
        return pos.y() < -self.DETACH_PX or pos.y() > self.height() + self.DETACH_PX

    def _end_slide(self) -> None:
        i = self._drag
        self._drag = None
        self._press = None
        if i is not None and self._drag_dx:
            self._offs[i] = self._offs.get(i, 0) + self._drag_dx
        self._drag_dx = 0
        self._start_slide_back()
        self._place_buttons()
        self.update()

    def mousePressEvent(self, event) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton:
            pos = event.position().toPoint()
            i = self.tabAt(pos)
            self._press = (i, pos) if i >= 0 else None
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:  # noqa: N802
        pos = event.position().toPoint()
        press = self._press
        if press is not None and event.buttons() & Qt.MouseButton.LeftButton:
            try:
                if self._drag is None and (pos - press[1]).manhattanLength() \
                        >= QApplication.startDragDistance() and press[0] < self.count():
                    self._drag = press[0]
                    self._grab_x = press[1].x()
                    if self._hover != -1:
                        self._hover = -1
                if self._drag is not None:
                    owner = self.window()
                    if self._leaving(pos) and hasattr(owner, "drag_tab_out") \
                            and owner.can_drag_out():
                        i = self._drag
                        self._drag_dx = 0
                        self._end_slide()
                        owner.drag_tab_out(self, i)
                        return
                    self._slide(pos.x())
                    return
            except Exception:  # noqa: BLE001 - a Qt handler must not raise
                import traceback

                traceback.print_exc()
                self._drag = None
        super().mouseMoveEvent(event)
        i = self.tabAt(pos)
        if i != self._hover:
            self._hover = i
            self.update()

    def mouseReleaseEvent(self, event) -> None:  # noqa: N802
        if self._drag is not None:
            self._end_slide()
            return
        self._press = None
        super().mouseReleaseEvent(event)

    # a tab dragged in from another side or window
    def _insert_at(self, x: float) -> tuple[int, float]:
        """(index, mark x) where a tab dropped at ``x`` goes."""
        n = self.count()
        for i in range(n):
            r = self.tabRect(i)
            if x < r.center().x():
                return i, r.left() + self.FOOT_R / 2
        if n:
            return n, self.tabRect(n - 1).right() - self.FOOT_R / 2
        return 0, 4.0

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        if event.mimeData().hasFormat(TAB_MIME):
            event.acceptProposedAction()
            self.dragMoveEvent(event)
        else:
            super().dragEnterEvent(event)

    def dragMoveEvent(self, event) -> None:  # noqa: N802
        if event.mimeData().hasFormat(TAB_MIME):
            event.acceptProposedAction()
            self.drop_x = self._insert_at(event.position().x())[1]
            self.update()
        else:
            super().dragMoveEvent(event)

    def dragLeaveEvent(self, event) -> None:  # noqa: N802
        self.drop_x = None
        self.update()
        super().dragLeaveEvent(event)

    def dropEvent(self, event) -> None:  # noqa: N802
        self.drop_x = None
        self.update()
        if not event.mimeData().hasFormat(TAB_MIME) or not _TAB_DRAG:
            super().dropEvent(event)
            return
        event.acceptProposedAction()
        _TAB_DRAG["target"] = (self.window(), self.parentWidget(),
                               self._insert_at(event.position().x())[0])

    def leaveEvent(self, event) -> None:  # noqa: N802
        super().leaveEvent(event)
        if self._hover != -1:
            self._hover = -1
            self.update()

    def _close_clicked(self, btn) -> None:
        for i in range(self.count()):
            if self.tabButton(i, QTabBar.ButtonPosition.RightSide) is btn:
                self.tabCloseRequested.emit(i)
                return

    def _place_plus(self) -> None:
        """Just after the last tab, centred on the tab row (inside the bar)."""
        h = self.PLUS_H
        if self.count():
            r = self.tabRect(self.count() - 1)
            # just past the tab body (its foot curve is inside the rect): the gap
            # to the last tab was too large (qian 2026-12-16)
            x, cy = r.right() + 1 - self.FOOT_R + 2, r.center().y() + self.TOP_GAP // 2
            if x + self.PLUS_W > self.width():
                # still more tabs than fit (the bar scrolls): the + stays at the right
                # end of the row rather than past it
                cy = self.tabRect(0).center().y()
        else:
            x, cy = 4, (self.height() - 1) // 2
        x = max(0, min(x, self.width() - self.PLUS_W - 2))
        self.plus.move(x, cy - (h - 1) // 2)
        self.plus.raise_()

    @staticmethod
    def _close_qss() -> str:
        pal = QApplication.palette()
        win = pal.color(pal.ColorRole.Window)
        dark = win.lightness() < 128
        grey = "#9aa0a6" if dark else "#8a9099"
        hover_bg = win.lighter(150).name() if dark else win.darker(112).name()
        return (f"QToolButton#GenomeTabClose {{ border: none; border-radius: 8px;"
                f" margin: {_GenomeTabBar.TOP_GAP}px 0px 0px 0px;"
                f" background: transparent; color: {grey}; font-size: 13px;"
                f" padding: 0px 0px 1px 0px; }}"
                f"QToolButton#GenomeTabClose:hover {{ background: {hover_bg};"
                f" color: palette(button-text); }}")

    def _restyle(self) -> None:
        # a plain + (no fill, no edge); the light rounded button shows on hover (qian)
        pal = QApplication.palette()
        win = pal.color(pal.ColorRole.Window)
        dark = win.lightness() < 128
        hover_bg = win.lighter(150).name() if dark else win.darker(110).name()
        edge = win.lighter(180).name() if dark else win.darker(125).name()
        self.plus.setStyleSheet(
            "QToolButton#GenomeTabPlus { border: 1px solid transparent; border-radius: 5px;"
            " background: transparent; color: palette(button-text); font-size: 16px;"
            " padding: 0px 0px 2px 0px; }"
            f"QToolButton#GenomeTabPlus:hover {{ background: {hover_bg};"
            f" border-color: {edge}; }}"
            f"QToolButton#GenomeTabPlus:pressed {{ background: {edge}; }}")
        qss = self._close_qss()
        for i in range(self.count()):
            b = self.tabButton(i, QTabBar.ButtonPosition.RightSide)
            if b is not None and b.objectName() == "GenomeTabClose":
                b.setStyleSheet(qss)


class _GenomeTabsPane(QTabWidget):
    """One side's genome tabs; tells the window when tabs come and go (the tab bar
    shows only with more than one genome)."""

    def __init__(self, on_count_changed, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setTabBar(_GenomeTabBar(self))
        self._on_count_changed = on_count_changed

    def paintEvent(self, event) -> None:  # noqa: N802
        """The tab strip's tint runs the full width of the side, also left of the
        bar (under the window buttons when the tabs are in the title bar)."""
        super().paintEvent(event)
        bar = self.tabBar()
        if bar.isVisible() and hasattr(bar, "colours"):
            from PySide6.QtGui import QPainter

            p = QPainter(self)
            page = self.currentWidget()
            bottom = bar.geometry().bottom() + 1
            if page is not None and page.isVisible():
                # stop where the page starts (it can reach up under the bar on macOS),
                # the same line as the bar's own strip
                bottom = min(bottom, page.mapTo(self, page.rect().topLeft()).y())
            p.fillRect(0, 0, self.width(), bottom, bar.colours()[0])
            p.end()

    def tabInserted(self, index: int) -> None:  # noqa: N802
        super().tabInserted(index)
        self._on_count_changed()

    def tabRemoved(self, index: int) -> None:  # noqa: N802
        super().tabRemoved(index)
        self._on_count_changed()


class GenomeBrowserWindow(QMainWindow):
    # another genome: a session file or FASTA to open (a new tab), or None to pick one
    genomeRequested = Signal(object)
    openRequested = Signal(object)     # a result file to open (report, consensus…)
    fileWritten = Signal(object)       # a file written from one of the views

    def __init__(self, session: Path | None, reference: Path | None,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("GenomeBrowserWindow")
        self._tabs: dict[int, _GenomeTab] = {}     # id(holder) → tab
        self._panes: list[QTabWidget] = []        # one per side (1 or 2)
        self._active = 0                           # the side the menus act on
        self._closing = False
        self._linking = False
        self._title_tabs = False                   # tabs drawn up in the title bar (macOS)
        self.synteny = None                        # PAF link of the two sides (synteny_view)
        _WINDOWS.append(self)

        # the genome drop-down (the breadcrumb chip of every tab, and File)
        self.genome_menu = QMenu(self)
        self.genome_menu.aboutToShow.connect(self._fill_genome_menu)
        # kept for callers of the old Genome ▾ button; the breadcrumb chip replaced it
        self.genome_btn = QToolButton(self)
        self.genome_btn.setText("Genome ▾")
        self.genome_btn.setVisible(False)

        self.splitter = QSplitter(Qt.Orientation.Horizontal, self)
        self.splitter.setObjectName("GenomeSides")
        self.splitter.setChildrenCollapsible(False)
        self.setCentralWidget(self.splitter)
        self._add_pane()
        QApplication.instance().focusChanged.connect(self._on_focus_changed)

        if session is None or reference is None:
            self.add_blank()           # no genome yet: the browser, empty (qian)
        else:
            self.add_genome(session, reference, activate=True)
        self.setAcceptDrops(True)      # drop a FASTA or a session to open it

        # the menu bar is the complete index of the commands, in the macOS order
        # (File, Edit, View, the app's own menus, Help); each side panel tab has a
        # menu of the same name: Browse (File, Tracks), Bookmarks, Display (View ›
        # Display), Find (Edit), Curate, Team (qian 2026-12-13, plan "Menus and side
        # panel"; no Window menu)
        from editbrowser.widgets import menu_bar

        self._make_view_actions()
        self.menu_actions = menu_bar.make_actions(self)
        self.file_menu = self.menuBar().addMenu("&File")
        self.file_menu.aboutToShow.connect(self._fill_file_menu)
        self._fill_file_menu()
        self.edit_menu = self.menuBar().addMenu("&Edit")
        self.edit_menu.aboutToShow.connect(self._fill_edit_menu)
        menu_bar.fill_edit_menu(self, self.edit_menu)
        # View: the side panel, zoom, Display, Appearance and the two sides
        self.view_menu = self.menuBar().addMenu("&View")
        self.view_menu.aboutToShow.connect(self._fill_view_menu)
        self._fill_view_menu()
        self.tracks_menu = self.menuBar().addMenu("&Tracks")
        self.tracks_menu.aboutToShow.connect(self._fill_tracks_menu)
        self._fill_tracks_menu()
        # Bookmarks: add one, import / export BED, then the bookmarks to go to
        self.bookmarks_menu = self.menuBar().addMenu("&Bookmarks")
        self.bookmarks_menu.aboutToShow.connect(self._fill_bookmarks_menu)
        self._fill_bookmarks_menu()
        # Curate: the gene's status and stepping, the edits, saving (the Curate tab)
        self.curation_menu = self.menuBar().addMenu("C&urate")
        self.curation_menu.aboutToShow.connect(
            lambda: self.panel.genes.fill_menu(self.curation_menu))
        self.panel.genes.fill_menu(self.curation_menu)
        self.genes_menu = self.curation_menu
        # Team: the twin of the Team tab, Sync first
        self.team_menu = self.menuBar().addMenu("Tea&m")
        self.team_menu.aboutToShow.connect(lambda: menu_bar.fill_team_menu(self, self.team_menu))
        menu_bar.fill_team_menu(self, self.team_menu)
        self.tools_menu = self.menuBar().addMenu("&Tools")
        self._fill_tools_menu()
        # Help: the manual, every shortcut, what each colour and symbol means (qian)
        self.help_menu = self.menuBar().addMenu("&Help")
        self._fill_help_menu()

        # unload tabs that have been out of view for a while
        self._unload_timer = QTimer(self)
        self._unload_timer.setInterval(_UNLOAD_CHECK_MS)
        self._unload_timer.timeout.connect(self.unload_idle_tabs)
        self._unload_timer.start()

        geometry = QSettings().value(_GEOMETRY_KEY)
        if geometry is None or not self.restoreGeometry(geometry):
            screen = QGuiApplication.primaryScreen()
            area = screen.availableGeometry() if screen is not None else None
            if area is not None:
                self.resize(int(area.width() * 0.85), int(area.height() * 0.85))
                self.move(area.center() - self.rect().center())
            else:
                self.resize(1400, 900)

    # ------------------------------------------------------------------- sides

    def _add_pane(self) -> QTabWidget:
        if self.synteny is not None:
            self.remove_synteny()        # ribbons join two sides only
        pane = _GenomeTabsPane(self._update_tab_bars, self.splitter)
        pane.setObjectName("GenomeTabs")
        pane.setDocumentMode(True)
        pane.setTabsClosable(False)     # the bar puts its own grey × on each tab
        pane.setMovable(False)          # the bar drags its tabs itself (Chrome-like)
        pane.setElideMode(Qt.TextElideMode.ElideMiddle)
        pane.currentChanged.connect(lambda _i, p=pane: self._on_tab_changed(p))
        pane.tabBarClicked.connect(lambda _i, p=pane: self._set_active(p))
        bar = pane.tabBar()
        bar.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        bar.customContextMenuRequested.connect(lambda pos, p=pane: self._tab_menu(p, pos))
        bar.plus.clicked.connect(lambda _c=False, p=pane: self._new_tab_in(p))
        # the bar's own ×: QTabWidget passes tabCloseRequested on only when it is
        # tabsClosable itself, which it is not (so the × did nothing)
        bar.tabCloseRequested.connect(lambda i, p=pane: self.close_tab(i, p))
        bar.installEventFilter(self)      # the empty bar moves the window (title bar tabs)
        pane.installEventFilter(self)     # and the strip under the window buttons
        self.splitter.addWidget(pane)
        self._panes.append(pane)
        self._arrange()
        self._even_sides()
        QTimer.singleShot(0, self, self._even_sides)     # once the new side is laid out
        self._style_panes()
        self._update_tab_bars()
        return pane

    def _update_tab_bars(self) -> None:
        """One genome open: no tab bar (nothing to switch to or tell apart); two
        genomes bring it back with its + button. One tab row: the genome shown below
        the synteny ribbons has none."""
        panes = getattr(self, "_panes", [])
        show = bool(panes) and panes[0].count() > 1 or bool(browser_windows(exclude=self))
        for k, p in enumerate(panes):
            on = show and k == 0
            p.tabBar().setVisible(on)
            plus = self._new_tab_button(p)
            if plus is not None:
                plus.setVisible(on)
        if panes:
            self._apply_title_tabs(show)

    # ------------------------------------------------------ tabs in the title bar

    TRAFFIC_LIGHTS_W = 78      # room left of the first tab for the close / min / zoom buttons

    @staticmethod
    def _title_tabs_supported() -> bool:
        import platform

        # the real macOS windows only (not the offscreen platform the tests use)
        return platform.system() == "Darwin" and QGuiApplication.platformName() == "cocoa"

    def _apply_title_tabs(self, on: bool) -> None:
        """macOS, with more than one genome (or two sides): the tabs go up into the
        title bar, right after the window buttons (as in Safari); the window title is
        hidden and the empty part of the tab row moves the window. With one genome the
        window has its normal title bar. Full screen changes nothing (no flash of tabs
        under the window buttons on the way out)."""
        if not self._title_tabs_supported():
            return
        handle = self.windowHandle()
        if handle is None:              # not shown yet: showEvent applies it
            return
        # full screen keeps it as it is (window buttons' room included): switching on
        # the way out of full screen came a moment late, the tabs showing under them
        on = bool(on)
        if on != self._title_tabs:
            self._title_tabs = on
            # the content may go under the title bar (not kept below it)
            self.setAttribute(Qt.WidgetAttribute.WA_ContentsMarginsRespectsSafeArea, not on)
            import warnings

            # the client area, once under the title bar, stays there: with one genome
            # again the content is only kept below the title bar (safe area above).
            # Taking the hint back left macOS's content view the old size while Qt
            # laid the window out 28 px shorter: with the GPU view's native child
            # windows a second, dead scroll bar showed under the real one after a
            # tab was closed (qian 2026-12-22)
            if on:
                with warnings.catch_warnings():  # shares its value with a deprecated name
                    warnings.simplefilter("ignore", DeprecationWarning)
                    handle.setFlag(Qt.WindowType.ExpandedClientAreaHint, True)
            handle.setFlag(Qt.WindowType.NoTitleBarBackgroundHint, on)
            from editbrowser.ui.platform import set_title_text_hidden

            set_title_text_hidden(self, on)
        self._place_title_lead()

    def _place_title_lead(self) -> None:
        """Room for the window buttons before the first tab of the left side only."""
        for k, pane in enumerate(self._panes):
            bar = pane.tabBar()
            if isinstance(bar, _GenomeTabBar):
                bar.set_lead(self.TRAFFIC_LIGHTS_W if self._title_tabs and k == 0 else 0)

    def _is_drag_area(self, obj, pos) -> bool:
        if self.splitter.orientation() == Qt.Orientation.Vertical and self.split:
            pane = obj if obj in self._panes else self._pane_of(obj)
            top = [self._panes[0]] if self.synteny is not None else self.side_rows()[0]
            if pane is not None and pane not in top:
                return False       # a side below: its tab row is not the title bar
        if obj in self._panes:
            # the free strip left of the first tab, under the window buttons
            bar = obj.tabBar()
            return bar.isVisible() and pos.y() <= bar.geometry().bottom()
        if isinstance(obj, _GenomeTabBar):
            if obj.tabAt(pos) >= 0 or obj.plus.geometry().contains(pos):
                return False
            return True
        return False

    def eventFilter(self, obj, event):  # noqa: N802
        from PySide6.QtCore import QEvent

        if self._title_tabs and event.type() in (
                QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonDblClick):
            if (event.button() == Qt.MouseButton.LeftButton
                    and self._is_drag_area(obj, event.position().toPoint())):
                if event.type() == QEvent.Type.MouseButtonDblClick:
                    # as a title bar: a double click zooms the window (or back)
                    self.showNormal() if self.isMaximized() else self.showMaximized()
                else:
                    handle = self.windowHandle()
                    if handle is not None:
                        handle.startSystemMove()
                return True
        return super().eventFilter(obj, event)

    def event(self, e) -> bool:  # noqa: D401
        from PySide6.QtCore import QEvent

        if e.type() == QEvent.Type.WindowActivate and self in _WINDOWS:
            _WINDOWS.remove(self)              # used last: listed last
            _WINDOWS.append(self)
        return super().event(e)

    def showEvent(self, event) -> None:  # noqa: N802
        # before the first paint (the native window exists by now), so the tabs never
        # show for a moment under the window buttons
        if self._panes:
            self._update_tab_bars()
        super().showEvent(event)
        QTimer.singleShot(0, _refresh_tab_rows)      # the others show their tab rows
        self._tidy_edit_menu_soon()

    def _fill_edit_menu(self) -> None:
        from editbrowser.widgets import menu_bar

        menu_bar.fill_edit_menu(self, self.edit_menu)
        self._tidy_edit_menu_soon()

    def _tidy_edit_menu_soon(self) -> None:
        """macOS adds AutoFill, Start Dictation and Emoji & Symbols to any Edit menu;
        qian does not want them (2026-12-14). Taken out now and once more after
        AppKit has finished launching and has put in its own items."""
        from editbrowser.ui import platform as _plat

        if QGuiApplication.platformName() != "cocoa":
            return
        _plat.tidy_edit_menu("Edit")
        for ms in (0, 400, 1500):
            QTimer.singleShot(ms, lambda: _plat.tidy_edit_menu("Edit"))

    @staticmethod
    def _new_tab_button(pane: QTabWidget) -> QToolButton | None:
        """The + after the side's last tab."""
        return getattr(pane.tabBar(), "plus", None)

    def side_rows(self) -> list[list[_GenomeTab]]:
        """The sides of the genome in front in rows: up to three side by side, four as
        2 x 2, five and six in two rows of three (tracks need width more than height:
        a side is never narrower than a third of the window)."""
        main = self._main(self._tab())
        views = [main, *main.sides] if main is not None else []
        n = len(views)
        if n <= 3:
            return [views]
        top = (n + 1) // 2
        return [views[:top], views[top:]]

    def _arrange(self) -> None:
        """The window's own sides: one, or two one above the other with the synteny
        ribbons (a genome's sides are in its tab, see _arrange_tab)."""
        self._place_title_lead()

    def _even_sides(self) -> None:
        from editbrowser.widgets.synteny_view import even_sides

        if even_sides(self):          # synteny: one above the other, ribbons between
            return
        sp = self.splitter
        n = len(self._panes)
        width = max(sp.width(), 2 * n)
        sp.setSizes([width // n] * n)

    def _remove_pane(self, pane: QTabWidget) -> None:
        """An empty side goes; the other one fills the window."""
        if pane not in self._panes or len(self._panes) == 1:
            return
        self.remove_synteny()
        self._panes.remove(pane)
        pane.hide()
        pane.setParent(None)
        pane.deleteLater()
        self._active = 0
        self._arrange()
        self._even_sides()
        self._style_panes()
        self._update_tab_bars()
        self._after_switch()

    @property
    def split(self) -> bool:
        """The genome in front shows more than one side (or synteny shows two)."""
        if len(self._panes) > 1:
            return True
        main = self._main(self._tab())
        return main is not None and bool(main.sides)

    def _pane_of(self, widget: QWidget | None) -> QTabWidget | None:
        while widget is not None:
            if widget in self._panes:
                return widget
            widget = widget.parentWidget()
        return None

    def _on_focus_changed(self, _old, new) -> None:
        pane = self._pane_of(new)
        if pane is not None:
            self._set_active(pane)
        view = self._view_at(new) if new is not None else None
        if view is not None:
            self.focus_view(view, focus=False)

    def focus_view(self, view: _GenomeTab, focus: bool = True) -> None:
        """Make ``view`` (a side of the genome in front) the one the menus act on."""
        main = self._main(view)
        if main is None:
            return
        was = main.front if main.front is not None else main
        main.front = view
        if was is not view:
            self._style_sides(main)
            self._after_switch()
        if focus and view.panel is not None:
            try:
                view.panel.canvas.setFocus()
            except RuntimeError:
                pass

    @staticmethod
    def _main(tab: _GenomeTab | None) -> _GenomeTab | None:
        """The genome tab a view belongs to (itself, or the tab of a side)."""
        return tab.owner if tab is not None and tab.owner is not None else tab

    def _all_views(self) -> list[_GenomeTab]:
        """Every view of this window: the genome tabs and their sides."""
        out = []
        for t in list(self._tabs.values()):
            out.append(t)
            out.extend(t.sides)
        return out

    def _view_of(self, holder: QWidget) -> _GenomeTab | None:
        t = self._tabs.get(id(holder))
        if t is not None:
            return t
        return next((v for v in self._all_views() if v.holder is holder), None)

    def _view_at(self, widget: QWidget | None) -> _GenomeTab | None:
        """The view (tab or side) a widget is in."""
        cells = {id(v.cell): v for v in self._all_views()}
        while widget is not None:
            v = cells.get(id(widget))
            if v is not None:
                return v
            widget = widget.parentWidget()
        return None

    def _set_active(self, pane: QTabWidget) -> None:
        if pane not in self._panes:
            return
        k = self._panes.index(pane)
        if k != self._active:
            self._active = k
            self._style_panes()
            self._after_switch()

    def _style_panes(self) -> None:
        """With two sides, only the side the menus act on keeps the accent line under
        its tab in front; the other side's tabs are plain."""
        for k, pane in enumerate(self._panes):
            bar = pane.tabBar()
            if hasattr(bar, "set_active"):     # the tab bar draws itself (Chrome-like)
                bar.set_active(not (self.split and k != self._active))
            else:
                bar.setStyleSheet("")

    @property
    def active_pane(self) -> QTabWidget:
        return self._panes[min(self._active, len(self._panes) - 1)]

    def _new_tab_in(self, pane: QTabWidget) -> None:
        """The + of a side: a blank tab there, as the window shows when the app starts
        with nothing to open (qian 2026-12-10; was the Open genome window). If a blank
        tab is already open it is shown instead (one blank tab at most)."""
        self._set_active(pane)
        self.add_blank(pane)

    # -------------------------------------------------------------------- tabs

    def _tab(self, index: int | None = None, pane: QTabWidget | None = None) -> _GenomeTab | None:
        """Tab ``index`` of ``pane``; with no index, the view the menus act on: the
        side in use of the tab in front."""
        pane = pane or self.active_pane
        w = pane.currentWidget() if index is None else pane.widget(index)
        t = self._tabs.get(id(w)) if w is not None else None
        if t is not None and index is None and t.front is not None and t.front in t.sides:
            return t.front
        return t

    def _tab_place(self, tab: _GenomeTab) -> tuple[QTabWidget, int] | tuple[None, int]:
        for pane in self._panes:
            i = pane.indexOf(tab.holder)
            if i >= 0:
                return pane, i
        return None, -1

    def genome_tabs(self, pane: QTabWidget | None = None) -> list[_GenomeTab]:
        """The genomes of this window in tab order (left side first)."""
        out = []
        for p in ([pane] if pane is not None else self._panes):
            for i in range(p.count()):
                t = self._tab(i, p)
                if t is not None:
                    out.append(t)
        return out

    def _visible_tabs(self) -> list[_GenomeTab]:
        """The views on screen: the tab in front of each window side, and its sides."""
        out = []
        for p in self._panes:
            w = p.currentWidget()
            t = self._tabs.get(id(w)) if w is not None else None
            if t is not None:
                out.append(t)
                out.extend(t.sides)
        return out

    @property
    def tab_widget(self) -> QTabWidget:
        """The tabs of the side in use (the left one when the window is not split)."""
        return self.active_pane

    @property
    def panel(self) -> ContigViewPanel:
        """The view of the genome in front (on the side in use)."""
        tab = self._tab()
        if tab.panel is None:
            self._make_panel(tab)
        return tab.panel

    @property
    def session(self) -> Path:
        return self._tab().session

    @session.setter
    def session(self, value: Path) -> None:
        self._tab().session = Path(value)

    @property
    def reference(self) -> Path:
        return self._tab().reference

    def index_of_session(self, session: Path) -> int:
        """Index among :meth:`genome_tabs` of the tab with ``session``, or -1."""
        session = Path(session)
        for i, t in enumerate(self.genome_tabs()):
            if t.session == session and not t.mirror:
                return i
        return -1

    def _tab_of_session(self, session: Path) -> _GenomeTab | None:
        """The tab of ``session`` (its own tab, not a second view of it)."""
        session = Path(session)
        for t in self.genome_tabs():
            if t.session == session and not t.mirror:
                return t
        return None

    def activate(self, tab: _GenomeTab) -> None:
        main = self._main(tab)
        pane, i = self._tab_place(main)
        if pane is not None:
            pane.setCurrentIndex(i)
            self._set_active(pane)
            if tab is not main:
                self.focus_view(tab, focus=False)

    def add_genome(self, session: Path, reference: Path, *, activate: bool = True,
                   pane: QTabWidget | None = None, index: int = -1) -> _GenomeTab:
        """Open a genome in a tab of its own (or bring its tab forward). The view is
        made and loaded when the tab is first shown."""
        tab = self._tab_of_session(session)
        if tab is not None:
            if activate:
                self.activate(tab)
            return tab
        pane = pane or self.active_pane
        if index < 0:
            # a blank tab (Sessions > New) on this side: the genome takes its place
            for t in self._tabs.values():
                if t.blank and pane.indexOf(t.holder) >= 0:
                    index = pane.indexOf(t.holder)
                    break
        # first, so the tab bar never shows two tabs for a moment (title bar on macOS)
        self._drop_blank()
        holder = QWidget(pane)
        box = QVBoxLayout(holder)
        box.setContentsMargins(0, 0, 0, 0)
        tab = _GenomeTab(holder, Path(session), Path(reference))
        self._tabs[id(holder)] = tab
        self._show_placeholder(tab)
        index = pane.insertTab(index, holder, tab.reference.name)
        self._label_tab(tab)
        if activate:
            pane.setCurrentIndex(index)
            self._set_active(pane)
        return tab

    def add_blank(self, pane: QTabWidget | None = None) -> _GenomeTab:
        """A tab with no genome yet: the browser's view (rail, toolbar, menus) with no
        tracks and a hint; the next genome opened takes its place. Used when the window
        starts with nothing to open and by Sessions > New (qian 2026-11-25: no genome
        picker there; the genome is chosen in the tab). One blank tab at most."""
        for t in self._tabs.values():
            if t.blank:
                self.activate(t)
                return t
        pane = pane or self.active_pane
        holder = QWidget(pane)
        box = QVBoxLayout(holder)
        box.setContentsMargins(0, 0, 0, 0)
        tab = _GenomeTab(holder, Path(), Path(), blank=True)
        self._tabs[id(holder)] = tab
        pane.insertTab(-1, holder, "No genome")
        pane.setCurrentWidget(holder)
        self._set_active(pane)
        self._make_panel(tab)
        tab.loaded = True
        return tab

    def _drop_blank(self) -> None:
        for t in list(self._tabs.values()):
            if t.blank:
                pane, i = self._tab_place(t)
                self._drop_panel(t)
                if pane is not None:
                    pane.removeTab(i)
                self._tabs.pop(id(t.holder), None)
                t.holder.hide()
                t.holder.deleteLater()

    @property
    def blank(self) -> bool:
        """No genome open yet."""
        tab = self._tab()
        return tab is not None and tab.blank

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        md = event.mimeData()
        if md.hasFormat(TAB_MIME):
            # a tab from another window may be dropped anywhere on this one (its tab
            # row is hidden with one genome); on its own window it makes a new one
            if _TAB_DRAG and _TAB_DRAG.get("win") is not self:
                event.acceptProposedAction()
            return
        if md.hasUrls() and any(u.isLocalFile() for u in md.urls()):
            event.acceptProposedAction()

    def dropEvent(self, event) -> None:  # noqa: N802
        if event.mimeData().hasFormat(TAB_MIME):
            if _TAB_DRAG and _TAB_DRAG.get("win") is not self:
                event.acceptProposedAction()
                _TAB_DRAG["target"] = (self, self.active_pane, -1)
            return
        for url in event.mimeData().urls():
            if url.isLocalFile():
                event.acceptProposedAction()
                path = Path(url.toLocalFile())
                QTimer.singleShot(0, self, lambda p=path: self.genomeRequested.emit(p))
                return

    def _label_tab(self, tab: _GenomeTab) -> None:
        if tab.owner is not None:
            self._style_sides(tab.owner)
            return
        if tab.sides:
            self._style_sides(tab)
        pane, i = self._tab_place(tab)
        if pane is None:
            return
        if tab.blank:
            pane.setTabText(i, "No genome")
            pane.setTabToolTip(i, "")
            return
        pane.setTabText(i, _shown_name(tab.reference))
        tip = str(tab.reference)
        if tab.mirror:
            tip += "\nA second view of this genome: its own place and zoom, the same " \
                   "gene edits (tracks and place are not saved to the session)"
        if not is_working_session(tab.session):
            tip += f"\nsession: {tab.session.name}"
        if tab.asleep and tab.hidden_since is not None:
            tip += "\n(unloaded to free memory — loads again when shown)"
        pane.setTabToolTip(i, tip)
        grey = self.palette().color(self.palette().ColorRole.PlaceholderText)
        pane.tabBar().setTabTextColor(i, grey if tab.asleep else QColor())

    def _show_placeholder(self, tab: _GenomeTab) -> None:
        if tab.placeholder is None:
            tab.placeholder = QLabel(f"{tab.reference.name}\n\nLoading…", tab.box)
            tab.placeholder.setAlignment(Qt.AlignmentFlag.AlignCenter)
            tab.placeholder.setEnabled(False)
            tab.box.layout().addWidget(tab.placeholder)
        tab.placeholder.show()

    def _wire_panel(self, tab: _GenomeTab) -> None:
        """Link a tab's view to this window (a tab dragged to another window is
        linked there again, see adopt_tab)."""
        panel = tab.panel
        if panel is None:
            return
        self._unwire_panel(tab)
        holder = tab.holder
        tab.conns = [
            panel.openRequested.connect(self.openRequested),
            panel.fileWritten.connect(self.fileWritten),
            panel.canvas.viewChanged.connect(lambda h=holder: self._on_view_changed(h)),
        ]
        panel._crumbs.set_genome("Open genome" if tab.blank else _shown_name(tab.reference),
                                 self.genome_menu)

    @staticmethod
    def _unwire_panel(tab: _GenomeTab) -> None:
        for c in tab.conns:
            try:
                QObject.disconnect(c)
            except (RuntimeError, TypeError):
                pass
        tab.conns = []

    def _make_panel(self, tab: _GenomeTab) -> ContigViewPanel:
        panel = ContigViewPanel(None, tab.box)
        tab.panel = panel
        self._wire_panel(tab)
        panel._set_browser_tabs(True)
        if tab.blank:
            self._blank_hint(panel)
        if tab.placeholder is not None:
            tab.placeholder.hide()
        tab.box.layout().addWidget(panel)
        panel.show()                       # the holder may be on screen already
        tab.panel = panel
        tab.loaded = False
        self._label_tab(tab)
        return panel

    def _blank_hint(self, panel: ContigViewPanel) -> None:
        """One faint line in the empty track area; the Sessions list open on the rail
        (the genomes used before are one click away)."""
        panel.canvas.empty_text = (
            "No genome open. Choose one with File › Open genome… (⌘O), the genome "
            "button above or the Sessions list, or drop a FASTA file here.")
        panel.canvas.viewport().update()
        panel.overview.sync_height()               # the slim strip of a genome
        panel.overview.update()
        panel._crumbs.set_empty(True)              # sequence / position boxes, empty
        sp = getattr(panel, "sessions_panel", None)
        if sp is not None:
            sp.store.setEnabled(False)            # nothing to save yet
        sec = getattr(panel, "_sessions_sec", None)
        if sec is not None:
            sec.blockSignals(True)            # not saved as the rail's own choice
            try:
                sec.set_open(True)
            finally:
                sec.blockSignals(False)

    def _ensure_loaded(self, tab: _GenomeTab | None) -> None:
        if tab is None or self._closing or tab.holder not in self._holders():
            return
        if tab.panel is None:
            self._make_panel(tab)
        if tab.loaded or tab.blank:
            return
        tab.loaded = True
        tab.panel.session_readonly = tab.mirror
        tab.panel.load(tab.session)
        if not tab.mirror:
            remember_session(tab.session)
        if tab.start_at is not None:
            src, tab.start_at = tab.start_at, None
            self._go_to(tab, src)
            # again once both sides have their width (the split narrowed the first)
            QTimer.singleShot(0, self, lambda t=tab, s_=src: self._go_to(t, s_))
            QTimer.singleShot(60, self, lambda t=tab, s_=src: self._go_to(t, s_))
            # a new side starts with its side panel folded to its tabs: the room
            # goes to the tracks (one click on a tab opens it); not remembered
            self._fold_rail(tab)
            QTimer.singleShot(0, self, lambda t=tab: self._fold_rail(t))

    @staticmethod
    def _fold_rail(tab: _GenomeTab) -> None:
        rail = getattr(tab.panel, "_rail", None) if tab.panel is not None else None
        try:
            if rail is not None and not rail.folded:
                rail.set_folded(True, remember=False)
        except Exception:  # noqa: BLE001, S110 - a Qt handler must not raise
            pass

    @staticmethod
    def _go_to(tab: _GenomeTab, src: _GenomeTab) -> None:
        """Show in a tab's view the place ``src`` shows (as it is now: the split made
        it narrower)."""
        panel = tab.panel
        try:
            m = src.panel.canvas.model if src.panel is not None else None
            span = src.panel.canvas.visible_span() if m is not None else None
            if panel is None or panel.canvas.model is None or span is None:
                return
            ref_id, a, b = m.ref_id, int(span[0]), int(span[1])
            if panel.canvas.model.ref_id != ref_id and not panel._nav_select_chrom(ref_id):
                return
            m = panel.canvas.model
            if m is not None and min(b, m.length) > a:
                panel.canvas.show_range(a, min(b, m.length))
        except Exception:  # noqa: BLE001, S110 - the session's own place stays
            pass

    def _holders(self) -> list[QWidget]:
        return [t.holder for t in self._all_views()]

    def _on_tab_changed(self, pane: QTabWidget) -> None:
        if self._closing:
            return
        now = time.monotonic()
        shown = self._main(self._tab(None, pane))
        for t in self.genome_tabs(pane):
            if t is shown:
                t.hidden_since = None
            elif t.hidden_since is None:
                t.hidden_since = now
        if shown is None:
            return
        for v in (shown, *shown.sides):        # the tab and its sides
            if self.isVisible() and not v.loaded:
                # after the tab has its size, so the first fit uses the real width
                QTimer.singleShot(0, self, lambda t=v: self._ensure_loaded(t))
            elif v.loaded:
                if not v.mirror:
                    remember_session(v.session)
                self._catch_up(v)
        if pane is self.active_pane:
            self._after_switch()

    def _after_switch(self) -> None:
        tab = self._tab()
        if tab is not None and tab.blank:
            self.setWindowTitle("EditBrowser")
        elif tab is not None:
            self.setWindowTitle(tab.reference.name)   # no app name (qian 2026-12-16)

    def close_tab(self, index: int, pane: QTabWidget | None = None,
                  ask: bool = True) -> bool:
        """Close one genome (and its sides), asking first: Close, Save session as… or
        Cancel (qian 2026-12-16; not for the blank tab). The last tab closes the
        window."""
        pane = pane or self.active_pane
        tab = self._tab(index, pane)
        if tab is None:
            return False
        if ask and not tab.blank:
            got = ask_close_tab(self, _shown_name(tab.reference))
            if got == "cancel":
                return False
            if got == "save":
                self.activate(tab)
                if self.save_session_as() is None:
                    return False
            pane, index = self._tab_place(tab)
            if pane is None:
                return False
        if len(self._tabs) <= 1:
            self.close()
            return True
        for v in list(tab.sides):
            self.close_side(v)
        self._drop_panel(tab)
        pane.removeTab(pane.indexOf(tab.holder))
        self._tabs.pop(id(tab.holder), None)
        tab.holder.hide()
        tab.holder.deleteLater()
        if not tab.mirror and not tab.blank:
            _promote_a_mirror(tab.session)
        if pane.count() == 0 and pane in self._panes:
            if len(self._panes) > 1:
                self.remove_synteny()       # the genome below the ribbons comes back
            if pane in self._panes and pane.count() == 0:
                self._remove_pane(pane)
        return True

    def _close_others(self, keep: _GenomeTab) -> None:
        """Close other tabs: one question for all of them."""
        others = [t for t in self.genome_tabs() if t is not keep]
        named = [t for t in others if not t.blank]
        if named:
            what = _shown_name(named[0].reference) if len(named) == 1 else \
                f"{len(named)} other genomes"
            if ask_close_tab(self, what, can_save=False) != "close":
                return
        self._closing_many = True
        try:
            for t in others:
                pane, i = self._tab_place(t)
                if pane is not None:
                    self.close_tab(i, pane, ask=False)
        finally:
            self._closing_many = False

    def _tab_menu(self, pane: QTabWidget, pos) -> None:
        bar = pane.tabBar()
        menu = self.tab_menu_for(pane, bar.tabAt(pos))
        if menu is not None:
            menu.exec(bar.mapToGlobal(pos))

    def tab_menu_for(self, pane: QTabWidget, index: int) -> QMenu | None:
        """The right-click menu of tab ``index`` of ``pane``."""
        if index < 0:
            return None
        tab = self._tab(index, pane)
        if tab is None:
            return None
        menu = QMenu(self)
        menu.addAction("Close", lambda: self.close_tab(pane.indexOf(tab.holder), pane))
        others = menu.addAction("Close other tabs", lambda: self._close_others(tab))
        others.setEnabled(len(self._tabs) > 1)
        menu.addSeparator()
        act = menu.addAction("Split", lambda: self.add_side(tab))
        act.setEnabled(not tab.blank and len(tab.sides) + 1 < MAX_SIDES)
        act.setToolTip("This genome again on a new side of its tab (up to 6): its own "
                       "place and zoom, the same tracks and gene edits")
        if tab.sides:
            menu.addAction("Unsplit", lambda: self.unsplit(tab))
        menu.addSeparator()
        # Chrome-like: put the genome in another window, or in a window of its own
        others = browser_windows(exclude=self)
        if others:
            sub = menu.addMenu("Move to window")
            for w in others:
                sub.addAction(w.window_label(), lambda w_=w: w_.adopt_tab(self, tab))
        act = menu.addAction("Move to new window", lambda: self._tab_to_new_window(
            tab, self.mapToGlobal(self.rect().topLeft()) + QPoint(160, 60)))
        act.setEnabled(len(self._tabs) > 1)
        menu.addSeparator()
        act = menu.addAction("Unload from memory", lambda: self.unload(tab))
        act.setEnabled(tab.panel is not None and tab not in self._visible_tabs())
        act.setToolTip("The tab stays; it loads again from its session when shown")
        return menu



    # ------------------------------------------ a tab to another side or window

    def can_drag_out(self) -> bool:
        """A tab may leave its row: to the other side, another window, or a new
        window of its own; a window's last tab only to another window (the empty
        window then closes, as in Chrome)."""
        if self._closing:
            return False
        return len(self._tabs) > 1 or bool(browser_windows(exclude=self))

    def drag_tab_out(self, bar: QTabBar, index: int) -> None:
        """A tab pulled off its row, as in Chrome: it opens in a window of its own
        that follows the pointer (a window's only genome: the window itself
        follows); let go over another window's tab row (or this window's other
        side) and it joins that row, the emptied window closing. The view moves as
        it is: tracks, place, edits and undo stay, nothing loads again."""
        from PySide6.QtGui import QCursor

        pane = bar.parentWidget()
        tab = self._tab(index, pane) if pane in self._panes else None
        if tab is None or _FOLLOW:
            return
        pos = QCursor.pos()
        win = self._tab_to_new_window(tab, pos) if len(self._tabs) > 1 else self
        if win is None:
            return
        _WindowFollow(win, tab).start()

    def _finish_tab_drag(self, tab: _GenomeTab, target, pos) -> None:
        try:
            if tab not in self._tabs.values():
                return
            if target is None:
                if len(self._tabs) > 1:
                    self._tab_to_new_window(tab, pos)
                return
            win, pane, index = target
            if win is self:
                self._move_tab(tab, pane, index)
            elif hasattr(win, "adopt_tab"):
                win.adopt_tab(self, tab, pane, index)
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            import traceback

            traceback.print_exc()

    def _move_tab(self, tab: _GenomeTab, pane: QTabWidget, index: int) -> None:
        """A tab to ``index`` of its own row (tabs do not go to other sides: the sides
        of a genome show only that genome, qian 2026-12-16)."""
        src, i = self._tab_place(tab)
        if src is None or src is not pane:
            return
        if index < 0 or index > pane.count():
            index = pane.count()
        if index > i:
            index -= 1
        if index != i:
            pane.tabBar().moveTab(i, index)
        pane.setCurrentIndex(pane.indexOf(tab.holder))

    def release_tab(self, tab: _GenomeTab) -> bool:
        """Take a tab off this window (it goes to another one), view and all."""
        if self.synteny is not None:
            self.remove_synteny()
        pane, i = self._tab_place(tab)
        if pane is None:
            return False
        last = len(self._tabs) <= 1
        self._unwire_panel(tab)
        for v in tab.sides:                  # its sides go along, inside its page
            self._unwire_panel(v)
        pane.removeTab(i)
        self._tabs.pop(id(tab.holder), None)
        if last:
            # its last genome went to another window: this one closes (Chrome)
            QTimer.singleShot(0, self, self.close)
            return True
        if pane.count() == 0:
            self._remove_pane(pane)
        self._after_switch()
        return True

    def adopt_tab(self, src: "GenomeBrowserWindow", tab: _GenomeTab,
                  pane: QTabWidget | None = None, index: int = -1) -> bool:
        """Take ``tab`` from window ``src`` into ``pane`` (at ``index``) of this one;
        its view comes along as it is (tracks, place, edits, undo)."""
        pane = pane if pane in self._panes else self.active_pane
        if tab.blank:
            mine = next((t for t in self._tabs.values() if t.blank), None)
            if mine is not None:             # one blank tab at most: show this one's
                src.close_tab(*reversed(src._tab_place(tab)))
                self.activate(mine)
                return True
        if not src.release_tab(tab):
            return False
        holder = tab.holder
        self._tabs[id(holder)] = tab
        j = pane.insertTab(index, holder, tab.reference.name)
        self._label_tab(tab)
        self._wire_panel(tab)
        for v in tab.sides:
            self._wire_panel(v)
        tab.hidden_since = None
        pane.setCurrentIndex(j)
        self._set_active(pane)
        if not tab.blank:
            self._drop_blank()
        if tab.panel is not None:
            tab.panel.show()
        if not tab.loaded and self.isVisible():
            QTimer.singleShot(0, self, lambda t=tab: self._ensure_loaded(t))
        self.raise_()
        self.activateWindow()
        return True

    def window_label(self) -> str:
        """How this window is named in "Move to window": its genomes."""
        names = ["No genome" if t.blank else _shown_name(t.reference)
                 for t in self.genome_tabs()]
        if not names:
            return "Empty window"
        front = self._tab()
        first = names[0] if front is None else (
            "No genome" if front.blank else _shown_name(front.reference))
        more = len(names) - 1
        return first if not more else f"{first} (and {more} more)"

    # set by the app's window manager: a new browser window set up like the others
    new_window = None

    def _make_window(self):
        """A new browser window set up like this one (empty)."""
        maker = self.new_window
        win = maker() if callable(maker) else None
        if win is None:
            win = GenomeBrowserWindow(None, None)
            win.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
            win.setStyleSheet(self.styleSheet())
            win.openRequested.connect(self.openRequested)
            win.new_window = self.new_window
        win.resize(self.size())
        return win

    @staticmethod
    def _fill_new_window_menus(win) -> None:
        # its menus as a window opened with a genome has them (it began blank)
        try:
            win._fill_file_menu()
            win._fill_tracks_menu()
            win.panel.genes.fill_menu(win.curation_menu)
        except Exception:  # noqa: BLE001, S110 - they fill again when opened
            pass

    def _tab_to_new_window(self, tab: _GenomeTab, pos):
        """A tab dropped away from every tab row: a window of its own, the size of
        this one, with the tab under the pointer."""
        win = self._make_window()
        win.move(max(0, pos.x() - 120), max(0, pos.y() - 14))
        if not win.adopt_tab(self, tab):
            win.close()
            return None
        win.show()
        win.raise_()
        win.activateWindow()
        for t in win._visible_tabs():
            win._ensure_loaded(t)
        self._fill_new_window_menus(win)
        win._place_under(pos)
        return win

    def _open_in_new_window(self, session: Path, reference: Path,
                            open_tab: _GenomeTab | None) -> _GenomeTab | None:
        """Sessions > Open in new window: the genome in a window of its own (a genome
        open here already moves there, unless it is this window's only one)."""
        pos = self.mapToGlobal(self.rect().topLeft()) + QPoint(60, 60)
        if open_tab is not None:
            if len(self._tabs) > 1:
                self._tab_to_new_window(open_tab, pos)
            else:
                self.activate(open_tab)
            return open_tab
        win = self._make_window()
        win.move(pos)
        tab = win.add_genome(session, reference, activate=True)
        win.show()
        win.raise_()
        win.activateWindow()
        for t in win._visible_tabs():
            win._ensure_loaded(t)
        self._fill_new_window_menus(win)
        return tab

    def _place_under(self, pos) -> None:
        """Move the window so its first tab sits under the global point ``pos``."""
        self._follow_offset = self.tab_anchor()
        self.move(pos - self._follow_offset)

    def tab_anchor(self) -> QPoint:
        """Offset from the window's position to the middle of its tab in front."""
        frame = self.geometry().topLeft() - self.pos()
        bar = self.active_pane.tabBar()
        if bar.isVisible() and bar.count():
            r = bar.tabRect(max(0, bar.currentIndex()))
            return frame + bar.mapTo(self, r.center())
        return QPoint(140, 14)

    def add_side(self, tab: _GenomeTab | None = None) -> _GenomeTab | None:
        """View > Split (⌘\\): the genome in front again on a new side of its tab, at
        the place of the side in use, with its own place and zoom from then on. It
        works with one tab; up to MAX_SIDES sides (qian 2026-12-16)."""
        src = tab or self._tab()
        if src is None or src.blank or self._closing:
            return None
        main = self._main(src)
        if len(main.sides) + 1 >= MAX_SIDES or self._tab_place(main)[0] is None:
            return None
        self.activate(main)
        if src.panel is not None and src.loaded and not src.mirror:
            src.panel._remember_tracks()          # the new side reads these tracks
        holder = QWidget()                      # its cell goes to the tab's grid
        box = QVBoxLayout(holder)
        box.setContentsMargins(0, 0, 0, 0)
        new = _GenomeTab(holder, main.session, main.reference)
        new.mirror = True
        new.owner = main
        new.start_at = src
        main.sides.append(new)
        self._show_placeholder(new)
        main.front = new
        self._arrange_tab(main)
        self._after_switch()
        if self.isVisible():
            QTimer.singleShot(0, self, lambda t=new: self._ensure_loaded(t))
        self._start_catch_up()
        return new

    def close_side(self, view: _GenomeTab) -> bool:
        """× on a side: it goes, the others share the room."""
        main = view.owner
        if main is None or view not in main.sides:
            return False
        main.sides.remove(view)
        if main.front is view:
            main.front = main
        self._unwire_panel(view)
        self._drop_panel(view)
        view.cell.hide()
        view.cell.setParent(None)
        view.cell.deleteLater()
        view.holder.deleteLater()
        self._arrange_tab(main)
        if not self._closing:
            self._after_switch()
        return True

    def _style_sides(self, main: _GenomeTab) -> None:
        views = [main, *main.sides]
        split = len(views) > 1
        front = main.front if main.front in views else main
        name = _shown_name(main.reference)
        for k, v in enumerate(views, 1):
            try:
                v.header.setVisible(split)
                if split:
                    v.header.set_text(k, name, v is front, v is not main)
            except RuntimeError:
                pass

    def _arrange_tab(self, main: _GenomeTab) -> None:
        """Lay a genome tab's sides out in its page (see side_rows)."""
        views = [main, *main.sides]
        lay = main.holder.layout()
        old = main.grid
        if len(views) == 1:
            if old is not None:
                lay.addWidget(main.cell)
                main.cell.show()
                main.grid = None
                old.hide()
                old.setParent(None)
                old.deleteLater()
            self._style_sides(main)
            return
        n = len(views)
        top = n if n <= 3 else (n + 1) // 2
        rows = [views[:top], views[top:]] if n > 3 else [views]
        grid = QSplitter(Qt.Orientation.Vertical, main.holder)
        grid.setObjectName("GenomeSides")
        grid.setChildrenCollapsible(False)
        for r in rows:
            row = QSplitter(Qt.Orientation.Horizontal, grid)
            row.setObjectName("GenomeSidesRow")
            row.setChildrenCollapsible(False)
            for v in r:
                row.addWidget(v.cell)
                v.cell.show()
            grid.addWidget(row)
        lay.addWidget(grid)
        main.grid = grid
        if old is not None:
            old.hide()
            old.setParent(None)
            old.deleteLater()
        self._style_sides(main)
        self._even_grid(main)
        QTimer.singleShot(0, self, lambda m=main: self._even_grid(m))

    @staticmethod
    def _even_grid(main: _GenomeTab) -> None:
        g = main.grid
        if g is None:
            return
        try:
            k = g.count()
            g.setSizes([max(g.height(), 2 * k) // k] * k)
            for i in range(k):
                row = g.widget(i)
                n = row.count()
                row.setSizes([max(row.width(), g.width(), 2 * n) // n] * n)
        except RuntimeError:
            pass


    def unsplit(self, tab: _GenomeTab | None = None) -> None:
        """View > Unsplit: the genome's added sides close (the tab stays)."""
        main = self._main(tab or self._tab())
        if main is None:
            return
        for v in list(main.sides):
            self.close_side(v)

    # ------------------------------------------------- opening genomes, sessions

    def open_genome_in(self, path: Path, where: str = WHERE_TAB) -> _GenomeTab | None:
        """A session file or a reference FASTA, in place of the tab in front
        (``replace``), in a new tab (``tab``) or on the other side (``side``). A genome
        that is open already comes forward instead (moved to the other side for
        ``side``)."""
        from editbrowser.backends import genome_tracks as gt
        from editbrowser.widgets import web_open as _wo

        if not gt.is_session_path(Path(path)) and _wo.is_ucsc_session_file(path):
            _wo.open_ucsc_session_file(self, Path(path))   # dropped UCSC session file
            return None
        try:
            session, reference = session_for(
                Path(path), self, is_open=lambda s: self._tab_of_session(s) is not None)
        except gt.IndexCancelled:
            return None
        except (gt.TrackError, OSError) as exc:
            QMessageBox.warning(self, "EditBrowser",
                                f"Could not open {Path(path).name}.\n\n{exc}")
            return None
        open_tab = self._tab_of_session(session)
        if where == WHERE_WINDOW:
            return self._open_in_new_window(session, reference, open_tab)
        if open_tab is not None:
            self.activate(open_tab)
            return open_tab
        current = self._main(self._tab())
        if where == WHERE_REPLACE and current is not None:
            if not self._may_replace(current):
                return None
            pane, i = self._tab_place(current)
            if pane is None:
                return self.add_genome(session, reference, activate=True)
            tab = self.add_genome(session, reference, activate=True, pane=pane, index=i)
            j = pane.indexOf(current.holder)
            if j >= 0:
                self.close_tab(j, pane, ask=False)
            return tab
        return self.add_genome(session, reference, activate=True)

    def _may_replace(self, tab: _GenomeTab) -> bool:
        """A session opening in place of ``tab``: ask first when the view's tracks
        are not saved as a session of their own (qian 2026-12-16)."""
        if tab.blank or not tab.loaded or not is_working_session(tab.session):
            return True
        if not any(v.panel is not None and v.panel.canvas.tracks
                   for v in (tab, *tab.sides)):
            return True
        got = ask_replace_view(self, _shown_name(tab.reference))
        if got == "cancel":
            return False
        if got == "save":
            self.activate(tab)
            return self.save_session_as() is not None
        return True

    def restore_layout(self, layout: dict) -> None:
        """The tabs of last time in one row (older layouts with several sides join
        it); only the tab in front loads now."""
        sides = layout.get("sides") or []
        pane = self._panes[0]
        order = [s for side in sides for s in side]
        for pos, s in enumerate(order):
            ref = session_reference(s)
            if ref is None:
                continue
            tab = self._tab_of_session(s)
            if tab is None:
                tab = self.add_genome(s, ref, activate=False, pane=pane)
            pane.tabBar().moveTab(pane.indexOf(tab.holder), min(pos, pane.count() - 1))
        k = layout.get("active", 0) or 0
        cur = layout.get("current") or []
        try:
            front = self._tab_of_session(sides[k][cur[k]])
        except (IndexError, TypeError):
            front = None
        if front is not None:
            self.activate(front)
        syn = layout.get("synteny") or {}
        refs = syn.get("genomes") or []
        if syn.get("paf") and Path(syn["paf"]).is_file() and len(refs) == 2:
            from editbrowser.widgets.synteny_view import start_synteny

            QTimer.singleShot(0, self, lambda: start_synteny(
                self, Path(syn["paf"]), refs=refs))

    def _layout(self) -> dict:
        # one row of tabs (the genome below the synteny ribbons too); the sides of a
        # genome are not reopened
        row = [t for p in self._panes for t in self.genome_tabs(p)
               if not t.blank and not t.mirror]
        front = self._main(self._tab(None, self._panes[0]))
        cur = row.index(front) if front in row else 0
        return {"sides": [[str(t.session) for t in row]],
                "current": [cur],
                "active": 0,
                "synteny": self.synteny.state() if self.synteny is not None else {}}

    # ---------------------------------------------------------- linked sides

    def _make_view_actions(self) -> None:
        self.split_action = QAction("Split", self)
        self.split_action.setShortcut(QKeySequence("Ctrl+\\"))
        self.split_action.setToolTip(
            "The genome in front again on a new side of its tab (up to 6), with its own "
            "place and zoom, to compare places of one genome")
        self.split_action.triggered.connect(lambda _c=False: self.add_side())
        self.addAction(self.split_action)
        self.unsplit_action = QAction("Unsplit", self)
        self.unsplit_action.setToolTip("Close the sides added to the genome in front")
        self.unsplit_action.triggered.connect(lambda _c=False: self.unsplit())
        self.link_action = QAction("Link navigation of the sides", self)
        self.link_action.setCheckable(True)
        self.link_action.setChecked(QSettings().value(_LINK_KEY, False, type=bool))
        self.link_action.setToolTip("Zooming or scrolling one side takes the other to the "
                                    "same place (same sequence name)")
        self.link_action.toggled.connect(self._set_link)
        # the side panel's tabs: ⌘1 … ⌘7 (the key of the tab in front folds the panel)
        from editbrowser.widgets.genome_navigator import RAIL_PAGE_KEYS, RAIL_PAGES

        self.rail_actions: list[QAction] = []
        for (key, title), keys in zip(RAIL_PAGES, RAIL_PAGE_KEYS):
            act = QAction(title, self)
            act.setShortcut(QKeySequence(keys))
            act.setMenuRole(QAction.MenuRole.NoRole)
            act.setData(key)
            act.triggered.connect(lambda _on=False, k=key: self.press_rail_page(k))
            self.addAction(act)
            self.rail_actions.append(act)
        self.unload_action = QAction("Unload tabs hidden for 10 minutes", self)
        self.unload_action.setCheckable(True)
        self.unload_action.setChecked(QSettings().value(_UNLOAD_KEY, True, type=bool))
        self.unload_action.setToolTip("Frees the memory of genomes not in view; they load "
                                      "again from their session when shown")
        self.unload_action.toggled.connect(
            lambda on: QSettings().setValue(_UNLOAD_KEY, bool(on)))

    def _fill_view_menu(self) -> None:
        """View: the side panel and its tabs, zoom and Back / Forward, Display and
        Appearance, then the two sides and the tabs (no Window menu, qian 2026-12-13;
        unloading hidden tabs on its own is in Settings)."""
        from editbrowser.widgets import menu_bar

        menu = self.view_menu
        menu.clear()
        menu_bar.fill_view_navigation(self, menu)
        menu.addSeparator()
        menu_bar.fill_display_menu(self, menu.addMenu("Display"))
        menu_bar.fill_appearance_menu(self, menu.addMenu("Appearance"))
        menu.addSeparator()
        main = self._main(self._tab())
        self.split_action.setEnabled(main is not None and not main.blank
                                     and len(main.sides) + 1 < MAX_SIDES)
        menu.addAction(self.split_action)
        self.unsplit_action.setEnabled(main is not None and bool(main.sides))
        menu.addAction(self.unsplit_action)
        menu.addAction(self.link_action)
        self.link_action.setEnabled(self.split)
        from editbrowser.widgets.synteny_view import fill_view_menu

        fill_view_menu(self, menu)
        menu.addSeparator()
        n = sum(1 for t in self.genome_tabs()
                if t.panel is not None and t not in self._visible_tabs())
        act = menu.addAction(f"Unload hidden tabs now ({n})",
                             lambda: self.unload_idle_tabs(force=True))
        act.setEnabled(n > 0)

    def _fill_tracks_menu(self) -> None:
        """Tracks: the view's own list (add, each track, remove), with the overview's
        density choice (the Browse tab's "Density of") under the add group."""
        from editbrowser.widgets import menu_bar

        menu = self.tracks_menu
        self.panel.fill_tracks_menu(menu)
        sep = next((a for a in menu.actions() if a.isSeparator()), None)
        sub = QMenu(menu)
        menu_bar.add_density_menu(self, sub)
        dens = sub.actions()[0] if sub.actions() else None
        if dens is not None and dens.menu() is not None:
            if sep is not None:
                menu.insertMenu(sep, dens.menu())
            else:
                menu.addMenu(dens.menu())

    def _front_rail(self):
        """The side panel (navigator rail) of the genome in front, if it is loaded."""
        tab = self._tab()
        panel = tab.panel if tab is not None else None
        return getattr(panel, "_rail", None) if panel is not None else None

    def press_rail_page(self, key: str) -> None:
        """⌘1 … ⌘7: that tab of the side panel to the front (its own key folds the
        panel to its tabs and opens it again)."""
        rail = self._front_rail()
        if rail is not None:
            rail.press_page(key)

    def _fill_help_menu(self) -> None:
        menu = self.help_menu
        menu.clear()
        act = menu.addAction("Manual", self.show_manual)
        act.setMenuRole(QAction.MenuRole.NoRole)
        act = menu.addAction("Shortcuts", self.show_shortcuts)
        act.setShortcut(QKeySequence("Ctrl+/"))
        act.setMenuRole(QAction.MenuRole.NoRole)    # stays in Help on macOS
        # one window for colours, symbols and gene checks (qian 2026-12-14)
        act = menu.addAction("Colours, symbols and checks", self.show_colour_scheme)
        act.setMenuRole(QAction.MenuRole.NoRole)

    def show_settings(self):
        from editbrowser.widgets.settings_window import show_settings

        return show_settings(self)

    def show_shortcuts(self):
        from editbrowser.widgets.help_dialogs import show_shortcuts

        return show_shortcuts(self)

    def show_manual(self):
        from editbrowser.widgets.help_dialogs import show_manual

        return show_manual(self)

    def show_gene_checks(self):
        """Colours, symbols and checks, at the gene checks."""
        w = self.show_colour_scheme()
        w.show_section("Intron checks")
        return w

    def show_colour_scheme(self):
        from editbrowser.widgets.help_dialogs import show_colour_scheme

        genes = None
        try:
            tab = self._tab()
            canvas = tab.panel.canvas if tab is not None and tab.panel is not None else None
            style = canvas.ann_style() if canvas is not None else None
            if style and style.get("forward") and style.get("reverse"):
                genes = (style["forward"], style["reverse"])
        except Exception:  # noqa: BLE001 - no view yet: the scheme's defaults
            genes = None
        return show_colour_scheme(self, genes)

    # ---------------------------------------- two views of one genome in step

    def _catch_up(self, tab: _GenomeTab) -> bool:
        """Edits made in another view of this genome (another side): drawn here."""
        panel = tab.panel
        if panel is None or not tab.loaded:
            return False
        moved = False
        try:
            for t in list(panel.canvas.tracks):
                fn = getattr(t, "catch_up", None)
                if fn is not None and fn():
                    panel.canvas.gene_track_changed(t)
                    moved = True
            if moved:
                genes = getattr(panel, "genes", None)
                if genes is not None:
                    genes.refresh()
        except Exception:  # noqa: BLE001, S110 - a Qt handler must not raise
            pass
        return moved

    CATCH_UP_MS = 150

    def _start_catch_up(self) -> None:
        t = getattr(self, "_catch_timer", None)
        if t is None:
            t = QTimer(self)
            t.setInterval(self.CATCH_UP_MS)
            t.timeout.connect(self._catch_up_all)
            self._catch_timer = t
        if not t.isActive():
            t.start()

    def _catch_up_all(self) -> None:
        """While a genome is shown twice (in any window), each view takes in the
        edits made in the other one (a few times a second; a number compare)."""
        if self._closing:
            return
        if not any(t.mirror for w in _all_windows() for t in w._all_views()):
            self._catch_timer.stop()
            return
        for w in _all_windows():
            for t in w._visible_tabs():
                w._catch_up(t)

    def _set_link(self, on: bool) -> None:
        QSettings().setValue(_LINK_KEY, bool(on))
        if on:
            src = self._tab()
            if src is not None:
                self._on_view_changed(src.holder)

    def _on_view_changed(self, holder: QWidget) -> None:
        """One side moved: the other side goes to the same place (when linked)."""
        if self.synteny is not None and not self._closing:
            self.synteny.strip.update()          # the ribbons follow both sides
        if self._linking or self._closing or not self.split \
                or not self.link_action.isChecked():
            return
        src = self._view_of(holder)
        visible = self._visible_tabs()
        if src is None or src not in visible or src.panel is None:
            return
        if self.synteny is not None and self.synteny.follow(src):
            return                               # through the PAF, not by name
        m = src.panel.canvas.model
        span = src.panel.canvas.visible_span() if m is not None else None
        if span is None:
            return
        self._linking = True
        try:
            for dst in visible:
                if dst is src or dst.panel is None or not dst.loaded:
                    continue
                if dst.panel.canvas.model is None:
                    continue
                if not dst.panel._nav_select_chrom(m.ref_id):
                    continue
                dm = dst.panel.canvas.model
                if dm is None:
                    continue
                a, b = span[0], min(span[1], dm.length)
                if b > a:
                    dst.panel.canvas.show_range(a, b)
        finally:
            self._linking = False

    def synteny_from_paf(self, path: str | None = None, wait: bool = False):
        """Link the two genomes in front through a whole-genome PAF (ribbons)."""
        from editbrowser.widgets.synteny_view import choose_paf, start_synteny

        if path is not None:
            return start_synteny(self, Path(path), wait=wait)
        return choose_paf(self)

    def remove_synteny(self) -> None:
        from editbrowser.widgets.synteny_view import remove_synteny

        remove_synteny(self)

    # ------------------------------------------------------------ memory

    def unload(self, tab: _GenomeTab) -> bool:
        """Free the view of a hidden tab: its session file keeps the tracks, the place
        and the bookmarks, and the tab loads again when it is shown. A tab in view, or
        one still loading or computing, stays."""
        if tab.panel is None or tab in self._visible_tabs() or self._closing:
            return False
        panel = tab.panel
        if _busy(panel):
            return False
        if tab.loaded:
            panel._remember_tracks()
            panel._save_nav()
        for v in tab.sides:                 # its sides go to sleep with it
            if v.panel is not None and not _busy(v.panel):
                self._drop_panel(v)
                self._show_placeholder(v)
        self._drop_panel(tab)
        self._show_placeholder(tab)
        self._label_tab(tab)
        QTimer.singleShot(0, gc.collect)
        return True

    def unload_idle_tabs(self, force: bool = False) -> int:
        """Unload hidden tabs (``force``: all of them now, else those hidden longer
        than :data:`UNLOAD_AFTER_S` when that is switched on)."""
        if not force and not self.unload_action.isChecked():
            return 0
        now = time.monotonic()
        n = 0
        for t in self.genome_tabs():
            if t.panel is None or t.hidden_since is None:
                continue
            if force or now - t.hidden_since >= UNLOAD_AFTER_S:
                n += self.unload(t)
        return n

    def _drop_panel(self, tab: _GenomeTab) -> None:
        panel = tab.panel
        if panel is None:
            return
        self._shutdown_panel(panel)
        tab.panel = None
        tab.loaded = False
        panel.hide()
        tab.box.layout().removeWidget(panel)
        panel.setParent(None)
        panel.deleteLater()

    @staticmethod
    def _shutdown_panel(panel: ContigViewPanel) -> None:
        panel.genes.save_all()
        canvas = getattr(panel, "canvas", None)
        if canvas is not None and hasattr(canvas, "_shutdown_tile_bake"):
            canvas._shutdown_tile_bake()

    # -------------------------------------------------------------------- menus

    def _fill_file_menu(self) -> None:
        """File: open a genome (also from the web), the recent ones, sessions, export."""
        menu = self.file_menu
        self._fill_genome_menu(menu)
        menu.insertAction(menu.actions()[0], self.menu_actions["new_tab"])
        menu.addSeparator()
        menu.addAction("Open session…", lambda: self.open_session_file())
        act = menu.addAction("Save session as…", lambda: self.save_session_as())
        act.setShortcut(QKeySequence.StandardKey.SaveAs)
        menu.addSeparator()
        act = menu.addAction("Export image…", lambda: self.panel.save_image())
        act.setShortcut(QKeySequence("Ctrl+Shift+E"))
        act.setToolTip("The view as PNG, PDF or SVG (both vector), every track at full height")
        from editbrowser.widgets.batch_snapshots import add_menu_action

        add_menu_action(self, menu)                  # a picture of each region in a list
        # no Files submenu here (qian 2026-12-08)
        menu.addSeparator()
        settings = getattr(self, "settings_action", None)
        if settings is not None and sys.platform != "darwin":
            menu.addAction(settings)           # Windows / Linux: File > Settings… (qian)
            menu.addSeparator()
        # ⌘W closes the tab (the last one closes the window), ⇧⌘W the window, as in
        # Safari and Finder (qian 2026-12-13)
        act = menu.addAction("Close tab", lambda: self.close_tab(self.active_pane.currentIndex()))
        act.setShortcut(QKeySequence.StandardKey.Close)
        menu.addAction("Close window", self.close, QKeySequence("Ctrl+Shift+W"))

    def _fill_tools_menu(self) -> None:
        """Tools > samtools: index, sort, convert to BAM (pysam / bundled Windows binary)."""
        from editbrowser.backends import samtools_cli as st

        menu = self.tools_menu
        menu.clear()
        self.samtools_menu = menu.addMenu("samtools")
        self.samtools_menu.setToolTip(f"Backend: {st.backend_name()}")
        self.samtools_menu.addAction("Index…", lambda: self._samtools_action("index"))
        self.samtools_menu.addAction("Sort…", lambda: self._samtools_action("sort"))
        self.samtools_menu.addAction(
            "Convert to BAM…", lambda: self._samtools_action("convert"))
        from editbrowser.widgets.analysis_tools import add_tool_actions

        add_tool_actions(self, menu)                 # dot plot and the other region tools
        menu.addSeparator()
        act = menu.addAction("BUSCO…", lambda: self.panel.genes.open_busco())
        act.setToolTip("Check the gene models of the track you edit against a BUSCO "
                       "lineage (busco_downloads): every BUSCO gene with its call as the "
                       "models are now, and the missing ones found in the genome")
        # Settings (theme, panel colour, colours): in the EditBrowser menu on macOS,
        # as in RepeatViewer; this menu is filled once, so the item stays there.
        # Windows / Linux: in the File menu (qian 2026-12-16), see _fill_file_menu
        act = QAction("Settings…", self)
        act.triggered.connect(lambda: self.show_settings())
        act.setShortcut(QKeySequence("Ctrl+,"))
        act.setMenuRole(QAction.MenuRole.PreferencesRole)
        self.settings_action = act
        if sys.platform == "darwin":
            menu.addSeparator()
            menu.addAction(act)
        else:
            self.addAction(act)            # Ctrl+, works before File is first opened

    def _samtools_action(self, op: str) -> None:
        """Run index / sort / convert on a file chosen by the user."""
        from editbrowser.backends import samtools_cli as st

        filters = {
            "index": "BAM / CRAM (*.bam *.cram);;All files (*)",
            "sort": "Alignments (*.bam *.sam *.sam.gz *.cram);;All files (*)",
            "convert": "SAM (*.sam *.sam.gz);;All files (*)",
        }
        titles = {"index": "Index BAM", "sort": "Sort alignments",
                  "convert": "Convert SAM to BAM"}
        start = str(self.session.parent) if self.session else ""
        path, _ = QFileDialog.getOpenFileName(self, titles[op], start, filters[op])
        if not path:
            return
        src = Path(path)

        def work() -> Path:
            if op == "index":
                return st.index_bam(src)
            if op == "sort":
                return st.sort_bam(src)
            return st.convert_to_bam(src)

        self._run_samtools_job(titles[op], work)

    def _run_samtools_job(self, title: str, work) -> None:
        """Run a long sort/index/convert off the UI thread with a simple wait dialog."""
        from editbrowser.backends import genome_tracks as gt
        from editbrowser.widgets.dialogs import ProgressDialog

        dlg = ProgressDialog(self, title, f"{title}…", busy=True)
        dlg.show()

        class _Job(QThread):
            done = Signal(object, object)   # result Path | None, error str | None

            def run(self_inner) -> None:
                try:
                    self_inner.done.emit(work(), None)
                except (gt.TrackError, OSError, ValueError) as exc:
                    self_inner.done.emit(None, str(exc))

        job = _Job(self)

        def finished(result, err) -> None:
            dlg.close()
            if err:
                QMessageBox.warning(self, title, err)
                return
            QMessageBox.information(self, title, f"Finished.\n\n{result}")

        job.done.connect(finished)
        job.finished.connect(job.deleteLater)
        self._samtools_job = job
        job.start()

    # ---------------------------------------------------------------- sessions

    # opens EditBrowser (.ebsession, older .ebgb / .rvgb), IGV (.xml), JBrowse 2 (.jbrowse, .json)
    # and UCSC (.txt) sessions; saves as EditBrowser (default), IGV or JBrowse 2
    _SESSION_FILTER = "Session (*.ebsession *.ebgb *.rvgb *.xml *.jbrowse *.json *.txt);;All files (*)"

    def open_session_file(self, path: str | None = None) -> None:
        """File > Open session…: a saved session (genome, tracks, view, bookmarks) of
        EditBrowser, IGV, JBrowse 2 or UCSC, in a tab of its own."""
        if path is None:
            path, _ = QFileDialog.getOpenFileName(
                self, "Open Session", str(self.session.parent), self._SESSION_FILTER)
        if not path:
            return
        from editbrowser.widgets import web_open as _wo

        if _wo.is_ucsc_session_file(path):     # a UCSC session saved to a file
            _wo.open_ucsc_session_file(self, Path(path))
            return
        from editbrowser.backends import web_sessions as _wsx3

        # (an IGV session naming a genome such as hg38 opens it from UCSC)
        if session_reference(Path(path)) is None and not _wsx3.genome_url_of(Path(path)):
            QMessageBox.warning(self, "Open Session",
                                f"{Path(path).name} is not a genome browser session, or "
                                "its genome file has moved.")
            return
        if Path(path) == self.session:
            return
        self.genomeRequested.emit(Path(path))

    def save_session_as(self, path: str | None = None) -> Path | None:
        """File > Save Session…: the genome, tracks (with their heights and colours),
        the place in view and the bookmarks, to a .rvgb file; this window then keeps
        saving there."""
        from editbrowser.backends import genome_tracks as gt

        if self.blank:                 # no genome open: nothing to save
            return None
        formats = gt.session_save_formats(self.reference, self.panel.canvas.tracks)
        if path is None:
            # EditBrowser's own session by default (qian 2026-12-17)
            start = self.session.parent / f"{self.reference.name}_session{gt.SESSION_SUFFIX}"
            from editbrowser.backends import web_files as _wf
            from editbrowser.backends import web_sessions as _wsx

            if _wf.is_web_path(self.reference):
                # a web genome: an online session, kept out of the web cache
                # named after the genome it was opened as (Human (hg38))
                name = re.sub(r"_browser(_\d+)?$", "", self.session.stem) \
                    if self.session.parent == _wsx.online_dir() else ""
                start = _wsx.unique_path(_wsx.online_session_path(
                    name or f"{self.reference.name}_session"))
            # format and file in the app's own window (path field + Browse…): the
            # macOS save panel hides its type menu (qian 2026-12-17)
            from editbrowser.widgets.session_format import ask_save_path

            got = ask_save_path(self, formats, start)
            path = str(got) if got is not None else None
        if not path:
            return None
        # only formats whose program can open this session (no server files in
        # IGV or JBrowse; qian 2026-12-17)
        out = gt.with_session_suffix(path, "", formats)
        panel = self.panel
        extras = {"bookmarks": [b.to_json() for b in panel._bookmarks],
                  "bookmark_groups": list(getattr(panel, "_bm_groups", [])),
                  "bookmark_shown": getattr(panel, "_bm_shown", None),
                  "recent": [p_.to_json() for p_ in panel._recent]}
        try:
            gt.write_session(out, self.reference, [t.to_json() for t in panel.canvas.tracks],
                             panel._current_locus(), extras)
        except OSError as exc:
            QMessageBox.warning(self, "Save Session", f"Could not save {out.name}.\n\n{exc}")
            return None
        from editbrowser.backends import web_sessions as _wsx2

        _wsx2.forget_auto(out)          # saved by the user: listed again
        main = self._main(self._tab())
        for v in (main, *main.sides):        # a genome's sides read the same session
            v.session = out
            if v.panel is not None:
                v.panel._path = out
        remember_session(out)
        self._label_tab(main)
        return out

    def _fill_bookmarks_menu(self) -> None:
        menu = self.bookmarks_menu
        menu.clear()
        panel = self.panel
        # B over the tracks does the same: the marked region, else the middle of the view
        act = menu.addAction("Add bookmark\tB", lambda: panel._add_bookmark())
        act.setEnabled(not self.blank)
        act = menu.addAction("Show bookmarks", lambda: self._show_rail_page("bookmarks"))
        act.setEnabled(self._front_rail() is not None)
        act = menu.addAction("Manage bookmarks…", lambda: panel._manage_bookmarks())
        act.setEnabled(not self.blank)
        # groups: which one the Bookmarks tab shows, new / rename / delete
        from editbrowser.widgets.common import menu_name
        from editbrowser.widgets.genome_navigator import fill_bookmark_group_menu

        menu.addSeparator()
        shown = getattr(panel, "_bm_shown", None)
        groups = list(getattr(panel, "_bm_groups", []))
        sub = menu.addMenu("Show group")
        fill_bookmark_group_menu(sub, panel._bookmarks, groups, shown,
                                 lambda g: panel.show_bookmark_group(g), menu_name)
        sub.setEnabled(bool(groups))
        menu.addSeparator()
        menu.addAction("Import from BED…", lambda: panel._import_bookmarks())
        # one Export item: a window asks which group (the group shown first)
        act = menu.addAction("Export to BED…", lambda: panel._export_bookmarks())
        act.setEnabled(bool(panel._bookmarks))
        from editbrowser.widgets.batch_snapshots import snapshot_bookmarks

        act = menu.addAction("Export bookmarks to pictures…", lambda: snapshot_bookmarks(self))
        act.setEnabled(bool(panel._bookmarks))
        act.setToolTip("Batch snapshots with every bookmark in the list")
        listed = panel.shown_bookmarks()      # the group shown on the Bookmarks tab
        if listed:
            menu.addSeparator()
            items = [(f"{bm.name or bm.locus()}",
                      (lambda b=bm: panel._nav_go(b.chrom, b.start, b.end, b.name)),
                      bm.locus(), None, False) for bm in listed]
            _add_short_list(menu, items, "More bookmarks")

    def _show_rail_page(self, key: str) -> None:
        rail = self._front_rail()
        if rail is not None:
            rail.show_page(key)
            rail.set_folded(False)

    def _add_local_tracks(self) -> None:
        try:
            panel = getattr(self, "panel", None)
            if panel is not None:
                panel._add_track_dialog()  # noqa: SLF001
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            QMessageBox.warning(self, "Add tracks", f"Something went wrong.\n\n{exc}")

    def _fill_genome_menu(self, menu: QMenu | None = None) -> None:
        menu = menu if isinstance(menu, QMenu) else self.genome_menu
        menu.clear()
        act = menu.addAction("Open genome…", lambda: self.genomeRequested.emit(None))
        act.setShortcut(QKeySequence.StandardKey.Open)
        from editbrowser.widgets.web_open import _current_genome_name, add_file_menu_action

        # track files on this computer, as Tracks › Add track… (qian 2026-12-11)
        add = menu.addAction("Add tracks…", self._add_local_tracks)
        add.setToolTip("Track files on this computer (GFF, BAM, bigWig, VCF, BED…) for "
                       "the genome in front")
        add.setEnabled(bool(_current_genome_name(self)))
        menu.addSeparator()
        # genomes, tracks, hubs by web address (web_open.py)
        add_file_menu_action(self, menu, shortcut=menu is self.file_menu)
        tabs = self.genome_tabs()
        if len(tabs) > 1:
            menu.addSeparator()
            head = menu.addAction("Open in this window")
            head.setEnabled(False)
            current = self._tab()
            names = _genome_labels([t.reference for t in tabs], [t.session for t in tabs])
            items = [(names[i], (lambda t_=t: self.activate(t_)), str(t.session), None,
                      t is current) for i, t in enumerate(tabs)]
            _add_short_list(menu, items, "More open genomes")
        open_sessions = {t.session for t in tabs}
        open_refs = {t.reference for t in tabs}
        # one line per genome (several sessions of one genome: the latest), and only
        # genomes (a coverage cache once opened as a "genome" is left out). A genome
        # from the web counts once whatever cache folder holds it (its address).
        recent: list[tuple[Path, Path]] = []
        seen: set = set()
        for p in recent_sessions():
            ref = session_reference(p)
            if ref is None or ref.name.lower().endswith(_NOT_GENOMES):
                continue
            key = _genome_key(ref)
            if key in seen:
                continue
            seen.add(key)
            recent.append((p, ref))
        if recent:
            menu.addSeparator()
            head = menu.addAction("Recent genomes")
            head.setEnabled(False)
            names = _genome_labels([ref for _s, ref in recent])
            items = []
            for i, (sess, ref) in enumerate(recent):
                # a genome opened on its own opens on its own again (no old tracks)
                target = ref if is_working_session(sess) else sess
                items.append((names[i], (lambda s_=target: self.genomeRequested.emit(s_)),
                              str(ref), sess in open_sessions or ref in open_refs, False))
            _add_short_list(menu, items, "More recent genomes")

    def open_session(self) -> None:
        """Show the window, then load (the first fit uses the real window width)."""
        self.show()
        self.raise_()
        self.activateWindow()
        self._to_front()
        for t in self._visible_tabs():
            self._ensure_loaded(t)

    def _to_front(self) -> None:
        """Make the app the active one (macOS), once now and once after loading: an app
        left in the background ignores mouse hover, so menus would not open their
        submenus until the window was clicked."""
        from editbrowser.ui.platform import bring_app_to_front

        bring_app_to_front()
        QTimer.singleShot(400, bring_app_to_front)

    def closeEvent(self, event) -> None:
        self._closing = True
        self._unload_timer.stop()
        try:
            QApplication.instance().focusChanged.disconnect(self._on_focus_changed)
        except (RuntimeError, TypeError):
            pass
        # reopened as tabs (and sides) next time (not by a window emptied by a tab
        # dragged to another one)
        if self._tabs:
            QSettings().setValue(LAYOUT_KEY, json.dumps(self._layout()))
        QTimer.singleShot(0, _refresh_tab_rows)
        # another window takes over at once: on macOS the menu bar is the active
        # window's, and with none made active it stayed empty (qian 2026-12-16)
        QTimer.singleShot(0, _activate_a_window)
        current = self._tab()
        if current is not None and not current.blank:
            remember_session(current.session)
        for t in self._all_views():
            if t.panel is not None:
                self._shutdown_panel(t.panel)
        if self._tabs:
            QSettings().setValue(_GEOMETRY_KEY, self.saveGeometry())
        # offscreen GPU rect widget can otherwise keep the process (and dock icon) alive
        from editbrowser.ui import gpu_rects

        gpu_rects.shutdown()
        super().closeEvent(event)
