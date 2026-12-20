"""Files on a server over ssh (sftp://): the sign-in window and Server files.

Sign-in: ssh asks its questions (password, one-time code, a new server's key)
through ``sftp_files``; ``install`` makes the app answer them in its own window,
on the window thread. Answers go straight to ssh; a password is kept (in the
system's protected store, saved_passwords) only when the person ticks the box.

Server files: a window that lists folders on a server (a ``Host`` from
~/.ssh/config, or user@server) so files can be picked instead of typed. It is
opened from Open genome from the web and Add tracks from the web and puts the
picked ``sftp://`` addresses into their address box.
"""

from __future__ import annotations

import logging
import re
import time

from PySide6.QtCore import QObject, QSettings, Qt, QThread, QTimer, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QFileIconProvider,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMessageBox,
    QTreeWidget,
    QTreeWidgetItem,
    QWidget,
)

from editbrowser.backends import saved_passwords as sp
from editbrowser.backends import sftp_files as sf
from editbrowser.backends import web_files as wf
from editbrowser.widgets.dialogs import Dialog

log = logging.getLogger(__name__)

SERVERS_KEY = "sftp/servers"          # servers typed before (newest first)
FOLDER_KEY = "sftp/folder/"           # + server: the folder last listed there
RECENT_KEY = "sftp/recent/"           # + server: folders listed there, newest first
BOOKMARKS_KEY = "sftp/bookmarks/"     # + server: folders bookmarked there (qian 2026-12-17)
MAX_RECENT_FOLDERS = 8
_places: dict[str, list] = {}         # server -> [(label, folder)] found this run
MAX_SERVERS = 12
# files never picked by hand: indexes sit beside their file and are found there
INDEX_ENDINGS = (".bai", ".csi", ".tbi", ".crai", ".fai", ".gzi")
RED = "#c0392b"
CONNECTING = "#b9770e"       # amber while connecting; red only when it failed (qian)
NEW_SERVER = "New server…"
SERVER_TIP = ("A Host from your ~/.ssh/config, or user@server. Your ssh keys and "
              "settings are used.")
NEW_HINT = ("Type your user name and the server's address as name@address (for "
            "example ab123456@login.cluster.org), then press Enter. Servers you used before "
            "and those in your ~/.ssh/config are in the list.")


# --------------------------------------------------------------------------- sign-in


class _Notifier(QObject):
    wake = Signal()


_notifier: _Notifier | None = None
_last_prompt: dict[str, tuple[str, float]] = {}    # host -> (prompt, when answered)
_used_saved: dict[str, float] = {}                 # host -> when its saved password went


def _clean_prompt(prompt: str) -> str:
    """ssh's question without its "(user@host)" lead."""
    return re.sub(r"^\([^)]*\)\s*", "", prompt.strip()) or "Password:"


def _top_window() -> QWidget | None:
    app = QApplication.instance()
    if app is None:
        return None
    return app.activeModalWidget() or app.activeWindow()


def ask(q: sf.Question) -> str | None:
    """Show ssh's question; the answer, or None when cancelled."""
    parent = _top_window()
    if q.confirm:
        d = Dialog(parent, f"Connect to {q.host}?", width=520)
        d.text(f"This computer has not connected to the server {q.host} before. "
               "Connect only if you expect this server.")
        fp = re.search(r"key fingerprint is (\S+)", q.prompt)
        if fp:
            d.hint(f"Server key: {fp.group(1).rstrip('.')}")
        d.button("Cancel", d.reject)
        d.button("Connect", d.accept, default=True)
        ok = d.exec() == Dialog.DialogCode.Accepted
        d.deleteLater()
        return "yes" if ok else None
    text = _clean_prompt(q.prompt)
    # a password may be kept in the system's protected store when the person ticks
    # the box (qian 2026-12-17); one-time codes never
    a_password = q.secret and sp.is_password_question(text)
    keep = a_password and sp.available()
    saved = sp.get(q.host) if keep else None
    saved_refused = False
    if saved is not None:
        used = _used_saved.get(q.host)
        if used is None or time.monotonic() - used > 120:
            _used_saved[q.host] = time.monotonic()
            _last_prompt[q.host] = (q.prompt, time.monotonic())
            return saved                       # asked again soon after: refused
        saved_refused = True
    _used_saved.pop(q.host, None)
    d = Dialog(parent, f"Sign in to {q.host}", width=460)
    prev = _last_prompt.get(q.host)
    if saved_refused:
        warn = d.text("The saved password was not accepted. Type it again.")
        warn.setStyleSheet(f"color: {RED};")
    elif prev and prev[0] == q.prompt and time.monotonic() - prev[1] < 120:
        warn = d.text("That was not accepted. Try again.")
        warn.setStyleSheet(f"color: {RED};")
    d.text(text)
    field = QLineEdit(d)
    from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

    field.setFixedHeight(RAIL_FIELD_H + 8)
    if q.secret:
        field.setEchoMode(QLineEdit.EchoMode.Password)
    d.body.addWidget(field)
    remember = None
    if keep:
        remember = QCheckBox(f"Remember password in your {sp.store_name()}", d)
        remember.setChecked(saved is not None)
        d.body.addWidget(remember)
        d.hint("Sent to the server only. Saved on this computer only when ticked.")
    elif a_password:
        d.hint("Sent to the server only; never saved. " + sp.why_not())
    else:
        d.hint("Sent to the server only; never saved.")
    d.button("Cancel", d.reject)
    d.button("Sign in", d.accept, default=True)
    field.returnPressed.connect(d.accept)
    field.setFocus()
    ok = d.exec() == Dialog.DialogCode.Accepted
    answer = field.text()
    field.clear()
    if ok and remember is not None:
        if remember.isChecked():
            sp.save(q.host, answer)
        elif saved is not None:
            sp.forget(q.host)
    d.deleteLater()
    _last_prompt[q.host] = (q.prompt, time.monotonic())
    return answer if ok else None


def install(app) -> None:
    """Once, at start: ssh's questions are asked in the app's own window."""
    global _notifier
    if _notifier is not None or app is None:
        return
    _notifier = _Notifier(app)
    _notifier.wake.connect(_service, Qt.ConnectionType.QueuedConnection)
    sf.set_prompt_handler(ask, _notifier.wake.emit)
    app.aboutToQuit.connect(_on_quit)


def _on_quit() -> None:
    """Stop every connection, then let the folder listings still running end:
    Qt aborts ("quit unexpectedly") when a running QThread is destroyed."""
    try:
        sf.quit_all()
    except Exception:  # noqa: BLE001 - quitting goes on
        log.exception("Closing server connections")
    import warnings

    for job in list(_threads):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")      # PySide warns when none is connected
            try:
                job.done.disconnect()
            except (RuntimeError, TypeError):
                pass
        job.wait(5000)


def _service() -> None:
    try:
        sf.service_questions()
    except Exception:  # noqa: BLE001 - a Qt slot must not raise
        log.exception("ssh sign-in")


# --------------------------------------------------------------------------- server files


class ElideEdit(QLineEdit):
    """A text box that shows a long text shortened in the middle with … while it is
    not being edited, and the whole text when hovered or clicked (qian
    2026-12-17). ``full_text()`` is always the whole text."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._full = ""
        self._busy = False
        self._done_w = -1                     # width the shown text was fitted to
        self.textChanged.connect(self._changed)

    def full_text(self) -> str:
        return self.text() if self.hasFocus() else self._full

    def _changed(self, text: str) -> None:
        if self._busy:
            return
        self._full = text
        self.setToolTip("")
        if not self.hasFocus():
            QTimer.singleShot(0, self._elide)

    def _elide(self) -> None:
        try:
            if self.hasFocus():
                return
            self._done_w = self.width()
            room = max(30, self.contentsRect().width() - 10)
            shown = self.fontMetrics().elidedText(self._full, Qt.TextElideMode.ElideMiddle,
                                                  room)
            if shown != self.text():
                self._busy = True
                self.setText(shown)
                self._busy = False
            # the whole text on hover only when it is cut short (qian 2026-12-17)
            self.setToolTip(self._full if shown != self._full else "")
            self.setCursorPosition(0)
        except RuntimeError:                 # deleted meanwhile
            pass

    def focusInEvent(self, event) -> None:  # noqa: N802
        if self.text() != self._full:
            self._busy = True
            self.setText(self._full)
            self._busy = False
        super().focusInEvent(event)

    def focusOutEvent(self, event) -> None:  # noqa: N802
        super().focusOutEvent(event)
        self._full = self.text()
        self._elide()

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        if not self.hasFocus():
            self._elide()

    def paintEvent(self, event) -> None:  # noqa: N802
        # fitted while narrower (before the window was laid out, or while it had
        # the focus): fit again to the room it has now (qian 2026-12-17: use the
        # whole box before shortening)
        if self._done_w != self.width() and not self.hasFocus():
            QTimer.singleShot(0, self._elide)
        super().paintEvent(event)


def _elided_combo(combo) -> None:
    """``combo`` (editable) shows long names shortened in the middle."""
    combo.setLineEdit(ElideEdit(combo))
    combo.view().setTextElideMode(Qt.TextElideMode.ElideMiddle)


def _full(combo) -> str:
    le = combo.lineEdit()
    return (le.full_text() if isinstance(le, ElideEdit) else combo.currentText()).strip()



def remembered_servers() -> list[str]:
    raw = QSettings().value(SERVERS_KEY, []) or []
    if isinstance(raw, str):
        raw = [raw]
    return [str(x) for x in raw if str(x).strip()]


def _recent_folders(server: str) -> list[str]:
    raw = QSettings().value(RECENT_KEY + server, []) or []
    if isinstance(raw, str):
        raw = [raw]
    return [str(x) for x in raw if str(x).strip()]


def bookmarks(server: str) -> list[str]:
    """The folders bookmarked on ``server``, in the order they were added."""
    raw = QSettings().value(BOOKMARKS_KEY + server, []) or []
    if isinstance(raw, str):
        raw = [raw]
    return [str(x) for x in raw if str(x).strip()]


def set_bookmark(server: str, path: str, on: bool) -> None:
    keep = [x for x in bookmarks(server) if x != path]
    if on:
        keep.append(path)
    QSettings().setValue(BOOKMARKS_KEY + server, keep)


def _star_icon(on: bool):
    """A drawn star for the bookmark button (a ☆ text glyph looked bad on the Mac,
    qian 2026-12-17): grey outline, or filled amber when bookmarked."""
    import math

    from PySide6.QtCore import QPointF
    from PySide6.QtGui import QColor, QIcon, QPainter, QPainterPath, QPen, QPixmap

    side, scale = 16, 3
    pix = QPixmap(side * scale, side * scale)
    pix.fill(Qt.GlobalColor.transparent)
    pix.setDevicePixelRatio(scale)
    p = QPainter(pix)
    p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    path = QPainterPath()
    for k in range(10):
        r = 7.0 if k % 2 == 0 else 3.0
        a = -math.pi / 2 + k * math.pi / 5
        pt = QPointF(8 + r * math.cos(a), 8.6 + r * math.sin(a))
        path.moveTo(pt) if k == 0 else path.lineTo(pt)
    path.closeSubpath()
    pen = QPen(QColor("#c98f00" if on else "#7a7a7a"), 1.3)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    p.setPen(pen)
    p.setBrush(QColor("#f5b800") if on else Qt.BrushStyle.NoBrush)
    p.drawPath(path)
    p.end()
    return QIcon(pix)


def remember_server(server: str) -> None:
    keep = [server, *[s for s in remembered_servers() if s != server]][:MAX_SERVERS]
    QSettings().setValue(SERVERS_KEY, keep)


def server_choices() -> list[str]:
    """Servers typed before, then the Host names of ~/.ssh/config."""
    out = list(remembered_servers())
    try:
        out += [h for h in sf.ssh_hosts() if h not in out]
    except Exception:  # noqa: BLE001 - a broken config lists nothing
        pass
    return out


def _server_parts(server: str) -> tuple[str, str, int | None]:
    """``user@host:port`` typed in the Server box → (user, host, port)."""
    s = server.strip()
    if sf.is_sftp(s):
        t = sf.split(s)
        return t.user, t.host, t.port
    user, _, host = s.rpartition("@")
    port = None
    m = re.fullmatch(r"(.+):(\d+)", host)
    if m:
        host, port = m.group(1), int(m.group(2))
    return user, host, port


def _size_text(n) -> str:
    if n is None:
        return ""
    for unit, k in (("GB", 1e9), ("MB", 1e6), ("KB", 1e3)):
        if n >= k:
            return f"{n / k:.1f} {unit}"
    return f"{n} B"


def note(text: str) -> None:
    """One line in <web cache>/sftp.log (what Files on a server did, for finding
    problems on a real server); never a password."""
    try:
        path = wf.cache_root() / "sftp.log"
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.is_file() and path.stat().st_size > 1_000_000:
            path.unlink()
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(time.strftime("%Y-%m-%d %H:%M:%S ") + text + "\n")
    except OSError:
        pass


class _List(QThread):
    done = Signal(object, str, str)          # entries, error, address listed

    def __init__(self, url: str, parent=None) -> None:
        super().__init__(parent)
        self.url = url

    def run(self) -> None:
        t0 = time.monotonic()
        try:
            sf.forget_down(self.url)           # asked for: try the server again
            url = sf.real_url(self.url)       # ~ and .. worked out by the server
            got = sf.listdir(url)
            key = sf.split(url).key
            if key not in _places:
                try:
                    _places[key] = sf.places(url)
                except Exception:  # noqa: BLE001 - places are a help only
                    _places[key] = []
            note(f"listed {url}: {len(got)} entries, {time.monotonic() - t0:.2f} s")
            self.done.emit(got, "", url)
        except Exception as exc:  # noqa: BLE001 - shown in the window
            detail = getattr(exc, "detail", "") or ""
            note(f"failed {self.url}: {type(exc).__name__}: {exc} {detail}".strip())
            self.done.emit(None, str(exc) or type(exc).__name__, self.url)


_threads: list = []


class ServerFilesDialog(Dialog):
    """Folders and files on a server, to pick. ``mode`` "genome": one file;
    "tracks": several (Shift / ⌘-click)."""

    def __init__(self, parent: QWidget | None, mode: str = "tracks",
                 server: str = "") -> None:
        super().__init__(parent, "Files on a server", width=0)
        self.mode = mode
        self.picked: list[str] = []
        self._job: _List | None = None
        self._url = ""
        self.resize(640, 480)
        from editbrowser.widgets.genome_finder import app_combo, flat_view

        self.server = app_combo(self)
        self.server.setEditable(True)
        _elided_combo(self.server)
        self._typed_before = set(remembered_servers())
        for name in server_choices():
            self.server.addItem(name)
            where = self._where_text(name)
            if where:
                self.server.setItemData(self.server.count() - 1, where,
                                        Qt.ItemDataRole.ToolTipRole)
        self.server.setMinimumWidth(200)
        self.server.lineEdit().setPlaceholderText("name@server address")
        self.server.setToolTip(SERVER_TIP)
        # Folder: a box to type in, and a drop-down of the folders above this one,
        # the usual places (home, work, scratch) and recent folders (qian
        # 2026-12-17: "how to go to work/ur376715")
        self.folder_box = app_combo(self)
        self.folder_box.setEditable(True)
        _elided_combo(self.folder_box)
        self.folder_box.setInsertPolicy(self.folder_box.InsertPolicy.NoInsert)
        # bookmarks have no limit (Recent keeps 8): a long list scrolls, also on
        # macOS where a popup may otherwise grow to the screen (qian 2026-12-17)
        self.folder_box.setMaxVisibleItems(20)
        self.folder_box.setStyleSheet(self.folder_box.styleSheet()
                                      + "QComboBox { combobox-popup: 0; }")
        self.folder_box.view().setVerticalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self.folder_box.view().setMinimumWidth(340)
        self.folder = self.folder_box.lineEdit()
        self.folder.setPlaceholderText("~ (home folder)")
        self.folder_box.setToolTip("A folder on the server; the list holds the folders "
                                   "above this one, your work folders and recent ones")
        self.folder_box.activated.connect(self._place_picked)
        self.server.setFixedHeight(max(self.server.height(), 26))
        self.folder_box.setFixedHeight(self.server.height())
        # no List button (qian 2026-12-17: not useful): picking a server or a
        # folder lists it, Enter lists what was typed
        up = self.button("Up", self._up)
        self.foot.removeWidget(up)
        # bookmark the folder shown (qian 2026-12-17); bookmarks head the Folder list
        self.mark_btn = self.button("", self._toggle_bookmark)
        from PySide6.QtCore import QSize

        self.mark_btn.setIconSize(QSize(16, 16))
        self.foot.removeWidget(self.mark_btn)
        self.mark_btn.setStyleSheet(self.mark_btn.styleSheet()
                                    + "QPushButton { padding: 0px; min-width: 0px; }")
        self.mark_btn.setFixedWidth(max(32, self.server.height() + 8))
        self.mark_btn.setEnabled(False)
        self._show_mark()
        # Server with the buttons after it, the Folder on a row of its own so a
        # long path has room (qian 2026-12-17)
        grid = QGridLayout()
        grid.setHorizontalSpacing(8)
        grid.setVerticalSpacing(8)
        grid.addWidget(QLabel("Server", self), 0, 0)
        row = QHBoxLayout()
        row.setSpacing(8)
        row.addWidget(self.server, 1)
        row.addWidget(up)
        row.addWidget(self.mark_btn)
        grid.addLayout(row, 0, 1)
        grid.addWidget(QLabel("Folder", self), 1, 0)
        grid.addWidget(self.folder_box, 1, 1)
        grid.setColumnStretch(1, 1)
        self.body.addLayout(grid)
        # what a short name stands for (qian 2026-12-17: "I don't know which server
        # I am connecting to")
        self.where = QLabel("", self)
        self.where.setWordWrap(True)
        self.where.setStyleSheet("color: #888;")
        self.where.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.body.addWidget(self.where)
        # a password saved for this server, and a way to forget it (qian 2026-12-17)
        self.saved_note = QLabel("", self)
        self.saved_note.setStyleSheet("color: #888;")
        self.saved_note.setTextFormat(Qt.TextFormat.RichText)
        self.saved_note.linkActivated.connect(lambda _l: self._forget_password())
        self.saved_note.hide()
        self.body.addWidget(self.saved_note)
        self.server.currentTextChanged.connect(lambda _t: self._show_where())
        self.status = QLabel("", self)
        self.status.setWordWrap(True)
        self.status.setMinimumWidth(1)       # a long one-line text never widens the window
        self.status.setStyleSheet("color: #888;")
        # after a failed connection: try again without retyping (qian 2026-12-17)
        self.retry_btn = self.button("Try again", self._list_typed)
        self.foot.removeWidget(self.retry_btn)
        self.retry_btn.hide()
        status_row = QHBoxLayout()
        status_row.setSpacing(8)
        status_row.addWidget(self.status, 1)
        status_row.addWidget(self.retry_btn, 0, Qt.AlignmentFlag.AlignTop)
        self.body.addLayout(status_row)
        # seconds shown while connecting, so a server that cannot be reached
        # (no VPN at home) is seen to be waiting, not stuck
        self._connect_text = ""
        self._connect_label = ""
        self._connect_since = 0.0
        self._tick = QTimer(self)
        self._tick.setInterval(1000)
        self._tick.timeout.connect(self._show_connecting)
        self.files = QTreeWidget(self)
        self.files.setHeaderLabels(["Name", "Size"])
        self.files.setRootIsDecorated(False)
        self.files.setUniformRowHeights(True)
        self.files.setSelectionMode(
            QAbstractItemView.SelectionMode.SingleSelection if mode == "genome"
            else QAbstractItemView.SelectionMode.ExtendedSelection)
        self.files.setTextElideMode(Qt.TextElideMode.ElideMiddle)
        flat_view(self.files)
        head = self.files.header()
        head.setStretchLastSection(False)
        head.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(1, QHeaderView.ResizeMode.Interactive)
        head.resizeSection(1, 90)
        self.files.itemDoubleClicked.connect(self._open_item)
        self.files.itemSelectionChanged.connect(self._sel_changed)
        self.body.addWidget(self.files, 1)
        self.hint("Only the parts of a file you look at are read (BAM, bigWig, VCF and "
                  "indexed files; keep the index beside the file). Other files are "
                  "copied once.")
        # a new server, typed as name@address: a footer button on the left (qian
        # 2026-12-17: not a row of the drop-down)
        self.button(NEW_SERVER, self._new_server, left=True)
        # a copy on this computer (qian 2026-12-17), the index files with it
        self.down_btn = self.button("Download…", self._download, left=True)
        self.foot.removeWidget(self.down_btn)
        self.foot.insertWidget(1, self.down_btn)
        self.down_btn.setToolTip("Copy the picked files (and their index files) to "
                                 "this computer")
        self.down_btn.setEnabled(False)
        self._names: set[str] = set()
        self.button("Cancel", self.reject)
        self.use_btn = self.button("Open" if mode == "genome" else "Add", self._use,
                                   default=True)
        self.use_btn.setEnabled(False)
        self._icons = QFileIconProvider()
        self.server.lineEdit().returnPressed.connect(self._list_typed)
        self.folder.returnPressed.connect(self._list_typed)
        self.server.activated.connect(lambda _i: self._server_changed())
        # only a server used here before is listed at once; one that is only in
        # ~/.ssh/config waits until picked or Enter, so nothing connects unasked
        first = _full(self.server)
        if server:
            self.server.setEditText(server)
            first = server
        self._show_where()
        if server or (first and first in self._typed_before):
            self._server_changed()
        else:
            self.server.setEditText(first if first in self._typed_before else "")
            self.status.setText("Pick a server, or type one and press Enter.")

    # ---- where a name leads

    def _where_text(self, server: str) -> str:
        server = server.strip()
        if not server or server == NEW_SERVER:
            return NEW_HINT
        try:
            user, host, port = _server_parts(server)
            if not host:
                return ""
            text = sf.describe(user, host, port)
            d = sf.destination(user, host, port)
        except Exception:  # noqa: BLE001 - an unreadable name shows nothing
            return ""
        if not text:
            return ""
        if d and d.get("alias"):
            return f"{server} connects to {text} (set in your ~/.ssh/config)"
        return f"Connects to {text}"

    def _show_where(self) -> None:
        try:
            # the real address only on hover (qian 2026-12-17: drop the
            # "connects to" line); the grey line only explains a new server
            text = self._where_text(_full(self.server))
            new = text == NEW_HINT
            self.server.setToolTip(SERVER_TIP if new or not text else text)
            self.where.setText(text if new else "")
            self.where.setVisible(new)
            self._show_saved()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Server name")

    def _account(self) -> str:
        server = _full(self.server)
        if not server or server == NEW_SERVER:
            return ""
        user, host, _port = _server_parts(server)
        return (f"{user}@" if user else "") + host if host else ""

    def _show_saved(self) -> None:
        account = self._account()
        on = bool(account) and sp.available() and sp.has(account)
        if on:
            self.saved_note.setText(f"Password saved in your {sp.store_name()}. "
                                    "<a href='forget'>Forget it</a>")
        self.saved_note.setVisible(on)

    def _forget_password(self) -> None:
        try:
            sp.forget(self._account())
            self._show_saved()
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            log.exception("Forget password")

    # ---- listing

    def _new_server(self) -> None:
        self.server.setEditText("")
        self.folder.setText("~")
        self.files.clear()
        self._url = ""
        self.server.lineEdit().setFocus()
        self._show_where()
        self.status.setStyleSheet("color: #888;")
        self.status.setText("")
        self._sel_changed()

    def _server_changed(self) -> None:
        name = _full(self.server)
        self.folder.setText(str(QSettings().value(FOLDER_KEY + name, "~") or "~"))
        self._list_typed()

    def _address(self, folder: str) -> str | None:
        server = _full(self.server)
        if not server or server == NEW_SERVER:
            return None
        if sf.is_sftp(server):
            return server
        user, host, port = _server_parts(server)
        f = folder.strip() or "~"
        if f == "~" or f.startswith("~/"):
            f = "/" + f
        return sf.make_url(user, host, port, f)

    def _list_typed(self) -> None:
        try:
            url = self._address(self.folder.full_text())
            if url is None:
                self.status.setText("Type a server name first.")
                return
            self._list(url)
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            self._show_error(str(exc))

    def _list(self, url: str) -> None:
        # a new pick replaces the one still running: its late answer (or failure)
        # is dropped, and the line shows the new server at once (qian 2026-12-17)
        self._drop_job()
        t = sf.split(url)
        self.retry_btn.hide()
        if sf.is_connected(url):
            self.status.setStyleSheet("color: #888;")
            self.status.setText("Reading the folder…")
        else:
            # its own colour while connecting, red only when it failed (qian 2026-12-17)
            # all it knows (user, address, port), on one line (qian 2026-12-17)
            where = sf.describe(t.user, t.host, t.port)
            if where and t.host in where:
                self._connect_text = f"Connecting to {where}…"
            elif where:
                self._connect_text = f"Connecting to {t.host} ({where})…"
            else:
                self._connect_text = f"Connecting to {t.host}…"
            self._connect_label = t.label
            self._connect_since = time.monotonic()
            self.status.setStyleSheet(f"color: {CONNECTING};")
            self.status.setWordWrap(False)
            self._tick.start()
            self._show_connecting()
        self.files.setEnabled(False)
        job = _List(url)
        job.done.connect(self._listed)
        job.finished.connect(lambda: _threads.remove(job) if job in _threads else None)
        _threads.append(job)
        self._job = job
        job.start()

    def _fill_places(self, t) -> None:
        """The Folder list: this folder and the ones above it, the usual places
        and recent folders, each group under a grey title."""
        box = self.folder_box
        box.blockSignals(True)
        try:
            text = self.folder.full_text() if isinstance(self.folder, ElideEdit) else ""
            box.clear()
            model = box.model()

            def title(name: str) -> None:
                box.addItem(name)
                it = model.item(box.count() - 1)
                it.setEnabled(False)
                f = it.font()
                f.setBold(True)
                it.setFont(f)

            def add(label: str, path: str, depth: int = 0) -> None:
                box.addItem(("   " * depth) + label, path)
                if path not in label:      # no hover when the row shows it whole
                    box.setItemData(box.count() - 1, path, Qt.ItemDataRole.ToolTipRole)

            marks = bookmarks(_full(self.server))
            if marks:
                title("Bookmarks")
                for path in marks:
                    add(path, path)
            title("This folder and above")
            parts = [p for p in t.path.split("/") if p]
            chain = ["/"] + ["/" + "/".join(parts[:i]) for i in range(1, len(parts) + 1)]
            for depth, path in enumerate(chain):
                add(path if depth == 0 else path.rsplit("/", 1)[-1], path, depth)
            got = _places.get(t.key) or []
            if got:
                title("Places")
                for label, path in got:
                    add(f"{label}  ({path})", path)
            server = _full(self.server)
            recent = [x for x in _recent_folders(server)
                      if x != t.path and x not in marks]
            if recent:
                title("Recent")
                for path in recent:
                    add(path, path)
            box.setCurrentIndex(-1)
            self.folder.setText(text or t.path)
        finally:
            box.blockSignals(False)

    def _place_picked(self, i: int) -> None:
        try:
            path = self.folder_box.itemData(i)
            if not path:
                return
            self.folder.setText(str(path))
            self._list_typed()
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            self._show_error(str(exc))

    def _show_connecting(self) -> None:
        """The amber connecting line with its seconds, kept on one line: a long
        name is shortened in the middle."""
        secs = int(time.monotonic() - self._connect_since)
        signing = any(q.host == self._connect_label for q in list(sf._pending))
        tail = (" waiting for your sign-in" if signing else "") + (
            f"{',' if signing else ''} {secs} s" if secs >= 2 else "")
        fm = self.status.fontMetrics()
        room = self.status.width() - fm.horizontalAdvance(tail) - 6
        text = self._connect_text
        if self.status.isVisible() and room > 80:
            text = fm.elidedText(text, Qt.TextElideMode.ElideMiddle, room)
        self.status.setText(text + tail)

    def _stop_connecting(self) -> None:
        self._tick.stop()
        self.status.setWordWrap(True)

    def _show_error(self, text: str) -> None:
        self._stop_connecting()
        self.status.setStyleSheet(f"color: {RED};")
        self.status.setText(text)
        self.files.setEnabled(True)

    def _listed(self, entries, error: str, url: str) -> None:
        # the job is done once it answered (its thread may still be ending: asking
        # isRunning() here kept a double-clicked folder from opening, qian 2026-12-17)
        self._job = None
        self._stop_connecting()
        try:
            if error:
                self._show_error(error)
                self.retry_btn.show()
                return
            self._url = url
            t = sf.split(url)
            server = _full(self.server)
            remember_server(server)
            QSettings().setValue(FOLDER_KEY + server, t.path)
            recent = [t.path, *[x for x in _recent_folders(server) if x != t.path]]
            QSettings().setValue(RECENT_KEY + server, recent[:MAX_RECENT_FOLDERS])
            self.folder.setText(t.path)
            self._fill_places(t)
            self._show_mark()
            self.files.setEnabled(True)
            self.files.clear()
            dir_icon = self._icons.icon(QFileIconProvider.IconType.Folder)
            file_icon = self._icons.icon(QFileIconProvider.IconType.File)
            self._names = {e["name"] for e in entries}
            shown = [e for e in entries if not e["name"].startswith(".")
                     and not (not e["dir"] and e["name"].lower().endswith(INDEX_ENDINGS))]
            shown.sort(key=lambda e: (not e["dir"], e["name"].lower()))
            for e in shown:
                it = QTreeWidgetItem([e["name"], "" if e["dir"] else _size_text(e.get("size"))])
                it.setIcon(0, dir_icon if e["dir"] else file_icon)
                it.setData(0, Qt.ItemDataRole.UserRole, e["dir"])
                it.setData(1, Qt.ItemDataRole.UserRole, e.get("size"))
                it.setTextAlignment(1, Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.files.addTopLevelItem(it)
            n_dirs = sum(1 for e in shown if e["dir"])
            self.status.setStyleSheet("color: #888;")
            n_files = len(shown) - n_dirs
            parts = [f"{n} {w}{'' if n == 1 else 's'}"
                     for n, w in ((n_dirs, "folder"), (n_files, "file")) if n]
            self.status.setText(", ".join(parts) if parts else "This folder is empty.")
            self._sel_changed()
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            self._show_error(str(exc))

    def _show_mark(self) -> None:
        """An empty star to bookmark the folder shown, a filled one when it is
        bookmarked already."""
        if not self._url:
            self.mark_btn.setEnabled(False)
            self.mark_btn.setIcon(_star_icon(False))
            self.mark_btn.setProperty("bookmarked", False)
            self.mark_btn.setToolTip("Bookmark this folder")
            return
        on = sf.split(self._url).path in bookmarks(_full(self.server))
        self.mark_btn.setEnabled(True)
        self.mark_btn.setIcon(_star_icon(on))
        self.mark_btn.setProperty("bookmarked", on)
        self.mark_btn.setToolTip("Remove this bookmark" if on else
                                 "Bookmark this folder (bookmarks are listed first "
                                 "under Folder)")

    def _toggle_bookmark(self) -> None:
        try:
            if not self._url:
                return
            t = sf.split(self._url)
            server = _full(self.server)
            on = t.path not in bookmarks(server)
            set_bookmark(server, t.path, on)
            self._fill_places(t)
            self._show_mark()                # the star says it (no status line, qian)
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            self._show_error(str(exc))

    def _child(self, name: str) -> str:
        t = sf.split(self._url)
        return sf.make_url(t.user, t.host, t.port, t.path.rstrip("/") + "/" + name)

    def _up(self) -> None:
        try:
            if not self._url:
                return
            t = sf.split(self._url)
            parent = t.path.rstrip("/").rsplit("/", 1)[0] or "/"
            self._list(sf.make_url(t.user, t.host, t.port, parent))
        except Exception as exc:  # noqa: BLE001
            self._show_error(str(exc))

    def _open_item(self, it: QTreeWidgetItem, _col: int = 0) -> None:
        try:
            is_dir = it.data(0, Qt.ItemDataRole.UserRole)
            note(f"double-click {it.text(0)!r} folder={is_dir!r} busy={self._job is not None}")
            if is_dir:
                self.status.setStyleSheet("color: #888;")
                self.status.setText(f"Opening {it.text(0)}…")
                self._list(self._child(it.text(0)))
            else:
                self._use()
        except Exception as exc:  # noqa: BLE001
            note(f"open failed: {type(exc).__name__}: {exc}")
            self._show_error(str(exc))

    def _chosen_files(self) -> list[str]:
        return [self._child(it.text(0)) for it in self.files.selectedItems()
                if not it.data(0, Qt.ItemDataRole.UserRole)]

    def _picked_folder(self):
        items = self.files.selectedItems()
        if len(items) == 1 and items[0].data(0, Qt.ItemDataRole.UserRole):
            return items[0]
        return None

    def _sel_changed(self) -> None:
        folder = self._picked_folder() is not None
        self.use_btn.setText("Open folder" if folder
                             else "Open" if self.mode == "genome" else "Add")
        self.use_btn.setEnabled(folder or bool(self._chosen_files()))
        self.down_btn.setEnabled(bool(self._chosen_files()))

    def _download(self) -> None:
        """The picked files, each with its index files (.bai, .tbi, .fai…) when
        they are beside it, into a folder on this computer."""
        try:
            files = [it for it in self.files.selectedItems()
                     if not it.data(0, Qt.ItemDataRole.UserRole)]
            if not files:
                return
            from editbrowser.widgets import web_open as wo

            title = "Download from the server"
            names = [it.text(0) for it in files]
            total = sum(int(it.data(1, Qt.ItemDataRole.UserRole) or 0) for it in files)
            jobs = []
            for n in names:
                jobs.append(n)
                low = n.lower()
                extra = [n + x for x in INDEX_ENDINGS]
                if low.endswith(".bam"):
                    extra.append(n[:-4] + ".bai")
                jobs += [x for x in extra if x in self._names and x not in jobs]
            intro = (f"{len(names)} files" if len(names) > 1 else "") + \
                (f" and {len(jobs) - len(names)} index files" if len(jobs) > len(names)
                 else "")
            dest = wo.ask_download_place(self, title, names[0], total,
                                         intro=intro.strip().capitalize())
            if dest is None:
                return
            folder = dest.parent
            urls = [(self._child(n), folder / n) for n in jobs]

            def run(progress, cancel):
                done = 0
                for i, (url, to) in enumerate(urls):
                    progress(f"Downloading {to.name}", i / len(urls))
                    wf.download(url, to, cancel=cancel,
                                progress=lambda d, t, i=i: progress(
                                    f"Downloading {to.name}",
                                    (i + (d / t if t else 0)) / len(urls)))
                    done += 1
                return done

            def finished(n, error: str) -> None:
                if error:
                    QMessageBox.warning(self, title, f"The download stopped.\n\n{error}")
                    return
                QMessageBox.information(self, title, f"Saved {n} "
                                        f"file{'' if n == 1 else 's'} in {folder}.")

            wo.run_with_progress(self, title, "Downloading", run, finished)
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            self._show_error(str(exc))

    def _use(self) -> None:
        if self.focusWidget() in (self.folder, self.server.lineEdit(), self.folder_box):
            return                               # Return there lists (List)
        folder = self._picked_folder()
        if folder is not None:                   # Return or the button: go into it
            self._open_item(folder)
            return
        got = self._chosen_files()
        if not got:
            return
        self.picked = got[:1] if self.mode == "genome" else got
        self.accept()

    def _drop_job(self) -> None:
        """Forget the listing still running (it ends by itself, unheard)."""
        if self._job is not None:
            try:
                self._job.done.disconnect(self._listed)
            except (RuntimeError, TypeError):
                pass
            self._job = None

    def done(self, r: int) -> None:  # noqa: D102 - a running listing ends by itself
        self._drop_job()
        super().done(r)


def _part_title(text: str, dlg) -> QLabel:
    from editbrowser.widgets.dialogs import px_font

    lab = QLabel(text, dlg)
    lab.setFont(px_font(dlg, 15, px_font(dlg, 15).Weight.Bold))
    return lab


def add_server_section(dlg) -> None:
    """The private part of Open genome / Add tracks from the web (qian 2026-12-17:
    public and private apart): a server and Browse files…, which opens Files on a
    server there and puts the picked addresses into the address box."""
    from editbrowser.widgets.dialogs import footer_button
    from editbrowser.widgets.genome_finder import app_combo

    from PySide6.QtWidgets import QVBoxLayout

    box = QWidget(dlg)
    lay = QVBoxLayout(box)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(6)
    dlg.heading("Your own server (ssh)", layout=lay)
    lay.itemAt(lay.count() - 1).widget().setToolTip(
        "Files on a computer you reach with ssh, such as a cluster")
    combo = app_combo(box)
    combo.setEditable(True)
    _elided_combo(combo)
    combo.addItems(server_choices())
    combo.lineEdit().setPlaceholderText("name@server address")
    combo.setMinimumWidth(260)
    combo.setToolTip("A Host from your ~/.ssh/config, a server used before, or "
                     "name@address for a new one")
    remembered = set(remembered_servers())
    if _full(combo) not in remembered:
        combo.setEditText("")
    btn = footer_button("Browse files…", box, getattr(dlg, "c", None))
    btn.setAttribute(Qt.WidgetAttribute.WA_LayoutUsesWidgetRect)
    btn.setToolTip("List the folders on this server and pick files")
    btn.clicked.connect(lambda: pick_into(dlg, _full(combo)))
    combo.lineEdit().returnPressed.connect(btn.click)
    row = QHBoxLayout()
    row.setContentsMargins(0, 0, 0, 0)
    row.setSpacing(8)
    row.addWidget(combo, 1)
    row.addWidget(btn)
    lay.addLayout(row)
    # Public (common genomes, online lists) on top, Private (your own server)
    # under it, then the address box that serves both (qian 2026-12-17)
    def hairline() -> QWidget:
        line = QWidget(dlg)
        line.setFixedHeight(1)
        line.setStyleSheet("background: palette(midlight);")
        return line

    body = dlg.body
    at = getattr(dlg, "_addr_at", None)
    at = body.count() if at is None else at
    parts = [("space", 10), ("w", hairline()), ("space", 4),
             ("w", _part_title("Private", dlg)), ("w", box)]
    if at < body.count():
        parts += [("space", 10), ("w", hairline()), ("space", 4)]
    for kind, what in parts:
        if kind == "space":
            body.insertSpacing(at, what)
        else:
            body.insertWidget(at, what)
        at += 1
    body.insertWidget(0, _part_title("Public", dlg))
    dlg.server_combo = combo


def pick_into(dlg, server: str = "") -> None:
    """From Open genome / Add tracks from the web: pick files on a server and put
    their addresses into the window's address box."""
    try:
        genome = getattr(dlg, "mode", "") == "genome"
        d = ServerFilesDialog(dlg, "genome" if genome else "tracks", server)
        if d.exec() != Dialog.DialogCode.Accepted or not d.picked:
            return
        if genome:
            dlg.edit.setText(d.picked[0])
        else:
            cur = dlg.edit.toPlainText().rstrip()
            dlg.edit.setPlainText((cur + "\n" if cur else "") + "\n".join(d.picked))
    except Exception:  # noqa: BLE001 - a Qt slot must not raise
        log.exception("Server files")
