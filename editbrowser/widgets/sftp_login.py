"""Files on a server over ssh (sftp://): the sign-in window and Server files.

Sign-in: ssh asks its questions (password, one-time code, a new server's key)
through ``sftp_files``; ``install`` makes the app answer them in its own window,
on the window thread. Answers go straight to ssh and are never kept.

Server files: a window that lists folders on a server (a ``Host`` from
~/.ssh/config, or user@server) so files can be picked instead of typed. It is
opened from Open genome from the web and Add tracks from the web and puts the
picked ``sftp://`` addresses into their address box.
"""

from __future__ import annotations

import logging
import re
import time

from PySide6.QtCore import QObject, QSettings, Qt, QThread, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QFileIconProvider,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QWidget,
)

from editbrowser.backends import sftp_files as sf
from editbrowser.widgets.dialogs import Dialog

log = logging.getLogger(__name__)

SERVERS_KEY = "sftp/servers"          # servers typed before (newest first)
FOLDER_KEY = "sftp/folder/"           # + server: the folder last listed there
MAX_SERVERS = 12
# files never picked by hand: indexes sit beside their file and are found there
INDEX_ENDINGS = (".bai", ".csi", ".tbi", ".crai", ".fai", ".gzi")
RED = "#c0392b"


# --------------------------------------------------------------------------- sign-in


class _Notifier(QObject):
    wake = Signal()


_notifier: _Notifier | None = None
_last_prompt: dict[str, tuple[str, float]] = {}    # host -> (prompt, when answered)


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
    d = Dialog(parent, f"Sign in to {q.host}", width=460)
    prev = _last_prompt.get(q.host)
    if prev and prev[0] == q.prompt and time.monotonic() - prev[1] < 120:
        warn = d.text("That was not accepted. Try again.")
        warn.setStyleSheet(f"color: {RED};")
    d.text(text)
    field = QLineEdit(d)
    from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

    field.setFixedHeight(RAIL_FIELD_H + 8)
    if q.secret:
        field.setEchoMode(QLineEdit.EchoMode.Password)
    d.body.addWidget(field)
    d.hint("Sent to the server only; never saved.")
    d.button("Cancel", d.reject)
    d.button("Sign in", d.accept, default=True)
    field.returnPressed.connect(d.accept)
    field.setFocus()
    ok = d.exec() == Dialog.DialogCode.Accepted
    answer = field.text()
    field.clear()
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
    app.aboutToQuit.connect(sf.close_all)


def _service() -> None:
    try:
        sf.service_questions()
    except Exception:  # noqa: BLE001 - a Qt slot must not raise
        log.exception("ssh sign-in")


# --------------------------------------------------------------------------- server files


def remembered_servers() -> list[str]:
    raw = QSettings().value(SERVERS_KEY, []) or []
    if isinstance(raw, str):
        raw = [raw]
    return [str(x) for x in raw if str(x).strip()]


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


class _List(QThread):
    done = Signal(object, str, str)          # entries, error, address listed

    def __init__(self, url: str, parent=None) -> None:
        super().__init__(parent)
        self.url = url

    def run(self) -> None:
        try:
            url = sf.real_url(self.url)       # ~ and .. worked out by the server
            self.done.emit(sf.listdir(url), "", url)
        except Exception as exc:  # noqa: BLE001 - shown in the window
            self.done.emit(None, str(exc) or type(exc).__name__, self.url)


_threads: list = []


class ServerFilesDialog(Dialog):
    """Folders and files on a server, to pick. ``mode`` "genome": one file;
    "tracks": several (Shift / ⌘-click)."""

    def __init__(self, parent: QWidget | None, mode: str = "tracks") -> None:
        super().__init__(parent, "Files on a server", width=0)
        self.mode = mode
        self.picked: list[str] = []
        self._job: _List | None = None
        self._next = ""
        self._url = ""
        self.resize(640, 480)
        from editbrowser.widgets.genome_finder import app_combo, flat_view

        self.server = app_combo(self)
        self.server.setEditable(True)
        self.server.addItems(server_choices())
        self.server.setMinimumWidth(200)
        self.server.lineEdit().setPlaceholderText("server, or user@server")
        self.server.setToolTip("A Host from your ~/.ssh/config, or user@server. "
                               "Your ssh keys and settings are used.")
        self.folder = QLineEdit(self)
        self.folder.setPlaceholderText("~ (home folder)")
        self.folder.setToolTip("A folder on the server. ~ is your home folder.")
        self.server.setFixedHeight(max(self.server.height(), 26))
        self.folder.setFixedHeight(self.server.height())
        go = self.button("List", self._list_typed)
        self.foot.removeWidget(go)
        up = self.button("Up", self._up)
        self.foot.removeWidget(up)
        row = QHBoxLayout()
        row.setSpacing(8)
        row.addWidget(QLabel("Server", self))
        row.addWidget(self.server, 2)
        row.addWidget(QLabel("Folder", self))
        row.addWidget(self.folder, 3)
        row.addWidget(go)
        row.addWidget(up)
        self.body.addLayout(row)
        self.status = QLabel("", self)
        self.status.setWordWrap(True)
        self.status.setStyleSheet("color: #888;")
        self.body.addWidget(self.status)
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
        self.button("Cancel", self.reject)
        self.use_btn = self.button("Open" if mode == "genome" else "Add", self._use,
                                   default=True)
        self.use_btn.setEnabled(False)
        self._icons = QFileIconProvider()
        self.server.lineEdit().returnPressed.connect(self._list_typed)
        self.folder.returnPressed.connect(self._list_typed)
        self.server.activated.connect(lambda _i: self._server_changed())
        if self.server.count():
            self._server_changed()
        else:
            self.status.setText("Type a server name, then List.")

    # ---- listing

    def _server_changed(self) -> None:
        name = self.server.currentText().strip()
        self.folder.setText(str(QSettings().value(FOLDER_KEY + name, "~") or "~"))
        self._list_typed()

    def _address(self, folder: str) -> str | None:
        server = self.server.currentText().strip()
        if not server:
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
            url = self._address(self.folder.text())
            if url is None:
                self.status.setText("Type a server name first.")
                return
            self._list(url)
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            self._show_error(str(exc))

    def _list(self, url: str) -> None:
        if self._job is not None and self._job.isRunning():
            self._next = url                 # listed when this one is done
            return
        self._next = ""
        t = sf.split(url)
        self.status.setStyleSheet("color: #888;")
        self.status.setText("Reading the folder…" if sf.is_connected(url)
                            else f"Connecting to {t.host}…")
        self.files.setEnabled(False)
        job = _List(url)
        job.done.connect(self._listed)
        job.finished.connect(lambda: _threads.remove(job) if job in _threads else None)
        _threads.append(job)
        self._job = job
        job.start()

    def _show_error(self, text: str) -> None:
        self.status.setStyleSheet(f"color: {RED};")
        self.status.setText(text)
        self.files.setEnabled(True)

    def _listed(self, entries, error: str, url: str) -> None:
        if self._next:
            nxt, self._next = self._next, ""
            self._job = None
            self._list(nxt)
            return
        try:
            if error:
                self._show_error(error)
                return
            self._url = url
            t = sf.split(url)
            server = self.server.currentText().strip()
            remember_server(server)
            QSettings().setValue(FOLDER_KEY + server, t.path)
            self.folder.setText(t.path)
            self.files.setEnabled(True)
            self.files.clear()
            dir_icon = self._icons.icon(QFileIconProvider.IconType.Folder)
            file_icon = self._icons.icon(QFileIconProvider.IconType.File)
            shown = [e for e in entries if not e["name"].startswith(".")
                     and not (not e["dir"] and e["name"].lower().endswith(INDEX_ENDINGS))]
            shown.sort(key=lambda e: (not e["dir"], e["name"].lower()))
            for e in shown:
                it = QTreeWidgetItem([e["name"], "" if e["dir"] else _size_text(e.get("size"))])
                it.setIcon(0, dir_icon if e["dir"] else file_icon)
                it.setData(0, Qt.ItemDataRole.UserRole, e["dir"])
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
            if it.data(0, Qt.ItemDataRole.UserRole):
                self._list(self._child(it.text(0)))
            else:
                self._use()
        except Exception as exc:  # noqa: BLE001
            self._show_error(str(exc))

    def _chosen_files(self) -> list[str]:
        return [self._child(it.text(0)) for it in self.files.selectedItems()
                if not it.data(0, Qt.ItemDataRole.UserRole)]

    def _sel_changed(self) -> None:
        self.use_btn.setEnabled(bool(self._chosen_files()))

    def _use(self) -> None:
        got = self._chosen_files()
        if not got:
            return
        self.picked = got[:1] if self.mode == "genome" else got
        self.accept()

    def done(self, r: int) -> None:  # noqa: D102 - a running listing ends by itself
        if self._job is not None:
            try:
                self._job.done.disconnect(self._listed)
            except (RuntimeError, TypeError):
                pass
        super().done(r)


def pick_into(dlg) -> None:
    """From Open genome / Add tracks from the web: pick files on a server and put
    their addresses into the window's address box."""
    try:
        genome = getattr(dlg, "mode", "") == "genome"
        d = ServerFilesDialog(dlg, "genome" if genome else "tracks")
        if d.exec() != Dialog.DialogCode.Accepted or not d.picked:
            return
        if genome:
            dlg.edit.setText(d.picked[0])
        else:
            cur = dlg.edit.toPlainText().rstrip()
            dlg.edit.setPlainText((cur + "\n" if cur else "") + "\n".join(d.picked))
    except Exception:  # noqa: BLE001 - a Qt slot must not raise
        log.exception("Server files")
