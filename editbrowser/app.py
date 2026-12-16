"""Application startup, and the genome browser windows."""

from __future__ import annotations

import sys
from pathlib import Path

from editbrowser.qt_runtime import (
    APP_DISPLAY_NAME as APP_NAME,
    configure_qt_runtime,
    install_macos_stderr_fd_filter,
)

configure_qt_runtime()

from PySide6.QtCore import QObject, Qt, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QApplication, QFileDialog, QMainWindow, QMessageBox, QWidget

from editbrowser.backends import genome_tracks as gt
from editbrowser.ui.theme import application_stylesheet
from editbrowser.ui.theme_mode import apply_theme, load_accent_color

_FASTA_FILTER = ("Genomes (*.fa *.fasta *.fna *.fas *.fsa *.fa.gz *.fasta.gz *.fna.gz "
                 "*.fa.bgz *.2bit *.gb *.gbk *.gbff *.genbank *.gb.gz *.gbk.gz *.gbff.gz);;"
                 "FASTA (*.fa *.fasta *.fna *.fas *.fsa);;"
                 "Compressed FASTA (*.fa.gz *.fasta.gz *.fna.gz *.fa.bgz);;"
                 "2bit (*.2bit);;GenBank (*.gb *.gbk *.gbff *.genbank *.gz);;All files (*)")
_FONT_PT = 12


class WindowManager(QObject):
    """Opens genomes in browser windows; a window holds several genomes as tabs (on one
    side, or split into two)."""

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.windows: list[QMainWindow] = []

    def _style(self) -> str:
        return application_stylesheet(toolbar_font_pt=_FONT_PT, browser_panel_font_pt=_FONT_PT,
                                      accent=load_accent_color())

    def open_last(self) -> bool:
        """The tabs open last time (the one in front loads first); else the genome used
        last; the first time, or when they are gone, the browser with no genome yet
        (opened from there)."""
        from editbrowser.widgets.genome_browser_window import (
            recent_sessions,
            saved_layout,
            session_reference,
        )

        layout = saved_layout()
        if layout["sides"]:
            k = layout["active"]
            first = layout["sides"][k][layout["current"][k]]
            reference = session_reference(first)
            if reference is not None:
                self.show_genome(first, reference)
                win = self.window_of(first)
                if win is not None and hasattr(win, "restore_layout"):
                    win.restore_layout(layout)
                return True
        for session in recent_sessions():
            reference = session_reference(session)
            if reference is not None:
                self.show_genome(session, reference)
                return True
        return self.show_blank()

    def show_blank(self) -> bool:
        """Nothing to reopen: the browser window with no genome yet (choose one from
        File > Open genome…, the genome button, the Sessions list or by dropping a
        FASTA), rather than a bare file dialog with nothing behind it."""
        self.show_genome(None, None)
        return True

    def pick_genome(self, replace_window: QWidget | None = None) -> bool:
        name, _f = QFileDialog.getOpenFileName(replace_window, "Open a genome", "", _FASTA_FILTER)
        return bool(name) and self.open_reference(Path(name), replace_window)

    def open_path(self, path: Path) -> bool:
        """A reference FASTA or a browser session."""
        from editbrowser.widgets.genome_browser_window import session_reference

        path = Path(path).expanduser()
        suffix = path.suffix.lower()
        if suffix == ".rvmap":
            QMessageBox.warning(
                None, APP_NAME,
                f"Can't open {path.name}.\n\nIt is a mapping result. Open a genome (FASTA) or "
                "a browser session instead.")
            return False
        if gt.is_session_path(path):     # .rvgb, or a session IGV saved (.xml)
            reference = session_reference(path)
            if reference is None:
                QMessageBox.warning(None, APP_NAME,
                                    f"Can't find the genome of {path.name}.\n\n"
                                    "Its FASTA file may have moved or been renamed.")
                return False
            self.show_genome(path, reference)
            return True
        return self.open_reference(path)

    def open_reference(self, reference: Path, replace_window: QWidget | None = None) -> bool:
        from editbrowser.widgets.genome_browser_window import session_for

        try:
            # reopen the existing session of this reference (its tracks), else start one
            session, reference = session_for(
                reference, replace_window, is_open=lambda s: self.window_of(s) is not None)
        except gt.IndexCancelled:
            return False
        except (gt.TrackError, OSError) as exc:
            QMessageBox.warning(replace_window, APP_NAME, f"Could not open {reference.name}.\n\n{exc}")
            return False
        self.show_genome(session, reference, replace_window)
        return True

    def _visible(self) -> list[QMainWindow]:
        self.windows = [w for w in self.windows if w.isVisible()]
        return self.windows

    def _browsers(self) -> list[QMainWindow]:
        return [w for w in self._visible() if hasattr(w, "add_genome")]

    def window_of(self, session: Path) -> QMainWindow | None:
        """The window that has ``session`` open (as one of its tabs)."""
        session = Path(session)
        for w in self._browsers():
            if w.index_of_session(session) >= 0:
                return w
        return None

    def show_genome(self, session: Path | None, reference: Path | None,
                    replace_window: QWidget | None = None) -> None:
        """Opening a genome that is open brings its tab (and window) forward; another
        one opens as a new tab of ``replace_window``, or of the browser window open
        already, and only the first one gets a window of its own."""
        from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

        win = None if session is None else self.window_of(Path(session))
        if win is None and session is not None:
            if replace_window is not None and hasattr(replace_window, "add_genome") \
                    and replace_window.isVisible():
                win = replace_window
            elif self._browsers():
                win = self._browsers()[-1]
        if win is not None:
            tab = win.add_genome(session, reference, activate=True)
            win.open_session() if not win.isVisible() else win._ensure_loaded(tab)
            win.raise_()
            win.activateWindow()
            return
        app = QApplication.instance()
        app.setQuitOnLastWindowClosed(False)
        win = self._new_window(session, reference)
        win.open_session()
        app.setQuitOnLastWindowClosed(True)

    def _new_window(self, session: Path | None, reference: Path | None) -> QMainWindow:
        """A browser window, set up but not shown yet (also for a tab dragged out of
        a window, Chrome-like)."""
        from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

        win = GenomeBrowserWindow(session, reference, None)
        win.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose, True)
        win.setStyleSheet(self._style())
        win.openRequested.connect(self._open_file)
        win.genomeRequested.connect(lambda s_, w_=win: self._on_genome_requested(w_, s_))
        win.destroyed.connect(self._on_window_destroyed)
        win.new_window = lambda: self._new_window(None, None)
        self.windows.append(win)
        return win

    def _on_genome_requested(self, win, path) -> None:
        """A window asks for another genome (its drop-down, File > Open, the + of a tab
        bar): a session or a FASTA, opened as a new tab of that window; None asks for
        one."""
        if path is None:
            self.pick_genome(win)
            return
        win.open_genome_in(Path(path))

    def _on_window_destroyed(self, *_args) -> None:
        """Last browser gone: drop the offscreen GPU widget and leave the dock."""
        self.windows = [w for w in self.windows if w is not None]
        try:
            from shiboken6 import isValid

            self.windows = [w for w in self.windows if isValid(w) and w.isVisible()]
        except Exception:
            self.windows = [w for w in self.windows if w.isVisible()]
        if self.windows:
            return
        from editbrowser.ui import gpu_rects

        gpu_rects.shutdown()
        app = QApplication.instance()
        if app is not None and not app.closingDown():
            app.quit()

    def _open_file(self, path) -> None:
        path = Path(path)
        if gt.is_session_path(path):
            self.open_path(path)
        else:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))


# EditBrowser was GenomeBrowser until December 2026, GenomeFlow until November 2026
OLD_APP_NAMES = ("GenomeBrowser", "GenomeFlow")
_ADOPTED_KEY = "adopted_old_settings"


def adopt_old_settings(app: QApplication) -> None:
    """First start after a rename: copy the settings of GenomeBrowser (or, when there are
    none, GenomeFlow): recent sessions, open tabs, Display choices, team name, ...
    into EditBrowser's own, once. The old settings are left as they are. The old store is opened the same way Qt opened it
    then (same organization, old application name), so it is found on every platform."""
    from PySide6.QtCore import QSettings

    new = QSettings()
    if new.value(_ADOPTED_KEY, False, type=bool):
        return
    if not new.allKeys():
        for name in OLD_APP_NAMES:
            app.setApplicationName(name)
            try:
                old = QSettings()
                keys = old.allKeys()
                values = [(key, old.value(key)) for key in keys]
            finally:
                app.setApplicationName(APP_NAME)
            if values:
                for key, value in values:
                    new.setValue(key, value)
                break
    new.setValue(_ADOPTED_KEY, True)
    new.sync()


def set_app_icon(app: QApplication) -> None:
    """The EditBrowser icon (assets/app_icon) for every window and, on macOS, the Dock."""
    from PySide6.QtGui import QIcon

    folder = Path(__file__).resolve().parent / "assets" / "app_icon"
    icon = QIcon()
    for px in (16, 32, 64, 128, 256, 512, 1024):
        f = folder / f"editbrowser_{px}.png"
        if f.exists():
            icon.addFile(str(f))
    if not icon.isNull():
        app.setWindowIcon(icon)


def run_app(file: Path | None = None) -> int:
    # files are read on worker threads while the window is up; Python lets a thread
    # hold the interpreter 5 ms at a time by default, so the window answers the mouse
    # in jerks then: 1 ms keeps menus and hovers smooth while tracks load
    sys.setswitchinterval(0.001)
    from editbrowser.ui.gc_tuning import quiet_gc

    quiet_gc()
    argv = [APP_NAME, *sys.argv[1:]]
    from editbrowser.ui.platform import hide_system_edit_items

    hide_system_edit_items()        # no Start Dictation / Emoji & Symbols in Edit (macOS)
    app = QApplication(argv)
    install_macos_stderr_fd_filter()
    app.setApplicationName(APP_NAME)
    if sys.platform == "darwin":
        # elsewhere Qt adds " - EditBrowser" to every window title (qian 2026-12-16)
        app.setApplicationDisplayName(APP_NAME)
    set_app_icon(app)
    app.setOrganizationName("TEtrimmer")
    app.setOrganizationDomain("github.com/qjiangzhao/TEtrimmer")
    adopt_old_settings(app)
    apply_theme()
    # Settings > Theme on Same as system: follow the system's switch while running
    from editbrowser.ui.theme_mode import watch_system_theme

    watch_system_theme()
    # Display > Colours: Classic or Colour-blind safe, before anything is drawn
    from editbrowser.ui import palette

    palette.apply(palette.saved_scheme())
    # every tooltip as the rounded info window of the track names (not the system box)
    from editbrowser.widgets.track_item_popup import install_tooltip_cards

    install_tooltip_cards(app)
    # message boxes: the question in bold, the explanation in normal weight
    from editbrowser.ui.message_boxes import install_message_box_style

    install_message_box_style(app)
    # web addresses: paste or drop links, redraw when web pieces land (web_open.py)
    from editbrowser.widgets import web_open

    web_open.install(app)
    manager = WindowManager(app)
    opened = manager.open_path(file) if file is not None else manager.open_last()
    return app.exec() if opened else 0


def restart_command(argv: list[str] | None = None, executable: str | None = None,
                    platform: str | None = None) -> list[str]:
    """How to start EditBrowser again (Settings > Graphics asks for a restart): the
    same way it was started, without a file, so it reopens the tabs it had. On macOS
    started from EditBrowser.py, through its small app bundle (``open -n``) so the new
    window comes to the front."""
    import os

    argv = list(sys.argv if argv is None else argv)
    exe = executable or sys.executable
    platform = platform or sys.platform
    if getattr(sys, "frozen", False):
        return [exe]
    first = Path(argv[0]) if argv and argv[0] else None
    if first is None or first.name == "__main__.py" or first.suffix != ".py":
        return [exe, "-m", "editbrowser"]
    script = first.resolve()
    if platform == "darwin" and (os.environ.get("EDITBROWSER_BUNDLED")
                                 or os.environ.get("GENOMEBROWSER_BUNDLED")):
        bundle = script.parent / ".app" / "EditBrowser.app"
        if bundle.exists():
            return ["/usr/bin/open", "-n", str(bundle)]
    return [exe, str(script)]


def restart_app() -> bool:
    """Close every window the usual way (tabs, session and layout saved as on a normal
    quit), start EditBrowser again and quit. False (nothing done) when a window stayed
    open, e.g. its close was cancelled."""
    import os

    from PySide6.QtCore import QProcess

    app = QApplication.instance()
    if app is None:
        return False
    if "PYTEST_CURRENT_TEST" in os.environ:
        # never from a test: it started real EditBrowser apps that wrote the
        # user's own settings (Settings closed with a GPU change, 2026-12-16)
        return False
    for w in list(QApplication.topLevelWidgets()):
        try:
            if isinstance(w, QMainWindow) and w.isVisible() and not w.close():
                return False
        except RuntimeError:
            pass
    cmd = restart_command()
    ok, _pid = QProcess.startDetached(cmd[0], cmd[1:], os.getcwd())
    if not ok:
        return False
    app.quit()
    return True
