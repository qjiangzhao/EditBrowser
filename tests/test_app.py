"""Opening files from the command line: the windows the app makes."""

from __future__ import annotations

from PySide6.QtCore import QLoggingCategory
from PySide6.QtWidgets import QMessageBox

from editbrowser.app import WindowManager
from editbrowser.backends import genome_tracks as gt


def _fasta(tmp_path):
    path = tmp_path / "g.fa"
    path.write_text(">chr1\n" + "ACGT" * 100 + "\n")
    return path


def test_fasta_opens_a_window_and_writes_a_session(qapp, tmp_path):
    manager = WindowManager()
    assert manager.open_path(_fasta(tmp_path))
    win = manager.windows[0]
    assert win.windowTitle() == "g.fa"
    assert (tmp_path / "g.fa_browser.ebsession").is_file()
    assert manager.open_path(win.session) and len(manager.windows) == 1    # same window
    win.close()


def test_closing_the_last_window_shuts_down_the_gpu_widget(qapp, tmp_path, monkeypatch):
    """A shown parentless GPU widget would otherwise leave EditBrowser in the dock."""
    from editbrowser.ui import gpu_rects

    stopped = []
    monkeypatch.setattr(gpu_rects, "shutdown", lambda: stopped.append(True))
    manager = WindowManager()
    assert manager.open_path(_fasta(tmp_path))
    win = manager.windows[0]
    win.close()
    qapp.processEvents()
    assert stopped


def test_session_without_its_reference_says_so(qapp, tmp_path, monkeypatch):
    fasta = _fasta(tmp_path)
    session = tmp_path / "s.rvgb"
    gt.write_session(session, fasta, [])
    fasta.unlink()
    said = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a: said.append(a[2]))
    assert not WindowManager().open_path(session)
    assert "s.rvgb" in said[0]


def test_pointer_messages_stay_out_of_the_terminal(qapp):
    category = QLoggingCategory("qt.pointer.dispatch")
    assert not category.isDebugEnabled() and not category.isWarningEnabled()


def test_submenus_open_quickly(qapp):
    from PySide6.QtWidgets import QStyle

    from editbrowser.ui.theme_mode import apply_theme

    apply_theme("light")
    delay = qapp.style().styleHint(QStyle.StyleHint.SH_Menu_SubMenuPopupDelay)
    assert delay <= 50
