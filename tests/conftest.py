"""Shared pytest fixtures for EditBrowser tests."""

from __future__ import annotations

import os

import pytest

# Headless-friendly Qt for dialog / widget tests in CI and sandboxes.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


@pytest.fixture(scope="session")
def qapp():
    """Session-scoped QApplication for widget tests."""
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance()
    if app is None:
        app = QApplication([])
    import sys

    if sys.platform == "win32":
        # the app always draws with Fusion (theme_mode.apply_theme); without it the
        # tests on Windows measured the native Windows style, whose controls are wider
        from PySide6.QtWidgets import QStyleFactory

        app.setStyle(QStyleFactory.create("Fusion"))
    return app


@pytest.fixture(autouse=True)
def _close_left_windows():
    """After each test, windows it left open are closed and deleted. Before, every
    browser window of earlier tests stayed alive in the worker: memory grew through
    the run, and a theme switch (which restyles every widget) then ran out of memory
    on the CI machines and the worker crashed."""
    yield
    from PySide6.QtCore import QCoreApplication, QEvent
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance()
    if app is None:
        return
    for w in list(app.topLevelWidgets()):
        try:
            w.close()
            w.deleteLater()
        except RuntimeError:                  # already deleted on the C++ side
            pass
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    app.processEvents()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    # a test that switched to dark and did not switch back: the next starts light
    from editbrowser.ui import palette

    if palette.is_dark():
        from editbrowser.ui import theme_mode

        theme_mode.switch_theme("light", save=False)


@pytest.fixture(autouse=True)
def _own_settings(tmp_path_factory):
    """Each test starts with empty settings of its own. QSettings is one file for
    the whole run (and is kept between runs), so a setting one test saved (recent
    genomes, Display choices, track heights) changed what later tests saw, and the
    result depended on which tests ran before."""
    from PySide6.QtCore import QSettings

    folder = tmp_path_factory.mktemp("settings")
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(folder))
    yield


@pytest.fixture(autouse=True)
def _no_restart(monkeypatch):
    """Closing Settings after a GPU change asks to restart, and the tests answer Yes:
    that started real EditBrowser apps (with the user's own settings). Never here."""
    import editbrowser.app as app_mod

    monkeypatch.setattr(app_mod, "restart_app", lambda: False)
    # closing a tab and replacing an unsaved view ask first: the tests answer for
    # them (a test of the question patches these itself)
    import editbrowser.widgets.genome_browser_window as gbw

    monkeypatch.setattr(gbw, "ask_close_tab", lambda *a, **k: "close")
    monkeypatch.setattr(gbw, "ask_replace_view", lambda *a, **k: "open")
    yield


@pytest.fixture(autouse=True)
def _rail_starts_on_browse(_own_settings):
    """Every test starts with the rail on its Browse page, unfolded (the page in
    front is remembered between runs of the app)."""
    from PySide6.QtCore import QSettings

    from editbrowser.widgets.genome_navigator import RAIL_FOLDED_KEY, RAIL_PAGE_KEY

    for key in (RAIL_PAGE_KEY, RAIL_FOLDED_KEY):
        QSettings().remove(key)
    yield


@pytest.fixture(autouse=True)
def _message_boxes_never_wait(monkeypatch):
    """A message box would wait for a click nobody makes (offscreen): the test then
    hung with no output. Instead its text goes to stderr (pytest shows it with the
    failure) and it answers Ok (Yes to a question). Tests that check a box patch
    QMessageBox themselves; theirs wins."""
    import sys

    from PySide6.QtWidgets import QMessageBox

    def box(kind):
        def show(_parent, title, text, *args, **kwargs):
            print(f"[QMessageBox.{kind}] {title}: {text}", file=sys.stderr)
            if kind == "question":
                return QMessageBox.StandardButton.Yes
            return QMessageBox.StandardButton.Ok
        return staticmethod(show)

    for kind in ("warning", "critical", "information", "question"):
        monkeypatch.setattr(QMessageBox, kind, box(kind))
    yield


@pytest.fixture(autouse=True)
def _team_windows_never_wait(monkeypatch):
    """The Sync preview and the name window would wait for a click offscreen: Sync
    goes ahead, and the name comes from QInputDialog (which tests patch)."""
    from editbrowser.widgets import team_safety as ts

    monkeypatch.setattr(ts.TeamSafety, "ask_sync_preview", lambda self, info: True)
    # "Take block K?" after an edit in a free block: Not now (qian 2026-11-26)
    from editbrowser.widgets.team_ui import TeamMenu

    monkeypatch.setattr(TeamMenu, "ask_take_block", lambda self, gene, k: False)

    # the name window goes through QInputDialog here, which tests patch
    from editbrowser.widgets import team_ui

    def name_window(owner, *, title="", subtitle="", names=None, last="", **_k):
        if names:
            name, ok = team_ui.QInputDialog.getItem(owner, title, subtitle, names,
                                                    names.index(last) if last in names
                                                    else 0, False)
        else:
            name, ok = team_ui.QInputDialog.getText(owner, title, subtitle, text=last)
        return name.strip() if ok and name else ""

    monkeypatch.setattr(team_ui, "ask_name_window", name_window)

    def team_setup(owner, *, last="", ask_name=True, blocks=True, **_k):
        name = name_window(owner, title="Team", subtitle="", last=last) if ask_name else "-"
        if not name:
            return "", None, ""
        size = None
        if blocks:
            size, ok = team_ui.QInputDialog.getInt(owner, "Block size", "", 300, 200,
                                                   100000, 50)
            size = int(size) if ok else 0
        folder = team_ui.QFileDialog.getExistingDirectory(owner, "")
        return ("" if name == "-" else name), size, folder or ""

    monkeypatch.setattr(team_ui, "ask_team_setup", team_setup)

    def join_paths(owner):
        shared, _f = team_ui.QFileDialog.getOpenFileName(owner, "", "", "")
        if not shared:
            return "", ""
        folder = team_ui.QFileDialog.getExistingDirectory(owner, "")
        return (shared, folder) if folder else ("", "")

    monkeypatch.setattr(team_ui, "ask_join_paths", join_paths)
    yield




# pysam / pyBigWig do not install on Windows. Many tests make their BAM files with
# pysam; there such a test is skipped. The app itself must never need them: when the
# missing module was imported by app code (not by the test), the test still fails.
_OPTIONAL_TEST_MODULES = ("pysam", "pyBigWig")


def _missing_in_test_code(excinfo) -> str | None:
    exc = excinfo.value
    if not isinstance(exc, ImportError) or (exc.name or "").split(".")[0] not in \
            _OPTIONAL_TEST_MODULES:
        return None
    here = os.path.dirname(os.path.abspath(__file__))
    app = os.path.join(os.path.dirname(here), "editbrowser")
    last = None
    for entry in excinfo.traceback:
        path = os.path.abspath(str(entry.path))
        if path.startswith(here) or path.startswith(app):
            last = path
    return exc.name if last is not None and last.startswith(here) else None


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    rep = outcome.get_result()
    if rep.failed and call.excinfo is not None:
        name = _missing_in_test_code(call.excinfo)
        if name:
            rep.outcome = "skipped"
            rep.longrepr = (str(item.path), item.location[1] or 0,
                            f"Skipped: the test makes its files with {name}, "
                            "which is not installed")
