"""Several genomes in one window: tabs, a genome split into sides (up to six views of
it inside its tab), linked navigation, opening sessions from the Sessions rail, the
question before a tab closes, and unloading hidden tabs."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from PySide6.QtCore import QEvent, QPoint, Qt
from PySide6.QtTest import QTest

from editbrowser.backends import genome_tracks as gt


def _fasta(folder: Path, name: str, seq: str = "ACGT" * 2000) -> Path:
    path = folder / name
    path.write_text(">chr1\n" + seq + "\n>chr2\n" + seq[:4000] + "\n")
    return path


def _wait(qapp, cond, ms: int = 4000) -> bool:
    from PySide6.QtCore import QElapsedTimer

    t = QElapsedTimer()
    t.start()
    while not cond() and t.elapsed() < ms:
        qapp.processEvents()
    return cond()


def _session(fasta: Path) -> Path:
    return fasta.with_name(fasta.name + "_browser.ebsession")


@pytest.fixture
def isolated_settings(tmp_path, monkeypatch):
    """Keep recent genomes / open tabs out of the real settings."""
    from PySide6.QtCore import QSettings

    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope,
                      str(tmp_path / "settings"))
    QSettings().clear()
    yield
    QSettings().clear()


@pytest.fixture
def genomes(tmp_path):
    a = _fasta(tmp_path, "Csat_v2.fa")
    b = _fasta(tmp_path, "Ccart_v1.fa")
    c = _fasta(tmp_path, "Cpall_v1.fa")
    (tmp_path / "CroSat.bed").write_text("chr1\t10\t90\tCroSat1\n")
    return a, b, c


@pytest.fixture
def manager(qapp, isolated_settings):
    from editbrowser.app import WindowManager

    m = WindowManager()
    yield m
    for w in list(m.windows):
        try:
            w.close()
        except RuntimeError:
            pass
    qapp.processEvents()


def _names(win, pane=None) -> list[str]:
    return [t.reference.name for t in win.genome_tabs(pane)]


def test_another_genome_opens_as_a_tab_of_the_same_window(qapp, manager, genomes):
    a, b, _c = genomes
    assert manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)
    assert len(manager._visible()) == 1
    assert _names(win) == ["Csat_v2.fa", "Ccart_v1.fa"]
    assert win.windowTitle() == "Ccart_v1.fa"
    assert win.reference == b and win.session == _session(b)
    assert _wait(qapp, lambda: win._tab().loaded and win.panel.canvas.model is not None)
    # a genome that is open comes forward instead of opening twice
    manager.open_path(a)
    assert win.tab_widget.count() == 2 and win.reference == a
    # a genome opened from outside (command line, Finder) joins the window as a tab
    manager.open_path(_fasta(a.parent, "other.fa"))
    assert len(manager._visible()) == 1 and win.tab_widget.count() == 3


def test_closing_tabs(qapp, manager, genomes):
    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    bar = win.tab_widget.tabBar()
    plus = win._new_tab_button(win.tab_widget)
    # one genome: no tab bar (nor its +); a second genome brings it back
    assert bar.isHidden() and plus is not None and plus.isHidden()
    win.genomeRequested.emit(b)
    assert not bar.isHidden() and not plus.isHidden()
    win.close_tab(1)
    assert _names(win) == ["Csat_v2.fa"] and win.isVisible()
    assert bar.isHidden()
    win.close_tab(0)
    qapp.processEvents()
    assert not manager._visible()


def test_new_tab_plus_lines_up_with_the_tab_row(qapp, manager, genomes):
    """The + used to sit above the tab baseline (QTabWidget corner widget). Hosted
    in the tab bar it must share the tab row's vertical center."""
    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)
    win.show()
    qapp.processEvents()
    pane = win.tab_widget
    bar = pane.tabBar()
    plus = win._new_tab_button(pane)
    assert plus is not None and not plus.isHidden()
    bar._place_plus()
    qapp.processEvents()
    tab_cy = _body_cy(bar, 0)
    plus_cy = plus.geometry().center().y()
    assert abs(tab_cy - plus_cy) <= 1
    assert plus.geometry().right() <= bar.width()


def _body_cy(bar, i: int) -> int:
    """Centre of a tab's body: below the strip showing above the tab in front."""
    r = bar.tabRect(i)
    return r.top() + bar.TOP_GAP + (r.height() - bar.TOP_GAP) // 2


def test_tab_in_front_joins_the_bar_below_like_chrome(qapp, manager, genomes):
    """qian 2026-12-14: the tab in front is a rounded shape of the bar's colour that
    joins the bar below (Chrome); the others sit flat on a tinted strip."""
    from PySide6.QtWidgets import QTabBar

    a, b, c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    for f in (b, c):
        win.genomeRequested.emit(f)
    win.resize(1100, 500)
    win.show()
    pane = win.tab_widget
    pane.setCurrentIndex(1)
    qapp.processEvents()
    bar = pane.tabBar()
    strip, front = bar.colours()
    assert strip != front
    img = bar.grab().toImage()
    dpr = img.devicePixelRatio()

    def at(x, y):
        return img.pixelColor(int(x * dpr), int(y * dpr)).name()

    sel, other = bar.tabRect(1), bar.tabRect(0)
    bottom = bar.height() - 1
    # the tab in front: its colour from the bottom edge (joins the bar) to near its top
    assert at(sel.center().x(), bottom) == front.name()
    assert at(sel.center().x(), sel.top() + bar.TOP_GAP + 2) == front.name()
    # strip above it and behind the other tabs
    assert at(sel.center().x(), 1) == strip.name()
    base = bar._base_y()
    assert at(other.left() + bar.FOOT_R + 4, base - 1) == strip.name()
    # the strip ends on one line across the side (also left of the bar, under the
    # macOS window buttons): no step where the page reaches up under the bar
    bar.set_lead(40)
    qapp.processEvents()
    whole = pane.grab().toImage()
    d2 = whole.devicePixelRatio()
    y0 = bar.geometry().top() + bar._base_y()

    def last_strip_row(x):
        y = y0 + 2
        while y > 0 and whole.pixelColor(int(x * d2), int(y * d2)).name() != strip.name():
            y -= 1
        return y

    assert last_strip_row(10) == last_strip_row(bar.x() + other.left() + bar.FOOT_R + 4)
    bar.set_lead(0)
    # every × sits inside its tab's body, the + on the same line
    for i in range(bar.count()):
        g = bar.tabButton(i, QTabBar.ButtonPosition.RightSide).geometry()
        x = g.adjusted(0, bar.TOP_GAP, 0, 0)                # the × inside its margin
        assert bar.tabRect(i).contains(x) and x.top() >= bar.TOP_GAP
        assert x.right() < bar.tabRect(i).right() - bar.FOOT_R + 1
        assert abs(x.center().y() - _body_cy(bar, i)) <= 1
    assert bar.height() <= bar.TAB_H + 2
    # a small gap from the name to the × (qian 2026-12-14: it was too wide)
    from PySide6.QtGui import QFontMetrics

    f = bar.font()
    f.setWeight(f.Weight.DemiBold)
    r = bar.tabRect(1)
    name_end = r.left() + bar.FOOT_R + bar.TEXT_PAD + QFontMetrics(f).horizontalAdvance(
        bar.tabText(1))
    close = bar.tabButton(1, QTabBar.ButtonPosition.RightSide).geometry()
    assert 0 <= close.left() - name_end <= bar.CLOSE_GAP + 2
    # one tab row: split, the genome's sides are in its tab, the row stays as it is
    assert win.add_side() is not None and win.split and len(win._panes) == 1
    qapp.processEvents()
    assert win._panes[0].tabBar().active


def test_many_tabs_keep_the_plus_after_the_last_tab(qapp, manager, genomes, tmp_path):
    """With more genomes than fit, the tabs used to run under the + and the scroll
    arrows. Tabs now share the width (names shortened) and the + stays after the last."""
    a, _b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    for i in range(9):
        win.genomeRequested.emit(_fasta(tmp_path, f"Genome_with_a_long_name_{i}.fa"))
    win.resize(900, 600)
    win.show()
    qapp.processEvents()
    pane = win.tab_widget
    bar = pane.tabBar()
    plus = win._new_tab_button(pane)
    assert bar.count() == 10 and not plus.isHidden()
    bar._place_plus()
    qapp.processEvents()
    last = bar.tabRect(bar.count() - 1)
    # after the last tab's body (its rect also holds the foot curve)
    assert last.right() - bar.FOOT_R < plus.geometry().left()
    assert plus.geometry().right() <= bar.width()
    assert abs(_body_cy(bar, bar.count() - 1) - plus.geometry().center().y()) <= 1
    # a wider window gives the names their room back
    win.resize(2600, 600)
    qapp.processEvents()
    bar._place_plus()
    assert bar.tabRect(0).width() > last.width()
    assert bar.tabRect(bar.count() - 1).right() - bar.FOOT_R < plus.geometry().left()


def test_a_long_genome_name_makes_no_very_wide_tab(qapp, manager, genomes, tmp_path):
    """A long file name made its tab very wide. Tabs now stop at MAX_TAB_W (the name
    shortened in the middle), with the full name on the hover card."""
    a, _b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    long = _fasta(tmp_path, "879332ZR_3BT17600002_hqv1_chromosomes_renamed_T807.fasta")
    win.genomeRequested.emit(long)
    win.resize(2600, 600)
    win.show()
    qapp.processEvents()
    bar = win.tab_widget.tabBar()
    i = next(k for k in range(bar.count()) if "879332ZR" in bar.tabText(k))
    assert bar.tabRect(i).width() <= bar.MAX_TAB_W <= 300
    assert bar.tabRect(1 - i).width() < bar.MAX_TAB_W      # a short name keeps its size
    assert long.name in bar.tabToolTip(i)


def test_closing_a_tab_asks_first_and_takes_its_sides(qapp, manager, genomes, monkeypatch):
    """qian 2026-12-16: closing a tab asks Close / Save session as… / Cancel (not for
    the blank tab); Close other tabs asks once; a tab's sides close with it."""
    from PySide6.QtWidgets import QTabBar

    from editbrowser.widgets import genome_browser_window as gbw

    a, b, c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    for f in (b, c):
        win.genomeRequested.emit(f)
    win.show()
    tab_a = win._tab_of_session(_session(a))
    win.activate(tab_a)
    assert _wait(qapp, lambda: tab_a.loaded)
    side = win.add_side()
    assert side in tab_a.sides
    asked = []
    monkeypatch.setattr(gbw, "ask_close_tab",
                        lambda w, name, can_save=True: asked.append(name) or "cancel")
    pane = win._panes[0]
    pane.tabBar().tabButton(pane.indexOf(tab_a.holder),
                            QTabBar.ButtonPosition.RightSide).click()     # its ×
    assert asked == ["Csat_v2.fa"] and tab_a in win.genome_tabs()        # Cancel
    saved = []
    monkeypatch.setattr(gbw, "ask_close_tab", lambda *a_, **k: "save")
    monkeypatch.setattr(win, "save_session_as",
                        lambda path=None: saved.append(1) or Path("x.rvgb"))
    assert win.close_tab(pane.indexOf(tab_a.holder), pane)               # saved, closed
    assert saved and tab_a not in win.genome_tabs() and not tab_a.sides
    # the blank tab closes without a question
    monkeypatch.setattr(gbw, "ask_close_tab", lambda *a_, **k: pytest.fail("asked"))
    win._new_tab_button(pane).click()
    qapp.processEvents()
    assert win.blank
    assert win.close_tab(pane.currentIndex(), pane) and not win.blank
    # Close other tabs: one question for all of them, without Save session as…
    got = []
    monkeypatch.setattr(gbw, "ask_close_tab",
                        lambda w, name, can_save=True: got.append((name, can_save)) or "close")
    keep = win.genome_tabs()[0]
    win._close_others(keep)
    assert got == [("Cpall_v1.fa", False)] and win.genome_tabs() == [keep]


def test_tabs_go_up_into_the_title_bar_with_more_than_one_genome(qapp, manager, genomes,
                                                                 monkeypatch):
    """macOS: one genome keeps the normal title bar; two genomes (or two sides) put the
    tabs in the title bar after the window buttons, and the empty tab row moves the
    window. Elsewhere nothing changes."""
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.show()
    qapp.processEvents()
    win._update_tab_bars()
    assert not win._title_tabs                         # not macOS here: no-op
    monkeypatch.setattr(GenomeBrowserWindow, "_title_tabs_supported",
                        staticmethod(lambda: True))
    win._update_tab_bars()
    assert not win._title_tabs                         # one genome: normal title bar
    win.genomeRequested.emit(b)
    qapp.processEvents()
    assert win._title_tabs
    assert win.windowHandle().flags() & Qt.WindowType.ExpandedClientAreaHint
    bar = win._panes[0].tabBar()
    lead = GenomeBrowserWindow.TRAFFIC_LIGHTS_W
    assert bar.x() == lead                             # clear of the window buttons
    assert bar.geometry().right() <= win._panes[0].width() - 1
    win.resize(win.width() - 40, win.height())         # a new layout keeps the room
    qapp.processEvents()
    assert bar.x() == lead
    moved = []
    monkeypatch.setattr(type(win.windowHandle()), "startSystemMove",
                        lambda self: moved.append(1) or True)
    empty = QPoint(bar.width() - 3, bar.height() // 2)
    assert bar.tabAt(empty) < 0
    QTest.mousePress(bar, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, empty)
    assert moved == [1]
    tab0 = bar.tabRect(0).center()
    QTest.mousePress(bar, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, tab0)
    assert moved == [1]                                # a tab is not a drag area
    QTest.mousePress(win._panes[0], Qt.MouseButton.LeftButton,
                     Qt.KeyboardModifier.NoModifier, QPoint(20, bar.height() // 2))
    assert moved == [1, 1]                             # under the window buttons
    win.showFullScreen()                               # in and out of full screen: the
    qapp.processEvents()                               # room stays (no late flash)
    assert win._title_tabs and bar.x() == lead
    win.showNormal()
    qapp.processEvents()
    assert win._title_tabs and bar.x() == lead
    win.close_tab(1, win._panes[0])
    qapp.processEvents()
    assert not win._title_tabs and bar.lead == 0
    # the client area stays under the title bar and the content is kept below it:
    # taking the hint back left a dead second scroll bar on the Mac (qian 2026-12-22)
    assert win.windowHandle().flags() & Qt.WindowType.ExpandedClientAreaHint
    assert win.testAttribute(Qt.WidgetAttribute.WA_ContentsMarginsRespectsSafeArea)


def test_sessions_rail_opens_in_place_in_a_new_tab_or_a_new_window(qapp, manager, genomes):
    from editbrowser.widgets import genome_browser_window as gbw

    a, b, c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    for f in (b, c):
        gt.write_session(_session(f), f, [])
    rail = win.panel.sessions_panel
    # right-click > Open in new tab
    rail.openInRequested.emit(_session(b), "tab")
    assert _names(win) == ["Csat_v2.fa", "Ccart_v1.fa"] and win.reference == b
    # a click (Open) takes the place of the genome in front
    win.panel.sessions_panel.loadRequested.emit(_session(c))
    assert _names(win) == ["Csat_v2.fa", "Cpall_v1.fa"] and win.reference == c
    # Open in new window: a window of its own (sides show one genome only)
    win.panel.sessions_panel.openInRequested.emit(_session(b), "window")
    qapp.processEvents()
    assert not win.split and _names(win) == ["Csat_v2.fa", "Cpall_v1.fa"]
    new = [w for w in gbw.browser_windows() if w is not win]
    assert len(new) == 1 and _names(new[0]) == ["Ccart_v1.fa"]
    assert _wait(qapp, lambda: all(t.loaded for t in new[0]._visible_tabs()))
    new[0].close()


def test_a_session_asks_before_it_replaces_an_unsaved_view(qapp, manager, genomes,
                                                           monkeypatch):
    """qian 2026-12-16: opening a session in place of a view whose tracks are not
    saved as a session asks first (Open without saving / Cancel / Save session as…)."""
    from types import SimpleNamespace

    from editbrowser.widgets import genome_browser_window as gbw

    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    gt.write_session(_session(b), b, [])
    tab = win._tab()
    assert _wait(qapp, lambda: tab.loaded)
    # no tracks: nothing to lose, no question
    monkeypatch.setattr(gbw, "ask_replace_view", lambda *a_, **k: pytest.fail("asked"))
    assert win._may_replace(tab)
    shown = SimpleNamespace(blank=False, loaded=True, session=_session(a), sides=[],
                            reference=a,
                            panel=SimpleNamespace(canvas=SimpleNamespace(tracks=[1])))
    asked = []
    monkeypatch.setattr(gbw, "ask_replace_view",
                        lambda w, name: asked.append(name) or "cancel")
    assert not win._may_replace(shown) and asked == ["Csat_v2.fa"]
    monkeypatch.setattr(gbw, "ask_replace_view", lambda w, name: "open")
    assert win._may_replace(shown)
    # a saved session (not the genome's working file) is never asked about
    shown.session = a.with_name("mine.rvgb")
    monkeypatch.setattr(gbw, "ask_replace_view", lambda *a_, **k: pytest.fail("asked"))
    assert win._may_replace(shown)
    # Cancel keeps the view
    monkeypatch.setattr(win, "_may_replace", lambda t: False)
    win.panel.sessions_panel.loadRequested.emit(_session(b))
    assert _names(win) == ["Csat_v2.fa"]


def test_the_session_menu_offers_the_three_places(qapp, manager, genomes):
    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    gt.write_session(_session(b), b, [])
    rail = win.panel.sessions_panel
    menu = rail.session_menu(_session(b))
    assert [x.text() for x in menu.actions()] == [
        "Open", "Open in new tab", "Open in new window"]
    menu.actions()[1].trigger()
    assert _names(win) == ["Csat_v2.fa", "Ccart_v1.fa"]


def test_split_works_with_one_tab_and_sides_stay_in_their_tab(qapp, manager, genomes):
    """qian 2026-12-16: split only shows the same genome again; its sides live in its
    tab (other genomes are tabs or windows, never sides)."""
    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.show()
    first = win._tab()
    assert _wait(qapp, lambda: first.loaded)
    assert not hasattr(win, "move_to_other_side")
    win.split_action.trigger()
    assert win.split and len(win._panes) == 1 and len(first.sides) == 1
    assert win.genome_tabs() == [first]
    assert not win._panes[0].tabBar().isVisible()      # one genome: still no tab row
    win.genomeRequested.emit(b)                         # another genome: a tab
    tab_b = win._main(win._tab())
    assert tab_b is not first and not tab_b.sides and not win.split
    win.activate(first)
    assert win.split and first.sides[0].cell.isVisibleTo(win)
    win.unsplit()
    assert not win.split and not first.sides and len(win.genome_tabs()) == 2


def test_linked_sides_follow_each_other(qapp, manager, genomes):
    a, _b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.resize(2400, 900)                 # room for two views side by side
    win.show()
    assert _wait(qapp, lambda: win._tab().loaded)
    win.add_side()
    assert _wait(qapp, lambda: all(t.loaded and t.panel.canvas.model is not None
                                   for t in win._visible_tabs()))
    left, right = win._visible_tabs()
    win.link_action.setChecked(True)
    _wait(qapp, lambda: False, 200)        # both sides laid out
    left.panel.canvas.show_range(1000, 1400)
    qapp.processEvents()
    span = right.panel.canvas.visible_span()
    assert span is not None and abs(span[0] - 1000) < 60
    # not linked: the other side stays
    win.link_action.setChecked(False)
    left.panel.canvas.show_range(3000, 3400)
    qapp.processEvents()
    assert abs(right.panel.canvas.visible_span()[0] - 1000) < 60


def test_hidden_tabs_unload_and_load_again(qapp, manager, genomes, monkeypatch):
    from editbrowser.widgets import genome_browser_window as gbw

    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    first = win._tab()
    assert _wait(qapp, lambda: first.loaded and first.panel.canvas.model is not None)
    first.panel.canvas.show_range(2000, 2600)
    win.genomeRequested.emit(b)
    assert _wait(qapp, lambda: win._tab().loaded)
    # the tab in view never unloads
    assert not win.unload(win._tab())
    # recently hidden: kept; hidden long enough: unloaded, its place saved
    assert win.unload_idle_tabs() == 0
    monkeypatch.setattr(gbw, "UNLOAD_AFTER_S", 0)
    assert win.unload_idle_tabs() == 1
    assert first.asleep and not first.loaded
    data = gt.load_session_data(first.session)
    assert data["locus"].startswith("chr1:")
    # shown again: a fresh view, loaded from its session
    win.activate(first)
    assert _wait(qapp, lambda: first.loaded and first.panel is not None
                 and first.panel.canvas.model is not None)


def test_a_busy_tab_is_not_unloaded(qapp, manager, genomes, monkeypatch):
    from editbrowser.widgets import genome_browser_window as gbw

    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    first = win._tab()
    assert _wait(qapp, lambda: first.loaded)
    win.genomeRequested.emit(b)
    monkeypatch.setattr(gbw, "_busy", lambda panel: True)
    assert not win.unload(first) and not first.asleep


def test_tabs_come_back_next_time(qapp, manager, genomes):
    from editbrowser.app import WindowManager

    a, b, c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)
    win.genomeRequested.emit(c)
    win.activate(win._tab_of_session(_session(b)))
    win.close()
    qapp.processEvents()
    again = WindowManager()
    assert again.open_last()
    win2 = again.windows[0]
    assert len(win2._panes) == 1
    assert _names(win2) == ["Csat_v2.fa", "Ccart_v1.fa", "Cpall_v1.fa"]
    assert win2.reference == b                       # the tab in front
    # only the tab in front was loaded
    hidden = [t for t in win2.genome_tabs() if t not in win2._visible_tabs()]
    assert hidden and all(t.asleep for t in hidden)
    win2.close()
    qapp.processEvents()


def test_start_shows_the_browser_with_no_genome_first(qapp, isolated_settings, genomes):
    """Nothing to reopen: the browser window comes up with no genome (rail, toolbar,
    menus, an empty track area with a hint), not a bare file dialog; the genome chosen
    from it takes the empty tab's place."""
    from editbrowser.app import WindowManager

    manager = WindowManager()
    assert manager.open_last()
    assert len(manager.windows) == 1
    win = manager.windows[0]
    qapp.processEvents()
    assert win.isVisible() and win.blank and win.windowTitle() == "EditBrowser"
    assert "No genome open" in win.panel.canvas.empty_text
    for fill in (win._fill_file_menu, win._fill_bookmarks_menu, win._fill_genome_menu,
                 lambda: win.panel.fill_tracks_menu(win.tracks_menu)):
        fill()                                  # the menus work with no genome
    assert win.save_session_as("/nonexistent/x.rvgb") is None
    assert not win.panel.sessions_panel.store.isEnabled()
    win.genomeRequested.emit(genomes[0])
    qapp.processEvents()
    assert not win.blank and _names(win) == [genomes[0].name]
    assert not win._panes[0].tabBar().isVisible()          # one genome: no tab bar
    assert win._layout()["sides"] == [[str(win.session)]]
    win.close()


def test_a_fasta_opens_on_its_own_without_old_tracks(qapp, isolated_settings, genomes):
    """Opening a FASTA loads just the genome: the tracks of an earlier visit (kept in
    its own <fasta>_browser.ebsession) do not come back, and that working file is not
    listed under Sessions (a session loads only when one is chosen)."""
    from editbrowser.widgets import genome_browser_window as gbw

    a = genomes[0]
    bed = a.parent / "CroSat.bed"
    session = a.with_name(a.name + "_browser" + gt.SESSION_SUFFIX)
    gt.write_session(session, a, [{"path": str(bed)}])
    assert gbw.is_working_session(session)
    got, ref = gbw.session_for(a)
    assert (got, ref) == (session, a) and gt.read_session(session).get("tracks") == []
    saved = a.with_name("mine.rvgb")
    gt.write_session(saved, a, [])
    assert not gbw.is_working_session(saved)
    gbw.remember_session(session)
    gbw.remember_session(saved)
    from editbrowser.widgets.sessions_panel import SessionsPanel

    panel = SessionsPanel()
    panel.refresh(session)
    assert panel._paths == [saved]


def test_sessions_new_opens_a_blank_tab_not_a_genome_picker(qapp, manager, genomes):
    """Sessions > New: a blank tab where the genome is chosen, no file window (qian
    2026-11-25); the genome chosen there takes the blank tab's place, and a second New
    brings the blank tab forward instead of adding another."""
    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    asked = []
    win.genomeRequested.connect(lambda p: asked.append(p) if p is None else None)
    win.panel.sessions_panel.newRequested.emit()
    qapp.processEvents()
    assert asked == []                                   # no genome picker
    assert win.blank and win.tab_widget.count() == 2
    assert "No genome open" in win.panel.canvas.empty_text
    win.tab_widget.setCurrentIndex(0)
    win.panel.sessions_panel.newRequested.emit()         # again: the same blank tab
    qapp.processEvents()
    assert win.blank and win.tab_widget.count() == 2
    win.genomeRequested.emit(b)
    qapp.processEvents()
    assert not win.blank and _names(win) == ["Csat_v2.fa", "Ccart_v1.fa"]
    assert win.reference == b


def test_plus_opens_a_blank_tab_like_the_start_window(qapp, manager, genomes):
    """The + after the tabs: a blank tab on that side, as when the app starts with
    nothing to open (qian 2026-12-10), not the Open genome window; a second + shows
    the same blank tab; the next genome opened takes its place."""
    a, b, c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)
    asked = []
    win.genomeRequested.connect(lambda p: asked.append(p) if p is None else None)
    win._new_tab_button(win.tab_widget).click()
    qapp.processEvents()
    assert asked == []                                   # no genome picker
    assert win.blank and win.tab_widget.count() == 3
    assert win.tab_widget.tabText(2) == "No genome"
    win.tab_widget.setCurrentIndex(0)
    win._new_tab_button(win.tab_widget).click()          # again: the same blank tab
    qapp.processEvents()
    assert win.blank and win.tab_widget.count() == 3
    win.genomeRequested.emit(c)
    qapp.processEvents()
    assert not win.blank and win.tab_widget.count() == 3
    assert _names(win)[-1] == c.name


def test_side_panel_tabs_switch_with_ctrl_digit_keys(qapp, manager, genomes):
    """⌘1 … ⌘7 bring the side panel's tabs to the front; the key of the tab in front
    folds the panel to its tabs and opens it again; the wheel over the tabs steps;
    the keys are in View › Side panel, the tab hints and Help › Shortcuts."""
    from PySide6.QtCore import QPointF
    from PySide6.QtGui import QKeySequence, QWheelEvent

    from editbrowser.widgets.genome_navigator import RAIL_PAGE_KEYS, RAIL_PAGES
    from editbrowser.widgets.help_dialogs import SHORTCUTS

    a, _b, _c = genomes
    assert manager.open_path(a)
    win = manager.windows[0]
    win.show()
    assert _wait(qapp, lambda: win._front_rail() is not None)
    rail = win._front_rail()
    keys = [a.shortcut().toString() for a in win.rail_actions]
    assert keys == [QKeySequence(k).toString() for k in RAIL_PAGE_KEYS]
    assert [a.text() for a in win.rail_actions] == [t for _k, t in RAIL_PAGES]
    win.press_rail_page("find")
    assert rail.current_page() == "find" and not rail.folded
    win.rail_actions[2].trigger()                       # Curate (third, qian 2026-12-14)
    assert rail.current_page() == "curate"
    win.press_rail_page("curate")                       # its own key: fold
    assert rail.folded and rail.current_page() == "curate"
    win.press_rail_page("curate")                       # and open again
    assert not rail.folded
    win.press_rail_page("curate")
    win.press_rail_page("display")                      # another key opens it there
    assert not rail.folded and rail.current_page() == "display"

    tabs = rail.side_tabs
    native = QKeySequence("Ctrl+3").toString(QKeySequence.SequenceFormat.NativeText)
    assert tabs.keys[2] == native

    def wheel(dy: int) -> None:
        pos = QPointF(10, 10)
        ev = QWheelEvent(pos, QPointF(tabs.mapToGlobal(pos.toPoint())), QPoint(0, 0),
                         QPoint(0, dy), Qt.MouseButton.NoButton,
                         Qt.KeyboardModifier.NoModifier, Qt.ScrollPhase.NoScrollPhase,
                         False)
        tabs.wheelEvent(ev)

    wheel(-120)
    assert rail.current_page() == "sessions"            # the tab after Display
    wheel(60)
    assert rail.current_page() == "sessions"            # half a notch: not yet
    wheel(60)
    assert rail.current_page() == "display"

    win._fill_view_menu()
    side = [m for m in win.view_menu.actions() if m.text() == "Side panel tabs"]
    assert side and [x.text() for x in side[0].menu().actions()] == [
        t for _k, t in RAIL_PAGES]
    listed = {k for _s, _w, rows in SHORTCUTS for _t, ks in rows for k in ks}
    assert set(RAIL_PAGE_KEYS) <= listed


def test_sequence_search_does_not_stop_the_side_panel_getting_narrower(qapp, manager,
                                                                      genomes):
    """Find in Sequence (bases) shows Mismatches, Both strands and Save BED in a row;
    the row wraps instead of setting the panel's minimum width, so the panel can
    still be dragged narrow in that tab (it could not be before)."""
    from editbrowser.widgets.genome_navigator import FIND_SEQUENCE

    a, b, _c = genomes
    assert manager.open_path(a)
    win = manager.windows[0]
    win.resize(1500, 900)
    win.show()
    win.genomeRequested.emit(b)
    assert _wait(qapp, lambda: len(win.genome_tabs()) == 2)
    assert _wait(qapp, lambda: win._front_rail() is not None)
    rail = win._front_rail()
    before = rail.minimumSizeHint().width()
    win.press_rail_page("find")
    rail.find_track.setCurrentIndex(rail.find_track.findData(FIND_SEQUENCE))
    qapp.processEvents()
    assert rail.find_opts.isVisible()
    assert rail.minimumSizeHint().width() <= before
    split = rail.parentWidget()
    while split is not None and not hasattr(split, "moveSplitter"):
        split = split.parentWidget()
    split.moveSplitter(split.width(), 2)            # drag the panel as narrow as it goes
    qapp.processEvents()
    assert split.sizes()[2] <= before
    # the row wrapped onto two lines and nothing overlaps the line under it
    opts = rail.find_opts
    assert rail.find_save.geometry().bottom() <= opts.height()
    assert opts.geometry().bottom() < rail.find_count.geometry().top() or \
        not rail.find_count.isVisible()


def test_plus_sits_close_to_the_last_tab(qapp, manager, genomes):
    """The + was about 30 px past the last tab's × (qian 2026-12-16)."""
    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)
    win.show()
    qapp.processEvents()
    pane = win.tab_widget
    bar = pane.tabBar()
    plus = win._new_tab_button(pane)
    bar._place_plus()
    gap = plus.geometry().center().x() - bar.tabRect(bar.count() - 1).right()
    assert 0 < gap <= 10


def _mouse(bar, kind, x, y, buttons):
    from PySide6.QtCore import QPointF
    from PySide6.QtGui import QMouseEvent
    from PySide6.QtWidgets import QApplication

    btn = Qt.MouseButton.LeftButton if kind != QEvent.Type.MouseMove else Qt.MouseButton.NoButton
    ev = QMouseEvent(kind, QPointF(x, y), bar.mapToGlobal(QPointF(x, y)), btn, buttons,
                     Qt.KeyboardModifier.NoModifier)
    QApplication.sendEvent(bar, ev)


def _three_tabs(qapp, manager, genomes):
    a, b, c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.genomeRequested.emit(b)
    win.genomeRequested.emit(c)
    win.resize(1200, 700)
    win.show()
    qapp.processEvents()
    return win


def test_dragged_tab_slides_and_takes_its_new_place(qapp, manager, genomes):
    """Dragging a tab moves it under the pointer (Chrome-like), drawn by the bar
    itself: Qt's own moving-tab picture (a second name with a blue line) is off."""
    win = _three_tabs(qapp, manager, genomes)
    pane = win.tab_widget
    bar = pane.tabBar()
    assert not pane.isMovable()
    names = [bar.tabText(i) for i in range(3)]
    r0, r1 = bar.tabRect(0), bar.tabRect(1)
    y = r0.center().y()
    L = Qt.MouseButton.LeftButton
    _mouse(bar, QEvent.Type.MouseButtonPress, r0.center().x(), y, L)
    _mouse(bar, QEvent.Type.MouseMove, r0.center().x() + 20, y, L)
    assert bar._drag == 0 and bar._draw_rect(0).left() == r0.left() + 20
    # past the middle of the next tab: they change places, the page comes along
    x = r1.right() - 2
    _mouse(bar, QEvent.Type.MouseMove, x, y, L)
    assert [bar.tabText(i) for i in range(3)] == [names[1], names[0], names[2]]
    assert bar._drag == 1 and bar.currentIndex() == 1
    assert win._tab(1, pane).reference.name == names[0]
    # the dragged tab is still drawn under the pointer
    assert abs(bar._draw_rect(1).center().x() - (x - (r0.center().x() - r0.center().x()))) \
        <= r0.width()
    _mouse(bar, QEvent.Type.MouseButtonRelease, x, y, Qt.MouseButton.NoButton)
    assert bar._drag is None
    qapp.processEvents()


def test_tab_pulled_off_the_row_starts_a_drag_out(qapp, manager, genomes, monkeypatch):
    win = _three_tabs(qapp, manager, genomes)
    bar = win.tab_widget.tabBar()
    seen = []
    monkeypatch.setattr(win, "drag_tab_out", lambda b, i: seen.append((b, i)))
    r = bar.tabRect(2)
    L = Qt.MouseButton.LeftButton
    _mouse(bar, QEvent.Type.MouseButtonPress, r.center().x(), r.center().y(), L)
    _mouse(bar, QEvent.Type.MouseMove, r.center().x() + 10, r.center().y(), L)
    _mouse(bar, QEvent.Type.MouseMove, r.center().x() + 10, bar.height() + 80, L)
    assert seen == [(bar, 2)]


def test_tab_dropped_away_gets_its_own_window_with_its_view(qapp, manager, genomes):
    """A tab dragged out of the row: a new window with the same view (no reload)."""
    from PySide6.QtCore import QPoint

    win = _three_tabs(qapp, manager, genomes)
    tab = win._tab(1)
    win.activate(tab)
    qapp.processEvents()
    win._ensure_loaded(tab)
    qapp.processEvents()
    panel = tab.panel
    assert panel is not None
    win._finish_tab_drag(tab, None, QPoint(300, 300))
    qapp.processEvents()
    browsers = [w for w in manager.windows if w.isVisible()]
    assert len(browsers) == 2
    new = [w for w in browsers if w is not win][0]
    assert len(win._tabs) == 2 and tab not in win._tabs.values()
    assert list(new._tabs.values()) == [tab] and tab.panel is panel
    assert panel.window() is new and not any(t.blank for t in new._tabs.values())
    # the view now talks to its new window
    got_old, got_new = [], []
    win.openRequested.connect(got_old.append)
    new.openRequested.connect(got_new.append)
    panel.openRequested.emit("x.rvgb")
    assert got_new == ["x.rvgb"] and got_old == []
    # and the new window opens genomes as tabs of its own
    assert callable(new.new_window)


def test_tab_dropped_on_another_window_joins_its_row(qapp, manager, genomes):
    from PySide6.QtCore import QPoint

    win = _three_tabs(qapp, manager, genomes)
    first = win._tab(0)
    win._finish_tab_drag(first, None, QPoint(200, 200))
    qapp.processEvents()
    other = [w for w in manager.windows if w is not win and w.isVisible()][0]
    moving = win._tab(0)
    win._finish_tab_drag(moving, (other, other.tab_widget, 0), QPoint(0, 0))
    qapp.processEvents()
    assert other.genome_tabs()[0] is moving and len(other._tabs) == 2
    assert len(win._tabs) == 1


def test_tab_dropped_on_its_row_takes_that_place(qapp, manager, genomes):
    from PySide6.QtCore import QPoint

    win = _three_tabs(qapp, manager, genomes)
    pane = win._panes[0]
    t = win._tab(2)
    win._finish_tab_drag(t, (win, pane, 0), QPoint(0, 0))
    assert pane.indexOf(t.holder) == 0 and len(win._panes) == 1


def _gone(w) -> bool:
    from shiboken6 import isValid

    return not isValid(w) or not w.isVisible()


def _two_windows(qapp, manager, genomes):
    from PySide6.QtCore import QPoint

    win = _three_tabs(qapp, manager, genomes)
    win._finish_tab_drag(win._tab(0), None, QPoint(200, 200))
    qapp.processEvents()
    qapp.processEvents()
    other = [w for w in manager.windows if w is not win and w.isVisible()][0]
    return win, other


def test_one_genome_window_shows_its_tab_while_another_window_is_open(qapp, manager,
                                                                       genomes):
    """Chrome-like: a window with one genome keeps a tab to drag back or right-click
    while another window is open; alone again, the tab row goes."""
    win, other = _two_windows(qapp, manager, genomes)
    assert len(other._tabs) == 1 and other.tab_widget.tabBar().isVisible()
    # its last tab may leave for the other window, which it then joins; the empty
    # window closes
    assert other.can_drag_out()
    moving = other._tab(0)
    other._finish_tab_drag(moving, (win, win.tab_widget, 1), QPoint(0, 0))
    qapp.processEvents()
    qapp.processEvents()
    assert win.genome_tabs()[1] is moving and len(win._tabs) == 3
    assert _gone(other)
    qapp.processEvents()
    assert win.tab_widget.tabBar().isVisible()          # three genomes


def test_last_tab_dropped_nowhere_stays(qapp, manager, genomes):
    win, other = _two_windows(qapp, manager, genomes)
    t = other._tab(0)
    other._finish_tab_drag(t, None, QPoint(50, 50))
    qapp.processEvents()
    assert other.isVisible() and other._tab(0) is t


def test_tab_menu_moves_a_genome_to_another_window_or_a_new_one(qapp, manager, genomes):
    win, other = _two_windows(qapp, manager, genomes)
    menu = other.tab_menu_for(other.tab_widget, 0)
    texts = [a.text() for a in menu.actions()]
    assert "Move to window" in texts and "Move to new window" in texts
    new_act = [a for a in menu.actions() if a.text() == "Move to new window"][0]
    assert not new_act.isEnabled()                      # its only genome
    sub = [a for a in menu.actions() if a.text() == "Move to window"][0].menu()
    assert [a.text() for a in sub.actions()] == [win.window_label()]
    moving = other._tab(0)
    sub.actions()[0].trigger()
    qapp.processEvents()
    qapp.processEvents()
    assert moving in win.genome_tabs() and _gone(other)
    # and back out of a window with several genomes into a new window
    menu = win.tab_menu_for(win.tab_widget, 0)
    new_act = [a for a in menu.actions() if a.text() == "Move to new window"][0]
    assert new_act.isEnabled()
    new_act.trigger()
    qapp.processEvents()
    assert len([w for w in manager.windows if w.isVisible()]) == 2


def test_pulled_out_tab_window_follows_the_pointer_and_drops_back(qapp, manager, genomes):
    """Chrome-like: the pulled-out tab is a window following the pointer; over another
    window's tab row a line shows where it goes, let go there and it joins it."""
    from editbrowser.widgets import genome_browser_window as gbw

    win = _three_tabs(qapp, manager, genomes)
    tab = win._tab(2)
    new = win._tab_to_new_window(tab, QPoint(400, 300))
    qapp.processEvents()
    assert new is not None and new._tab(0) is tab
    follow = gbw._WindowFollow(new, tab)
    follow.start()
    far = QPoint(2000, 1500)
    follow.move_to(far)
    assert new.pos() == far - follow.off and follow.target is None
    bar = win.tab_widget.tabBar()
    over = bar.mapToGlobal(bar.tabRect(0).center() - QPoint(10, 0))
    follow.move_to(over)
    assert follow.target is not None and follow.target[0] is win
    assert bar.drop_x is not None
    follow.finish(over)
    qapp.processEvents()
    qapp.processEvents()
    assert win.genome_tabs()[0] is tab and len(win._tabs) == 3
    assert _gone(new) and bar.drop_x is None and not gbw._FOLLOW


def test_window_let_go_away_from_tab_rows_stays_where_it_is(qapp, manager, genomes):
    from editbrowser.widgets import genome_browser_window as gbw

    win = _three_tabs(qapp, manager, genomes)
    tab = win._tab(1)
    new = win._tab_to_new_window(tab, QPoint(400, 300))
    follow = gbw._WindowFollow(new, tab)
    follow.start()
    follow.move_to(QPoint(1500, 900))
    follow.finish(QPoint(1500, 900))
    qapp.processEvents()
    assert new.isVisible() and new._tab(0) is tab and len(win._tabs) == 2


def _span(tab):
    c = tab.panel.canvas
    return c.model.ref_id, c.visible_span()


def test_split_shows_the_genome_again_on_a_new_side(qapp, manager, genomes):
    """qian 2026-12-16: with one tab, Split did nothing. Now it adds a side with the
    genome in front again, at the same place; each side then has its own place, and
    the second view never writes the session. × on a side closes it."""
    a, _b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.resize(2000, 900)
    win.show()
    first = win._tab()
    assert _wait(qapp, lambda: first.loaded and first.panel.canvas.model is not None)
    first.panel.canvas.show_range(1000, 3000)
    qapp.processEvents()
    win.split_action.trigger()
    assert win.split and len(win._panes) == 1 and len(first.sides) == 1
    second = first.sides[0]
    assert second.mirror and second.session == first.session and second.owner is first
    assert win._tab() is second                   # the menus act on the new side
    assert _wait(qapp, lambda: second.loaded and second.panel.canvas.model is not None)
    _wait(qapp, lambda: False, 300)
    a0, b0 = first.panel.canvas.visible_span()
    a1, b1 = second.panel.canvas.visible_span()
    assert abs(a1 - a0) < 200 and abs(b1 - b0) < 200        # the same place to start
    assert second.panel.session_readonly and not first.panel.session_readonly
    second.panel.canvas.show_range(5000, 6000)               # its own place
    qapp.processEvents()
    assert first.panel.canvas.visible_span()[0] < 2000
    before = _session(a).read_text()
    second.panel._remember_tracks()
    assert _session(a).read_text() == before               # never written by the view
    assert win.index_of_session(first.session) == 0        # the genome's own tab
    assert json.loads(json.dumps(win._layout()))["sides"] == [[str(first.session)]]
    # headers: Side 1 (no ×), Side 2 (×), the side in use in the accent colour
    assert first.header.isVisibleTo(win) and second.header.isVisibleTo(win)
    assert first.header.label.text().startswith("Side 1")
    assert not first.header.close_btn.isVisibleTo(win)
    assert second.header.active and not first.header.active
    win.focus_view(first)
    assert first.header.active and win._tab() is first
    # the split button after the dot plot button splits too
    first.panel._split_btn.click()
    assert len(first.sides) == 2
    # × closes that side
    second.header.close_btn.click()
    assert first.sides and second not in first.sides
    win.unsplit()
    assert not win.split and win.genome_tabs() == [first]
    assert not first.header.isVisibleTo(win)


def test_up_to_six_sides_in_rows(qapp, manager, genomes):
    """Up to six sides: three side by side, four as 2 x 2, five and six as two rows
    of three. They belong to the genome's tab."""
    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.resize(2100, 1000)
    win.show()
    first = win._tab()
    assert _wait(qapp, lambda: first.loaded)
    for n in range(2, 7):
        assert win.add_side() is not None
        assert len(first.sides) + 1 == n
        _wait(qapp, lambda: False, 50)
        rows = win.side_rows()
        assert [len(r) for r in rows] == {2: [2], 3: [3], 4: [2, 2], 5: [3, 2],
                                          6: [3, 3]}[n]
        if n >= 4:
            ys = [v.cell.mapTo(win, QPoint(0, 0)).y() for v in rows[0]]
            assert len(set(ys)) == 1
            assert min(v.cell.mapTo(win, QPoint(0, 0)).y() for v in rows[1]) > ys[0]
    assert win.add_side() is None and len(first.sides) == 5        # six at most
    win._fill_view_menu()
    assert not win.split_action.isEnabled() and win.unsplit_action.isEnabled()
    menu = win.tab_menu_for(win._panes[0], 0)
    texts = [x.text() for x in menu.actions()]
    assert "Split" in texts and "Unsplit" in texts
    assert not any(t.startswith("Move to side") or t == "Move to a new side" for t in texts)
    # another genome opens as a tab of its own, with one view
    win.genomeRequested.emit(b)
    tab_b = win._main(win._tab())
    assert tab_b is not first and not tab_b.sides and win.side_rows() == [[tab_b]]
    win.activate(first)
    # × on a side closes that side only
    win.close_side(first.sides[-1])
    assert [len(r) for r in win.side_rows()] == [3, 2]
    win.close_side(first.sides[-1])
    assert [len(r) for r in win.side_rows()] == [2, 2]
    win.unsplit()
    assert len(win._panes) == 1 and not first.sides and len(win.genome_tabs()) == 2


def test_closing_a_genome_tab_closes_its_sides(qapp, manager, genomes):
    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.show()
    win.genomeRequested.emit(b)
    first = win._tab_of_session(_session(a))
    win.activate(first)
    assert _wait(qapp, lambda: first.loaded)
    second = win.add_side(first)
    assert _wait(qapp, lambda: second.loaded)
    win.close_tab(win._panes[0].indexOf(first.holder), win._panes[0])
    assert not first.sides and second.panel is None
    assert win._tab_of_session(_session(a)) is None and _names(win) == ["Ccart_v1.fa"]
    assert not win.split




def test_closing_a_tab_leaves_one_scroll_bar_per_view(qapp, manager, genomes):
    """After a tab closes, the view left has one horizontal scroll bar on screen and
    nothing of the closed tab's view is left (qian 2026-12-22: a second, dead scroll
    bar under the real one after an online genome's tab was closed)."""
    from PySide6.QtWidgets import QScrollBar

    from editbrowser.widgets.contig_view import ContigViewPanel

    a, b, _c = genomes
    manager.open_path(a)
    win = manager.windows[0]
    win.show()
    win.genomeRequested.emit(b)
    qapp.processEvents()
    tabs = win.genome_tabs()
    assert len(tabs) == 2
    closed = tabs[1].panel
    pane, index = win._tab_place(tabs[1])
    assert win.close_tab(index, pane, ask=False)
    qapp.processEvents()
    panels = [p for p in win.findChildren(ContigViewPanel) if p.isVisible()]
    assert len(panels) == 1 and panels[0] is not closed
    bars = [s for s in win.findChildren(QScrollBar)
            if s.isVisible() and s.orientation() == Qt.Orientation.Horizontal
            and panels[0].canvas.isAncestorOf(s)]
    assert len(bars) == 1
    every = [s for s in win.findChildren(QScrollBar)
             if s.isVisible() and s.orientation() == Qt.Orientation.Horizontal]
    assert every == bars                               # none of the closed view's
