"""The menu bar as the complete index, each side panel tab with a menu of the same
name, Settings for what is set once (qian 2026-12-13, plan "Menus and side panel")."""

from __future__ import annotations

import pytest
from PySide6.QtGui import QKeySequence

from editbrowser.backends import genome_tracks as gt


def _wait(qapp, cond, ms: int = 4000) -> bool:
    from PySide6.QtCore import QElapsedTimer

    t = QElapsedTimer()
    t.start()
    while not cond() and t.elapsed() < ms:
        qapp.processEvents()
    return cond()


@pytest.fixture
def win(qapp, tmp_path):
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 3000 + "\n")
    ann = tmp_path / "ann.gff3"
    ann.write_text("chr1\t.\tgene\t1001\t1600\t.\t+\t.\tID=g1;Name=GeneA\n"
                   "chr1\t.\tmRNA\t1001\t1600\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t1001\t1200\t.\t+\t.\tParent=t1\n"
                   "chr1\t.\texon\t1401\t1600\t.\t+\t.\tParent=t1\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    w = GenomeBrowserWindow(session, fa)
    w.resize(1300, 800)
    w.open_session()
    assert _wait(qapp, lambda: w.panel.canvas.model is not None
                 and len(w.panel.canvas.tracks) == 1)
    yield w
    w.close()


def _texts(menu) -> list[str]:
    menu.aboutToShow.emit()
    return [a.text() for a in menu.actions() if a.text()]


def test_menu_bar_follows_the_macos_order_and_the_tabs(win):
    from editbrowser.widgets.genome_navigator import RAIL_PAGES

    titles = [a.text().replace("&", "") for a in win.menuBar().actions()]
    assert titles == ["File", "Edit", "View", "Tracks", "Bookmarks", "Curate", "Team",
                      "Tools", "Help"]
    # every tab has a twin menu (Browse: File and Tracks, Display: View, Find: Edit)
    twin = {"Browse": "Tracks", "Display": "View", "Find": "Edit", "Sessions": "File"}
    for _k, tab in RAIL_PAGES:
        assert twin.get(tab, tab) in titles, tab
    assert len(RAIL_PAGES) == 7          # Online joined Browse; Sessions has its own tab


def test_edit_menu_finds_and_goes_to(qapp, win):
    texts = _texts(win.edit_menu)
    assert texts[:2] == ["Undo", "Redo"]
    assert {"Copy sequence", "Find gene…", "Find sequence…", "Go to position…"} <= set(texts)
    acts = win.menu_actions
    assert acts["find_gene"].shortcut() == QKeySequence("Ctrl+F")
    assert acts["goto"].shortcut() == QKeySequence("Ctrl+L")
    rail = win.panel._rail
    rail.show_page("browse")
    acts["find_seq"].trigger()
    assert rail.current_page() == "find"
    from editbrowser.widgets.genome_navigator import FIND_SEQUENCE_NAME

    assert rail.find_track.currentText() == FIND_SEQUENCE_NAME
    acts["find_gene"].trigger()
    assert rail.find_track.currentText() != FIND_SEQUENCE_NAME
    acts["goto"].trigger()
    assert win.panel._goto.text()                       # the place in view, to edit
    # the marked region's bases to the clipboard
    from PySide6.QtGui import QGuiApplication

    win.panel.canvas.set_region_selection(10, 20)
    win.edit_menu.aboutToShow.emit()
    copy = next(a.menu() for a in win.edit_menu.actions() if a.text() == "Copy sequence")
    assert copy.actions()[0].text() == "Of the marked region"
    copy.actions()[0].trigger()
    assert QGuiApplication.clipboard().text() == ">chr1:11-20\n" + ("ACGT" * 6)[10:20] + "\n"


def test_view_menu_zooms_folds_the_panel_and_holds_display(qapp, win):
    texts = _texts(win.view_menu)
    for want in ("Hide side panel", "Side panel tabs", "Zoom in", "Zoom out", "Back",
                 "Forward", "Display", "Appearance", "Split", "Unsplit"):
        assert want in texts, (want, texts)
    assert "Unload tabs hidden for 10 minutes" not in texts      # in Settings now
    c = win.panel.canvas
    c.show_range(0, 8000)
    qapp.processEvents()
    span = c.visible_span()
    win.menu_actions["zoom_in"].trigger()
    qapp.processEvents()
    a, b = c.visible_span()
    assert b - a < span[1] - span[0]
    rail = win.panel._rail
    win.menu_actions["side"].trigger()
    assert rail.folded
    win.menu_actions["side"].trigger()
    assert not rail.folded
    # View › Display changes the Display tab's own controls
    disp = next(a.menu() for a in win.view_menu.actions() if a.text() == "Display")
    lp = win.panel.layout_panel
    arrows = next(a for a in disp.actions() if a.text() == lp.arrows.text())
    before = lp.arrows.isChecked()
    arrows.trigger()
    assert lp.arrows.isChecked() != before
    labels = next(a.menu() for a in disp.actions() if a.text() == "Gene labels")
    labels.actions()[2].trigger()
    assert lp.label.currentIndex() == 2


def test_close_tab_takes_command_w(win):
    texts = _texts(win.file_menu)
    acts = {a.text(): a for a in win.file_menu.actions()}
    assert texts[0] == "New tab"
    assert acts["Close tab"].shortcut() == QKeySequence(QKeySequence.StandardKey.Close)
    assert acts["Close window"].shortcut() == QKeySequence("Ctrl+Shift+W")
    assert acts["Close tab"].isEnabled()               # the last tab closes the window


def test_read_limits_on_display_scroll_wait_in_settings(qapp, win):
    """qian 2026-12-14: Reads up to, Max reads, Mismatches, Insertions and Gaps right
    under Reads on Display; Scroll wait in Settings; no Coverage row on Display."""
    from PySide6.QtWidgets import QFormLayout, QLabel

    lp = win.panel.layout_panel
    for spin in (lp.read_window, lp.max_reads, lp.mismatch_window, lp.ins_over,
                 lp.gap_over):
        assert spin.isVisibleTo(lp)
    assert not lp.scroll_reads.isVisibleTo(lp)
    assert not lp.coverage_scale.isVisibleTo(lp)
    form = next(f for f in lp.findChildren(QFormLayout)
                if any(f.itemAt(r, QFormLayout.ItemRole.FieldRole)
                       and f.itemAt(r, QFormLayout.ItemRole.FieldRole).widget() is lp.read_window
                       for r in range(f.rowCount())))
    rows = []
    for r in range(form.rowCount()):
        it = form.itemAt(r, QFormLayout.ItemRole.LabelRole)
        if it is not None and isinstance(it.widget(), QLabel) and form.isRowVisible(r):
            rows.append(it.widget().text())
    assert rows == ["Reads up to", "Max reads", "Mismatches", "Insertions", "Gaps"]
    s = win.show_settings()
    try:
        # the five are in Settings too, kept in step both ways (qian 2026-12-14)
        assert set(s.reads) == {"scroll", "window", "max", "mismatch", "ins", "gap"}
        s.reads["scroll"].setValue(30)
        assert win.panel.canvas.scroll_reads_pct == 30
        s.reads["window"].setValue(300)
        assert lp.read_window.value() == 300 and gt.BAM_READ_WINDOW == 300_000
        lp.gap_over.setValue(12)
        assert s.reads["gap"].value() == 12
        lp.read_window.setValue(200)
        assert s.reads["window"].value() == 200
        # Memory: unloading hidden tabs (was in View)
        s.unload.setChecked(False)
        assert not win.unload_action.isChecked()
        s.unload.setChecked(True)
        assert win.unload_action.isChecked()
    finally:
        s.reads["scroll"].setValue(60)
        s.close()
    # Restore defaults puts the read rows back too
    lp.gap_over.setValue(40)
    assert win.panel.canvas.gap_over == 40
    lp._restore_defaults()
    assert lp.gap_over.value() == 5 and win.panel.canvas.gap_over == 5


def test_team_and_curate_menus(win):
    curate = _texts(win.curation_menu)
    assert curate[0] == "Edit gene models"
    sub = next(a.menu() for a in win.curation_menu.actions()
               if a.text() == "Edit gene models")
    assert [a.text() for a in sub.actions()] == ["ann.gff3"]
    assert _texts(win.team_menu) == ["Start a team project…", "Join a team…"]


def test_bookmarks_menu_and_tab_without_more_button(win):
    texts = _texts(win.bookmarks_menu)
    assert texts[:2] == ["Add bookmark\tB", "Show bookmarks"]
    rail = win.panel._rail
    assert rail.bm_more.isHidden()
    assert "Bookmarks menu" in rail.bm_empty.text()


def test_help_lists_the_new_keys():
    from editbrowser.widgets.help_dialogs import MANUAL, SHORTCUTS

    listed = {k for _s, _w, rows in SHORTCUTS for _t, ks in rows for k in ks}
    assert {"Ctrl+F", "Ctrl+Shift+F", "Ctrl+L", "Ctrl+0", "Ctrl+T",
            "std:ZoomIn", "std:ZoomOut", "Ctrl+Shift+W", "std:Close"} <= listed
    assert "Ctrl+7" in listed                          # the Sessions tab (2026-12-14)
    assert any("Where is a command?" == q for _t, _n, st in MANUAL for q, _a in st)


def test_macos_edit_menu_tidy_is_harmless_elsewhere(qapp):
    """qian 2026-12-14: no AutoFill, Start Dictation or Emoji & Symbols in Edit.
    The AppKit work runs only on the Cocoa platform; here it does nothing."""
    from editbrowser.ui import platform as plat

    plat.hide_system_edit_items()
    assert plat.tidy_edit_menu("Edit") == 0


def test_display_tab_theme_row_and_restore_at_bottom_left(qapp, win):
    """qian 2026-12-14: Theme on Display, Restore defaults at the bottom left."""
    from editbrowser.ui import theme_mode as tm

    lp = win.panel.layout_panel
    box = lp.layout()
    # the Restore defaults row is the last thing in the page
    last = [box.itemAt(i) for i in range(box.count()) if box.itemAt(i).spacerItem() is None]
    assert last[-1].layout() is lp._top_row
    row = lp._top_row
    assert row.itemAt(0).widget().text() == "Restore defaults"       # on the left
    # Theme row follows Settings and drives it
    assert lp.theme.currentData() == tm.load_theme_mode()
    s = win.show_settings()
    try:
        lp.theme.setCurrentIndex(lp.theme.findData("dark"))
        assert tm.load_theme_mode() == "dark"
        assert s.theme.currentData() == "dark"
        s.theme.setCurrentIndex(s.theme.findData("light"))
        qapp.processEvents()
        lp._sync_theme()
        assert lp.theme.currentData() == "light"
    finally:
        tm.switch_theme("auto")
        s.close()
