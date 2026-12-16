"""Settings: dark mode (Same as system / Light / Dark) and the panel colour, applied at
once; inks drawn on the page follow; exported images stay light (qian 2026-12-11)."""

from __future__ import annotations

from pathlib import Path

import pytest

pytest.importorskip("PySide6")

from PySide6.QtGui import QColor, QPalette  # noqa: E402

from editbrowser.ui import palette  # noqa: E402
from editbrowser.ui import theme_mode as tm  # noqa: E402


def _wait(qapp, cond, ms: int = 5000) -> bool:
    from PySide6.QtCore import QElapsedTimer

    t = QElapsedTimer()
    t.start()
    while not cond() and t.elapsed() < ms:
        qapp.processEvents()
    return cond()


@pytest.fixture
def back_to_light(qapp):
    yield
    tm.switch_theme("light", save=False)
    palette.apply(palette.CLASSIC)


def test_dark_and_light_switch_the_palette_and_the_inks(qapp, back_to_light):
    from editbrowser.widgets import genome_tracks_view as tv

    tm.switch_theme("dark")
    assert tm.load_theme_mode() == "dark"
    assert palette.is_dark()
    assert qapp.palette().color(QPalette.ColorRole.Window).lightness() < 80
    assert tv.GENE_SELECTED.lightness() > 200          # the dashed frame: light
    assert tv._DEL_LINE.lightness() > 200              # deletion lines: light
    tm.switch_theme("light")
    assert not palette.is_dark()
    assert qapp.palette().color(QPalette.ColorRole.Window).lightness() > 200
    assert tv.GENE_SELECTED.lightness() < 50
    assert tv._DEL_LINE.lightness() < 50


def test_panel_tones_change_the_panels_not_the_track_area(qapp, back_to_light):
    for key, (_label, fill, _edge) in tm.LIGHT_TONES.items():
        tm.save_tone(False, key)
        tm.switch_theme("light", save=False)
        pal = qapp.palette()
        assert pal.color(QPalette.ColorRole.Window).name() == QColor(fill).name()
        assert pal.color(QPalette.ColorRole.Base).name() == "#ffffff"
    for key, (_label, fill, _edge) in tm.DARK_TONES.items():
        tm.save_tone(True, key)
        tm.switch_theme("dark", save=False)
        pal = qapp.palette()
        assert pal.color(QPalette.ColorRole.Window).name() == QColor(fill).name()
        assert pal.color(QPalette.ColorRole.Base).lightness() < \
            pal.color(QPalette.ColorRole.Window).lightness()
    assert tm.load_tone(False) == "grey" and tm.load_tone(True) == "black"


def test_new_default_panel_colour_is_white(qapp):
    assert tm.load_tone(False) == "white"
    assert tm.load_theme_mode() == "auto"


def test_fixed_greys_in_style_sheets_follow_a_switch():
    light = [1.0, 0.94, 0.97, 0.85, 0.78, 0.45, 0.55, 0.13]
    dark = [0.15, 0.18, 0.21, 0.28, 0.33, 0.6, 0.6, 0.88]
    f = tm._lightness_map(light, dark)
    sheet = ("QLabel { color: #6b7480; background: #f0f0f0; border: 1px solid #d7d7d7; }"
             "QPushButton#p { background: #3d7be0; color: #ffffff; }")
    out = tm._map_sheet(sheet, f)
    assert "#3d7be0" in out                     # a colour with a hue stays
    assert "color: #ffffff" in out              # white text on the blue fill stays
    grey = QColor(out.split("background: ")[1].split(";")[0])
    assert grey.lightness() < 80                # the light grey panel turns dark
    muted = QColor(out.split("color: ")[1].split(";")[0])
    assert muted.lightness() > 120              # muted text turns light


@pytest.fixture
def window(qapp, tmp_path):
    from editbrowser.app import WindowManager
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGTTGCA" * 500 + "\n")
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n"
                   "chr1\tx\tgene\t100\t900\t.\t+\t.\tID=g1\n"
                   "chr1\tx\tmRNA\t100\t900\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\tx\texon\t100\t300\t.\t+\t.\tParent=t1\n"
                   "chr1\tx\texon\t600\t900\t.\t+\t.\tParent=t1\n")
    from editbrowser.backends import genome_tracks as gt

    session = tmp_path / "s.rvgb"
    gt.write_session(session, fa, [{"path": str(gff)}], locus="chr1:1-1200")
    win = GenomeBrowserWindow(session, fa)
    win.setStyleSheet(WindowManager()._style())
    win.resize(1000, 600)
    win.show()
    win.open_session()
    _wait(qapp, lambda: win.panel is not None and win.panel.canvas.model is not None)
    yield win
    win.close()
    qapp.processEvents()


def test_settings_item_sits_in_the_app_menu_with_cmd_comma(qapp, window, back_to_light):
    from PySide6.QtGui import QAction, QKeySequence

    act = window.settings_action
    assert act.menuRole() == QAction.MenuRole.PreferencesRole
    assert act.shortcut() == QKeySequence("Ctrl+,")
    from editbrowser.widgets.help_dialogs import SHORTCUTS

    keys = [k for _t, _w, rows in SHORTCUTS for _n, ks in rows for k in ks]
    assert "Ctrl+," in keys


def test_settings_item_is_in_the_file_menu_on_windows_and_linux(qapp, window, back_to_light,
                                                                 monkeypatch):
    import sys

    monkeypatch.setattr(sys, "platform", "win32")
    window._fill_file_menu()
    assert window.settings_action in window.file_menu.actions()
    window._fill_file_menu()                        # filled again: still one, still alive
    assert window.file_menu.actions().count(window.settings_action) == 1
    assert window.settings_action.text() == "Settings…"


def test_settings_window_switches_at_once(qapp, window, back_to_light):
    w = window.show_settings()
    try:
        assert not hasattr(w, "scheme")          # Colours stay in Display (qian)
        w.theme.setCurrentIndex(w.theme.findData("dark"))
        qapp.processEvents()
        assert palette.is_dark()
        assert window.palette().color(QPalette.ColorRole.Window).lightness() < 80
        # Background lists the dark tones in dark mode
        keys = [w.tone.itemData(i) for i in range(w.tone.count())]
        assert keys == list(tm.DARK_TONES)
        w.tone.setCurrentIndex(w.tone.findData("black"))
        assert tm.load_tone(True) == "black"
        w.theme.setCurrentIndex(w.theme.findData("light"))
        qapp.processEvents()
        keys = [w.tone.itemData(i) for i in range(w.tone.count())]
        assert keys == list(tm.LIGHT_TONES)
        w.tone.setCurrentIndex(w.tone.findData("warm"))
        assert tm.load_tone(False) == "warm"
        assert window.palette().color(QPalette.ColorRole.Window).name() == \
            QColor(tm.LIGHT_TONES["warm"][1]).name()
    finally:
        w.close()


def test_exported_image_stays_light_in_dark_mode(qapp, window, back_to_light, tmp_path):
    from PySide6.QtGui import QImage

    tm.switch_theme("dark", save=False)
    qapp.processEvents()
    canvas = window.panel.canvas
    out = Path(canvas.save_image(tmp_path / "view.png"))
    img = QImage(str(out))
    assert not img.isNull()
    corner = img.pixelColor(img.width() - 3, img.height() - 3)
    assert corner.lightness() > 240                    # the light page
    assert palette.is_dark()                           # and the screen still dark
    assert canvas.palette().color(QPalette.ColorRole.Base).lightness() < 80


def test_track_colours_too_dark_for_the_dark_page_are_drawn_lighter(qapp, back_to_light):
    tm.switch_theme("dark", save=False)
    black = palette.visible("#000000")
    assert black.lightness() > 150                   # GC percent (black) shows
    navy = palette.visible("#1f4e79")
    assert navy.lightness() > 150 and navy.hue() == QColor("#1f4e79").hue()
    assert palette.visible("#3a6ea5").name() == "#3a6ea5"     # light enough: kept
    tm.switch_theme("light", save=False)
    assert palette.visible("#000000").name() == "#000000"     # the light page: as set
