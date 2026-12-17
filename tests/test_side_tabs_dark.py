"""The rail's side tabs can be read on a dark window as on a light one."""

import pytest

pytest.importorskip("PySide6")

from PySide6.QtGui import QColor, QPalette  # noqa: E402

from editbrowser.widgets import genome_navigator as gn  # noqa: E402


def _ink(tabs, index):
    """How far the pixels of one tab stray from its background (0: nothing drawn)."""
    img = tabs.grab().toImage()
    r = tabs._rects()[index].adjusted(3, 3, -3, -3)
    base = tabs.palette().color(QPalette.ColorRole.Base)
    far = 0
    for y in range(int(r.top()), int(r.bottom())):
        for x in range(int(r.left()), int(r.right())):
            c = img.pixelColor(x, y)
            far = max(far, abs(c.lightness() - base.lightness()))
    return far


@pytest.mark.parametrize("window,base,text", [("#ececec", "#ffffff", "#000000"),
                                              ("#1e1e1e", "#2b2b2b", "#f0f0f0")])
def test_names_of_the_tabs_behind_stand_out_from_their_background(qapp, window, base, text):
    tabs = gn._SideTabs(["Browse", "Bookmarks", "Display", "Find"])
    pal = tabs.palette()
    pal.setColor(QPalette.ColorRole.Window, QColor(window))
    pal.setColor(QPalette.ColorRole.Base, QColor(base))
    pal.setColor(QPalette.ColorRole.WindowText, QColor(text))
    pal.setColor(QPalette.ColorRole.Mid, QColor("#808080"))
    tabs.setPalette(pal)
    tabs.resize(tabs.minimumSizeHint().width() + 4, tabs.minimumSizeHint().height() + 10)
    tabs.show()
    qapp.processEvents()
    for i in (1, 2, 3):                     # the tabs behind the one in front
        assert _ink(tabs, i) > 90, (window, i)
    tabs.close()



def test_every_side_tab_has_an_icon_under_its_name(qapp):
    """Each page's tab carries a small upright icon at its foot (qian 2026-12-17);
    the tab grows by the icon, the strip gets no wider, and on a window too low for
    the longer tabs the icons are left out (the minimum height does not grow)."""
    names = [t for _k, t in gn.RAIL_PAGES]
    tabs = gn._SideTabs(names)
    assert all(tabs.glyphs), dict(zip(names, tabs.glyphs))
    assert len(set(tabs.glyphs)) == len(names)          # no two tabs alike
    for with_icon, without in zip(tabs._rects(True), tabs._rects(False)):
        assert with_icon.height() == without.height() + gn.SIDE_TAB_ICON + gn.SIDE_TAB_ICON_GAP
        assert with_icon.width() == without.width()
    low = tabs.minimumSizeHint().height()
    assert low == int(tabs._rects(False)[-1].bottom()) + 4
    tabs.resize(tabs.minimumSizeHint().width() + 4, low + 10)
    assert tabs._rects() == tabs._rects(False)          # too low: names only
    tabs.resize(tabs.minimumSizeHint().width() + 4, int(tabs._rects(True)[-1].bottom()) + 10)
    assert tabs._rects() == tabs._rects(True)
    tabs.show()
    qapp.processEvents()
    img = tabs.grab().toImage()
    base = tabs.palette().color(QPalette.ColorRole.Base)
    for i, r in enumerate(tabs._rects()):
        if i == tabs.current:
            continue
        foot = r.adjusted(3, r.height() - 6 - gn.SIDE_TAB_ICON, -3, -6)
        far = max(abs(img.pixelColor(x, y).lightness() - base.lightness())
                  for y in range(int(foot.top()), int(foot.bottom()))
                  for x in range(int(foot.left()), int(foot.right())))
        assert far > 60, names[i]                          # the icon was drawn
    tabs.close()
