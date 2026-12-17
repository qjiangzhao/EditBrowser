"""Display > Colours: the Classic and Colour-blind safe schemes, and the curation
marks (○ approved, ✕ problem, ⊗ both, □ needs review, △ more isoforms)."""

from __future__ import annotations

import pytest
from PySide6.QtCore import QSettings
from PySide6.QtGui import QColor, QImage, QPainter

from editbrowser.ui import palette


@pytest.fixture(autouse=True)
def _classic_after(qapp):
    yield
    palette.apply(palette.CLASSIC)
    QSettings().remove(palette.SETTINGS_KEY)


def test_colour_blind_scheme_rebinds_the_drawing_colours(qapp):
    from editbrowser.backends import alignment_style as st
    from editbrowser.backends import te_classes
    from editbrowser.widgets import common, genome_navigator, team_ui
    from editbrowser.widgets import genome_tracks_view as tv

    assert palette.apply(palette.COLORBLIND) == palette.CLASSIC
    assert tv._INS.name() == "#ff00ff"
    assert common.NUCLEOTIDE_COLORS["T"] == "#CC3311"
    assert tv.ANN_STYLE_DEFAULT["forward"] == "#d9a21b"     # strand colours stay
    assert tv.JUNCTION_COLORS == ("#d9a21b", "#3f7fbf", "#999999")
    assert tv.GENE_SELECTED.name() == "#000000"             # red only means "problem"
    assert st.FWD == "#f1dca8"                               # read fills are fixed
    assert te_classes.TE_CATEGORY_COLORS["LTR"] == "#117733"
    assert len(team_ui._BLOCK_COLORS) == 8
    assert genome_navigator.BOOKMARK_COLORS[0] == "#d55e00"
    palette.apply(palette.CLASSIC)
    assert tv._INS.name() == "#f07800"
    assert common.NUCLEOTIDE_COLORS["T"] == "#F06090"
    assert tv.ANN_STYLE_DEFAULT["forward"] == "#d9a21b"


def test_bookmarks_keep_their_slot_and_hand_picked_colours_stay():
    assert palette.map_bookmark_color("#6f5bd3", palette.CLASSIC,
                                      palette.COLORBLIND) == "#cc79a7"
    assert palette.map_bookmark_color("#123456", palette.CLASSIC,
                                      palette.COLORBLIND) == "#123456"


def test_mark_kind_follows_the_sketch():
    assert palette.mark_kind("Approved", False) == "approved"
    assert palette.mark_kind("Approved", True) == "approved_problem"
    assert palette.mark_kind("", True) == "problem"
    assert palette.mark_kind("", True, minor_only=True) == "problem"   # ✕ too (qian)
    assert palette.mark_kind("Needs review", False) == "none"          # grey dot
    assert palette.mark_kind("", False) == "none"
    assert palette.mark_kind("", False, isoforms=True) == "isoform"
    assert palette.mark_kind("", True, isoforms=True) == "problem"
    assert palette.mark_kind("", False, star=True) == "star"
    assert palette.mark_kind("", True, star=True) == "problem"
    assert palette.mark_kind("Approved", False, isoforms=True, star=True) == "approved"
    assert palette.mark_kind("Approved", True, star=True) == "approved_problem"
    assert palette.mark_kind("Approved", False, star=True) == "approved"
    # ⚠ marked a problem by hand, from an earlier round (qian 2026-12-04)
    assert palette.mark_kind("", True, marked=True) == "marked"
    assert palette.mark_kind("", False, isoforms=True, star=True, marked=True) == "marked"
    assert palette.mark_kind("Approved", False, marked=True) == "approved_problem"


@pytest.mark.parametrize("kind", ["approved", "problem", "approved_problem", "review",
                                  "isoform", "minor", "star", "marked"])
def test_every_mark_draws_in_its_colour(qapp, kind):
    img = QImage(40, 20, QImage.Format.Format_ARGB32)
    img.fill(QColor("white"))
    p = QPainter(img)
    w = palette.draw_mark(p, kind, 2, 2, 14, ink=QColor("#000000"))
    p.end()
    assert w == palette.mark_width(kind, 14)
    seen = {img.pixelColor(x, y).name() for x in range(40) for y in range(20)}
    assert len(seen) > 1
    if kind in ("approved", "approved_problem"):
        assert any(QColor(c).green() > QColor(c).red() + 40 for c in seen)
    if kind in ("problem", "approved_problem"):
        assert any(QColor(c).red() > QColor(c).green() + 60 for c in seen)
    if kind == "marked":                # amber fill and the dark "!"
        assert any(QColor(c).red() > 200 and QColor(c).blue() < 80 for c in seen)
        assert any(QColor(c).lightness() < 80 for c in seen)


def test_display_colours_switch_every_view_and_are_saved(qapp, tmp_path):
    from editbrowser.backends import genome_tracks as gt
    from editbrowser.widgets import contig_view as cv

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 500 + "\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [])
    panel = cv.ContigViewPanel(session)
    try:
        combo = panel.layout_panel.color_scheme
        assert combo.currentData() == palette.CLASSIC
        combo.setCurrentIndex(combo.findData(palette.COLORBLIND))
        assert palette.current() == palette.COLORBLIND
        assert QSettings().value(palette.SETTINGS_KEY) == palette.COLORBLIND
        assert panel.canvas.ann_style()["forward"] == "#d9a21b"
        assert panel.canvas._colors["T"][0].name() == "#cc3311"
        combo.setCurrentIndex(combo.findData(palette.CLASSIC))
        assert panel.canvas._colors["T"][0].name() == "#f06090"
    finally:
        panel.close()
