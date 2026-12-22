"""Genome-browser tracks in the contig view: an .rvmap with an extra track, and a
reference opened on its own (.rvgb session) with annotation, PAF and BAM tracks."""

from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import pytest
from PySide6.QtCore import QPointF

from editbrowser.backends import genome_tracks as gt
from editbrowser.widgets import contig_view as cv
from tests.test_contig_view import _payload


def _file_name(path: str) -> str:
    """The file name of a saved track path (Windows paths have backslashes)."""
    return re.split(r"[\\/]", path)[-1]


def _wait_tracks(qapp, panel, n, timeout=10.0):
    t0 = time.time()
    while (len(panel.canvas.tracks) < n or not panel._tracks_btn.isEnabled()) \
            and time.time() - t0 < timeout:
        qapp.processEvents()
    qapp.processEvents()


def test_rvmap_with_an_annotation_track(qapp, tmp_path):
    path = tmp_path / "x.fa_map.rvmap"
    path.write_text(json.dumps(_payload()))
    bed = tmp_path / "te.bed"
    bed.write_text("ref\t2\t12\tTE1\t0\t-\n")
    panel = cv.ContigViewPanel(path)
    panel.resize(900, 600)
    panel.show()
    qapp.processEvents()
    c = panel.canvas
    before = c.header_h()
    c.add_track(gt.open_track(bed))
    assert c.header_h() > before
    top, _h = c._extra_spans[0]
    c.show_base(8, zoom_to_letters=True)
    tip = c.track_tooltip(QPointF(c.x_of(6), top + 4))
    assert tip and "TE1" in tip
    # reads still sit below the tracks
    assert c._track_y()["reads"] > top
    panel.grab()
    c.remove_track(0)
    assert c.header_h() == before


@pytest.fixture
def genome(tmp_path):
    seq = "ACGT" * 2500
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    (tmp_path / "a.gff3").write_text(
        "chr1\t.\tgene\t101\t900\t.\t+\t.\tID=g1;Name=GeneA\n"
        "chr1\t.\tLTR_retrotransposon\t2001\t3000\t.\t-\t.\tID=te1;Name=Gypsy-7\n")
    (tmp_path / "r.paf").write_text(
        "q1\t100\t0\t100\t+\tchr1\t10000\t200\t300\t99\t100\t60\tcs:Z::50*ac:49\n")
    return fa


def test_session_opens_reference_with_tracks(qapp, genome):
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")},
                                       {"path": str(genome.parent / "r.paf")}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 2)
    m = panel.current_model()
    assert m.browser and m.length == 10000 and m.reference.startswith("ACGT")
    assert [t.name for t in panel.canvas.tracks] == ["a.gff3", "r.paf"]
    assert not panel._tabs.isTabVisible(panel._tabs.indexOf(panel._reads_view))
    panel._goto.setText("Gypsy")
    panel._go_to()
    s, e = panel.canvas.visible_span()
    assert s <= 2000 and e >= 3000
    panel.canvas.show_range(240, 260)
    assert panel.canvas.letters()
    panel.grab()
    # the session remembers changed tracks
    panel._remove_track(0)
    saved = gt.read_session(session)
    assert [t["path"] for t in saved["tracks"]] == [str(genome.parent / "r.paf")]


def test_bam_track_in_browser(qapp, genome, tmp_path):
    pysam = pytest.importorskip("pysam")
    sam = tmp_path / "r.sam"
    sam.write_text("@SQ\tSN:chr1\tLN:10000\n"
                   "r1\t0\tchr1\t101\t60\t20M\t*\t0\t0\tACGTACGTACGTACGTTCGT\t*\n")
    bam = tmp_path / "r.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(bam)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    t = panel.canvas.tracks[0]
    assert isinstance(t, gt.IndexedBamTrack)
    panel.canvas.show_range(95, 130)
    assert gt.mismatches_against(t.fetch("chr1", 95, 130)[0][0],
                                 panel.current_model().reference, 95, 130) == [(116, "T")]
    panel.grab()


def _browser(qapp, genome):
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")},
                                       {"path": str(genome.parent / "r.paf")}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 2)
    return session, panel


def test_drag_track_name_reorders_and_is_saved(qapp, genome):
    from PySide6.QtCore import QEvent, QPointF

    from editbrowser.widgets.genome_tracks_view import TRACK_DRAG_THRESH

    session, panel = _browser(qapp, genome)
    c = panel.canvas
    i_gff = next(i for i, t in enumerate(c.tracks) if t.name == "a.gff3")
    i_paf = next(i for i, t in enumerate(c.tracks) if t.name == "r.paf")
    # drag the upper of the two below the lower (past the click threshold)
    src, dst_i = (i_gff, i_paf) if i_gff < i_paf else (i_paf, i_gff)
    top_s, _ = c._extra_spans[src]
    top_d, h_d = c._extra_spans[dst_i]
    start = QPointF(20, top_s + 5)
    end = QPointF(20, top_d + h_d - 3)
    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, start))
    mid = QPointF(start.x(), start.y() + (TRACK_DRAG_THRESH + 2) * (1 if end.y() > start.y() else -1))
    c.mouseMoveEvent(_mouse_at(c, QEvent.Type.MouseMove, mid))
    c.mouseMoveEvent(_mouse_at(c, QEvent.Type.MouseMove, end))
    c.mouseReleaseEvent(_mouse_at(c, QEvent.Type.MouseButtonRelease, end))
    names = [t.name for t in c.tracks]
    assert names.index("r.paf" if src == i_gff else "a.gff3") < names.index(
        "a.gff3" if src == i_gff else "r.paf")
    saved = [_file_name(p_["path"]) for p_ in gt.read_session(session)["tracks"]]
    assert saved.index("r.paf" if src == i_gff else "a.gff3") < saved.index(
        "a.gff3" if src == i_gff else "r.paf")
    # move_track still restores a known order
    ig = next(i for i, t in enumerate(c.tracks) if t.name == "a.gff3")
    c.move_track(ig, 0)
    assert c.tracks[0].name == "a.gff3"


def test_move_tracks_block_keeps_order_and_selection(qapp, genome):
    """Multi-selected tracks move as one block to an insertion slot."""
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    assert len(c.tracks) >= 2
    before = [t.name for t in c.tracks]
    # No-op: block already at the top
    c.selected_tracks = [0, 1]
    c.move_tracks_block([0, 1], 0)
    assert [t.name for t in c.tracks] == before
    assert c.selected_tracks == [0, 1]
    # Move the first two tracks to the bottom (order kept)
    n = len(c.tracks)
    c.move_tracks_block([0, 1], n)
    after = before[2:] + before[:2]
    assert [t.name for t in c.tracks] == after
    assert c.selected_tracks == [n - 2, n - 1]
    # Move that block back to the top
    c.move_tracks_block(c.selected_tracks, 0)
    assert [t.name for t in c.tracks] == before
    assert c.selected_tracks == [0, 1]


def test_drag_on_ruler_zooms_to_region(qapp, genome):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.fit()
    qapp.processEvents()
    vp = c.viewport()
    x0, x1 = int(c.x_of(2000)), int(c.x_of(4000))
    QTest.mousePress(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(x0, 10))
    QTest.mouseMove(vp, QPoint(x1, 10))
    QTest.mouseRelease(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                       QPoint(x1, 10))
    # releasing marks the region (no chip, no zoom yet); Select zooms there
    a, b = c.region_sel
    assert abs(a - 2000) < 150 and abs(b - 4000) < 150
    assert c._sel_chip is None or not c._sel_chip.isVisible()
    assert c.visible_span()[1] - c.visible_span()[0] > 9000
    panel._select_btn.click()
    assert c.region_sel is None
    s, e = c.visible_span()
    assert abs(s - 2000) < 150 and abs(e - 4000) < 150
    # the top bar: the sequence, then the region as chrom:start-end (no "bp", no ›)
    crumbs = panel._crumbs
    assert crumbs.chrom.text() == "chr1" and crumbs.range.isVisible()
    assert "chr1" not in crumbs.range.text() and "bp" not in crumbs.range.text()
    assert crumbs.range.height() == crumbs.chrom.height() == crumbs.CHIP_H + 2
    assert not any(sep.isVisible() for sep in crumbs.seps)
    assert not crumbs.gene.isVisible()          # never a gene name after the position
    assert not panel._legend_btn.isVisible() and panel._nav_zoom.isVisible()
    # no search box, Tracks / Files buttons or Zoom to bases in the browser toolbar
    assert not any(w.isVisible() for w in (panel._goto, panel._tracks_btn, panel._files_btn))
    assert not any(w.isVisible() for w in panel._old_zoom)
    assert panel._nav_fit_btn.isVisible()
    # typing a region in the box goes there
    crumbs.range.setText("5,001-6,000")
    crumbs.range.returnPressed.emit()
    s, e = c.visible_span()
    assert abs(s - 5000) < 100 and abs(e - 6000) < 100
    # the slider follows the zoom, and moving it zooms
    v = panel._zoom_slider.value()
    assert 0 < v < 100
    panel._zoom_slider.setValue(0)
    assert c.visible_span()[1] - c.visible_span()[0] > 9000
    # Esc clears a selection
    c.set_region_selection(100, 200)
    QTest.keyClick(c, Qt.Key.Key_Escape)
    assert c.region_sel is None
    # S zooms to a marked region, as the Select button does
    c.fit()
    c.set_region_selection(3000, 3500)
    QTest.keyClick(c, Qt.Key.Key_S)
    assert c.region_sel is None
    s, e = c.visible_span()
    assert abs(s - 3000) < 60 and abs(e - 3500) < 60
    # a sideways step is a fixed share of the view, not a few bases
    assert c.horizontalScrollBar().singleStep() >= c._data_w() // 20 - 1


def _mouse(c, kind, x, y):
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QMouseEvent

    t = {"press": QEvent.Type.MouseButtonPress, "move": QEvent.Type.MouseMove,
         "release": QEvent.Type.MouseButtonRelease}[kind]
    pos = QPointF(x, y)
    buttons = Qt.MouseButton.NoButton if kind == "release" else Qt.MouseButton.LeftButton
    ev = QMouseEvent(t, pos, c.viewport().mapToGlobal(pos), Qt.MouseButton.LeftButton,
                     buttons, Qt.KeyboardModifier.NoModifier)
    {"press": c.mousePressEvent, "move": c.mouseMoveEvent,
     "release": c.mouseReleaseEvent}[kind](ev)


def test_click_read_opens_details_and_drag_pans(qapp, genome):
    from editbrowser.widgets.track_item_popup import TrackItemPopup

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(150, 450)
    qapp.processEvents()
    panel.grab()
    i = [t.name for t in c.tracks].index("r.paf")
    top, _h = c._extra_spans[i]
    y = top + 4 - c.verticalScrollBar().value()      # first read row (no coverage strip on top)
    got = []
    c.trackItemClicked.connect(lambda k, it, _p: got.append((k, it.name)))
    _mouse(c, "press", c.x_of(250), y)
    _mouse(c, "release", c.x_of(250), y)
    assert got == [(i, "q1")]
    popups = [w for w in qapp.topLevelWidgets() if isinstance(w, TrackItemPopup)
              and w.isVisible()]
    assert popups and "q1" in popups[-1].details_text()
    popups[-1].close()
    # drag to pan: no click, the view moves
    h0 = c.horizontalScrollBar().value()
    _mouse(c, "press", c.x_of(250), y)
    _mouse(c, "move", c.x_of(250) - 120, y)
    _mouse(c, "release", c.x_of(250) - 120, y)
    assert len(got) == 1
    assert c.horizontalScrollBar().value() > h0


def test_colour_by_settings_are_saved_and_drawn(qapp, genome):
    from editbrowser.backends import alignment_style as style

    session, panel = _browser(qapp, genome)
    c = panel.canvas
    i = [t.name for t in c.tracks].index("r.paf")
    c.show_range(150, 450)
    for value, _label in style.COLOR_MODES:
        panel._set_track_setting(i, "color_by", value)
        panel.grab()
    panel._set_track_setting(i, "shade_mapq", False)
    saved = gt.read_session(session)["tracks"]
    paf = next(s for s in saved if s["path"].endswith("r.paf"))
    assert paf["settings"]["color_by"] == style.COLOR_NONE
    assert paf["settings"]["shade_mapq"] is False
    from PySide6.QtWidgets import QMenu

    menu = QMenu()
    panel._fill_track_menu(menu, i)
    labels = [a.text() for a in menu.actions()]
    assert "Colour by" in labels and "Marks on reads" in labels
    marks = next(a.menu() for a in menu.actions() if a.text() == "Marks on reads")
    assert "Shade MAPQ 0 reads" in [a.text() for a in marks.actions()]


def test_browser_has_the_navigator_rail_not_the_side_panel(qapp, genome):
    _session, panel = _browser(qapp, genome)
    assert panel._rail.isVisible() and not panel._side.isVisible()
    assert panel._crumbs.isVisible()
    assert [c for c, _n in panel._rail.map.chroms] == ["chr1"]
    # a click on a track name (no drag) selects the track, without a menu
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    c = panel.canvas
    asked = []
    c.trackContextMenu.disconnect()
    c.trackContextMenu.connect(lambda k, _pos: asked.append(k))
    top0, _h0 = c._extra_spans[0]
    QTest.mouseClick(c.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(20, top0 + 5))
    assert asked == [] and c.selected_track == 0
    # click the data area (or other chrome): deselect
    QTest.mouseClick(c.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(c.label_w + 40, top0 + 5))
    assert c.selected_track is None
    QTest.mouseClick(c.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(20, top0 + 5))
    assert c.selected_track == 0
    QTest.keyClick(c, Qt.Key.Key_Escape)
    assert c.selected_track is None


def test_multiple_tracks_select_and_delete(qapp, genome, tmp_path):
    """Cmd/Ctrl toggle, Shift range, and Delete remove several tracks at once."""
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    bed = tmp_path / "b.bed"
    bed.write_text("chr1\t10\t50\tA\n")
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.add_track(gt.open_track(bed), above_reads=True)
    qapp.processEvents()
    panel.grab()
    assert len(c.tracks) == 3

    c.set_selected_track(0)
    assert c.selected_tracks == [0]
    c.set_selected_track(2, add=True)
    assert c.selected_tracks == [0, 2]
    c.set_selected_track(0)
    c.set_selected_track(2, extend=True)
    assert c.selected_tracks == [0, 1, 2]

    removed = []
    c.tracksRemoveRequested.connect(lambda keys: removed.append(list(keys)))
    QTest.keyClick(c, Qt.Key.Key_Delete)
    assert removed == [[0, 1, 2]]
    assert [t.name for t in c.tracks] == []
    assert c.selected_tracks == []
    panel.close()


def test_name_column_clicks_shift_either_way_and_cmd_toggles(qapp, genome, tmp_path):
    """Real clicks (press + release) on track names: Shift selects the range from the
    last plain click, downward or upward; Cmd / Ctrl / Alt adds or removes one track
    (both were undone by the release before, qian 2026-11-24)."""
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    for name in ("b.bed", "c.bed"):
        (tmp_path / name).write_text("chr1\t10\t50\tA\n")
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    for name in ("b.bed", "c.bed"):
        c.add_track(gt.open_track(tmp_path / name), above_reads=True)
    qapp.processEvents()
    panel.grab()
    n = len(c.tracks)
    assert n >= 3
    M = Qt.KeyboardModifier

    def click(k, mods=M.NoModifier):
        top = c._extra_spans[k][0] - c.verticalScrollBar().value()
        QTest.mouseClick(c.viewport(), Qt.MouseButton.LeftButton, mods, QPoint(20, int(top) + 5))
        qapp.processEvents()

    click(0)
    click(n - 1, M.ShiftModifier)
    assert c.selected_tracks == list(range(n))          # top first, then Shift down
    click(n - 1)
    click(0, M.ShiftModifier)
    assert c.selected_tracks == list(range(n))          # bottom first, then Shift up
    click(0)
    click(1, M.ShiftModifier)
    click(2, M.ShiftModifier)
    assert c.selected_tracks == [0, 1, 2]               # the anchor stays on the first click
    for mod in (M.ControlModifier, M.AltModifier):
        click(0)
        click(2, mod)
        assert c.selected_tracks == [0, 2]
        click(0, mod)
        assert c.selected_tracks == [2]
    panel.close()


def test_gap_under_reads_is_the_same_in_every_mode(qapp, genome, tmp_path):
    """Expanded, Squished and Collapsed leave the same small gap under the last row."""
    from editbrowser.widgets.genome_tracks_view import (MODE_COLLAPSED, MODE_SQUISHED,
                                                       ROWS_AIR)

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    t = c.tracks[0]
    for mode in (None, MODE_SQUISHED, MODE_COLLAPSED):
        if mode is not None:
            panel._set_track_mode(0, mode)
        groups, rows_h = c._layout(t)
        assert 0 <= rows_h - groups[0][2] * c._row_h(t) <= ROWS_AIR
    panel.close()


def test_plain_click_in_multi_selection_selects_one(qapp, genome):
    """A click (no Cmd / Shift) on a name inside a multi-selection keeps only that track."""
    from types import SimpleNamespace
    from PySide6.QtCore import QPointF, Qt

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel.grab()
    assert len(c.tracks) >= 2
    c.set_selected_track(0)
    c.set_selected_track(1, extend=True)
    assert c.selected_tracks == [0, 1]
    ev = SimpleNamespace(position=lambda: QPointF(5, 5),
                         modifiers=lambda: Qt.KeyboardModifier.NoModifier)
    c._track_drag, c._track_drop = 1, None
    c._track_drag_mods = Qt.KeyboardModifier.NoModifier
    assert c.tracks_mouse_release(ev)
    assert c.selected_tracks == [1]
    panel.close()


def test_multi_select_menu_applies_mode_and_group(qapp, genome, tmp_path):
    """Squished / Group by on one selected track updates every selected track."""
    from editbrowser.backends import alignment_style as style
    from editbrowser.widgets.genome_tracks_view import MODE_EXPANDED, MODE_SQUISHED

    bed = tmp_path / "b.bed"
    bed.write_text("chr1\t10\t50\tA\n")
    paf2 = tmp_path / "r2.paf"
    paf2.write_text(
        "q2\t100\t0\t100\t+\tchr1\t10000\t400\t500\t99\t100\t60\n")
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.add_track(gt.open_track(bed), above_reads=True)
    c.add_track(gt.open_track(paf2), above_reads=True)
    qapp.processEvents()
    ann = [i for i, t in enumerate(c.tracks) if t.kind == gt.KIND_ANNOTATION]
    assert len(ann) >= 2
    c.selected_tracks = [ann[0], ann[1]]
    panel._set_track_mode(ann[0], MODE_SQUISHED)
    assert all(c.tracks[i].settings.get("mode") == MODE_SQUISHED for i in ann[:2])
    untouched = [i for i in range(len(c.tracks)) if i not in ann[:2]]
    assert untouched and all(
        c.tracks[i].settings.get("mode", MODE_EXPANDED) != MODE_SQUISHED for i in untouched)

    aln = [i for i, t in enumerate(c.tracks) if t.kind == gt.KIND_ALIGNMENT]
    assert len(aln) >= 2
    c.selected_tracks = list(aln)
    panel._set_track_setting(aln[0], "group_by", style.COLOR_STRAND)
    assert all(c.tracks[i].settings.get("group_by") == style.COLOR_STRAND for i in aln)
    panel.close()


def test_rail_folds_hides_and_picks_the_density_track(qapp, genome):
    _session, panel = _browser(qapp, genome)
    r = panel._rail
    # the density comes from the first annotation track unless another is picked
    combo = r.density_track
    # (the mapping file here, a PAF, is not offered)
    assert [combo.itemText(i) for i in range(combo.count())] == ["None", "a.gff3"]
    assert combo.currentText() == "a.gff3" and r.map.density
    combo.setCurrentIndex(0)
    assert r.map.density == {}
    assert gt.read_session(_session)["density_track"] == ""
    # sections fold; the rail has tabs down its right edge (no panel icon), and
    # the tab in front, clicked again, folds the rail to its tabs
    r.genome.set_open(False)
    assert not r.genome.body.isVisible() and r.tracks_section.body.isVisible()
    r.genome.set_open(True)
    assert panel._side_btn.isHidden() and r.isVisible() and not panel._side.isVisible()
    assert r.side_tabs.names == ["Browse", "Bookmarks", "Curate", "Team", "Find", "Display",
                                "Sessions"]
    # a local genome: the Online tracks section of Browse offers a link (it was a tab
    # of its own until qian 2026-12-13)
    assert not panel._online_page.section.holder.isHidden()
    r.show_page("browse")
    r.side_tabs.currentClicked.emit()
    assert r.folded and not r._stack.isVisible() and r.side_tabs.isVisible()
    # folded, the rail is only its tabs: the tracks get the room
    assert panel._view_split.sizes()[2] == r.side_tabs.width()
    assert panel._view_split.handleWidth() == 0      # no drag handle, no gap
    r.show_page("find")                    # another tab opens the rail on its page
    assert not r.folded and r.find_section.body.isVisible()
    assert panel._view_split.handleWidth() > 0
    assert not r.genome.body.isVisible()   # Browse is behind now
    r.show_page("browse")


def test_sequence_picker_is_a_short_filtered_list(qapp):
    from editbrowser.widgets.genome_navigator import ChromPicker

    chroms = [(f"scaffold_{i}", 1000 + i) for i in range(300)]
    picked = []
    pk = ChromPicker(chroms, "scaffold_150")
    pk.picked.connect(picked.append)
    pk.show()
    assert pk.list.height() < 400 and pk.list.count() == 300
    assert pk.list.currentItem().data(0x0100) == "scaffold_150"
    pk.filter.setText("_29")
    pk._pick_first()
    assert picked == ["scaffold_29"]


def test_back_forward_recent_and_gene_chip(qapp, genome):
    session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel._nav_go("chr1", 1000, 2000, "first")
    panel._nav_go("chr1", 5000, 6000, "second")
    assert [p_.label for p_ in panel._recent][:2] == ["second", "first"]
    assert panel._crumbs.back.isEnabled() and not panel._crumbs.forward.isEnabled()
    panel._nav_back()
    s, _e = c.visible_span()
    assert abs(s - 1000) < 100
    assert panel._crumbs.forward.isEnabled()
    panel._nav_forward()
    assert abs(c.visible_span()[0] - 5000) < 100
    # the recent places are kept in the session
    saved = gt.read_session(session)
    assert [r["label"] for r in saved["recent"]][:2] == ["second", "first"]
    # typing a feature name goes there and names the gene chip
    panel._goto.setText("Gypsy")
    panel._go_to()
    assert panel._goto.text() == ""
    assert panel._recent[0].label.startswith("Gypsy")


def test_ruler_right_click_steps_back_through_view_history(qapp, genome):
    """Ruler right-click walks several remembered zooms; when history is empty it
    keeps zooming out (and does not undo that zoom on the next click)."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.fit()
    qapp.processEvents()
    fit_ppb = c.ppb
    # three spaced zooms so each is a history stop (gesture window does not coalesce)
    c._view_mark_t = 0.0
    c.show_range(1000, 5000)
    c._view_mark_t = 0.0
    c.show_range(2000, 3000)
    c._view_mark_t = 0.0
    c.show_range(2200, 2600)
    mid = c.visible_span()
    assert mid[1] - mid[0] < 800

    def right_on_ruler() -> None:
        x = float(c.x_of(2400))
        ev = QMouseEvent(QEvent.Type.MouseButtonPress, QPointF(x, 8.0),
                         Qt.MouseButton.RightButton, Qt.MouseButton.RightButton,
                         Qt.KeyboardModifier.NoModifier)
        assert c.ruler_zoom_out_click(ev)

    right_on_ruler()
    assert abs(c.visible_span()[0] - 2000) < 150
    right_on_ruler()
    assert abs(c.visible_span()[0] - 1000) < 150
    right_on_ruler()
    # back to fit (or the first remembered overview)
    assert c.visible_span()[1] - c.visible_span()[0] > 5000
    ppb_before = c.ppb
    right_on_ruler()                       # history empty: zoom out 2x (no-op at fit)
    right_on_ruler()
    # must not jump back into a tight zoom (old bug: fallback zoom was remembered)
    assert c.visible_span()[1] - c.visible_span()[0] > 5000
    assert c.ppb <= ppb_before + 1e-12 or abs(c.ppb - fit_ppb) < 1e-9
    panel.close()


def test_back_forward_keyboard_shortcuts(qapp, genome):
    """⌘[ / ⌘] drive Back / Forward, not only the buttons. The window's View › Back
    and Forward own the keys (qian 2026-12-13): the view keeps no copy, two
    shortcuts on one key would cancel each other out."""
    from PySide6.QtGui import QKeySequence, QShortcut

    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")}])
    win = GenomeBrowserWindow(session, genome)
    win.open_session()
    _wait_tracks(qapp, win.panel, 1)
    panel = win.panel
    c = panel.canvas
    keys = {sc.key().toString() for sc in panel.findChildren(QShortcut)}
    assert not keys & {"Ctrl+[", "Ctrl+]", "Meta+[", "Meta+]"}
    back, fwd = win.menu_actions["back"], win.menu_actions["forward"]
    assert QKeySequence("Ctrl+[") in back.shortcuts()
    assert QKeySequence("Ctrl+]") in fwd.shortcuts()
    panel._nav_go("chr1", 1000, 2000, "first")
    panel._nav_go("chr1", 5000, 6000, "second")
    back.trigger()
    qapp.processEvents()
    assert abs(c.visible_span()[0] - 1000) < 100
    fwd.trigger()
    qapp.processEvents()
    assert abs(c.visible_span()[0] - 5000) < 100
    win.close()


def test_bookmarks_are_flagged_and_saved(qapp, genome, monkeypatch):
    from editbrowser.widgets import genome_navigator as nav

    session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(2000, 3000)
    monkeypatch.setattr(nav.BookmarkDialog, "exec", lambda self: 1)
    c.set_region_selection(2100, 2200)
    panel._add_bookmark()
    assert len(panel._bookmarks) == 1
    bm = panel._bookmarks[0]
    assert (bm.chrom, bm.start, bm.end) == ("chr1", 2100, 2200)
    assert c.bookmark_flags and c.bookmark_flags[0][:2] == (2100, 2200)
    c.viewport().grab()                       # the flag and its band draw
    saved = gt.read_session(session)
    assert saved["bookmarks"][0]["start"] == 2100
    # rewriting the tracks keeps the bookmarks
    panel._remember_tracks()
    assert gt.read_session(session)["bookmarks"][0]["start"] == 2100
    panel._delete_bookmark(0)
    assert gt.read_session(session)["bookmarks"] == [] and not c.bookmark_flags
    # B adds one at the middle of the view
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    QTest.keyClick(c, Qt.Key.Key_B)
    assert len(panel._bookmarks) == 1 and panel._bookmarks[0].end - panel._bookmarks[0].start == 1


def test_mismatch_details_draw(qapp, genome, tmp_path):
    """Base-quality fading, clip marks and insertion lengths draw (smoke test at base
    zoom). Coverage is its own track now, so the reads start at the track's top."""
    pysam = pytest.importorskip("pysam")
    seq = "ACGT" * 2500
    lines = ["@SQ\tSN:chr1\tLN:10000"]
    for i in range(12):
        p = 100 + i * 3
        read = list(seq[p:p + 60])
        read[150 - p] = "T" if seq[150] != "T" else "G"            # a SNP at 150
        read = "".join(read[:20]) + "AAAAAAA" + "".join(read[20:53])
        lines.append(f"r{i}\t0\tchr1\t{p + 1}\t60\t20M7I23M10S\t*\t0\t0\t{read}\t"
                     + "I" * 30 + "#" * 30)
    sam = tmp_path / "m.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "m.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(bam)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    c.show_range(100, 220)
    _wait_reads(qapp, c)
    img = c.viewport().grab().toImage()
    top, _h = c._extra_spans[0]
    v = c.verticalScrollBar().value()
    y = int(top + 4 - v)                     # the first read row

    def px(bp):
        return img.pixelColor(int(c.x_of(bp) + c.ppb / 2), y).name()

    # the first read (r0, 100-143) is drawn; the reads over 150 mark its SNP
    read = px(130)
    assert read != "#ffffff"
    col = {img.pixelColor(int(c.x_of(150) + c.ppb / 2), yy).name()
           for yy in range(int(top - v), int(top + _h - v))}
    assert c._colors["T"][0].name() in col     # every read there has T (reference G)
    for key in ("shade_quality", "flag_clips"):
        panel._set_track_setting(0, key, False)
        c.viewport().grab()


def _snp_bam(tmp_path):
    pysam = pytest.importorskip("pysam")
    seq = "ACGT" * 2500
    lines = ["@SQ\tSN:chr1\tLN:10000", "@RG\tID:a\tSM:s1", "@RG\tID:b\tSM:s2"]
    for i in range(16):
        p = 100 + i * 2
        read = list(seq[p:p + 60])
        if i % 2:                                     # odd reads carry T/G at 150
            read[150 - p] = "T" if seq[150] != "T" else "G"
        lines.append(f"r{i}\t{16 if i % 3 == 0 else 0}\tchr1\t{p + 1}\t60\t60M\t*\t0\t0\t"
                     f"{''.join(read)}\t*\tRG:Z:{'ab'[i % 2]}")
    sam = tmp_path / "s.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "s.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    return bam


def _open_bam(qapp, genome, bam):
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(bam)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 700)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    return session, panel


def _wait_reads(qapp, c, timeout: float = 10.0) -> None:
    """Reads arrive in the background; a coverage track no longer loads them first."""
    end = time.time() + timeout
    while time.time() < end:
        span = c.visible_span()
        if span is not None and all(
                t.loaded_near(c.model.ref_id, int(span[0]), int(span[1]))
                for t in c.tracks if t.kind == gt.KIND_ALIGNMENT and hasattr(t, "loaded_near")):
            break
        c.viewport().repaint()
        qapp.processEvents()
        time.sleep(0.01)
    c.viewport().repaint()
    qapp.processEvents()


def test_sort_by_base_puts_the_variant_reads_on_top(qapp, genome, tmp_path):
    session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    c.viewport().grab()
    t = c.tracks[0]
    panel.sort_track(0, "base", 150)
    _wait_reads(qapp, c)          # the rows are sorted once the reads are in
    c.viewport().grab()
    placed = sorted((yoff, it.name) for it, yoff in c._placed(t, 150, 151) if yoff is not None)
    names = [n for _y, n in placed]
    odd = [n for n in names if int(n[1:]) % 2]
    assert names[:len(odd)] == odd and len(odd) == 8
    assert gt.read_session(session)["tracks"][0]["settings"]["sort"]["by"] == "base"
    panel._set_track_setting(0, "sort", None)
    assert "sort" not in t.settings


def test_group_by_sample_draws_bands(qapp, genome, tmp_path):
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    _wait_reads(qapp, c)             # the heights below are of loaded reads (a busy run)
    c.viewport().grab()
    h0 = c._extra_track_h(c.tracks[0])
    panel._set_track_setting(0, "group_by", "sample")
    _wait_reads(qapp, c)
    c.viewport().grab()
    qapp.processEvents()
    groups, _h = c._layout(c.tracks[0])
    assert [g for g, _top, _n in groups] == ["s1", "s2"]
    by_group = {}
    for it, yoff in c._placed(c.tracks[0], 100, 220):
        by_group.setdefault("ab"[int(it.name[1:]) % 2], []).append(yoff)
    # s1 (read group a) reads sit above every s2 read
    assert max(y for y in by_group["a"] if y is not None) < \
        min(y for y in by_group["b"] if y is not None)
    assert c._extra_track_h(c.tracks[0]) != h0
    from PySide6.QtWidgets import QMenu

    menu = QMenu()
    c.track_menu_bp = 150
    panel._fill_track_menu(menu, 0)
    labels = [a.text() for a in menu.actions()]
    assert "Group by" in labels and "Sort reads at 151 by" in labels
    menu = QMenu()                       # right-click on the name: no base pointed at
    c.track_menu_bp = None
    panel._fill_track_menu(menu, 0)
    act = next(a for a in menu.actions() if a.text().startswith("Sort reads"))
    assert not act.isEnabled() and act.menu() is None


def test_collapsed_pairs_and_filters_in_the_view(qapp, genome, tmp_path):
    from editbrowser.widgets.genome_tracks_view import MODE_COLLAPSED

    session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    t = c.tracks[0]
    expanded = c._extra_track_h(t)
    rows = c._max_rows(t)
    panel._set_track_mode(0, MODE_COLLAPSED)
    # the track keeps its height (trimmed to whole rows); thinner rows fit more
    assert abs(c._extra_track_h(t) - expanded) < c._row_h(t) + 10 and c._max_rows(t) > rows
    # collapsed: thin touching rows (2 px), not one row
    ys = {y for _it, y in c._placed(t, 100, 220) if y is not None}
    assert c._row_h(t) == 2 and len(ys) > 1 and all(y % 2 == 0 for y in ys)
    c.viewport().grab()
    panel._set_track_setting(0, "pairs", True)
    panel._set_track_setting(0, "min_mapq", 61)            # every read has MAPQ 60
    c.viewport().grab()
    assert c._placed(t, 100, 220) == []
    insp = panel._track_inspector
    assert insp.pairs.isChecked() and insp.min_mapq.value() == 61
    saved = gt.read_session(session)["tracks"][0]["settings"]
    assert saved["pairs"] is True and saved["min_mapq"] == 61 and saved["mode"] == "collapsed"


@pytest.fixture(autouse=True)
def _own_browser_settings(tmp_path, monkeypatch):
    """The recent-genomes list goes to a test file, never the user's settings."""
    from PySide6.QtCore import QSettings

    import editbrowser.widgets.genome_browser_window as gbw

    ini = str(tmp_path / "browser_settings.ini")
    monkeypatch.setattr(gbw, "_settings", lambda: QSettings(ini, QSettings.Format.IniFormat))


def test_genome_browser_reopens_the_last_genome(qapp, genome, tmp_path, monkeypatch):
    import editbrowser.widgets.genome_browser_window as gbw

    other = tmp_path / "other.fa"
    other.write_text(">c\n" + "ACGT" * 100 + "\n")
    s1 = gt.session_path_for(genome)
    gt.write_session(s1, genome, [])
    s2 = gt.session_path_for(other)
    gt.write_session(s2, other, [])
    assert gbw.recent_sessions() == []
    gbw.remember_session(s1)
    gbw.remember_session(s2)
    gbw.remember_session(s1)
    assert gbw.recent_sessions() == [s1, s2]
    assert gbw.session_reference(s2) == other

    # Tools > Genome Browser opens the last one, whatever is selected
    opened = []

    class _Main:
        show_genome = staticmethod(lambda s, r, w=None: opened.append((s, r)))
        show_blank = staticmethod(lambda: opened.append("ask"))

    from editbrowser.app import WindowManager

    WindowManager.open_last(_Main())
    assert opened == [(s1, genome)]
    monkeypatch.setattr(gbw, "recent_sessions", list)
    WindowManager.open_last(_Main())
    assert opened[-1] == "ask"


def test_genome_menu_lists_recent_genomes(qapp, genome):
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [])
    win = GenomeBrowserWindow(session, genome)
    win.open_session()
    asked = []
    win.genomeRequested.connect(asked.append)
    win._fill_genome_menu()
    acts = [a for a in win.genome_menu.actions() if not a.isSeparator()]
    assert acts[0].text() == "Open genome…"
    assert [a.text() for a in acts if a.isCheckable()] == ["g.fa"]
    assert acts[-1].isChecked()
    acts[0].trigger()
    acts[-1].trigger()
    # a genome's working session (<fasta>_browser.ebsession) opens as the genome alone:
    # a session loads only when it is chosen in Sessions (qian, 2026-11-19)
    assert asked == [None, genome]
    # the genome is a drop-down chip right after Back / Forward, before the sequence
    crumbs = win.panel._crumbs
    assert crumbs.genome.isVisible() and crumbs.genome.menu() is win.genome_menu
    assert crumbs.genome.text() == "g.fa"          # no ▾: the name is the drop-down
    lay = crumbs.layout()
    assert lay.indexOf(crumbs.forward) < lay.indexOf(crumbs.genome) < lay.indexOf(crumbs.chrom)
    # long names are shortened in the middle at a fixed width
    long = "scaffold_" + "x" * 80 + "_end"
    crumbs.set_where(long, 0, 100, "")
    assert crumbs.chrom.width() == crumbs.CHROM_W or crumbs.chrom.maximumWidth() == crumbs.CHROM_W
    assert "…" in crumbs.chrom.text() and crumbs.chrom.text().endswith("end")  # font: _ may go
    assert crumbs._chrom_name == long
    win.close()


def test_genome_browser_window_has_no_title_or_tabs_and_fills_the_width(qapp, genome):
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")}])
    win = GenomeBrowserWindow(session, genome)
    win.resize(500, 400)
    win.open_session()
    _wait_tracks(qapp, win.panel, 1)
    assert win.windowTitle() == "g.fa"
    assert not win.panel._title.isVisible()
    assert not win.panel._tabs.tabBar().isVisible()
    c = win.panel.canvas
    win.resize(1400, 800)
    qapp.processEvents()
    # the whole reference still spans the (now wider) view
    assert c.x_of(c.model.length) > c.viewport().width() - 20
    win.close()


def test_gene_label_leaves_the_intron_visible(qapp, tmp_path):
    from PySide6.QtGui import QColor

    seq = "ACGT" * 2500
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + seq + "\n")
    (tmp_path / "m.gff3").write_text(
        "chr1\t.\tmRNA\t101\t3000\t.\t+\t.\tID=m1;Name=BLGH_00875-mRNA-1\n"
        "chr1\t.\texon\t101\t200\t.\t+\t.\tParent=m1\n"
        "chr1\t.\texon\t2901\t3000\t.\t+\t.\tParent=m1\n"
        "chr1\t.\tCDS\t101\t200\t.\t+\t0\tParent=m1\n"
        "chr1\t.\tCDS\t2901\t3000\t.\t+\t0\tParent=m1\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [{"path": str(tmp_path / "m.gff3")}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 400)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    c.show_range(50, 3050)
    t = c.tracks[0]
    it = t.fetch("chr1", 0, 4000)[0][0]
    fm_w = 90
    _rect, _pen, over_line, _fill = c._gene_label(it, QColor("#4a90d9"), 0, 11, fm_w,
                                          c.x_of(it.start), c.x_of(it.end))
    assert over_line          # exons too narrow at this zoom: written over the line
    c.show_range(100, 210)    # zoomed into the first exon: the name goes inside it
    _rect, _pen, over_line, _fill = c._gene_label(it, QColor("#4a90d9"), 0, 11, fm_w,
                                          c.x_of(it.start), c.x_of(it.end))
    assert not over_line
    panel.grab()


def test_feature_popup_copies_its_sequence_and_files_drop_in_as_tracks(qapp, genome):
    from PySide6.QtCore import QMimeData, QUrl
    from PySide6.QtGui import QDropEvent, QGuiApplication

    from editbrowser.widgets.track_item_popup import TrackItemPopup

    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 500)
    panel.show()
    qapp.processEvents()
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(genome.parent / "a.gff3")),
                  QUrl.fromLocalFile(str(genome))])          # the FASTA is not a track
    assert panel._dropped_tracks(mime) == [genome.parent / "a.gff3"]
    from PySide6.QtCore import QPointF, Qt

    ev = QDropEvent(QPointF(200, 200), Qt.DropAction.CopyAction, mime,
                    Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier)
    panel.dropEvent(ev)
    _wait_tracks(qapp, panel, 1)
    assert [t.name for t in panel.canvas.tracks] == ["a.gff3"]
    gene = next(it for it, _r in panel.canvas.tracks[0].fetch("chr1", 0, 10000)
                if it.name == "GeneA")
    pop = TrackItemPopup(gene, chrom="chr1", fetch=panel._reference_fetcher())
    assert [b.text() for b in (pop.copy_name, pop.copy_all)] == ["Copy name", "Copy details"]
    pop.copy_name.click()
    assert QGuiApplication.clipboard().text() == "GeneA"


def test_duplicate_add_warns_and_junction_alone_does_not_block_bam(
        qapp, genome, tmp_path, monkeypatch):
    """Already-open files get a warning; a leftover splice-junction track must not stop
    the BAM from being added again after the reads were removed."""
    from pathlib import Path

    from PySide6.QtCore import QMimeData, QUrl

    bam = _snp_bam(tmp_path)
    _session, panel = _open_bam(qapp, genome, bam)
    c = panel.canvas
    warned = []
    monkeypatch.setattr(panel, "_warn_tracks_already_added",
                        lambda paths: warned.append([Path(p).name for p in paths]))
    # same BAM again: warn, no second alignment track
    before = len(c.tracks)
    panel.genes.add_files([bam])
    assert warned and bam.name in warned[0]
    assert len([t for t in c.tracks if t.kind == gt.KIND_ALIGNMENT]) == 1
    assert len(c.tracks) == before

    # junctions share the BAM path; remove only the alignment and leave a junction
    aln_i = next(i for i, t in enumerate(c.tracks) if t.kind == gt.KIND_ALIGNMENT)
    j = gt.JunctionTrack(bam, source=c.tracks[aln_i])
    c.tracks.insert(aln_i, j)
    c._tracks_changed()
    # removing the BAM also clears its junction overlay
    aln_i = next(i for i, t in enumerate(c.tracks) if t.kind == gt.KIND_ALIGNMENT)
    c.remove_tracks([aln_i])
    assert not any(t.kind == gt.KIND_ALIGNMENT for t in c.tracks)
    assert not any(t.kind == gt.KIND_JUNCTION and t.path == bam for t in c.tracks)

    # orphan junction alone must not block re-adding the BAM
    c.add_track(gt.JunctionTrack(bam))
    warned.clear()
    fresh, dup = panel._partition_new_tracks([bam])
    assert fresh == [bam] and dup == []
    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(bam))])
    assert panel._dropped_tracks(mime) == [bam]
    panel.close()


def test_trackpad_scrolls_the_browser_faster(qapp, genome, tmp_path):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtGui import QWheelEvent

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.resize(600, 150)
    qapp.processEvents()
    v = c.verticalScrollBar()
    v.setValue(0)
    ev = QWheelEvent(QPointF(300, 100), QPointF(300, 100), QPoint(0, -10), QPoint(0, -30),
                     Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier,
                     Qt.ScrollPhase.ScrollUpdate, False)
    c.wheelEvent(ev)
    assert v.maximum() > 30 and v.value() == round(10 * cv.TRACKPAD_V_GAIN)


def test_shift_scroll_zooms_around_the_mouse(qapp, genome, tmp_path):
    """Up (or sideways: macOS turns Shift + wheel into that) zooms in and down zooms out,
    with a mouse wheel and a trackpad; the base under the mouse stays there."""
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtGui import QWheelEvent

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.resize(800, 300)
    qapp.processEvents()
    c.show_range(2000, 6000)
    qapp.processEvents()
    x = c.label_w + 200.0

    import sys

    def scroll(angle, phase):
        before = c.bp_at(x)
        scale = c.ppb
        # Linux / Windows: Shift + a mouse wheel moves along the sequence there (as in
        # other programs), Ctrl + wheel zooms
        mod = (Qt.KeyboardModifier.ShiftModifier if sys.platform == "darwin" or
               phase != Qt.ScrollPhase.NoScrollPhase else Qt.KeyboardModifier.ControlModifier)
        c.wheelEvent(QWheelEvent(QPointF(x, 100), QPointF(x, 100), QPoint(0, 0), angle,
                                 Qt.MouseButton.NoButton, mod, phase, False))
        qapp.processEvents()
        assert abs(c.bp_at(x) - before) <= 2 / c.ppb          # within 2 pixels
        return c.ppb / scale

    for phase in (Qt.ScrollPhase.NoScrollPhase, Qt.ScrollPhase.ScrollUpdate):
        assert scroll(QPoint(0, 120), phase) > 1.2
        assert scroll(QPoint(0, -120), phase) < 0.85
        assert scroll(QPoint(120, 0), phase) > 1.2
        assert scroll(QPoint(-120, 0), phase) < 0.85


def test_zoom_prefers_selection_over_the_mouse(qapp, genome, tmp_path):
    """With marked columns, − / + / wheel zoom around that region, not the pointer."""
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtGui import QWheelEvent

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.resize(800, 300)
    qapp.processEvents()
    c.show_range(2000, 6000)
    qapp.processEvents()
    c.set_region_selection(3000, 3200)
    mid = 3100.0
    mouse_x = c.label_w + 50.0          # far from the selection mid on screen
    ax = c.x_of(mid)
    assert abs(ax - mouse_x) > 40

    c.zoom(1.5, mouse_x)
    qapp.processEvents()
    assert abs(c.bp_at(ax) - mid) <= 2 / c.ppb

    ax = c.x_of(mid)
    scale = c.ppb
    c.wheelEvent(QWheelEvent(QPointF(mouse_x, 100), QPointF(mouse_x, 100),
                             QPoint(0, 0), QPoint(0, 120),
                             Qt.MouseButton.NoButton, Qt.KeyboardModifier.ControlModifier,
                             Qt.ScrollPhase.NoScrollPhase, False))
    qapp.processEvents()
    assert c.ppb / scale > 1.2
    assert abs(c.bp_at(ax) - mid) <= 2 / c.ppb

    c.set_region_selection(None)
    before = c.bp_at(mouse_x)
    c.zoom(1.5, mouse_x)
    qapp.processEvents()
    assert abs(c.bp_at(mouse_x) - before) <= 2 / c.ppb


def test_added_gene_track_goes_above_the_reads(qapp, genome, tmp_path):
    session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    panel._load_tracks([genome.parent / "a.gff3"])
    _wait_tracks(qapp, panel, 2)
    assert panel.canvas.tracks[0].kind == gt.KIND_ANNOTATION
    saved = [_file_name(p_["path"]) for p_ in gt.read_session(session)["tracks"]]
    assert saved[0] == "a.gff3"


def test_loading_tracks_shows_progress_dialog(qapp, genome, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QDialog

    _session, panel = _browser(qapp, genome)
    shown: list[str] = []
    real = panel._track_load_progress_dialog

    def wrap():
        dlg = real()
        shown.append(dlg.windowTitle())
        return dlg

    monkeypatch.setattr(panel, "_track_load_progress_dialog", wrap)
    gff = tmp_path / "slow.gff3"
    gff.write_text(
        "##gff-version 3\n"
        + "".join(f"c1\t.\tgene\t{i+1}\t{i+5}\t.\t+\t.\tID=g{i};Name=G{i}\n"
                  for i in range(80)))
    panel._load_tracks([gff])
    qapp.processEvents()
    assert shown == ["Loading tracks"]
    _wait_tracks(qapp, panel, 1)
    assert panel.canvas.tracks[0].kind == gt.KIND_ANNOTATION
    assert panel._tracks_btn.isEnabled()


def test_dragging_a_track_near_the_bottom_scrolls(qapp, genome, tmp_path):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    panel._load_tracks([genome.parent / "a.gff3"])
    _wait_tracks(qapp, panel, 2)
    c = panel.canvas
    c.resize(600, 160)
    qapp.processEvents()
    v = c.verticalScrollBar()
    v.setValue(0)
    vp = c.viewport()
    top0, _h0 = c._extra_spans[0]
    QTest.mousePress(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(20, top0 + 3))
    QTest.mouseMove(vp, QPoint(20, vp.height() - 5))
    assert v.value() > 0
    QTest.mouseRelease(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                       QPoint(20, vp.height() - 5))


def test_track_is_highlighted_while_its_menu_is_open(qapp, genome, monkeypatch):
    from PySide6.QtCore import QPoint
    from PySide6.QtWidgets import QMenu

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    seen = []

    class _Menu(QMenu):
        def exec(self, *_a):
            seen.append(c.menu_track)

    monkeypatch.setattr(cv, "QMenu", _Menu)
    panel._track_menu(1, QPoint(0, 0))
    assert seen == [1] and c.menu_track is None
    c.set_menu_track(0)
    c.viewport().grab()                       # the highlight draws
    c.set_menu_track(None)


def test_frame_codons_on_both_strands():
    from editbrowser.widgets.contig_view import frame_codons

    ref = "CCATGAAATAGCC"
    assert frame_codons(ref, "+", 2, 0, 13) == [(2, "M"), (5, "K"), (8, "*")]
    # reverse complement GGCTATTTCATGG read from the end: G Y F M
    assert frame_codons(ref, "−", 0, 0, 13) == [(1, "M"), (4, "F"), (7, "Y"), (10, "G")]


def test_reference_menu_adds_reverse_complement_and_translation(qapp, genome):
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(110, 140)                    # letters: the reverse complement shows
    before = c._track_y()["reads"]
    panel._set_sequence_rows(revcomp=True, frames="all")
    ys = c._track_y()
    assert "revcomp" in ys and "frames" in ys and len(c.translation_frames()) == 6
    assert ys["reads"] > before
    c.show_range(110, 140)                    # letters and amino acids draw
    c.viewport().grab()
    c.show_range(0, 9000)                     # zoomed out: no translation rows
    assert c.translation_frames() == [] and "frames" not in c._track_y()
    c.viewport().grab()
    c.show_range(100, 1600)
    assert c.complement_seq()[:4] == c.model.reference[:4].translate(
        str.maketrans("ACGT", "TGCA"))
    panel._set_sequence_rows(revcomp=False, frames="off")
    c.show_range(110, 140)                    # the same view as at the start
    assert c._track_y()["reads"] == before


def test_hover_text_stays_narrow():
    from editbrowser.widgets import genome_tracks_view as gtv

    long = ",".join(f"InterPro:IPR{i:06d}" for i in range(40))
    info = f"geneID BLGH_02691, Dbxref {gtv._short(long, gtv.TIP_VALUE_CHARS)}, Ontology {long}"
    rows = gtv._wrap(info)
    assert len(rows) <= gtv.TIP_INFO_LINES
    assert all(len(r) <= gtv.TIP_LINE_CHARS for r in rows)
    assert rows[-1].endswith("…")
    assert gtv._short("short", 10) == "short"


def test_bookmarks_from_bed_and_back():
    from editbrowser.widgets.genome_navigator import (
        Bookmark,
        bookmarks_from_bed,
        bookmarks_to_bed,
    )

    text = (
        "track name=x itemRgb=On\n"
        "# comment\n"
        "chr1\t99\t200\n"                                   # BED3: no name -> locus
        "chr1\t10\t20\tTE1\t0\t+\t10\t20\t0,128,255\n"       # BED9 colour
        "chr1\t30\t40\tLTR\tGypsy element near gene\n"         # description in col 5
        "chrX\t1\t5\tnope\n"                                  # not in this genome
        "chr1 500 20000 tail\n"                                 # spaces; end clipped
        "bad line\n")
    bms, skipped = bookmarks_from_bed(text, {"chr1": 10000})
    assert [b.name for b in bms] == ["chr1:100-200", "TE1", "LTR", "tail"]
    assert (bms[0].start, bms[0].end) == (99, 200)
    assert bms[1].color == "#0080ff"
    assert bms[2].note == "Gypsy element near gene"
    assert bms[3].end == 10000
    assert len(skipped) == 2 and "chrX" in skipped[0]
    out = bookmarks_to_bed(bms + [Bookmark("p", "chr1", 5, 6, note="a\tb")])
    again, sk = bookmarks_from_bed(out)
    assert not sk
    assert [(b.chrom, b.start, b.end, b.name) for b in again] == [
        (b.chrom, b.start, b.end, b.name) for b in bms] + [("chr1", 5, 6, "p")]
    assert again[1].color == "#0080ff" and again[2].note == "Gypsy element near gene"
    assert again[-1].note == "a b"


def test_import_bookmarks_from_bed_file(qapp, genome, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: None)
    _s, panel = _browser(qapp, genome)
    bed = tmp_path / "marks.bed"
    bed.write_text("chr1\t100\t300\tmyTE\t0\t-\t100\t300\t255,0,0\n")
    panel._import_bookmarks(str(bed))
    assert [b.name for b in panel._bookmarks] == ["myTE"]
    assert panel._rail.bookmarks[0].color == "#ff0000"
    panel._import_bookmarks(str(bed))           # the same line twice: not duplicated
    assert len(panel._bookmarks) == 1
    out = tmp_path / "out.bed"
    panel._export_bookmarks(str(out))
    assert "chr1\t100\t300\tmyTE" in out.read_text()



def test_no_read_hover_when_the_view_is_too_wide_for_reads(qapp, genome, tmp_path):
    from PySide6.QtCore import QPointF

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    c.show_range(100, 220)
    c.viewport().grab()
    i = c.tracks.index(t)
    top, _h = c._extra_spans[i]
    yoff = next(y for _it, y in c._placed(t, 150, 151) if y is not None)
    # coverage is its own track — no embedded ALN_COV_H strip above the reads
    y = top + yoff + 1 - c.verticalScrollBar().value()
    pos = QPointF(c.x_of(150) + 1, y)
    assert c.track_items_at(pos)[1]
    # the view is wider than the read window: only "Zoom in" is drawn, no hover
    t.read_window = 50
    c.viewport().grab()
    assert c.track_items_at(pos)[1] == []


def test_clicking_a_sequence_bar_keeps_the_width_in_view(qapp, tmp_path):
    from PySide6.QtCore import QPointF, Qt
    from PySide6.QtTest import QTest

    fa = tmp_path / "two.fa"
    s1, s2 = "ACGT" * 25_000, "TTGA" * 50_000
    fa.write_text(">c1\n" + s1 + "\n>c2\n" + s2 + "\n")
    (tmp_path / "a.gff3").write_text("c1\t.\tgene\t101\t900\t.\t+\t.\tID=g1;Name=G\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [{"path": str(tmp_path / "a.gff3")}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1100, 600)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    c.show_range(10_000, 30_000)
    for _ in range(3):
        qapp.processEvents()
    panel._nav_sync(record=False)
    mp = panel._rail.map
    for row, chrom in ((0, "c1"), (1, "c2")):
        bar = mp._bar(row)
        QTest.mouseClick(mp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                         QPointF(bar.left() + bar.width() * 0.5, bar.center().y()).toPoint())
        for _ in range(5):
            qapp.processEvents()
        s, e = c.visible_span()
        assert c.model.ref_id == chrom
        assert abs((e - s) - 20_000) < 2500, (chrom, s, e)
    # from a view of a whole sequence a click shows 20 kb, not the whole next one
    c.fit()
    for _ in range(3):
        qapp.processEvents()
    panel._nav_sync(record=False)
    bar = mp._bar(1)
    QTest.mouseClick(mp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPointF(bar.left() + bar.width() * 0.5, bar.center().y()).toPoint())
    for _ in range(5):
        qapp.processEvents()
    s, e = c.visible_span()
    assert abs((e - s) - 20_000) < 2500, (s, e)


def test_ruler_double_click_zooms_to_bases_and_right_or_shift_click_zooms_out(qapp, genome):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(2000, 6000)
    qapp.processEvents()
    vp = c.viewport()
    x = int(c.x_of(4000))
    QTest.mouseDClick(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                      QPoint(x, 10))
    assert c.letters()
    s, e = c.visible_span()
    assert s < 4000 < e
    w0 = e - s
    QTest.mouseClick(vp, Qt.MouseButton.RightButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(x, 10))
    s, e = c.visible_span()
    assert e - s > w0 * 1.8
    w1 = e - s
    QTest.mouseClick(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.ShiftModifier,
                     QPoint(x, 10))
    s, e = c.visible_span()
    assert e - s > w1 * 1.8
    # the double-click left that position marked; a click marks another one
    assert c.region_sel == (c.bp_at(x), c.bp_at(x) + 1) or c.region_sel[1] - c.region_sel[0] == 1
    xm = c.label_w + (vp.width() - c.label_w) // 3
    target = c.bp_at(xm)
    QTest.mouseClick(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(xm, 10))
    a, b = c.region_sel
    assert b - a == 1 and abs(a - target) <= 2
    # − / + zoom around the marked position: it stays where it was on screen
    x_before = c.x_of(a)
    c.zoom(1.5)
    assert abs(c.x_of(a) - x_before) < 3
    # hovering the ruler shows a tag there instead of a popup, with a line down the view
    c.region_sel = None
    x = c.label_w + 150
    y = c.viewport().height() - 5
    plain = c.viewport().grab().toImage().pixelColor(x, y).name()
    c.set_ruler_hover(float(x))
    assert c._ruler_hover == float(x)
    qapp.processEvents()
    assert c.viewport().grab().toImage().pixelColor(x, y).name() != plain
    c.set_ruler_hover(None)
    qapp.processEvents()
    assert c.viewport().grab().toImage().pixelColor(x, y).name() == plain


def test_browser_window_menu_bar_has_file_and_tracks(qapp, genome):
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")}])
    win = GenomeBrowserWindow(session, genome)
    win.open_session()
    _wait_tracks(qapp, win.panel, 1)
    titles = [a.text() for a in win.menuBar().actions()]
    # the macOS order, each side panel tab with its menu (qian 2026-12-13)
    assert titles == ["&File", "&Edit", "&View", "&Tracks", "&Bookmarks", "C&urate",
                      "Tea&m", "&Tools", "&Help"]
    win._fill_file_menu()
    texts = [a.text() for a in win.file_menu.actions()]
    assert texts[:2] == ["New tab", "Open genome…"] and "Close window" in texts
    win.panel.fill_tracks_menu(win.tracks_menu)
    texts = [a.text() for a in win.tracks_menu.actions()]
    assert texts[0] == "Add tracks…" and "a.gff3" in texts
    # a thin line under the top bar separates it from the overview below
    assert not win.panel._nav_rule.isHidden()
    assert win.panel._nav_rule.height() == 1
    # the position box: the chips' font, a little narrower than before
    cr = win.panel._crumbs
    cr.set_where("chr1", 0, 5000, "")
    assert cr.range.font() == cr.genome.font() == cr.chrom.font()
    # the genome and sequence names start at the left, like the position text
    win.resize(1100, 300)
    win.show()
    qapp.processEvents()
    for chip in (cr.genome, cr.chrom):
        img = chip.grab().toImage()
        y = img.height() // 2
        xs = [x for x in range(3, img.width() - 3)
              if img.pixelColor(x, y).lightness() < 120]
        assert xs and min(xs) < 20, chip.text()
    # just fits a region on a 1 Gbp chromosome
    from PySide6.QtGui import QFontMetrics
    need = QFontMetrics(cr.range.font()).horizontalAdvance("1,000,000,000-1,000,000,000")
    assert need + 16 <= cr.range.width() <= need + 30
    cr.range.setText("1,000,000,000-1,000,000,000")
    cr.range.setCursorPosition(0)
    assert cr.range.cursorRect().left() >= 0
    win.close()


def test_live_height_drag_draws_rows_without_wiping_tiles(qapp, genome, tmp_path):
    """Height drag used to stretch the picture, then wipe every tile on release."""
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    _wait_reads(qapp, c)
    c.viewport().repaint()
    qapp.processEvents()
    assert c._tile_cache
    before = set(c._tile_cache)
    epoch = c._tiles_epoch
    top, h = c._extra_spans[0]
    edge = int(top + h - gtv.TRACK_GAP / 2)
    vp = c.viewport()
    QTest.mousePress(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(c.label_w + 80, edge))
    assert c._track_resize is not None
    QTest.mouseMove(vp, QPoint(c.label_w + 80, edge + 48))
    qapp.processEvents()
    c.viewport().repaint()
    # the gesture does not clear the cache (that was the shake / reload)
    assert c._tiles_epoch == epoch
    assert before.issubset(c._tile_cache)
    QTest.mouseRelease(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                       QPoint(c.label_w + 80, edge + 48))
    assert c._track_resize is None
    assert c._tiles_epoch == epoch
    assert c.tracks[0].settings.get("height")
    panel.close()


def test_track_height_is_dragged_from_its_bottom_line_and_saved(qapp, genome):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    from editbrowser.widgets import genome_tracks_view as gtv

    session, panel = _browser(qapp, genome)
    c = panel.canvas
    vp = c.viewport()
    top, h = c._extra_spans[0]
    edge = int(top + h - 2)
    assert c.tracks_hover_cursor(QPointF(300, top + 3)) is None
    assert c.tracks_hover_cursor(QPointF(300, edge)) == Qt.CursorShape.SplitVCursor
    # only a few pixels off the rule — not the empty band between tracks
    assert c.tracks_hover_cursor(QPointF(300, edge + 3)) == Qt.CursorShape.SplitVCursor
    assert c.tracks_hover_cursor(QPointF(300, edge + 20)) is None
    QTest.mousePress(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(300, edge))
    QTest.mouseMove(vp, QPoint(300, edge + 40))
    QTest.mouseRelease(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                       QPoint(300, edge + 40))
    assert c._extra_spans[0][1] == h + 40          # exactly as tall as dragged
    assert [t.name for t in c.tracks] == ["a.gff3", "r.paf"]     # not reordered
    saved = gt.read_session(session)["tracks"][0]
    assert saved.get("settings", {}).get("height") == c.tracks[0].settings["height"]
    # rows below the track's height are not laid out: a short track shows few rows
    c.set_track_height(1, gtv.MIN_ROWS_H)
    t = c.tracks[1]
    assert c._shown_rows(t) == max(1, gtv.MIN_ROWS_H // c._row_h(t))
    # back to the default from the menu
    panel._set_track_height(0, None)
    assert "height" not in c.tracks[0].settings
    assert c._extra_spans[0][1] == h


def test_height_cursor_matches_painted_rule_when_scrolled(qapp, genome):
    """SplitV must sit on the on-screen rule, not page Y (scroll used to miss)."""
    from PySide6.QtCore import Qt

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel._set_track_height(0, 280)
    panel._set_track_height(1, 280)
    qapp.processEvents()
    c.viewport().repaint()
    qapp.processEvents()
    assert c.verticalScrollBar().maximum() > 0
    c.verticalScrollBar().setValue(min(140, c.verticalScrollBar().maximum()))
    qapp.processEvents()
    c.viewport().repaint()
    qapp.processEvents()
    v = c.verticalScrollBar().value()
    c._resize_hover = None
    # mid-track body: never the height cursor
    top1, h1 = c._extra_spans[1]
    mid_vp = top1 + h1 / 2 - v
    assert c.tracks_hover_cursor(QPointF(300, mid_vp)) is None
    # the painted rule for track 0 (if still on screen) or track 1
    for i, (top, h) in enumerate(c._extra_spans[:-1]):
        vp_y = c._resize_rule_viewport_y(i)
        assert vp_y is not None
        if not 0 <= vp_y < c.viewport().height():
            continue
        c._resize_hover = None
        assert c.tracks_hover_cursor(QPointF(300, vp_y)) == Qt.CursorShape.SplitVCursor
        assert c.resize_edge_at(QPointF(300, vp_y)) == i
    panel.close()


def test_height_cursor_override_survives_tooltip_leave(qapp, genome):
    """QToolTip Leave must not drop SplitV while the pointer is still on the line."""
    from PySide6.QtCore import QEvent, QPoint, Qt
    from PySide6.QtGui import QCursor
    from PySide6.QtWidgets import QApplication, QToolTip

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    vp = c.viewport()
    top, h = c._extra_spans[0]
    edge = QPoint(300, int(top + h - 2))
    assert c.tracks_hover_cursor(QPointF(edge)) == Qt.CursorShape.SplitVCursor
    c._apply_resize_cursor(True)
    assert c._split_v_override
    # Put the cursor over the viewport so leaveEvent's geometry check keeps SplitV
    QCursor.setPos(vp.mapToGlobal(edge))
    qapp.processEvents()
    QToolTip.showText(vp.mapToGlobal(edge), "depth tip", c)
    qapp.processEvents()
    c.leaveEvent(QEvent(QEvent.Type.Leave))
    qapp.processEvents()
    # still over the viewport geometrically → override stays
    assert c._split_v_override
    assert QApplication.overrideCursor() is not None
    QToolTip.hideText()
    c._apply_resize_cursor(False)
    panel.close()


def test_line_between_tracks_is_clear_across_names_and_data(qapp, genome):
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    qapp.processEvents()
    top, h = c._extra_spans[0]
    img = c.viewport().grab().toImage()
    y = int(top + h - 2)
    want = c._track_rule_color().name()
    assert img.pixelColor(20, y).name() == want                     # name column
    assert img.pixelColor(c.label_w + 200, y).name() == want        # data area
    assert img.pixelColor(c.label_w + 200, y - 1).name() != want    # a single line


def test_freeze_at_top_sticks_under_the_ruler(qapp, genome, monkeypatch):
    session, panel = _browser(qapp, genome)
    c = panel.canvas
    # make the page tall enough to scroll past the second track
    panel._set_track_height(0, 320)
    panel._set_track_height(1, 320)
    qapp.processEvents()
    top1, h1 = c._extra_spans[1]
    base = c._ruler_pin_h()
    assert c.stuck_frozen_tracks(0) == []
    panel._set_track_setting(1, "frozen", True)
    assert c.tracks[1].settings.get("frozen")
    # not stuck until scrolled so its top meets the ruler pin
    assert c.stuck_frozen_tracks(0) == []
    v_hit = max(0, top1 - base)
    stuck = c.stuck_frozen_tracks(v_hit)
    assert len(stuck) == 1 and stuck[0][0] == 1 and stuck[0][3] == base
    assert stuck[0][2] == h1
    monkeypatch.setattr(c.verticalScrollBar(), "value", lambda: v_hit)
    assert c.browser_pinned_h() == base + h1
    assert c.track_at_y(c._header_y(QPointF(20, base + 4))) == 1
    # remembered in the session
    assert gt.read_session(session)["tracks"][1].get("settings", {}).get("frozen") is True
    panel._set_track_setting(1, "frozen", None)
    assert c.stuck_frozen_tracks(v_hit) == []


@pytest.mark.skipif(sys.platform == "win32",
                    reason="pixel layout: other fonts on the Windows test machine")
def test_a_frozen_track_looks_as_it_does_unfrozen(qapp, genome):
    """Frozen at the top, a track keeps the name column (its features do not run over
    it) and the lines through every track (the position line) run through it too."""
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel._set_track_height(0, 320)
    panel._set_track_height(1, 400)     # room to scroll past its top (thinner bars)
    panel.resize(1000, 500)
    panel.show()
    qapp.processEvents()
    c.show_range(0, 400)
    qapp.processEvents()
    top1, h1 = c._extra_spans[1]
    base = c._ruler_pin_h()
    panel._set_track_setting(1, "frozen", True)
    c.verticalScrollBar().setValue(int(top1 - base) + 40)
    qapp.processEvents()
    stuck = c.stuck_frozen_tracks()
    assert stuck and stuck[0][0] == 1
    vy, sh = stuck[0][3], stuck[0][2]
    x = c.label_w + 150
    c._ruler_hover = float(x)
    c.viewport().repaint()
    img = c.viewport().grab().toImage()
    window = c.palette().color(c.palette().ColorRole.Window).name()
    y = vy + sh // 2
    assert img.pixelColor(int(c.label_w) - 3, y).name() == window   # name column kept
    from editbrowser.widgets.genome_tracks_view import _SEL_EDGE

    assert img.pixelColor(x, y).name() == _SEL_EDGE.name()          # the line runs on
    import os
    if os.environ.get("SHOT"):
        img.save(os.environ["SHOT"])
    c._ruler_hover = None
    panel.close()


def test_scrolling_long_reads_never_moves_a_read(qapp, tmp_path):
    """qian: long reads on top as in IGV, no flash. A real BAM of short and long
    reads, scrolled left and right frame by frame: once the rows of the sequence are
    in, no read ever changes row (they come from all reads of the sequence, not from
    the edge of the view)."""
    import random

    pysam = pytest.importorskip("pysam")
    L = 400_000
    rnd = random.Random(1)
    fa = tmp_path / "g.fa"
    seq = "".join(rnd.choice("ACGT") for _ in range(L))
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, L, 60)) + "\n")
    lines = [f"@SQ\tSN:chr1\tLN:{L}"]
    for n in range(1500):
        ln = rnd.randrange(15000, 40000) if n % 4 == 0 else rnd.randrange(500, 3000)
        p = rnd.randrange(0, L - ln)
        lines.append(f"r{n}\t0\tchr1\t{p + 1}\t60\t{ln}M\t*\t0\t0\t*\t*")
    (tmp_path / "s.sam").write_text("\n".join(lines) + "\n")
    bam = tmp_path / "s.bam"
    pysam.sort("-o", str(bam), str(tmp_path / "s.sam"))
    pysam.index(str(bam))
    _session, panel = _open_bam(qapp, fa, bam)
    panel.resize(1200, 800)
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)

    def spin(sec):
        end = time.time() + sec
        while time.time() < end:
            qapp.processEvents()
            c.viewport().repaint()

    c.show_range(250_000, 290_000)
    end = time.time() + 10
    while time.time() < end and (t._region is None or t._region.fixed is None):
        spin(0.05)
    assert t._region is not None and t._region.fixed is not None
    seen: dict = {}
    moved = []
    h = c.horizontalScrollBar()
    for step in [-60] * 40 + [80] * 40:
        c.begin_view_interaction()
        h.setValue(h.value() + step)
        spin(0.02)
        span = c.visible_span()
        for it, row in t.fetch_loaded("chr1", int(span[0]), int(span[1])):
            k = (it.name, it.start)
            if seen.setdefault(k, row) != row:
                moved.append(k)
    assert seen and not moved
    panel.close()


def test_no_position_box_on_hover_in_the_browser(qapp, genome, tmp_path, monkeypatch):
    shown = []
    monkeypatch.setattr(cv.QToolTip, "showText", lambda *a, **k: shown.append(a[1]))
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(5000, 6000)            # no reads here
    c.viewport().grab()
    for y in range(40, c.viewport().height() - 10, 15):
        _mouse(c, "move", c.label_w + 120, y)
    assert not any("No coverage" in t or t.startswith("Position") for t in shown)


def test_view_box_is_centred_on_the_overview_bar(qapp, genome):
    from PySide6.QtGui import QColor

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(4000, 4400)
    qapp.processEvents()
    ov = panel.overview
    img = ov.grab().toImage()
    # the view box is blue now (ideogram look, qian 2026-12-13)
    blue = QColor("#1f6fd6")

    def is_blue(col):
        return col.blue() > 150 and col.red() < 110 and col.green() < 150

    x = int(ov._x0() + 4200 * ov._scale())
    ys = [y for y in range(img.height()) for dx in (-3, -2, -1, 0, 1, 2, 3)
          if is_blue(img.pixelColor(x + dx, y))]
    assert ys and blue.isValid()
    mid = ov.SLIM_HEIGHT / 2
    above, below = mid - min(ys), max(ys) + 1 - mid
    assert abs(above - below) <= 1


def test_mark_button_bookmarks_the_view(qapp, genome, monkeypatch):
    from PySide6.QtWidgets import QDialog

    from editbrowser.widgets import genome_navigator as gn

    monkeypatch.setattr(gn.BookmarkDialog, "exec", lambda self: QDialog.DialogCode.Accepted)
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    btn = panel._mark_btn
    # an icon button now (qian 2026-12-11): no text, its name on the hover card
    assert btn.isVisible() and btn.text() == "" and not btn.icon().isNull()
    assert btn.toolTip().startswith("Bookmark this view (B)")
    c.show_range(2000, 3000)
    a, b = c.visible_span()
    n = len(panel._bookmarks)
    btn.click()
    bm = panel._bookmarks[-1]
    assert len(panel._bookmarks) == n + 1
    assert bm.chrom == "chr1" and (bm.start, bm.end) == (max(0, a), min(10_000, b))
    # a region marked on the ruler is bookmarked instead
    c.set_region_selection(2200, 2300)
    btn.click()
    assert (panel._bookmarks[-1].start, panel._bookmarks[-1].end) == (2200, 2300)


def test_top_bar_icon_buttons(qapp, genome, monkeypatch):
    """Select, Fit, Mark, Copy position and Export image are small icon buttons
    (RepeatViewer's look): no text, a name on the hover card, a sharp 2x icon."""
    from PySide6.QtCore import QSize
    from PySide6.QtWidgets import QApplication

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    qapp.processEvents()
    btns = [panel._select_btn, panel._nav_fit_btn, panel._mark_btn,
            panel._copy_pos_btn, panel._image_btn, panel._dot_btn]
    for b in btns:
        assert b.isVisible() and b.text() == ""
        assert b.accessibleName() and b.toolTip().startswith(b.accessibleName())
        assert b.width() <= b.height() + 8               # small squares
        pm = b.icon().pixmap(QSize(14, 14), 2.0)
        assert pm.devicePixelRatio() == 2.0 and pm.width() == 28
        img = pm.toImage()
        assert any(img.pixelColor(x, y).alpha() > 0
                   for x in range(img.width()) for y in range(img.height()))
    assert len({b.y() for b in btns}) == 1
    # Copy position: the view, or the region marked on the ruler, as chr:start-end
    c.show_range(2000, 3000)
    a, b = c.visible_span()
    panel._copy_pos_btn.click()
    assert QApplication.clipboard().text() == f"chr1:{a + 1}-{min(b, 10_000)}"
    assert panel._copy_pos_btn.toolTip().startswith("Copied chr1:")
    c.set_region_selection(2200, 2300)
    panel._copy_pos_btn.click()
    assert QApplication.clipboard().text() == "chr1:2201-2300"
    # Export image asks for a file (File › Export Image…)
    asked = []
    monkeypatch.setattr(panel, "save_image", lambda *a: asked.append(1))
    panel._image_btn.click()
    assert asked == [1]
    panel.close()


def test_wide_view_mapping_tracks_are_compact_without_read_layout(
        qapp, genome, tmp_path, monkeypatch):
    """Past BAM_READ_WINDOW reads are not drawn: short zoom-in note only (coverage
    lives on its own track) and skip laying out empty read rows."""
    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    # the test genome is only 10 kb — shrink the window so "wide" applies here
    t.read_window = 50
    c.show_range(0, 400)
    c._update_scrollbars()
    assert not t.reads_visible(*c.visible_span())
    assert c._aln_cov_band(t) == 0
    assert c._extra_track_h(t) == gtv.NOTE_H + gtv.TRACK_GAP
    assert c._hidden_rows(t) == 0
    layouts = []
    real = c._layout
    monkeypatch.setattr(c, "_layout",
                        lambda tr: layouts.append(tr) or real(tr))
    fetches = []
    monkeypatch.setattr(t, "_region_for",
                        lambda *a, **k: fetches.append(a) or None)
    c.viewport().grab()
    assert layouts == []
    assert fetches == []                      # must not decode BAM when zoomed out
    t.read_window = gt.BAM_READ_WINDOW
    c.show_range(100, 220)
    c._update_scrollbars()
    # the default height, trimmed to whole rows (the same small gap under the last)
    assert abs(c._extra_track_h(t) - (gtv.DEFAULT_ALN_TRACK_H - gtv.ALN_COV_H - 2)) \
        < c._row_h(t)


def test_wide_view_does_not_fetch_bam_for_subwindow_tiles(
        qapp, genome, tmp_path, monkeypatch):
    """A 512 px tile can be < 100 kb even when the view is wider — coverage and
    layout_version must not start BAM fetches for those sub-windows."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    t.read_window = 50
    # seed a fake loaded region as if the user had zoomed in before
    t._region = object()
    c.show_range(0, 400)
    c._update_scrollbars()
    c.viewport().grab()
    assert t._region is None                  # released once the view is wide
    # a window wider than read_window: complete without loading, no version bump
    assert t.layout_version("chr1", 0, 200) == 0
    assert t.tile_complete("chr1", 0, 200)


def test_tile_builds_are_budgeted_like_a_game_frame(
        qapp, genome, tmp_path, monkeypatch):
    """Missing tiles are not all rasterized in one paint — over-budget ones use LOD
    and a refine pass continues afterward."""
    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    _wait_reads(qapp, c)
    c.viewport().grab()
    t = c.tracks[0]
    # force every tile miss so the budget is exercised
    c._tile_cache.clear()
    monkeypatch.setattr(c, "TILES_PER_FRAME", 1)
    lod = []
    real_lod = c._paint_tile_lod
    monkeypatch.setattr(c, "_paint_tile_lod",
                        lambda *a, **k: lod.append(1) or real_lod(*a, **k))
    c._view_live = False
    c._zoom_live = False
    c.viewport().repaint()
    assert c._tile_builds <= 1
    # the rest: a refine pass, cheap LOD, or (with the last picture shown stretched)
    # background workers
    assert c._tiles_deferred or lod or c._tile_bake_pending
    # settle refine fills the rest without staying in interaction LOD forever
    c._end_view_interaction()
    for _ in range(8):
        qapp.processEvents()
        c.viewport().repaint()
        if not c._tiles_deferred:
            break
    assert c._tile_builds >= 0


def test_view_interaction_marks_camera_busy(qapp, genome, tmp_path):
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.begin_view_interaction()
    assert c._view_live and c._view_busy()
    c._end_view_interaction()
    assert not c._view_live


def test_mapping_track_has_a_fixed_height_and_marks_hidden_rows(
        qapp, genome, tmp_path, monkeypatch):
    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    _wait_reads(qapp, c)                # reads arrive in the background
    c.viewport().grab()
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    i = c.tracks.index(t)
    rh = c._row_h(t)
    # the default height, whatever the reads need (no embedded coverage strip)
    assert c._aln_cov_band(t) == 0
    # the default height, trimmed to whole rows (the same small gap under the last)
    assert abs(c._extra_track_h(t) - (gtv.DEFAULT_ALN_TRACK_H - gtv.ALN_COV_H - 2)) \
        < c._row_h(t)
    assert c._hidden_rows(t) == 0
    # a set height is kept exactly; rows that do not fit are counted for the mark
    rows = t.row_count(c.model.ref_id)
    c.set_track_height(i, 2 * rh)
    assert c._extra_track_h(t) == 2 * rh + gtv.TRACK_GAP
    assert c._hidden_rows(t) == rows - 2
    marks = []
    real = c._paint_more_mark
    monkeypatch.setattr(c, "_paint_more_mark",
                        lambda p, t_, top, h, w: marks.append(c._hidden_rows(t_)) or
                        real(p, t_, top, h, w))
    c.viewport().grab()
    assert marks == [rows - 2]
    # the mark's strip is never shifted sideways with the reads
    top, h = c._extra_spans[i]
    # the mark and the row above it (its top edge reaches into that row) stay out
    # of the sideways pixel shift: shifted, that edge was left as a grey line
    assert c._blit_rects == [(top, h - gtv.TRACK_GAP - gtv.GenomeTracksMixin.MORE_H - 2)]

def test_rail_sessions_under_gene_editor(qapp, genome, tmp_path, monkeypatch):
    """Sessions on its own tab: Save / Open / recent list."""
    from pathlib import Path

    from editbrowser.widgets import genome_browser_window as gbw

    session, panel = _browser(qapp, genome)
    gbw.remember_session(session)
    sp = panel.sessions_panel
    assert sp.store.text() == "Save"
    assert sp.load.text() == "Open…"
    # Sessions on its own tab under Team (qian 2026-12-14); Gene editor and Team too
    rail = panel._rail
    assert rail._pages["sessions"]["body"].isAncestorOf(sp)
    gene_h = panel.genes.section.holder
    team_h = panel.genes.team_section.holder
    assert rail._pages["curate"]["extra"].indexOf(gene_h) > -1     # the Curate tab
    assert rail._pages["team"]["extra"].indexOf(team_h) > -1       # its own Team tab
    assert rail._pages["display"]["body"].isAncestorOf(panel.layout_panel)
    # the genome's own working session is not listed (a genome opened on its own);
    # a saved session is
    sp.refresh(session)
    assert sp.current.text() == ""
    saved = tmp_path / "mine.rvgb"
    gt.write_session(saved, genome, [{"path": str(genome.parent / "a.gff3")}])
    gbw.remember_session(saved)
    sp.refresh(saved)
    assert "Current:" in sp.current.text()
    assert sp._list.count() >= 1
    # a recent session's info window: name, full path, genome, tracks, saved
    row = sp._list.itemAt(0).widget()
    assert row.tip_lines[:2] == [saved.name, str(saved)]
    assert f"Genome: {genome.name}" in row.tip_lines
    assert any(t.startswith("Tracks: ") for t in row.tip_lines)
    assert row.toolTip() == "" and not row.tip_compact
    # right-click on the rail: every section open, or every section folded
    rail = panel._rail
    rail.set_all_open(False)
    assert rail.sections() and not any(s.head.isChecked() for s in rail.sections())
    rail.set_all_open(True)
    assert all(s.head.isChecked() for s in rail.sections())
    loaded = []
    monkeypatch.setattr(panel, "_load_session", lambda p: loaded.append(Path(p)))
    other = tmp_path / "other.rvgb"
    gt.write_session(other, genome, [])
    sp.loadRequested.emit(other)
    assert loaded == [other]
    monkeypatch.setattr(panel, "_save_session_as", lambda: loaded.append("store"))
    sp.storeRequested.emit(None)
    assert loaded[-1] == "store"
    panel.close()


def test_sessions_list_current_on_top_filter_rename_remove(qapp, genome, tmp_path,
                                                          monkeypatch):
    """Sessions: New / Save / Load, count + Sort like Sequences, current bold on
    top for Recent, a filter, Rename… and Remove from list on the right-click menu."""
    from editbrowser.widgets import genome_browser_window as gbw
    from editbrowser.widgets.sessions_panel import SORT_NAME, SessionsPanel

    monkeypatch.setattr(gbw, "_settings", lambda: _MemSettings())
    paths = []
    for k in range(5):
        p = tmp_path / f"s{k}.rvgb"
        gt.write_session(p, genome, [])
        gbw.remember_session(p)
        paths.append(p)
    sp = SessionsPanel()
    sp.resize(300, 600)
    sp.show()
    assert [b.text() for b in (sp.new, sp.store, sp.load)] == ["New", "Save", "Open…"]
    news = []
    sp.newRequested.connect(lambda: news.append(1))
    sp.new.click()
    assert news == [1]
    sp.refresh(paths[1])
    rows = [sp._list.itemAt(i).widget() for i in range(sp._list.count())]
    assert rows[0].title.full_text() == "s1.rvgb" and rows[0].property("current")
    # only the current session's name is bold
    assert rows[0].title.font().weight() > rows[1].title.font().weight()
    assert sp.filter.isVisible() and sp.count.text() == "5 sessions"
    assert sp.sort.text().startswith("Sort: Recent")
    assert "rgba" not in rows[0].styleSheet()       # no tint for the current one
    # Sort by name: alphabetical, current stays bold but need not be first
    sp.set_sort(SORT_NAME)
    assert sp.sort.text().startswith("Sort: Name")
    named = [sp._list.itemAt(i).widget().title.full_text() for i in range(sp._list.count())]
    assert named == sorted(named, key=str.lower)
    sp.set_sort("recent")
    # Cmd-click two sessions, then Delete: both off the list, files kept
    from unittest import mock

    from PySide6.QtCore import Qt as _Qt
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication as _QA

    with mock.patch.object(_QA, "keyboardModifiers",
                           staticmethod(lambda: _Qt.KeyboardModifier.ControlModifier)):
        sp._row_clicked(paths[3])
        sp._row_clicked(paths[4])
    assert sp._selected == [paths[3], paths[4]]
    QTest.keyClick(sp, _Qt.Key.Key_Delete)
    assert paths[3] not in gbw.recent_sessions() and paths[4] not in gbw.recent_sessions()
    assert paths[3].is_file() and sp._selected == []
    assert sp.count.text() == "3 sessions"
    # every window's list is the same: a second list follows the first one's change
    other = SessionsPanel()
    other.refresh(None)
    assert other.count.text() == "3 sessions"
    gbw.forget_session(paths[0])
    assert sp.count.text() == "2 sessions" and other.count.text() == "2 sessions"
    gbw.remember_session(paths[0])
    assert other.count.text() == "3 sessions"
    other.close()
    # Shift-click picks the range from the last clicked session
    with mock.patch.object(_QA, "keyboardModifiers",
                           staticmethod(lambda: _Qt.KeyboardModifier.NoModifier)):
        sp._row_clicked(sp._shown_paths()[0])
    with mock.patch.object(_QA, "keyboardModifiers",
                           staticmethod(lambda: _Qt.KeyboardModifier.ShiftModifier)):
        sp._row_clicked(sp._shown_paths()[2])
    assert sp._selected == sp._shown_paths()[:3]
    sp.select_sessions([])
    sp.filter.setText("s2")
    assert sp._list.count() == 1 and sp.count.text() == "1 of 3 sessions"
    sp.filter.clear()
    menu = sp.session_menu(paths[2], more=True)
    assert [a.text() for a in menu.actions() if a.text()] == [
        "Open", "Open in new tab", "Open in new window", menu.actions()[4].text(),
        "Copy file path", "Rename…", "Remove from list"]
    next(a for a in menu.actions() if a.text() == "Copy file path").trigger()
    from PySide6.QtWidgets import QApplication

    assert QApplication.clipboard().text() == str(paths[2])
    got = sp.rename_session(paths[1], "renamed")
    assert got == tmp_path / "renamed.rvgb" and got.is_file() and not paths[1].exists()
    assert sp._current_path == got and gbw.recent_sessions()[0] != paths[1]
    assert got in gbw.recent_sessions()
    sp.remove_session(paths[2])
    assert paths[2] not in gbw.recent_sessions() and paths[2].is_file()
    sp.close()


class _MemSettings:
    _store: dict = {}

    def value(self, key, default=None):
        return self._store.get(key, default)

    def setValue(self, key, value):  # noqa: N802
        self._store[key] = value


def test_browser_saves_and_opens_sessions_and_has_a_bookmarks_menu(
        qapp, genome, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QDialog

    from editbrowser.widgets import genome_navigator as gn
    from editbrowser.widgets import genome_browser_window as gbw
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    monkeypatch.setattr(gn.BookmarkDialog, "exec", lambda self: QDialog.DialogCode.Accepted)
    warned = []
    monkeypatch.setattr(gbw.QMessageBox, "warning", lambda *a, **k: warned.append(a[2]))
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")}])
    win = GenomeBrowserWindow(session, genome)
    win.open_session()
    _wait_tracks(qapp, win.panel, 1)
    win._fill_file_menu()
    texts = [a.text() for a in win.file_menu.actions()]
    assert "Open session…" in texts and "Save session as…" in texts
    # Bookmarks menu: add the view, import / export, then the bookmarks
    win._fill_bookmarks_menu()
    acts = {a.text(): a for a in win.bookmarks_menu.actions()}
    assert {"Import from BED…", "Export to BED…"} <= set(acts)
    assert not acts["Export to BED…"].isEnabled()
    win.panel.canvas.show_range(2000, 3000)
    acts["Add bookmark\tB"].trigger()
    assert len(win.panel._bookmarks) == 1
    win._fill_bookmarks_menu()
    assert win.bookmarks_menu.actions()[-1].text() == win.panel._bookmarks[0].name
    # Save Session…: tracks, heights, the place and the bookmarks in a new file
    win.panel.canvas.set_track_height(0, 77)
    out = win.save_session_as(str(tmp_path / "mine"))
    assert out == tmp_path / "mine.ebsession" and win.session == out
    data = gt.read_session(out)
    assert data["reference"] == str(genome)
    assert data["tracks"][0]["settings"]["height"] == 77
    assert len(data["bookmarks"]) == 1 and data["locus"]
    # Open Session…: asks the app for that session
    asked = []
    win.genomeRequested.connect(asked.append)
    win.open_session_file(str(session))
    assert asked == [session]
    win.open_session_file(str(tmp_path / "nope.rvgb"))   # not a session: a warning only
    assert asked == [session] and warned
    win.close()


def test_track_height_show_all_fits_every_row(qapp, genome, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMenu

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    # until the reads are in, Show all keeps the tallest height (a busy run was slower)
    _wait_reads(qapp, c)
    c.viewport().grab()
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    i = c.tracks.index(t)
    rh = c._row_h(t)
    monkeypatch.setattr(t, "row_count", lambda ref: 100)      # 100 rows: past 320 px
    assert c._extra_track_h(t) <= gtv.DEFAULT_ALN_TRACK_H
    menu = QMenu()
    panel._fill_track_menu(menu, i)
    sub = next(a.menu() for a in menu.actions() if a.text() == "Track height")
    acts = {a.text(): a for a in sub.actions()}
    assert "320 px" in acts and "Default" in acts
    acts["Show all rows"].trigger()
    assert t.settings.get("show_all") and "height" not in t.settings
    assert c._extra_track_h(t) == 100 * rh + gtv.TRACK_GAP
    # dragging (or a set height) leaves Show all
    c.set_track_height(i, 90)
    assert "show_all" not in t.settings


def test_zoom_into_reads_kicks_without_blocking(qapp, genome, tmp_path, monkeypatch):
    """Zooming from a coverage-only span into reads starts workers and returns."""
    import time

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    t.read_window = 400
    c.show_range(0, 8000)
    assert c.visible_span()[1] - c.visible_span()[0] > t.read_window
    kicked = []
    real = t.request_reads
    monkeypatch.setattr(t, "request_reads",
                        lambda *a, **k: kicked.append(a) or real(*a, **k))

    def slow(*_a, **_k):
        time.sleep(0.5)

    monkeypatch.setattr(t, "_probe_job", slow)
    # The old path scanned the BAM here, on the zoom call, whenever a place was set.
    t._want = (t.resolve(c.model.ref_id), 0, 0)
    t0 = time.monotonic()
    c.zoom(40)
    assert time.monotonic() - t0 < 0.3
    span = c.visible_span()
    assert span[1] - span[0] <= t.read_window
    assert kicked and kicked[0][0] == c.model.ref_id
    panel.close()


def test_rows_in_view_does_not_decode_bam(qapp, genome, tmp_path, monkeypatch):
    """Track height at a new place (no reads loaded near it) does not decode the
    BAM on the window's thread: it asks for the reads and keeps the old height."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(100, 400)
    t._region = None
    t.__dict__.pop("_view_rows_memo", None)
    monkeypatch.setattr(
        t, "_region_for",
        lambda *a, **k: (_ for _ in ()).throw(AssertionError("height layout decoded the BAM")))
    assert c._rows_in_view(t) >= 1
    panel.close()


def test_show_range_kicks_bam_reads_before_paint(qapp, genome, tmp_path):
    """Coverage → reads jump starts workers in show_range, not only mid-paint."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    kicked = []
    t.request_reads = lambda ref, a, b: kicked.append((ref, a, b))
    c.show_range(100, 220)
    assert kicked and kicked[0][0] == c.model.ref_id
    panel.close()


def test_deep_place_still_draws_reads_inside_the_read_window(
        qapp, genome, tmp_path, monkeypatch):
    """>30k alignments used to blank the track with 'zoom in' even under 100 kb."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(100, 400)
    monkeypatch.setattr(t, "loaded_near", lambda *a, **k: True)
    monkeypatch.setattr(t, "tile_complete", lambda *a, **k: True)
    monkeypatch.setattr(t, "count_in", lambda *a, **k: 35_000)
    monkeypatch.setattr(t, "count_loaded", lambda *a, **k: 35_000)
    monkeypatch.setattr(t, "reads_visible", lambda *a, **k: True)
    w = c.viewport().width()
    span = c._reads_span(t, 100, 400, w)
    assert isinstance(span, tuple), span
    assert "zoom in" not in str(span).lower()
    panel.close()


def test_coverage_peak_does_not_fall_while_tiles_load(
        qapp, genome, tmp_path, monkeypatch):
    """Partial BAM peaks used to shrink the strip and flip the max label."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(100, 400)
    peaks = iter([50.0, 3500.0, 120.0])

    def fake_peak(*_a, **_k):
        try:
            return next(peaks)
        except StopIteration:
            return 120.0

    monkeypatch.setattr(t, "coverage_peak", fake_peak)
    monkeypatch.setattr(t, "tile_complete", lambda *a, **k: False)
    r1, s1 = c._coverage_peaks(t, 100, 400)
    r2, s2 = c._coverage_peaks(t, 100, 400)
    r3, s3 = c._coverage_peaks(t, 100, 400)
    assert r2 >= r1 and s2 >= s1
    assert r3 >= r2 and s3 >= s2          # never shrink mid-load
    assert r3 == 3500.0
    panel.close()


def test_zoom_out_to_scaffold_does_not_keep_locus_peak(
        qapp, genome, tmp_path, monkeypatch):
    """Zooming a locus out to the whole scaffold used to keep the locus depth max."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    monkeypatch.setattr(t, "coverage_peak", lambda *_a, **_k: 80.0)
    monkeypatch.setattr(t, "tile_complete", lambda *a, **k: True)
    r_loc, _s = c._coverage_peaks(t, 100, 400)
    assert r_loc == 80.0
    monkeypatch.setattr(t, "coverage_peak", lambda *_a, **_k: 600.0)
    r_wide, _s2 = c._coverage_peaks(t, 0, 2_000_000)
    assert r_wide == 600.0                 # not stuck at 80 from the locus
    panel.close()


def test_coverage_peak_uses_the_visible_window_only(qapp, genome, tmp_path, monkeypatch):
    """Scale max must come from what is on screen, not ± one window of padding."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    seen = []

    def fake_peak(ref, start, end):
        seen.append((start, end))
        return 42.0 if (start, end) == (100, 400) else 10_290.0

    monkeypatch.setattr(t, "coverage_peak", fake_peak)
    monkeypatch.setattr(t, "tile_complete", lambda *a, **k: True)
    raw, rounded = c._coverage_peaks(t, 100, 400)
    assert seen == [(100, 400)]
    assert raw == 42.0
    assert rounded == c._round_coverage_peak(42.0)
    panel.close()


def test_bam_loads_in_the_background_and_neighbour_tiles_are_drawn_ahead(
        qapp, genome, tmp_path, monkeypatch):
    import threading

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    t._cache = type(t._cache)(size=16)          # nothing decoded yet
    t._region = None
    real = t._decode_tile
    gate = threading.Event()
    monkeypatch.setattr(t, "_decode_tile",
                        lambda bam, key, tile: gate.wait(5) and real(bam, key, tile))
    notes = []
    # coverage is its own track: the BAM track says why its rows are not drawn yet
    span_of = c._reads_span
    monkeypatch.setattr(c, "_reads_span",
                        lambda t_, a, b, w: notes.append(span_of(t_, a, b, w)) or notes[-1])
    c.show_range(100, 220)
    t0 = time.monotonic()
    c.viewport().grab()
    assert time.monotonic() - t0 < 0.5                     # the window did not wait
    assert "Loading reads…" in notes
    gate.set()
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline and not t.tile_complete(c.model.ref_id, 100, 220):
        qapp.processEvents()
        time.sleep(0.01)
    qapp.processEvents()
    time.sleep(0.05)
    qapp.processEvents()
    c.viewport().grab()
    assert c._placed(t, 100, 221)
    # after a pause the tiles beside the view are drawn into the cache too
    before = len(c._tile_cache)
    t0 = time.monotonic()
    c._prerender()
    assert time.monotonic() - t0 < 0.5          # queued for workers, not drawn here
    assert c._extra_tiles == 0
    deadline = time.monotonic() + 10
    while time.monotonic() < deadline and len(c._tile_cache) <= before:
        qapp.processEvents()
        time.sleep(0.01)
    assert len(c._tile_cache) > before
    assert c.PREFETCH_TILES >= 3


def test_pan_bakes_mapping_tiles_off_ui_thread(qapp, genome, tmp_path):
    """While panning, missing mapping tiles are baked on a worker and swapped in."""
    import time

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    _wait_reads(qapp, c)
    t0 = time.monotonic()
    while time.monotonic() - t0 < 8:
        c.viewport().repaint()
        qapp.processEvents()
        if c._tile_cache:
            break
    assert c._tile_cache
    c.begin_view_interaction()
    assert c._view_live and not getattr(c, "_zoom_live", False)
    # clear so the next paint must miss and enqueue background bakes
    c._tile_cache.clear()
    c.viewport().repaint()
    qapp.processEvents()
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline and not c._tile_cache:
        qapp.processEvents()
        time.sleep(0.01)
    assert c._tile_cache, "worker should swap mapping tiles in during pan"
    c._end_view_interaction()
    panel.close()


def test_rail_sorts_sequences_and_finds_features(qapp, genome):
    from editbrowser.widgets import genome_navigator as gn

    assert [c for c in sorted(["s10", "s2", "s1"], key=gn.natural_key)] == ["s1", "s2", "s10"]
    _session, panel = _browser(qapp, genome)
    r = panel._rail
    r.set_sort("file")
    r.set_chroms([("chr10", 50), ("chr2", 900), ("chr1", 300)])
    r.set_density({"chr1": [0.1, 0.9], "chr2": [0.2], "chr10": [0.0]})
    order = lambda: [c for c, _n in r.map.chroms]          # noqa: E731
    assert order() == ["chr10", "chr2", "chr1"]             # file order
    assert r.sort.text() == "Sort: File order ▾"
    assert r._sort_actions["file"].isChecked()
    seen = []
    r.sortChanged.connect(seen.append)
    for key, want in (("name", ["chr1", "chr2", "chr10"]),
                      ("length", ["chr2", "chr1", "chr10"]),
                      ("density", ["chr1", "chr2", "chr10"])):
        r._sort_actions[key].trigger()
        assert order() == want, key
        assert r._sort_actions[key].isChecked()
    assert seen[-1] == "density"
    r.set_sort("file")                   # back to file order (it is remembered)
    assert r._sort_actions["file"].isChecked()
    r.set_chroms(panel._nav_chroms())
    # Find: the annotation track and the bases are offered; mapped reads are not searched
    names = [r.find_track.itemText(i) for i in range(r.find_track.count())]
    assert names == ["a.gff3", gn.FIND_SEQUENCE_NAME]
    r.find_box.setText("genea")
    r._find_now()
    assert [h[0] for h in r.find_hits] == ["GeneA"] and r.find_hits[0][1] == "chr1"
    assert r.find_count.text() == "1 found"
    r.find_box.setText("nothing-like-this")
    r._find_now()
    assert r.find_hits == [] and r.find_note.text() == "Nothing matches."
    # a result goes there
    r.find_box.setText("Gypsy")
    r._find_now()
    went = []
    r.goRequested.connect(lambda *a: went.append(a))
    r.find_results.itemAt(0).widget().clicked.emit()
    assert went and went[0][0] == "chr1" and went[0][3].startswith("Gypsy")


def test_sideways_scroll_redraws_only_the_new_strip_of_read_tracks(qapp, genome, tmp_path):
    from PySide6.QtGui import QRegion

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    c.viewport().grab()
    assert c._blit_rects                                     # the read track can be shifted
    areas = []
    real = c.viewport().update
    c.viewport().update = lambda *a: areas.append(a) or real(*a)
    scrolls = []
    real_scroll = c.viewport().scroll
    c.viewport().scroll = lambda *a: scrolls.append(a) or real_scroll(*a)
    c.scrollContentsBy(-5, 0)                                # Qt's default: no full redraw
    assert areas == []
    hb = c.horizontalScrollBar()
    hb.setValue(hb.value() + 10)
    assert scrolls and scrolls[0][0] == -10
    assert any(a and isinstance(a[0], QRegion) for a in areas)   # the rest, not everything


def test_pan_paint_does_not_wipe_scrolled_mapping_pixels(qapp, genome, tmp_path):
    """fillRect(whole viewport) before clip erased BAM pixels shifted by scroll —
    mapping went white while genes stayed (see screen recording 2026-11-10)."""
    from PySide6.QtCore import QRect, Qt
    from PySide6.QtGui import QColor, QPaintEvent, QPainter, QRegion

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 220)
    c.viewport().repaint()
    qapp.processEvents()
    assert c._blit_rects
    assert not c.viewport().autoFillBackground()
    assert c.viewport().testAttribute(Qt.WidgetAttribute.WA_OpaquePaintEvent)
    top, hh = c._blit_rects[0]
    v = c.verticalScrollBar().value()
    vp = c.viewport()
    mark = QColor(20, 180, 90)
    qp = QPainter(vp)
    y = int(top - v) + 8
    x = c.label_w + 40
    qp.fillRect(QRect(x, y, 30, 12), mark)
    qp.end()
    before = QColor(vp.grab().toImage().pixel(x + 5, y + 5))
    assert before.green() > 100, before
    # paint only the label column (as after a blit that left the mapping strip alone)
    c.paintEvent(QPaintEvent(QRegion(QRect(0, 0, c.label_w, vp.height()))))
    after = QColor(vp.grab().toImage().pixel(x + 5, y + 5))
    assert after.green() > 100, f"mapping pixels must survive partial paint, got {after.name()}"
    panel.close()


def test_bigwig_and_bedgraph_tracks_draw_bars_with_a_range(qapp, genome, tmp_path):
    from PySide6.QtCore import QPointF
    from PySide6.QtWidgets import QMenu

    bg = tmp_path / "s.bedgraph"
    bg.write_text("chr1\t100\t400\t2.5\nchr1\t400\t800\t-1\n")
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")},
                                       {"path": str(bg)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 2)
    c = panel.canvas
    t = c.tracks[1]
    assert t.kind == gt.KIND_SIGNAL
    c.show_range(0, 1000)
    c.viewport().grab()
    assert c._signal_range[id(t)] == (-1.0, 2.5)   # autoscaled to nice numbers, with zero
    # the name cell says how the bars are scaled (qian 2026-12-14)
    assert c._label_note(t) == "bedGraph; autoscale, linear"
    t.settings["coverage_scale"] = "log"
    assert c._label_note(t) == "bedGraph; autoscale, log"
    del t.settings["coverage_scale"]
    assert c._extra_track_h(t) == 60 + 6
    top, h = c._extra_spans[1]
    x = c.x_of(250)
    v = c.verticalScrollBar().value()
    tip = c.track_tooltip(QPointF(x + 1, top + 20 - v))
    assert tip and "2.5" in tip
    menu = QMenu()
    panel._fill_track_menu(menu, 1)
    labels = [a.text() for a in menu.actions()]
    assert "Data range" in labels and "Expanded" not in labels
    panel._set_signal_range(1, (0, 10))
    c.viewport().grab()
    assert c._signal_range[id(t)] == (0.0, 10.0)
    assert gt.read_session(session)["tracks"][1]["settings"]["range_max"] == 10
    panel._set_signal_range(1, None)
    assert "range_max" not in t.settings


def test_vcf_track_draws_sites_and_sample_genotypes(qapp, genome, tmp_path):
    from PySide6.QtCore import QPointF
    from PySide6.QtWidgets import QMenu

    from editbrowser.widgets import genome_tracks_view as gtv

    vcf = tmp_path / "v.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\t"
                   "FORMAT\tsA\tsB\nchr1\t150\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1\n")
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(vcf)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    t = c.tracks[0]
    assert t.kind == gt.KIND_VARIANT
    assert c._extra_track_h(t) == gtv.VAR_SITE_H + 2 + 2 * gtv.VAR_ROW_H + gtv.TRACK_GAP
    c.show_range(100, 200)
    img = c.viewport().grab().toImage()
    top, _h = c._extra_spans[0]
    v = c.verticalScrollBar().value()
    x = c.x_of(149) + 2
    # sample rows: sA het (blue), sB hom var (cyan)
    y_a = top + gtv.VAR_SITE_H + 2 + gtv.VAR_ROW_H // 2 - v
    y_b = y_a + gtv.VAR_ROW_H
    dpr = img.devicePixelRatio()
    assert img.pixelColor(int(x * dpr), int(y_a * dpr)).name() == "#2c5fd3"
    assert img.pixelColor(int(x * dpr), int(y_b * dpr)).name() == "#1fb3c8"
    tip = c.track_tooltip(QPointF(x, y_b))
    assert tip and "sB: hom var" in tip and "rs1" in tip
    tip = c.track_tooltip(QPointF(x, top + 8 - v))
    assert "allele frequency 0.75" in tip and "het 1" in tip
    menu = QMenu()
    panel._fill_track_menu(menu, 0)
    labels = [a.text() for a in menu.actions()]
    assert "Squished" in labels and "Collapsed" not in labels and "Colour by" not in labels


def test_removing_coverage_track_does_not_restore_embedded_strip(
        qapp, genome, tmp_path):
    """Remove the standalone coverage track: BAM reads stay without a coverage strip."""
    bam = _snp_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=10)
    _session, panel = _open_bam(qapp, genome, bam)
    c = panel.canvas
    aln = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    cov = panel._coverage_bw_track(aln) if isinstance(aln, gt.IndexedBamTrack) else next(
        x for x in c.tracks if x.kind == gt.KIND_COVERAGE and x.path == aln.path)
    assert cov is not None
    assert c._aln_cov_band(aln) == 0
    panel._remove_track(c.tracks.index(cov))
    assert all(x.kind != gt.KIND_COVERAGE or x.path != aln.path for x in c.tracks)
    assert cov not in c.tracks
    assert aln.settings.get("show_coverage") is False
    assert c._aln_cov_band(aln) == 0
    # Session restore must not bring coverage (or the strip) back
    panel._toggle_coverage_track(c.tracks.index(aln), False)  # no-op if already off
    assert c._aln_cov_band(aln) == 0


def test_junction_track_hidden_past_read_window(qapp, genome, tmp_path, request):
    """Past BAM_READ_WINDOW: no junction arcs (even with a junction cache) — zoom-in note only."""
    from editbrowser.backends import genome_tracks as gt
    from editbrowser.widgets import genome_tracks_view as gtv
    from tests.test_genome_tracks import _spliced_bam

    bam = _spliced_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=100)
    _session, panel = _open_bam(qapp, genome, bam)
    c = panel.canvas
    # the test genome is 10 kb: show reads up to 1 kb (Display > Reads up to) so a
    # whole-sequence view is past the read window. It passed only when an earlier
    # test had left a small window behind.
    old = gt.BAM_READ_WINDOW
    gt.set_read_limits(1_000)
    request.addfinalizer(lambda: gt.set_read_limits(old))
    aln_i = next(i for i, x in enumerate(c.tracks) if x.kind == gt.KIND_ALIGNMENT)
    panel._toggle_junction_track(aln_i, True)
    # the BAM's coverage track may sit above it
    j = next(x for x in c.tracks if x.kind == gt.KIND_JUNCTION)
    assert j.has_junction_cache()
    wide = gt.BAM_READ_WINDOW + 50_000
    c.show_range(0, wide)
    qapp.processEvents()
    assert not j.reads_visible(*c.visible_span())
    assert c._extra_track_h(j) == gtv.WIDE_JUNCTION_H + gtv.TRACK_GAP
    got = c._junction_arcs(j, 0, wide, c.viewport().width())
    assert isinstance(got, str) and "Zoom in below" in got and "junctions" in got
    c.show_range(0, 900)
    qapp.processEvents()
    arcs = c._junction_arcs(j, 0, 900, c.viewport().width())
    assert isinstance(arcs, tuple) and len(arcs[0]) > 0


def test_junction_track_and_saving_images(qapp, genome, tmp_path):
    from PySide6.QtCore import QPointF
    from PySide6.QtGui import QImage
    from PySide6.QtWidgets import QMenu

    from tests.test_genome_tracks import _spliced_bam

    bam = _spliced_bam(tmp_path)
    _session, panel = _open_bam(qapp, genome, bam)
    c = panel.canvas
    c.show_range(0, 2000)
    _wait_reads(qapp, c)
    aln_i = next(i for i, x in enumerate(c.tracks) if x.kind == gt.KIND_ALIGNMENT)
    menu = QMenu()
    panel._fill_track_menu(menu, aln_i)
    labels = [a.text() for a in menu.actions()]
    assert "Show splice junctions" in labels
    assert not any("Sashimi" in x for x in labels)
    panel._toggle_junction_track(aln_i, True)
    j = next(x for x in c.tracks if x.kind == gt.KIND_JUNCTION)
    aln = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    assert j.source is aln     # reads shared
    c.viewport().grab()
    assert c._junction_peak[id(j)] == 5
    j_i = c.tracks.index(j)
    top, h = c._extra_spans[j_i]
    v = c.verticalScrollBar().value()
    tip = c.track_tooltip(QPointF(c.x_of(300), top + 10 - v))
    assert tip and "151–550" in tip and "Junction" not in tip
    assert "(400 bp)" in tip
    assert "5 involved\n5 support (100.0%)\n0 not support" in tip
    assert "Strand\t" in tip
    assert "through intron" not in tip
    card = c.track_hover_card(QPointF(c.x_of(300), top + 10 - v))
    keys = [k for k, _v in card["rows"]]
    assert keys[0] == "Position" and "Track" not in keys
    assert keys.index("Strand") == keys.index("Position") + 1
    # labels: supporting reads and the splice share (no unspliced through that intron → 100%)
    assert c._junction_support_pct(5, 0) == 100
    assert c._junction_support_pct(5, 5) == 50
    assert c._junction_unspliced(j, 150, 550) == 0
    packed = c._pack_junction_labels(
        [{"d": 10, "down": False, "x0": 100.0, "x1": 200.0, "tw": 40,
          "prefer_y": top + 8, "stack_dir": 1, "text": "10 (100%)"},
         {"d": 3, "down": False, "x0": 110.0, "x1": 190.0, "tw": 40,
          "prefer_y": top + 8, "stack_dir": 1, "text": "3 (100%)"}],
        top + 1, top + h - 1, float(c.label_w), float(c.viewport().width()))
    assert len(packed) == 2
    # higher support keeps the preferred layer; the weaker one stacks below
    by_d = {a["d"]: rect for rect, a in packed}
    assert by_d[10].top() < by_d[3].top()
    mid_y = top + h / 2
    # reverse (blue) → upper blank; forward (red) → lower blank
    blue = c._pack_junction_labels(
        [{"d": 6, "down": True, "x0": 100.0, "x1": 200.0, "tw": 40,
          "prefer_y": mid_y - 14, "stack_dir": -1, "text": "6 (55%)"}],
        top + 1, top + h - 1, float(c.label_w), float(c.viewport().width()))
    assert len(blue) == 1 and blue[0][0].bottom() <= mid_y + 1
    red = c._pack_junction_labels(
        [{"d": 45, "down": False, "x0": 100.0, "x1": 200.0, "tw": 48,
          "prefer_y": mid_y + 2, "stack_dir": 1, "text": "45 (92%)"}],
        top + 1, top + h - 1, float(c.label_w), float(c.viewport().width()))
    assert len(red) == 1 and red[0][0].top() >= mid_y - 1
    aln_i = c.tracks.index(aln)
    # File > Export Image…: PNG at twice the size, PDF / SVG as vector, every track
    png = panel.save_image(tmp_path / "view.png")
    img = QImage(str(png))
    assert img.width() == 2 * c.viewport().width() and img.height() == 2 * c.page_height()
    svg = panel.save_image(tmp_path / "view.svg")
    text = svg.read_text()
    assert text.startswith("<?xml") and "<path" in text
    assert "<image" not in text                    # drawn as shapes, not pictures
    pdf = panel.save_image(tmp_path / "view.pdf")
    raw = pdf.read_bytes()
    assert raw.startswith(b"%PDF") and b"/Subtype /Image" not in raw   # vector, no pictures
    w, h = c.viewport().width(), c.page_height()
    box = re.search(rb"/MediaBox \[0 0 ([\d.]+) ([\d.]+)\]", raw)
    from editbrowser.widgets.image_export import pdf_dpi
    k = 72 / pdf_dpi()
    assert box and 0 <= float(box[1]) - w * k < 1 and 0 <= float(box[2]) - h * k < 1
    panel._toggle_junction_track(aln_i, False)
    assert all(t.kind != gt.KIND_JUNCTION for t in c.tracks)


def test_ruler_and_sequence_stay_pinned_while_tracks_scroll(qapp, genome, tmp_path):
    from PySide6.QtCore import QPointF

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    panel.resize(1000, 300)
    c.tracks[0].settings["height"] = 600
    c._tracks_changed()
    c.show_range(100, 220)
    c.viewport().grab()
    pin = c.browser_pinned_h()
    top0 = c._extra_spans[0][0]
    assert 0 < pin <= top0
    sb = c.verticalScrollBar()
    sb.setValue(min(sb.maximum(), 200))
    v = sb.value()
    assert v > 0
    img = c.viewport().grab().toImage()
    dpr = img.devicePixelRatio()
    # the ruler is still at the top: a mouse there is on the ruler, not a track
    x = c.x_of(150)
    assert c._in_ruler(QPointF(x, 10))
    assert c._header_y(QPointF(x, pin - 2)) == pin - 2
    # just under the pinned rows: the scrolled track
    assert c._header_y(QPointF(x, pin + 5)) == pin + 5 + v
    assert c.track_at_y(c._header_y(QPointF(x, pin + 5))) == 0
    # the ruler's tick labels are drawn in the pinned strip (not the page's
    # background there)
    bg = c.palette().color(c.palette().ColorRole.Base)
    row = [img.pixelColor(int(px * dpr), int(12 * dpr)) for px in range(c.label_w + 2, 900)]
    assert any(col != bg for col in row)


def test_annotation_track_keeps_its_height_and_marks_rows_out_of_room(
        qapp, genome, tmp_path):
    bed = tmp_path / "o.bed"
    bed.write_text("chr1\t100\t500\tA\nchr1\t200\t600\tB\nchr1\t300\t700\tC\n"
                   "chr1\t5000\t5400\tD\n")
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(bed)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    t = c.tracks[0]
    rh = c._row_h(t)
    c.show_range(50, 800)
    h = c._extra_track_h(t)
    c.show_range(4800, 5600)                     # one feature here: same height
    assert c._extra_track_h(t) == h
    c.set_track_height(0, 2 * rh)
    assert c._extra_track_h(t) == 2 * rh + 6
    assert c._hidden_rows(t) == 0                # one row in view
    c.show_range(50, 800)
    assert c._shown_rows(t) == 2 and c._hidden_rows(t) == 1

def test_mappings_are_not_offered_for_density(qapp, genome, tmp_path):
    """BAM / SAM tracks stay out of "Density of", also when an old session chose one;
    signal tracks stay in."""
    bam = _snp_bam(tmp_path)
    bg = tmp_path / "s.bedgraph"
    bg.write_text("chr1\t0\t5000\t1\nchr1\t5000\t10000\t4\n")
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")},
                                       {"path": str(bam)}, {"path": str(bg)}])
    gt.update_session_extras(session, {"density_track": str(bam)})
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 3)
    r = panel._rail
    combo = r.density_track
    items = [combo.itemData(i) for i in range(combo.count())]
    assert items == ["", str(genome.parent / "a.gff3"), str(bg)]
    assert combo.currentData() == "" and r.map.density == {}
    assert not bam.with_name(bam.name + ".rvcov.npz").exists()
    assert not gt.bam_bigwig_path(bam).exists()
    panel._set_density_track(str(bg))
    assert r.map.density["chr1"][-1] == 1.0
    panel.close()


@pytest.mark.skipif(sys.platform == "win32",
                    reason="pixel layout: other fonts on the Windows test machine")
def test_side_panel_is_narrow_and_long_names_give_way(qapp):
    """The rail opens about 290 px wide whatever the track names; when narrow, the
    Density picker keeps its chevron, track names lose their middle to "…", and
    the Bookmarks buttons stay in sight."""
    from editbrowser.widgets import genome_navigator as gn

    r = gn.NavigatorRail()
    long = "X204SC20113153_18__strand_unique_max_intron_1000_filte_mapped.bam"
    r.set_density_tracks([("/a/" + long, long)], "/a/" + long)
    r.set_tracks([("bgh_dh14_v4.gff", True, ""), (long, True, "")])
    assert r.sizeHint().width() == gn.RAIL_W
    r.resize(240, 700)
    r.show()
    qapp.processEvents()
    body = r._body
    assert body.width() <= 240                       # nothing wider than the rail
    combo = r.density_track
    assert combo.geometry().right() <= body.width()
    box = r.track_boxes[1]
    assert box.full_text() == long and "…" in box.text()
    assert box.text().startswith("X204") and box.text().endswith(".bam")
    assert r.track_boxes[0].text() == "bgh_dh14_v4.gff"
    assert r.bm_more.isHidden()          # no ⋯ (qian 2026-12-13)
    for b in (r.add_btn,):
        right = b.mapTo(body, b.rect().topRight()).x()
        assert 0 < right <= body.width()
    r.close()


def test_rail_bookmark_tip_uses_hover_card(qapp, monkeypatch):
    """Bookmarks: HoverCard only when name/place is truncated; none when all fits."""
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QLabel

    from editbrowser.widgets import genome_navigator as gn
    from editbrowser.widgets.genome_navigator import Bookmark

    r = gn.NavigatorRail()
    r.resize(320, 600)
    r.show()
    r.show_page("bookmarks")             # Bookmarks has a tab of its own
    r.set_bookmarks([Bookmark(name="TE", chrom="scaffold_9", start=10, end=50,
                              note="check ends")])
    qapp.processEvents()
    row = r.bm_box.itemAt(0).widget()
    assert row.toolTip() == ""
    assert row.tip_lines[0] == "TE"
    assert row.note is None  # notes are not listed on bookmark rows
    assert row.tip_delay_ms == 0
    assert not row.tip_needed()  # short name + locus fit → no info window
    monkeypatch.setattr(QApplication, "widgetAt", staticmethod(lambda _p: row))
    r._arm_track_tip(row)
    QTest.qWait(20)
    assert r._track_tip is None

    # When the locus line is clipped, HoverCard shows name / chrom / position.
    r.set_bookmarks([Bookmark(name="similarity", chrom="scaffold_23",
                              start=1_534_251, end=1_534_252)])
    qapp.processEvents()
    row = r.bm_box.itemAt(0).widget()
    row.where.setFixedWidth(40)   # force "…" on the place line
    qapp.processEvents()
    assert row.where.is_elided() and row.tip_needed()
    monkeypatch.setattr(QApplication, "widgetAt", staticmethod(lambda _p: row))
    r._arm_track_tip(row)
    QTest.qWait(20)
    tip = r._track_tip
    assert tip is not None and tip.objectName() == "trackHoverCard"
    plains = [p.text().replace("\u200b", "") for p in tip.findChildren(QLabel, "plain")]
    assert plains[0] == "similarity" and plains[1] == "scaffold_23"
    assert plains[2] == row.tip_lines[2]
    from editbrowser.widgets.track_item_popup import HOVER_LOCUS_SAMPLE

    fig2 = tip.fontMetrics().horizontalAdvance(HOVER_LOCUS_SAMPLE) + 40
    assert tip.width() <= fig2 + 8
    r._hide_track_tip()
    r.close()


def test_rail_bookmark_order_and_filter(qapp):
    """Bookmarks Order button ticks a sort; filter keeps edit indices."""
    from editbrowser.widgets import genome_navigator as gn
    from editbrowser.widgets.genome_navigator import (
        BOOKMARK_COLORS,
        BM_SORT_ADDED,
        BM_SORT_COLOR,
        BM_SORT_NAME,
        BM_SORT_POSITION,
        Bookmark,
    )

    r = gn.NavigatorRail()
    r.show()
    r.show_page("bookmarks")             # Bookmarks has a tab of its own
    r.set_bookmarks([
        Bookmark(name="zeta", chrom="scaffold_2", start=100, end=200, note="hidden",
                 color=BOOKMARK_COLORS[2]),
        Bookmark(name="alpha", chrom="scaffold_10", start=50, end=60,
                 color=BOOKMARK_COLORS[0]),
        Bookmark(name="beta", chrom="scaffold_2", start=10, end=20,
                 color=BOOKMARK_COLORS[1]),
    ])
    assert r.bm_sort.isVisible() and r.bm_filter.isVisible()
    assert r.bm_sort.text() == "Sort: Added ▾"
    assert r.bm_count.text() == "3 bookmarks"
    assert "Colour" in [a.text() for a in r._bm_sort_actions.values()]
    assert r._bm_sort_actions[BM_SORT_ADDED].isChecked()
    assert r.bm_box.count() == 3
    assert r.bm_box.itemAt(0).widget().title.full_text() == "zeta"
    r._set_bm_sort(BM_SORT_NAME)
    assert r._bm_sort_actions[BM_SORT_NAME].isChecked()
    assert [r.bm_box.itemAt(i).widget().title.full_text() for i in range(3)] == [
        "alpha", "beta", "zeta"]
    r._set_bm_sort(BM_SORT_POSITION)
    assert r._bm_sort_actions[BM_SORT_POSITION].isChecked()
    assert [r.bm_box.itemAt(i).widget().title.full_text() for i in range(3)] == [
        "beta", "zeta", "alpha"]
    r._set_bm_sort(BM_SORT_COLOR)
    assert r._bm_sort_actions[BM_SORT_COLOR].isChecked()
    # Palette order: red, purple, teal → alpha, beta, zeta
    assert [r.bm_box.itemAt(i).widget().title.full_text() for i in range(3)] == [
        "alpha", "beta", "zeta"]
    r.bm_filter.setText("alpha")
    assert r.bm_box.count() == 1
    assert r.bm_box.itemAt(0).widget().title.full_text() == "alpha"
    # Filtered row still maps to original index 1 for Edit/Delete.
    assert r._bookmark_rows()[0][0] == 1
    r.close()


def test_rail_control_hints_use_hover_card(qapp, monkeypatch):
    """Bookmarks + Add uses a HoverCard hint, not the system QToolTip (the ⋯ button
    is gone, qian 2026-12-13)."""
    from PySide6.QtCore import QEvent
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QLabel

    from editbrowser.widgets import genome_navigator as gn
    from editbrowser.widgets.track_item_popup import HOVER_HINT_DELAY_MS

    r = gn.NavigatorRail()
    r.show()
    r.show_page("bookmarks")             # Bookmarks has a tab of its own
    assert r.bm_more.toolTip() == ""
    assert r.add_btn.toolTip() == ""
    monkeypatch.setattr(QApplication, "widgetAt", staticmethod(lambda _p: r.add_btn))
    QApplication.sendEvent(r.add_btn, QEvent(QEvent.Type.Enter))
    QTest.qWait(HOVER_HINT_DELAY_MS + 80)
    tip = r._hints._tip
    assert tip is not None and tip.objectName() == "trackHoverCard"
    texts = " ".join(w.text() for w in tip.findChildren(QLabel))
    assert "Bookmark the selected region" in texts.replace("\u200b", "")
    r._hints.hide()
    r.close()


def test_bookmark_dialog_note_position_custom_color(qapp, monkeypatch):
    """Note is a single-line field; Position is editable; custom colours can be added."""
    from PySide6.QtGui import QColor
    from PySide6.QtWidgets import QColorDialog, QDialog, QLineEdit

    from editbrowser.widgets.genome_navigator import BOOKMARK_COLORS, Bookmark, BookmarkDialog

    bm = Bookmark(name="bgh01137", chrom="scaffold_9", start=3_356_713, end=3_356_714,
                  note="", color=BOOKMARK_COLORS[-1])
    dlg = BookmarkDialog(bm, None, "Add bookmark")
    assert isinstance(dlg.note, QLineEdit)
    assert dlg.note.objectName() == "bmField"
    assert isinstance(dlg.place, QLineEdit)
    assert "scaffold_9" in dlg.place.text()
    dlg.place.setText("scaffold_9:1,000-2,000")
    dlg.note.setText("check junction")
    monkeypatch.setattr(
        QColorDialog, "getColor",
        staticmethod(lambda *_a, **_k: QColor("#112233")))
    dlg._add_custom_color()
    assert dlg.color.lower() == "#112233"
    assert any(c.lower() == "#112233" for c, _b in dlg._swatches)
    dlg.accept()
    assert dlg.result() == QDialog.DialogCode.Accepted
    out = dlg.result_bookmark()
    assert out.chrom == "scaffold_9" and out.start == 999 and out.end == 2000
    assert out.note == "check junction" and out.color.lower() == "#112233"
    dlg.close()


def test_rail_track_right_click_opens_track_menu(qapp, genome):
    """Right-click a Tracks-list name uses the same track menu as the view."""
    from PySide6.QtCore import QPoint

    _session, panel = _browser(qapp, genome)
    r = panel._rail
    r.show()
    qapp.processEvents()
    assert r.track_boxes
    # Don't run menu.exec — only check the rail emits the index.
    r.trackMenuRequested.disconnect(panel._track_menu)
    got = []
    r.trackMenuRequested.connect(lambda i, pos: got.append((i, pos)))
    r.track_boxes[0].menuRequested.emit(QPoint(40, 80))
    assert got and got[0][0] == 0
    panel.close()


def test_rail_tracks_bookmarks_find_show_all_rows(qapp):
    """Tracks / Bookmarks / Find list every row in a capped nested scroll (like Genome)."""
    from editbrowser.widgets import genome_navigator as gn
    from editbrowser.widgets.genome_navigator import Bookmark

    r = gn.NavigatorRail()
    r.resize(320, 1000)
    r.show()
    r.set_tracks([(f"t{i}.bam", True, f"/tmp/t{i}.bam") for i in range(12)])
    assert len(r.track_boxes) == 12
    assert r.tracks_scroll.isVisible()
    # up to TRACK_LIST_ROWS (50) tracks before the list scrolls
    assert r.tracks_scroll.height() == 12 * gn.TRACK_ROW_H + 6
    r.set_bookmarks([Bookmark(name=f"b{i}", chrom="chr1", start=i, end=i + 10)
                     for i in range(12)])
    r.show_page("bookmarks")               # Bookmarks has a tab of its own
    assert r.bm_box.count() == 12 and r.bm_scroll.isVisible()
    # Bookmarks and Find have pages to themselves: their lists take the whole height
    assert r.bm_scroll.height() > gn.RAIL_LIST_ROWS * gn.BOOKMARK_ROW_H + 6
    r.set_find_results(
        [(f"g{i}", "chr1", i, i + 5, "") for i in range(12)], 12)
    r.show_page("find")                    # Find has a page (tab) of its own
    assert r.find_results.count() == 12 and r.find_scroll.isVisible()
    assert r.find_scroll.height() > gn.RAIL_LIST_ROWS * gn.FIND_ROW_H + 6
    # Short lists shrink the viewport (no empty scroll chrome).
    r.set_tracks([("only.bam", True, "/tmp/only.bam")])
    assert r.tracks_scroll.height() == 1 * gn.TRACK_ROW_H + 6
    r.close()


def test_rail_track_tip_is_figure3_card_after_dwell(qapp, monkeypatch):
    """Tracks list: delayed name+path HoverCard, no drag-instruction tooltip."""
    from PySide6.QtTest import QTest
    from PySide6.QtWidgets import QApplication, QLabel

    from editbrowser.widgets import genome_navigator as gn

    r = gn.NavigatorRail()
    r.show()
    path = "/Users/me/data/mapped.bam"
    r.set_tracks([("mapped.bam", True, path), ("other.gff", True, "/tmp/other.gff")])
    box = r.track_boxes[0]
    assert box.toolTip() == ""
    monkeypatch.setattr(QApplication, "widgetAt", staticmethod(lambda _p: box))
    r._arm_track_tip(box)
    assert r._track_tip is None                    # dwell first
    QTest.qWait(gn.TRACK_HOVER_DELAY_MS + 100)
    tip = r._track_tip
    assert tip is not None and tip.objectName() == "trackHoverCard"
    plains = tip.findChildren(QLabel, "plain")
    assert [p.text().replace("\u200b", "") for p in plains] == ["mapped.bam", path]
    r._hide_track_tip()
    r.close()


def test_rail_shift_click_shows_or_hides_a_track_range(qapp, monkeypatch):
    """Shift-click on a Tracks tick applies that shown state from the last click
    through the clicked row."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication

    from editbrowser.widgets import genome_navigator as gn

    r = gn.NavigatorRail()
    r.set_tracks([(f"t{i}.bam", True, "") for i in range(5)])
    got = []
    r.tracksShown.connect(lambda changes: got.append(list(changes)))
    # plain click sets the anchor and unticks t1
    r._on_track_toggled(1, False)
    assert got == [[(1, False)]] and r._track_anchor == 1
    got.clear()
    monkeypatch.setattr(QApplication, "keyboardModifiers",
                        staticmethod(lambda: Qt.KeyboardModifier.ShiftModifier))
    # Shift-click t4 off → hide 1..4 (anchor was 1; clicked state False)
    r._on_track_toggled(4, False)
    assert got == [[(1, False), (2, False), (3, False), (4, False)]]
    assert not any(b.isChecked() for b in r.track_boxes[1:5])
    assert r.track_boxes[0].isChecked()
    r.close()


def test_double_click_in_the_tracks_zooms_in_there_not_fit(qapp, genome):
    from PySide6.QtCore import QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(1000, 9000)
    qapp.processEvents()
    a0, b0 = c.bp_at(c.label_w), c.bp_at(c.label_w + c._data_w())
    x = c.label_w + c._data_w() * 0.75                   # three quarters along
    spot = c.bp_at(x)
    y = c.viewport().height() - 20                       # in the tracks, below the ruler
    ev = QMouseEvent(QMouseEvent.Type.MouseButtonDblClick, QPointF(x, y), QPointF(x, y),
                     Qt.MouseButton.LeftButton, Qt.MouseButton.LeftButton,
                     Qt.KeyboardModifier.NoModifier)
    c.mouseDoubleClickEvent(ev)
    a1, b1 = c.bp_at(c.label_w), c.bp_at(c.label_w + c._data_w())
    assert abs((b1 - a1) - (b0 - a0) / 2) < (b0 - a0) * 0.05      # 2x in, not Fit
    assert abs((a1 + b1) / 2 - spot) < (b0 - a0) * 0.02           # around the spot


def test_a_click_clears_the_marked_region(qapp, genome):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(1000, 9000)
    qapp.processEvents()
    vp = c.viewport()
    x = int(c.label_w + c._data_w() * 0.3)
    # in a track
    c.set_region_selection(2000, 4000)
    y = int(c._extra_spans[0][0] + 6)
    QTest.mouseClick(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, QPoint(x, y))
    assert c.region_sel is None
    # below the tracks
    c.set_region_selection(2000, 4000)
    QTest.mouseClick(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(x, vp.height() - 3))
    assert c.region_sel is None
    # on the ruler: clears a region; with none, marks one position
    c.set_region_selection(2000, 4000)
    yr = 8
    while yr < 60 and not c._in_ruler(QPointF(x, yr)):
        yr += 2
    QTest.mouseClick(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, QPoint(x, yr))
    assert c.region_sel is None
    QTest.mouseClick(vp, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, QPoint(x, yr))
    assert c.region_sel is not None and c.region_sel[1] - c.region_sel[0] == 1


def test_drag_a_name_in_the_tracks_list_to_reorder(qapp, genome):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    session, panel = _browser(qapp, genome)
    panel._nav_sync()
    r, c = panel._rail, panel.canvas
    assert [b.full_text() for b in r.track_boxes] == ["a.gff3", "r.paf"]
    box = r.track_boxes[0]
    start = QPoint(30, box.height() // 2)                         # on the name
    below = r.track_boxes[1]
    end_g = below.mapToGlobal(QPoint(10, below.height() - 2))     # under the 2nd name
    end = box.mapFromGlobal(end_g)
    QTest.mousePress(box, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, start)
    QTest.mouseMove(box, QPoint(start.x(), start.y() + 8))
    QTest.mouseMove(box, end)
    assert r._track_line.isVisible()                              # where it will go
    QTest.mouseRelease(box, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, end)
    qapp.processEvents()
    assert [t.name for t in c.tracks] == ["r.paf", "a.gff3"]
    assert [b.full_text() for b in r.track_boxes] == ["r.paf", "a.gff3"]
    assert all(b.isChecked() for b in r.track_boxes)              # no tick changed
    assert [_file_name(t["path"]) for t in gt.read_session(session)["tracks"]] \
        == ["r.paf", "a.gff3"]                                    # saved
    # a plain click still ticks
    b0 = r.track_boxes[0]
    QTest.mouseClick(b0, Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(8, b0.height() // 2))
    assert not r.track_boxes[0].isChecked()


def test_annotation_rows_below_the_track_height_are_hidden_not_overlaid(qapp, tmp_path):
    """A short track shows its first rows; the rest are not drawn on top of the last one
    (two overlapping genes used to end up in one row, one over the other)."""
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 1000 + "\n")
    gff = tmp_path / "a.gff3"
    gff.write_text("".join(f"chr1\t.\tgene\t{100 + k}\t{900 + k}\t.\t+\t.\tID=g{k}\n"
                           for k in range(4)))
    session = tmp_path / "g.rvgb"
    gt.write_session(session, fa, [{"path": str(gff), "settings": {"height": 30}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(900, 500)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    c.show_range(0, 1000)
    qapp.processEvents()
    t = c.tracks[0]
    shown = c._shown_rows(t)
    assert shown < 4 and c._hidden_rows(t) == 4 - shown
    drawn = []
    real = c._draw_feature
    c._draw_feature = lambda p, it, x0, x1, y, *a, **k: (drawn.append((it.name, y)),
                                                         real(p, it, x0, x1, y, *a, **k))
    c._tracks_changed()
    panel.grab()
    names = {n for n, _y in drawn}
    assert names == {f"g{k}" for k in range(shown)}
    assert len({y for _n, y in drawn}) == shown           # one row each, none shared
    panel.close()


def test_hidden_rows_do_not_flash_before_the_place_is_loaded(
        qapp, genome, tmp_path, monkeypatch):
    """A half-loaded BAM must not publish a tiny "1 more row" and then the real count."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    _wait_reads(qapp, c)
    t = c.tracks[0]
    ref = c.model.ref_id
    t._hidden_hold = (ref, 100, 400, 40)
    monkeypatch.setattr(t, "tile_complete", lambda *a, **k: False)
    assert c._hidden_rows(t) == 40
    t._hidden_hold = None
    assert c._hidden_rows(t) == 0
    panel.close()


def test_alignment_more_rows_counts_only_the_view(qapp, tmp_path):
    """The "N more rows" mark of a read track counts the rows the reads in view use."""
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2000 + "\n")
    rows = ["@SQ\tSN:chr1\tLN:8000"]
    rows += [f"d{k}\t0\tchr1\t101\t60\t50M\t*\t0\t0\t{'A' * 50}\t*" for k in range(40)]
    rows += ["s1\t0\tchr1\t6001\t60\t50M\t*\t0\t0\t" + "A" * 50 + "\t*"]
    sam = tmp_path / "r.sam"
    sam.write_text("\n".join(rows) + "\n")
    session = tmp_path / "g.rvgb"
    gt.write_session(session, fa, [{"path": str(sam), "settings": {"height": 60}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(900, 500)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(50, 250)
    _wait_reads(qapp, c)                # counted from loaded reads (a busy run is slower)
    assert c._hidden_rows(t) > 0
    c.show_range(5900, 6200)
    _wait_reads(qapp, c)
    assert c._hidden_rows(t) == 0
    panel.close()


def test_show_reverse_complement_from_the_menu(qapp, genome, monkeypatch):
    """The menu item turns the row on and off (its handler used to get no on/off value
    from PySide and failed, so nothing happened)."""
    from PySide6.QtWidgets import QMenu

    shown = []

    class _Menu(QMenu):
        def exec(self, *a):                    # noqa: A003 (Qt name)
            shown.append(self)

    monkeypatch.setattr(cv, "QMenu", _Menu)
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel._set_sequence_rows(revcomp=False)
    c.show_range(110, 140)
    for want in (True, False):
        panel._sequence_menu(120, c.mapToGlobal(c.rect().center()))
        act = next(a for a in shown[-1].actions() if a.text() == "Show reverse complement")
        act.trigger()
        assert c.seq_revcomp is want and ("revcomp" in c._track_y()) is want
    panel.close()

def test_sequence_menu_reveals_the_genome_fasta(qapp, genome, monkeypatch):
    """Right-click on the sequence row: Reveal in Finder shows the genome's FASTA."""
    from PySide6.QtWidgets import QMenu

    from editbrowser.ui import platform as gf_platform

    shown, revealed = [], []

    class _Menu(QMenu):
        def exec(self, *a):                    # noqa: A003 (Qt name)
            shown.append(self)

    monkeypatch.setattr(cv, "QMenu", _Menu)
    monkeypatch.setattr(gf_platform, "reveal_in_file_manager", revealed.append)
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(110, 140)
    panel._sequence_menu(120, c.mapToGlobal(c.rect().center()))
    act = next(a for a in shown[-1].actions()
               if a.text() in ("Reveal in Finder", "Show in Explorer", "Show in File Manager"))
    act.trigger()
    assert revealed and revealed[0] == panel._reference_fasta()
    assert revealed[0].suffix in (".fa", ".fasta", ".fna", ".gz") or revealed[0].is_file()
    panel.close()


def test_name_column_folds_to_a_strip_and_back(qapp, genome):
    """‹ in the name column's top cell hides it to a thin strip; › brings it back at
    the width it had."""
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.fold_labels(False, notify=True)       # as left by an earlier run (saved setting)
    c.show_range(110, 140)
    qapp.processEvents()
    c.set_label_width(180)
    btn = c._fold_btn
    assert btn is not None and not btn.isHidden() and btn.text() == "‹"
    btn.click()
    assert c.labels_folded and c.label_w == c.FOLDED_W and btn.text() == "›"
    assert not c._on_edge(c.label_w)
    panel.resize(900, 500)
    panel.show()
    qapp.processEvents()
    img = panel.overview.grab().toImage()          # no clipped "ch…" of the name above
    bg = img.pixelColor(2, 2).lightness()
    assert all(abs(img.pixelColor(x, y).lightness() - bg) < 30
               for x in range(c.FOLDED_W) for y in range(img.height()))
    btn.click()
    assert not c.labels_folded and c.label_w == 180
    panel.close()


def test_narrow_side_folds_the_top_bar_from_the_right(qapp, genome):
    """A narrow side (split window, small screen): Mark, Fit, Select… go from the
    right instead of the bar setting the window's minimum width."""
    _session, panel = _browser(qapp, genome)
    panel.resize(1400, 500)
    panel.show()
    qapp.processEvents()
    wide = [w.isVisible() for w in (panel._mark_btn, panel._nav_fit_btn, panel._zoom_out_btn)]
    assert panel._image_btn.isVisible() and panel._copy_pos_btn.isVisible()
    panel.resize(460, 500)
    for _ in range(10):
        qapp.processEvents()
    panel._nav_fold.fold()         # settled sizes (a full run can leave a resize pending)
    assert wide == [True, True, True]
    # the icon buttons go first, from the right (narrow icons: Fit can stay)
    assert not panel._image_btn.isVisible() and not panel._copy_pos_btn.isVisible()
    shown = [w.isVisible() for w in reversed(panel._nav_fold._items())]   # left to right
    assert shown == sorted(shown, reverse=True)      # what is hidden is on the right
    assert panel.minimumSizeHint().width() < 460
    bar = panel._nav_bar
    assert bar.layout().minimumSize().width() <= bar.width()
    panel.close()


def test_hover_line_on_the_sequence_rows(qapp, genome):
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel._set_sequence_rows(revcomp=True, frames="forward")
    c.show_range(110, 140)
    qapp.processEvents()
    ys = c._track_y()
    v = c.verticalScrollBar().value()
    for row in ("reference", "revcomp", "frames"):
        pos = QPointF(c.label_w + 50, ys[row] + 3 - v)
        assert c._in_sequence_rows(pos)
        c.mouseMoveEvent(QMouseEvent(QEvent.Type.MouseMove, pos, pos, Qt.MouseButton.NoButton,
                                     Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier))
        assert c._ruler_hover == pos.x()
    away = QPointF(c.label_w + 50, ys["reads"] + 40 - v)
    c.mouseMoveEvent(QMouseEvent(QEvent.Type.MouseMove, away, away, Qt.MouseButton.NoButton,
                                 Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier))
    assert c._ruler_hover is None
    panel._set_sequence_rows(revcomp=False, frames="off")
    panel.close()


def _mouse_at(c, kind, pos, button=None):
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QMouseEvent

    b = button or Qt.MouseButton.LeftButton
    held = Qt.MouseButton.NoButton if kind in (QMouseEvent.Type.MouseButtonRelease,
                                                QMouseEvent.Type.MouseMove) else b
    return QMouseEvent(kind, pos, pos, b if kind != QMouseEvent.Type.MouseMove
                       else Qt.MouseButton.NoButton, held, Qt.KeyboardModifier.NoModifier)


def test_drag_on_the_sequence_row_selects(qapp, genome):
    from PySide6.QtCore import QEvent, QPointF

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(100, 200)
    qapp.processEvents()
    y = c._track_y()["reference"] + 3 - c.verticalScrollBar().value()
    a, b = QPointF(c.x_of(120), y), QPointF(c.x_of(150), y)
    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, a))
    c.mouseMoveEvent(_mouse_at(c, QEvent.Type.MouseMove, b))
    c.mouseReleaseEvent(_mouse_at(c, QEvent.Type.MouseButtonRelease, b))
    assert c.region_sel is not None and abs(c.region_sel[0] - 120) <= 1 \
        and abs(c.region_sel[1] - 150) <= 1
    panel.close()


def test_s_selects_anywhere_then_zooms(qapp, genome):
    """S held: the line follows the mouse and a drag marks a region; S let go: the
    line goes, the region stays; S again (tap or hold): zoom there."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QKeyEvent

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(0, 4000)
    qapp.processEvents()

    def key(kind, repeat=False):
        ev = QKeyEvent(kind, Qt.Key.Key_S, Qt.KeyboardModifier.NoModifier, "s", repeat)
        (c.keyPressEvent if kind == QEvent.Type.KeyPress else c.keyReleaseEvent)(ev)

    key(QEvent.Type.KeyPress)
    assert c.select_mode
    top, h = c._extra_spans[-1]                 # the read track, far from the ruler
    y = top + h / 2 - c.verticalScrollBar().value()
    hover = QPointF(c.x_of(1000), y)
    c.mouseMoveEvent(_mouse_at(c, QEvent.Type.MouseMove, hover))
    assert c._ruler_hover == hover.x()
    a, b = QPointF(c.x_of(1000), y), QPointF(c.x_of(2000), y)
    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, a))
    c.mouseMoveEvent(_mouse_at(c, QEvent.Type.MouseMove, b))
    c.mouseReleaseEvent(_mouse_at(c, QEvent.Type.MouseButtonRelease, b))
    key(QEvent.Type.KeyRelease)
    assert not c.select_mode and c._ruler_hover is None
    sel = c.region_sel
    assert sel is not None and sel[1] - sel[0] > 500
    key(QEvent.Type.KeyPress)                   # S again: zoom
    span = c.visible_span()
    assert c.region_sel is None and not c.select_mode
    assert span[0] <= sel[0] + 5 and span[1] >= sel[1] - 5 and span[1] - span[0] < 2000
    key(QEvent.Type.KeyRelease)
    key(QEvent.Type.KeyPress)                   # nothing marked: line while held
    assert c.select_mode
    key(QEvent.Type.KeyRelease, repeat=True)    # auto-repeat: still held
    assert c.select_mode
    key(QEvent.Type.KeyRelease)
    assert not c.select_mode
    panel.close()


def test_s_held_double_click_tracks_zooms_to_bases_right_click_goes_back(qapp, genome):
    """With S held (vertical line), the tracking area matches the ruler: double-click
    zooms to nucleotide level; right-click steps back one view."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QKeyEvent

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(0, 4000)
    qapp.processEvents()
    w0 = c.visible_span()[1] - c.visible_span()[0]

    press = QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_S, Qt.KeyboardModifier.NoModifier, "s")
    c.keyPressEvent(press)
    assert c.select_mode
    top, h = c._extra_spans[-1]
    y = top + h / 2 - c.verticalScrollBar().value()
    x = c.x_of(1000)
    pos = QPointF(x, y)
    assert c._select_mode_data_area(pos)

    c.mouseDoubleClickEvent(_mouse_at(c, QEvent.Type.MouseButtonDblClick, pos,
                                      Qt.MouseButton.LeftButton))
    assert c.letters()
    s, e = c.visible_span()
    assert s < 1000 < e and (e - s) < w0 / 10

    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, pos,
                                Qt.MouseButton.RightButton))
    s2, e2 = c.visible_span()
    assert (e2 - s2) > (e - s) * 1.5
    c.keyReleaseEvent(QKeyEvent(QEvent.Type.KeyRelease, Qt.Key.Key_S,
                                Qt.KeyboardModifier.NoModifier, "s"))
    panel.close()


def test_more_rows_mark_expands_here_until_the_view_moves(qapp, tmp_path):
    from PySide6.QtCore import QEvent, QPointF, Qt

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2000 + "\n")
    rows = ["@SQ\tSN:chr1\tLN:8000"]
    rows += [f"d{k}\t0\tchr1\t101\t60\t50M\t*\t0\t0\t{'A' * 50}\t*" for k in range(40)]
    sam = tmp_path / "r.sam"
    sam.write_text("\n".join(rows) + "\n")
    session = tmp_path / "g.rvgb"
    gt.write_session(session, fa, [{"path": str(sam), "settings": {"height": 60}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(900, 700)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(50, 250)
    end = time.monotonic() + 10                 # reads are laid out in the background:
    while True:                                 # on a busy machine that takes longer
        qapp.processEvents()
        panel.grab()
        if c._hidden_rows(t) > 0 or time.monotonic() > end:
            break
        time.sleep(0.05)
    assert c._hidden_rows(t) > 0
    r = c._more_marks[id(t)]
    v = c.verticalScrollBar().value()
    pos = QPointF(r.center().x(), r.center().y() - v)
    # the pill sits on the height line; hover is a hand, not the up-down resize cursor
    assert c.tracks_hover_cursor(pos) == Qt.CursorShape.PointingHandCursor
    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, pos))
    c.mouseReleaseEvent(_mouse_at(c, QEvent.Type.MouseButtonRelease, pos))
    assert c._hidden_rows(t) == 0 and c.rows_height(t) > 60
    assert t.settings["height"] == 60                       # the defined height is kept
    c.show_range(4000, 4200)                                # somewhere else
    qapp.processEvents()
    assert c.rows_height(t) == 60
    panel.close()


def test_more_rows_on_genes_does_not_smear_bam_tiles(qapp, genome, tmp_path):
    """Clicking "⋯ N more rows" on a gene track must not vertically stretch BAM tiles
    below it (that left long pink/blue drips down the page)."""
    from PySide6.QtCore import QEvent, QPointF
    from PySide6.QtGui import QPainter, QPixmap

    from editbrowser.widgets import genome_tracks_view as gtv

    bed = tmp_path / "genes.bed"
    bed.write_text("\n".join(f"chr1\t{100 + 40 * k}\t{500 + 40 * k}\tg{k}" for k in range(12)))
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:10000"]
    rows += [f"r{k}\t0\tchr1\t{200 + k}\t60\t40M\t*\t0\t0\t{'A' * 40}\t*" for k in range(30)]
    sam.write_text("\n".join(rows) + "\n")
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [
        {"path": str(bed), "settings": {"height": 48}},
        {"path": str(sam)},
    ])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 700)
    panel.show()
    _wait_tracks(qapp, panel, 2)
    c = panel.canvas
    genes, bam = c.tracks[0], c.tracks[1]
    c.show_range(50, 800)
    qapp.processEvents()
    panel.grab()
    assert c._hidden_rows(genes) > 0
    top, h = c._extra_spans[1]
    body = h - gtv.TRACK_GAP
    pm = QPixmap(200, max(1, body))
    pm.fill()
    c._zoom_snaps = {id(bam): (c.ppb, c.horizontalScrollBar().value(), body,
                               c.model.ref_id, pm)}
    # a snap built for a short track must not paint into a taller strip
    probe = QPixmap(400, 800)
    probe.fill()
    qp = QPainter(probe)
    assert not c._paint_zoom_snapshot(qp, bam, top, body + 400,
                                      c.horizontalScrollBar().value())
    qp.end()
    before_bam = {k for k in (c._tile_cache or {}) if k[0] == id(bam)}
    r = c._more_marks[id(genes)]
    v = c.verticalScrollBar().value()
    pos = QPointF(r.center().x(), r.center().y() - v)
    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, pos))
    # right after the click, before paint rebuilds snaps: the poison snap is gone
    assert id(bam) not in (c._zoom_snaps or {})
    qapp.processEvents()
    panel.grab()
    assert c._expansion_holds(genes)
    assert c._hidden_rows(genes) == 0
    after_bam = {k for k in (c._tile_cache or {}) if k[0] == id(bam)}
    assert before_bam.issubset(after_bam)          # BAM tiles not wiped
    assert abs(c._extra_spans[1][1] - h) < 2       # BAM height unchanged
    # any new snap matches the BAM's real body height (no tall smear target)
    snap = (c._zoom_snaps or {}).get(id(bam))
    if snap is not None:
        assert abs(snap[2] - (c._extra_spans[1][1] - gtv.TRACK_GAP)) <= 1
    panel.close()


def test_grouped_more_rows_expands_each_strand_then_resets(qapp, tmp_path):
    """First-of-pair reverse kept most of the hidden rows: expand must show that
    group's rows in view (not an equal split), then the set height returns after a
    move — same idea as a gene track's "N more rows" mark."""
    from PySide6.QtCore import QEvent, QPointF

    from editbrowser.backends import alignment_style as style

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 5000 + "\n")
    rows = ["@SQ\tSN:chr1\tLN:20000"]
    rows += [f"f{k}\t99\tchr1\t1100\t60\t40M\t=\t1300\t240\t{'A' * 40}\t*"
             for k in range(20)]
    rows += [f"r{k}\t83\tchr1\t1100\t60\t40M\t=\t900\t-240\t{'A' * 40}\t*"
             for k in range(60)]
    rows += [f"x{k}\t83\tchr1\t15000\t60\t40M\t=\t14800\t-240\t{'A' * 40}\t*"
             for k in range(200)]                          # loaded, but not in view
    sam = tmp_path / "r.sam"
    sam.write_text("\n".join(rows) + "\n")
    session = tmp_path / "g.rvgb"
    gt.write_session(session, fa, [{"path": str(sam), "settings": {
        "height": 100, "group_by": style.COLOR_FIRST_STRAND}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 800)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(1000, 1700)
    qapp.processEvents()
    panel.grab()
    need = c._group_rows_in_view(t)
    assert need.get("first-of-pair reverse", 0) > need.get("first-of-pair forward", 0)
    before = c._hidden_rows(t)
    assert before > 0
    # the mark counts only this place, not the far reverse reads at 15 kb
    assert before < 200
    r = c._more_marks[id(t)]
    v = c.verticalScrollBar().value()
    pos = QPointF(r.center().x(), r.center().y() - v)
    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, pos))
    c.mouseReleaseEvent(_mouse_at(c, QEvent.Type.MouseButtonRelease, pos))
    qapp.processEvents()
    panel.grab()
    shown = {g: n for g, _y, n in c._layout(t)[0]}
    assert shown.get("first-of-pair reverse") >= need["first-of-pair reverse"]
    assert c._hidden_rows(t) == 0
    assert t.settings["height"] == 100
    c.show_range(5000, 5700)
    qapp.processEvents()
    assert c._defined_rows_height(t) == 100
    assert getattr(t, "_expanded", None) is None
    panel.close()


def test_name_column_click_selects_without_drop_line_or_resize_steal(qapp, genome):
    """A name-column click (with small jitter) selects on press with a soft wash,
    never shows the full-width blue reorder line; the height latch does not steal."""
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QColor, QPainter

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    qapp.processEvents()
    top, h = c._extra_spans[0]
    # near the bottom of the name column — used to hit the height latch instead
    pos = QPointF(20, top + h - 3)
    assert c.tracks_hover_cursor(pos) != Qt.CursorShape.SplitVCursor
    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, pos))
    assert c._track_drag == 0 and c._track_drop is None
    assert c.selected_track == 0                  # selected on press
    # 2 px jitter: still a click, no drop line
    jitter = QPointF(pos.x() + 2, pos.y() + 2)
    c.mouseMoveEvent(_mouse_at(c, QEvent.Type.MouseMove, jitter))
    assert c._track_drop is None
    drops, washes = [], []
    orig = QPainter.fillRect

    def spy(self, *a):
        colour = a[1] if len(a) >= 2 else None
        if isinstance(colour, QColor):
            if colour.name() == "#1f5fbf":
                drops.append(a[0])
            elif colour.name() == "#3d7be0" and colour.alpha() == c.NAME_SEL_ALPHA:
                washes.append(a[0])
        return orig(self, *a)

    QPainter.fillRect = spy
    try:
        c.viewport().repaint()
    finally:
        QPainter.fillRect = orig
    assert drops == [] and washes
    assert all(r.width() >= c.label_w - 2 for r in washes)   # full name column, not a bar
    c.mouseReleaseEvent(_mouse_at(c, QEvent.Type.MouseButtonRelease, jitter))
    assert c.selected_track == 0 and c._track_drag is None
    panel.close()


def test_track_highlight_stays_below_the_pinned_rows_and_sequence_rows_select(qapp, genome):
    """Plain selection washes the name column; menu tint stays below pinned rows.
    Sequence-row names still select SEQUENCE_ROWS."""
    from PySide6.QtCore import QEvent, QPointF
    from PySide6.QtGui import QColor, QPainter

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel.resize(1000, 300)
    c.set_track_height(1, 600)
    c.show_range(100, 1600)
    qapp.processEvents()
    c.verticalScrollBar().setValue(c.verticalScrollBar().maximum())
    v = c.verticalScrollBar().value()
    assert v > 0
    # selected, no menu: soft wash (no left accent bar)
    c.set_selected_track(1)
    c.set_menu_track(None)
    washes, bars = [], []
    orig = QPainter.fillRect

    def spy_sel(self, *a):
        colour = a[1] if len(a) >= 2 else None
        if isinstance(colour, QColor) and colour.name() == "#3d7be0":
            if colour.alpha() == c.NAME_SEL_ALPHA:
                washes.append(a[0])
            elif colour.alpha() == 255 and a[0].width() <= 4:
                bars.append(a[0])
        return orig(self, *a)

    QPainter.fillRect = spy_sel
    try:
        c.viewport().repaint()
    finally:
        QPainter.fillRect = orig
    assert bars == []
    # menu open: stronger tint appears, clipped below the pinned rows
    fills = []

    def spy(self, *a):
        colour = a[1] if len(a) >= 2 else None
        if isinstance(colour, QColor) and colour.alpha() == 45:
            fills.append((a[0], self.transform().dy()))
        return orig(self, *a)

    c.set_menu_track(1)
    QPainter.fillRect = spy
    try:
        c.viewport().repaint()
    finally:
        QPainter.fillRect = orig
        c.set_menu_track(None)
    pin = c.browser_pinned_h()
    for rect, dy in fills:
        assert rect.top() + dy >= pin - 1
    c.verticalScrollBar().setValue(0)
    qapp.processEvents()
    y = c._track_y()["reference"] + 3
    pos = QPointF(10, y)
    c.mousePressEvent(_mouse_at(c, QEvent.Type.MouseButtonPress, pos))
    c.mouseReleaseEvent(_mouse_at(c, QEvent.Type.MouseButtonRelease, pos))
    assert c.selected_track == c.SEQUENCE_ROWS
    c.viewport().grab()
    assert v > 0
    panel.close()


def test_holding_s_does_not_flicker_select_mode(qapp, genome):
    from PySide6.QtCore import QEvent, QPointF, Qt
    from PySide6.QtGui import QKeyEvent

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.keyPressEvent(QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_S,
                              Qt.KeyboardModifier.NoModifier, "s"))
    for _ in range(5):                         # the key held: auto-repeat events
        c.keyReleaseEvent(QKeyEvent(QEvent.Type.KeyRelease, Qt.Key.Key_S,
                                    Qt.KeyboardModifier.NoModifier, "s", True))
        c.keyPressEvent(QKeyEvent(QEvent.Type.KeyPress, Qt.Key.Key_S,
                                  Qt.KeyboardModifier.NoModifier, "s", True))
        assert c.select_mode
    top, h = c._extra_spans[-1]
    pos = QPointF(c.x_of(500), top + h / 2 - c.verticalScrollBar().value())
    assert c.tracks_hover_cursor(pos) == Qt.CursorShape.CrossCursor
    c.set_select_mode(False)
    panel.close()


def test_gff_track_bakes_exons_like_editing_not_solid_bars(qapp, genome, monkeypatch):
    """Settled GFF tiles use the exon painter (like editing). Bars only for overview LOD."""
    import numpy as np
    from PySide6.QtGui import QPainter, QImage

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ANNOTATION)
    monkeypatch.setattr(gtv, "ANN_BATCH_FEATURES", 1)
    used = []
    real = c._paint_annotation_igv

    def watch(*a, **k):
        used.append(True)
        return real(*a, **k)

    monkeypatch.setattr(c, "_paint_annotation_igv", watch)
    c.show_range(0, 9000)
    img = QImage(400, 80, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(0)
    p = QPainter(img)
    # settled / tile bake: same path as the editing track (transcripts, not bars)
    c._paint_annotation_track(p, t, 0, 0, 9000, c.palette().color(c.palette().ColorRole.Text))
    assert not used, "settled GFF paint must not use overview bars"
    # overview LOD while tiles catch up: bars OK
    monkeypatch.setattr(c, "ppb", 1e-4)
    c._paint_tile_lod(p, t, 0, 0, 9000)
    p.end()
    assert used, "chromosome-scale LOD may use IGV bars until tiles arrive"
    x0 = np.array([0.0, 2.0, 10.0], np.float64)
    w = np.array([2.5, 1.0, 3.0], np.float64)
    rows = np.array([0, 0, 1], np.int32)
    cids = np.array([0, 0, 0], np.int16)
    mx, mw, mr, mc = gtv.GenomeTracksMixin._merge_ann_bars(x0, w, rows, cids)
    assert list(mr) == [0, 1] and list(mc) == [0, 0]
    assert abs(float(mx[0]) - 0.0) < 1e-6 and abs(float(mw[0]) - 3.0) < 1e-6
    panel.close()


def test_count_in_is_exact_overlaps_not_query_bound(tmp_path):
    """Long early genes must not make a distant window look crowded."""
    items = [gt.TrackItem(0, 1_000_000, name="long"),
             gt.TrackItem(500, 600, name="near"),
             gt.TrackItem(900_000, 900_100, name="far")]
    ix = gt.ChromIndex(items)
    t = gt.Track(tmp_path / "x.gff3", "x")
    t._chroms = {"chr1": ix}
    assert t.count_in("chr1", 900_000, 900_200) == 2   # long + far
    assert t.count_in("chr1", 500, 600) == 2            # long + near
    assert t.count_in("chr1", 2_000_000, 2_000_100) == 0


def test_layout_section_changes_annotation_drawing(qapp, genome):
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    lp = panel.layout_panel
    t = c.tracks[0]
    assert t.kind == gt.KIND_ANNOTATION
    before = c._row_h(t)
    lp.label.setCurrentIndex(lp.label.findData("on"))
    lp.model_h.setValue(16)
    lp.gap.setValue(6)
    assert c._row_h(t) == 22 and c.ann_style()["model_h"] == 16
    lp.label.setCurrentIndex(lp.label.findData("below"))
    assert c._row_h(t) == 22 + c.ann_style()["label_pt"] + 5
    assert lp.label.currentText() == "Below the gene"
    lp.label_pt.setValue(9)
    lp.arrows.setChecked(False)
    lp.hover_info.setChecked(False)
    assert c.ann_style()["hover_info"] is False
    c.show_range(0, 4000)
    panel.grab()                                  # draws with every setting
    from PySide6.QtCore import QPointF

    top, _h = c._extra_spans[0]
    it, row = next(iter(t.fetch(c.model.ref_id, 0, 4000)))
    v = c.verticalScrollBar().value()
    rh = c._row_h(t)
    feat_pos = QPointF(c.x_of((it.start + it.end) // 2),
                       top + row * rh + 2 - v)
    assert c.track_hover_card(feat_pos) is None
    lp.hover_info.setChecked(True)
    tip = c.track_hover_card(feat_pos)
    assert tip is not None and tip.get("rows")
    lp.label.setCurrentIndex(lp.label.findData("off"))
    panel.grab()
    lp.findChild(type(lp.label.parent()), None)
    from PySide6.QtWidgets import QPushButton

    next(b for b in lp.findChildren(QPushButton) if b.text() == "Restore defaults").click()
    assert c._row_h(t) == before
    assert c.ann_style()["hover_info"] is True
    assert panel._rail.findChild(type(lp)) is lp
    panel.close()


def test_plain_gff_gene_models_use_the_editing_colours(qapp, genome, monkeypatch):
    from PySide6.QtGui import QColor

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.set_ann_style({})
    t = c.tracks[0]
    used = {}
    real = c._draw_feature

    def spy(p, it, x0, x1, y, body_h, color, *a, **k):
        used[it.name] = QColor(color).name()
        return real(p, it, x0, x1, y, body_h, color, *a, **k)

    monkeypatch.setattr(c, "_draw_feature", spy)
    c.show_range(0, 4000)
    c._tracks_changed()
    panel.grab()
    amber = QColor("#d9a21b").darker(135).name()
    assert used.get("GeneA") == amber                  # a + strand gene, darker bar
    assert used.get("Gypsy-7") != amber                # a TE keeps its type colour
    assert t.kind == gt.KIND_ANNOTATION
    panel.close()


def test_minus_strand_models_are_blue_and_the_rose_trial_is_undone(qapp, genome):
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    assert c.ann_style()["forward"] == "#d9a21b" and c.ann_style()["reverse"] == "#3f7fbf"
    c.set_ann_style({"reverse": "#d4708e", "label": "below"})   # saved while rose was default
    assert c.ann_style()["reverse"] == "#3f7fbf" and c.ann_style()["label"] == "below"
    c.set_ann_style({"reverse": "#112233"})                      # a colour someone chose
    assert c.ann_style()["reverse"] == "#112233"
    c.set_ann_style({})
    panel.close()

def test_reverse_complement_row_only_with_the_bases(qapp, genome):
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel._set_sequence_rows(revcomp=True)
    c.show_range(0, 4000)                      # too far out for letters
    assert not c.letters() and "revcomp" not in c._track_y()
    c.show_range(110, 140)                     # letters
    assert c.letters() and "revcomp" in c._track_y()
    panel._set_sequence_rows(revcomp=False)
    panel.close()


def test_zoom_steps_stretch_the_tiles_until_the_zoom_stops(qapp, tmp_path):
    from editbrowser.widgets import contig_view as cv

    fa = tmp_path / "g.fa"
    fa.write_text(">c\n" + "ACGT" * 5000 + "\n")
    ann = tmp_path / "a.gff3"
    ann.write_text("".join(f"c\t.\tgene\t{s}\t{s + 300}\t.\t+\t.\tID=g{s}\n"
                           for s in range(100, 19000, 700)))
    session = tmp_path / "s.rvgb"
    gt.write_session(session, fa, [{"path": str(ann)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(900, 400)
    panel.show()
    c = panel.canvas
    import time

    t0 = time.time()
    while len(c.tracks) < 1 and time.time() - t0 < 10:
        qapp.processEvents()
    c.show_range(2000, 6000)
    c.viewport().repaint()
    drawn = len(c._tile_cache)
    c.zoom(1.2)
    assert c._zoom_live
    c.viewport().repaint()
    assert len(c._tile_cache) == drawn            # nothing drawn anew mid-zoom
    c._end_zoom_preview()
    c.viewport().repaint()
    assert not c._zoom_live and len(c._tile_cache) > drawn
    panel.close()


def test_bam_zoom_stretches_tiles_instead_of_flashing(qapp, genome, tmp_path):
    """Mapping tracks used to flash: mid-zoom the layout key changed, preview missed,
    and coverage-only LOD replaced the reads until settle."""
    from PySide6.QtGui import QImage, QPainter

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    import time

    t0 = time.time()
    while time.time() - t0 < 8:
        c.viewport().repaint()
        qapp.processEvents()
        # the tile cache is made with the first drawn tile (after the reads load)
        if any(k[0] == id(c.tracks[0]) for k in (getattr(c, "_tile_cache", None) or {})):
            break
    assert any(k[0] == id(c.tracks[0]) for k in (getattr(c, "_tile_cache", None) or {}))
    drawn = len(c._tile_cache)
    t = c.tracks[0]
    top, h = c._extra_spans[0]
    body_h = h - gtv.TRACK_GAP
    c.zoom(1.3)
    assert c._zoom_live
    # pretend BAM layout / version / height changed (as they do when the region reloads)
    base_key = (id(t), c.model.ref_id, c.ppb, c._mode(t), 99, body_h + 40,
                repr(sorted(c.ann_style().items())), "layout-after-zoom", 999,
                c.viewport().devicePixelRatioF(), 0, getattr(c, "_tiles_epoch", 0),
                (1.0, "log"), None)
    img = QImage(c.viewport().size(), QImage.Format.Format_ARGB32)
    img.fill(0)
    qp = QPainter(img)
    ok = c._paint_zoom_preview(qp, c._tile_cache, base_key, top, body_h,
                               c.horizontalScrollBar().value(), 0, 4)
    qp.end()
    assert ok, "mid-zoom must stretch prior BAM tiles even when layout_key changed"
    c.viewport().repaint()
    assert len(c._tile_cache) == drawn          # no new tiles baked while zooming
    c._end_zoom_preview()
    panel.close()


def test_continuous_zoom_does_not_regrab_stretched_frame(qapp, genome, tmp_path):
    """Wheel-zoom must keep the first-step tile snapshot; never viewport.grab()."""
    from PySide6.QtGui import QColor, QPixmap

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    c.viewport().repaint()
    qapp.processEvents()
    t = c.tracks[0]
    body_h = max(1, c._extra_spans[0][1] - 2)
    first = QPixmap(120, body_h)
    first.fill(QColor(10, 20, 30))
    c._zoom_snaps = {id(t): (c.ppb, c.horizontalScrollBar().value(),
                             body_h, c.model.ref_id, first)}
    c._zoom_live = True
    grabs = []
    real_grab = c.viewport().grab
    c.viewport().grab = lambda *a, **k: grabs.append(1) or real_grab(*a, **k)
    c.begin_zoom_preview()
    c.zoom(1.25)
    c.begin_zoom_preview()
    assert grabs == [], "must not grab the viewport for zoom previews"
    got = c._zoom_snaps[id(t)]
    assert got[4] is first, "first-step snapshot must be kept for the whole gesture"
    c._end_zoom_preview()
    panel.close()


def test_zoom_capture_never_grabs_viewport(qapp, genome, tmp_path):
    """Retina grab.copy used device pixels with logical geometry → floating ghosts."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    c.viewport().repaint()
    qapp.processEvents()
    grabs = []
    real_grab = c.viewport().grab
    c.viewport().grab = lambda *a, **k: grabs.append(1) or real_grab(*a, **k)
    c._zoom_live = False
    c._capture_zoom_snapshots_from_tiles()
    c.begin_zoom_preview()
    assert grabs == [], "zoom snapshots must come from tiles, not viewport.grab()"
    c._end_zoom_preview()
    panel.close()


def test_zoom_scrollbar_does_not_pan_blit(qapp, genome, tmp_path):
    """Zoom recenters hscroll; pan-blit of the old ppb frame caused ghost labels."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    c.viewport().repaint()
    qapp.processEvents()
    assert c._blit_rects
    scrolls = []
    real_scroll = c.viewport().scroll
    c.viewport().scroll = lambda *a: scrolls.append(a) or real_scroll(*a)
    c.zoom(1.4)
    assert c._zoom_live
    assert scrolls == [], "mid-zoom must not pixel-shift mapping strips"
    c._end_zoom_preview()
    panel.close()


def test_bam_zoom_keeps_snapshot_while_reads_reload(qapp, genome, tmp_path, monkeypatch):
    """While BAM says Loading for the new span, paint the last mapping strip — not a
    blank coverage / Loading flash."""
    from PySide6.QtGui import QColor, QImage, QPainter, QPixmap

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    _wait_reads(qapp, c)
    import time

    t0 = time.time()
    while time.time() - t0 < 8:
        c.viewport().repaint()
        qapp.processEvents()
        if any(k[0] == id(c.tracks[0]) for k in (c._tile_cache or {})):
            break
    from editbrowser.widgets import genome_tracks_view as gtv

    t = c.tracks[0]
    top, h = c._extra_spans[0]
    body_h = h - gtv.TRACK_GAP
    mark = QColor(64, 96, 160)
    pm = QPixmap(200, max(1, body_h))
    pm.fill(mark)
    c._zoom_snaps = {id(t): (c.ppb, c.horizontalScrollBar().value(),
                             body_h, c.model.ref_id, pm)}
    monkeypatch.setattr(c, "_reads_span",
                        lambda *_a, **_k: "Loading reads…")
    heads = []
    monkeypatch.setattr(c, "_paint_alignment_head",
                        lambda *a, **k: heads.append(k.get("note") or (a[7] if len(a) > 7 else "")))
    c._zoom_live = True
    img = QImage(c.viewport().size(), QImage.Format.Format_ARGB32)
    img.fill(0xFFFFFFFF)
    qp = QPainter(img)
    mid = c.palette().color(c.palette().ColorRole.Mid)
    c._paint_aln_track(qp, t, top, h, 100, 400, c.viewport().width(), mid)
    qp.end()
    assert not heads, "mid-zoom must not replace reads with Loading coverage"
    # the snapshot colour should land in the data area (not left white)
    sample = img.pixelColor(c.label_w + 20, top + min(20, max(1, body_h // 2)))
    assert sample.red() == mark.red() and sample.blue() == mark.blue(), sample
    c._zoom_live = False
    panel.close()


def test_sideways_scroll_waits_for_reads(qapp, genome, tmp_path, monkeypatch):
    """At read zoom a sideways scroll stops where the reads end (no blank read
    columns) and goes on to where it was asked once they are in."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(100, 400)
    qapp.processEvents()
    sb = c.horizontalScrollBar()
    v0 = sb.value()
    edge = int((v0 + c._data_w()) / c.ppb) + 20        # reads end 20 bp past the view
    monkeypatch.setattr(t, "loaded_span", lambda _ref: (0, edge))
    monkeypatch.setattr(c, "_drawn_frontier", lambda *_a: None)
    c.scroll_reads_pct = 100
    sb.setValue(v0 + int(200 * c.ppb))
    assert sb.value() < v0 + int(200 * c.ppb)
    assert (sb.value() + c._data_w()) / c.ppb <= edge + 1
    monkeypatch.setattr(t, "loaded_span", lambda _ref: (0, 1 << 40))
    import time
    end = time.monotonic() + 2
    while time.monotonic() < end and sb.value() != v0 + int(200 * c.ppb):
        qapp.processEvents()
    assert sb.value() == v0 + int(200 * c.ppb)
    panel.close()


def test_drawn_frontier_only_counts_current_tile_keys(qapp, genome, tmp_path):
    """Scroll wait must not treat leftover tiles (same scale, old layout key) as
    drawn — that made the % look broken while panning."""
    from PySide6.QtGui import QPixmap

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(100, 400)
    _wait_reads(qapp, c)
    panel.grab()
    qapp.processEvents()
    bk = c._col_keys[id(t)]
    tw = c.TILE_PX
    hval = c.horizontalScrollBar().value()
    k0 = int(hval // tw)
    k1 = int((hval + c._data_w()) // tw)
    # current-key tiles only through k0; a stale key covers far ahead
    stale = (*bk[:7], "stale-layout", *bk[8:])
    pm = QPixmap(8, 8)
    cache = {(*bk, k0): pm}
    cache.update({(*stale, k): pm for k in range(k0, k1 + 20)})
    c._tile_cache = cache
    edge = c._drawn_frontier(t, hval, +1)
    assert edge is not None and edge == float((k0 + 1) * tw)
    # with current-key tiles through the view, frontier is past the right edge
    c._tile_cache = {(*bk, k): pm for k in range(k0, k1 + 1)}
    edge = c._drawn_frontier(t, hval, +1)
    assert edge is not None and edge >= float((k1 + 1) * tw)
    panel.close()


def test_sideways_scroll_may_run_ahead_of_the_reads_by_the_setting(qapp, genome, tmp_path,
                                                                   monkeypatch):
    """Display > Scroll wait: 60 % lets the view scroll until 40 % of its width is
    past the reads; 0 % never waits."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(100, 400)
    qapp.processEvents()
    sb = c.horizontalScrollBar()
    v0 = sb.value()
    dw = c._data_w()
    edge = int((v0 + dw) / c.ppb)                       # reads end at the view's edge
    monkeypatch.setattr(t, "loaded_span", lambda _ref: (0, edge))
    monkeypatch.setattr(c, "_drawn_frontier", lambda *_a: None)
    far = v0 + dw - 2
    c.scroll_reads_pct = 60
    sb.setValue(far)
    ahead = sb.value() + dw - edge * c.ppb               # px of the view past the reads
    assert 0.35 * dw <= ahead <= 0.41 * dw
    c.scroll_reads_pct = 0
    c._scroll_target = None
    sb.setValue(v0)
    c._hold_since = None
    sb.setValue(far)
    assert sb.value() == far
    panel.close()


def test_right_click_on_the_ruler_goes_back_to_the_previous_view(qapp, genome):
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtTest import QTest

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    vp = c.viewport()
    c.show_range(3000, 5000)
    qapp.processEvents()
    first = c.visible_span()
    c.show_range(3500, 4500)
    second = c.visible_span()
    c.show_range(3800, 3900)
    qapp.processEvents()
    x = int(c.label_w + c._data_w() * 0.3)
    yr = 8
    while yr < 60 and not c._in_ruler(QPointF(x, yr)):
        yr += 2
    QTest.mouseClick(vp, Qt.MouseButton.RightButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(x, yr))
    assert c.visible_span() == second
    QTest.mouseClick(vp, Qt.MouseButton.RightButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(x, yr))
    assert c.visible_span() == first
    # nothing left to go back to: zooms out 2x
    w = first[1] - first[0]
    QTest.mouseClick(vp, Qt.MouseButton.RightButton, Qt.KeyboardModifier.NoModifier,
                     QPoint(x, yr))
    s, e = c.visible_span()
    assert e - s > 1.8 * w


def test_double_click_with_a_marked_column_zooms_in_on_that_column(qapp, genome):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(1000, 9000)
    qapp.processEvents()
    a0, b0 = c.visible_span()
    c.set_region_selection(3000, 3001)
    x = int(c.label_w + c._data_w() * 0.8)               # far from the column
    y = c.viewport().height() - 20
    QTest.mouseDClick(c.viewport(), Qt.MouseButton.LeftButton,
                      Qt.KeyboardModifier.NoModifier, QPoint(x, y))
    a1, b1 = c.visible_span()
    assert abs((b1 - a1) - (b0 - a0) / 2) < (b0 - a0) * 0.05
    assert abs((a1 + b1) / 2 - 3000) < (b0 - a0) * 0.02
    assert c.region_sel == (3000, 3001)                    # still marked


def test_show_coverage_builds_the_bigwig_and_bigwig_tracks_scale(qapp, genome, tmp_path):
    """"Show coverage" shows the BAM's <name>_rv.bw as a bigWig track (made first
    when missing), no grey coverage track; linear or log, coverage-style numbers."""
    import time

    from PySide6.QtWidgets import QMenu

    from tests.test_genome_tracks import _spliced_bam

    bam = _spliced_bam(tmp_path)
    _session, panel = _open_bam(qapp, genome, bam)
    c = panel.canvas
    aln_i = next(i for i, x in enumerate(c.tracks) if x.kind == gt.KIND_ALIGNMENT)
    assert not any(x.kind in (gt.KIND_COVERAGE, gt.KIND_SIGNAL) for x in c.tracks)
    aln_i = next(i for i, x in enumerate(c.tracks) if x.kind == gt.KIND_ALIGNMENT)
    menu = QMenu()
    panel._fill_track_menu(menu, aln_i)
    labels = [a.text() for a in menu.actions()]
    assert not any("bigWig" in x for x in labels) and "Show coverage" in labels
    assert not gt.bam_bigwig_path(bam).exists()
    panel._toggle_coverage_track(aln_i, True)
    end = time.time() + 90                     # a separate process scans the BAM
    # the junctions file is written just after the bigWig: wait for both
    while not (gt.bam_bigwig_path(bam).exists() and gt.bam_junctions_path(bam).exists()) \
            and time.time() < end:
        qapp.processEvents()
        time.sleep(0.02)
    assert gt.bam_bigwig_path(bam).is_file() and gt.bam_junctions_path(bam).is_file()
    end = time.time() + 10
    while not any(x.kind == gt.KIND_SIGNAL for x in c.tracks) and time.time() < end:
        qapp.processEvents()
        time.sleep(0.02)
    assert not any(x.kind == gt.KIND_COVERAGE for x in c.tracks)
    i = next(k for k, x in enumerate(c.tracks) if x.kind == gt.KIND_SIGNAL)
    aln_i = next(k for k, x in enumerate(c.tracks) if x.kind == gt.KIND_ALIGNMENT)
    assert i == aln_i - 1 and Path(c.tracks[i].path) == gt.bam_bigwig_path(bam)
    from editbrowser.widgets.genome_tracks_view import COVERAGE_H
    assert c.rows_height(c.tracks[i]) == COVERAGE_H
    menu = QMenu()
    panel._fill_track_menu(menu, aln_i)
    assert next(a for a in menu.actions() if a.text() == "Show coverage").isChecked()
    # off and on again: the file is there, so it is just loaded
    panel._toggle_coverage_track(aln_i, False)
    assert not any(x.kind == gt.KIND_SIGNAL for x in c.tracks)
    aln_i = next(k for k, x in enumerate(c.tracks) if x.kind == gt.KIND_ALIGNMENT)
    panel._toggle_coverage_track(aln_i, True)
    i = next(k for k, x in enumerate(c.tracks) if x.kind == gt.KIND_SIGNAL)
    menu = QMenu()
    panel._fill_track_menu(menu, i)
    scale = next(a.menu() for a in menu.actions() if a.text() == "Scale")
    assert [a.text() for a in scale.actions()] == ["Linear", "Log"]
    assert c._fmt_signal_tick(150000) == "150,000" and c._fmt_signal_tick(0) == "0"
    c.show_range(0, 2000)
    c.viewport().grab()
    lo, hi = c._signal_range[id(c.tracks[i])]
    panel._set_track_setting(i, "coverage_scale", "log")
    c.viewport().grab()
    assert c.tracks[i].settings["coverage_scale"] == "log"
    assert c._signal_range[id(c.tracks[i])] == (lo, hi)
    assert c._signal_unfold(float(c._signal_fold([99.0], "log")[0]), "log") == \
        pytest.approx(99.0)
    # Display > Coverage switches the coverage bigWig too
    panel._set_coverage_scale("linear")
    assert c.tracks[i].settings["coverage_scale"] == "linear"
    panel._set_coverage_scale("log")
    assert c.tracks[i].settings["coverage_scale"] == "log"


def test_display_read_limits_apply_to_every_bam(qapp, genome, tmp_path):
    """Display > Reads up to (kb) and Max reads (thousands): every BAM at once."""
    from editbrowser.widgets.layout_panel import MAX_READS_K_DEFAULT, READ_WINDOW_KB_DEFAULT

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    t = next(x for x in panel.canvas.tracks if x.kind == gt.KIND_ALIGNMENT)
    try:
        panel._set_read_limits(150, 500)
        assert gt.BAM_READ_WINDOW == 150_000 and t.read_window == 150_000
        assert t.VIEW_READ_BUDGET == 500_000
        assert t.reads_visible(0, 1000) and not t.reads_visible(0, 150_001)
        from PySide6.QtWidgets import QFormLayout, QLabel

        from editbrowser.widgets import help_button, layout_panel

        lp = panel.layout_panel
        labels = []
        for form in lp.findChildren(QFormLayout):      # the Genes / Reads / Hover groups
            for r in range(form.rowCount()):
                item = form.itemAt(r, QFormLayout.ItemRole.LabelRole)
                if item is not None and isinstance(item.widget(), QLabel) \
                        and form.isRowVisible(r):
                    labels.append(item.widget().text())
        # Reads up to and Max reads are on the Display tab (back there qian 2026-12-14)
        assert "Max reads" in labels and "Most reads" not in labels
        shown = []
        import unittest.mock as um

        with um.patch.object(help_button, "show_help_message",
                             lambda *a: shown.append(a)):
            lp.help.click()
        assert lp.help.text() == "?" and shown and "Max reads" in shown[0][2]
        assert all(f"<b>{x}</b>" in layout_panel.DISPLAY_HELP for x in labels)
    finally:
        panel._set_read_limits(READ_WINDOW_KB_DEFAULT, MAX_READS_K_DEFAULT)
    assert gt.BAM_READ_WINDOW == 200_000 and t.VIEW_READ_BUDGET == 1_000_000


def test_a_long_track_name_wraps_over_up_to_three_lines(qapp):
    from PySide6.QtGui import QFont, QFontMetrics

    from editbrowser.widgets.genome_tracks_view import wrap_track_name

    fm = QFontMetrics(QFont())
    name = "X204SC20113153_18__strand_unique_max_intron_1000_filte_mapped2.bam"
    w = fm.horizontalAdvance("X204SC20113153_18__strand_un")
    one = wrap_track_name(fm, name, w, 1)
    assert len(one) == 1 and "…" in one[0]                # a short track: one line
    three = wrap_track_name(fm, name, w, 3)
    assert 1 < len(three) <= 3
    assert all(fm.horizontalAdvance(x) <= w for x in three)
    assert three[0].endswith("_")                         # breaks after "_"
    assert wrap_track_name(fm, "a.bam", w, 3) == ["a.bam"]


def test_a_mapping_track_label_lists_group_display_and_height(qapp, genome, tmp_path):
    from editbrowser.backends import alignment_style as style

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    rows = [text for _c, text in c._track_info_rows(t, 206)]
    assert rows == ["Display: Expanded", "Track height: 200 px"]      # not grouped: no Group
    t.settings["group_by"] = style.COLOR_STRAND
    t.settings["mode"] = "squished"
    rows = [text for _c, text in c._track_info_rows(t, 106)]
    assert rows == ["Group: Strand", "Display: Squished", "Track height: 100 px"]
    panel.close()


def test_bam_of_another_genome_says_so_not_loading(qapp, genome, tmp_path):
    """A BAM with no sequence by the name in view (aligned to another genome) says so;
    it does not sit on "Loading reads…" for ever."""
    import pysam

    src = _snp_bam(tmp_path)
    other = tmp_path / "other.bam"
    with pysam.AlignmentFile(str(src)) as bam:
        hdr = bam.header.to_dict()
        old = hdr["SQ"][0]["SN"]
        for sq in hdr["SQ"]:
            sq["SN"] = "NC_" + sq["SN"] + "_x"
        with pysam.AlignmentFile(str(other), "wb", header=hdr) as out:
            for a in bam:
                d = a.to_dict()
                d["ref_name"] = "NC_" + d["ref_name"] + "_x"
                d["next_ref_name"] = "=" if d["next_ref_name"] in ("=", "*") else \
                    "NC_" + d["next_ref_name"] + "_x"
                out.write(pysam.AlignedSegment.from_dict(d, out.header))
    pysam.index(str(other))
    _session, panel = _open_bam(qapp, genome, other)
    c = panel.canvas
    c.show_range(100, 220)
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    got = c._reads_span(t, 100, 220, c.viewport().width())
    assert isinstance(got, str) and got.startswith("No reads:") and old in got
    # zoomed out past the read window: the same warning, never "Zoom in below …"
    note = c._zoom_note(t, "reads")
    assert note.startswith("No reads:") and "Zoom in" not in note
    panel.close()


def test_track_menu_ticks_turn_off_and_on(qapp, genome, tmp_path):
    """Shade MAPQ 0 / Fade low-quality / Mark soft clips and the Hide items toggle."""
    from PySide6.QtWidgets import QMenu

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    i = next(k for k, x in enumerate(c.tracks) if x.kind == gt.KIND_ALIGNMENT)
    t = c.tracks[i]
    for key, label, fill in (
            ("shade_mapq", "Shade MAPQ 0 reads", panel._fill_track_menu),
            ("flag_clips", "Mark soft clips ≥ 20 bp", panel._fill_track_menu),
            ("hide_duplicates", "Duplicates", panel._fill_filter_menu)):
        from editbrowser.backends import alignment_style as style

        before = bool(t.settings.get(key, style.FILTER_DEFAULTS.get(key, True)))
        menu = QMenu()
        fill(menu, i)
        acts = [a for a in menu.actions() if a.text() == label]
        for sub in menu.findChildren(QMenu):
            acts += [a for a in sub.actions() if a.text() == label]
        acts[0].trigger()
        assert bool(t.settings[key]) is (not before)
        menu.deleteLater()
    panel.close()


def test_mismatches_show_at_wide_zoom_up_to_the_display_setting(qapp, genome, tmp_path):
    """Display > Mismatches (kb): mismatches are marked on the reads in wide views
    and in squished mode too (IGV); 0 = close zoom only. Insertions longer than the
    Insertions size show whenever reads are drawn (not only in the mismatch window).
    Display sets the sizes; the track menu turns marks on or off for one track."""
    import unittest.mock as um

    from PySide6.QtGui import QImage, QPainter

    from editbrowser.widgets import genome_tracks_view as gtv
    from editbrowser.widgets.layout_panel import READ_MARKS_DEFAULT

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    c.show_range(0, 8000)                           # far below 2 bp per pixel
    _wait_reads(qapp, c)
    assert c.ppb < gtv.MISMATCH_MIN_PPB
    lp = panel.layout_panel
    assert lp.marks() == READ_MARKS_DEFAULT
    assert not hasattr(lp, "show_mismatches")       # on/off is the track menu only

    def drawn(mode: str = gtv.MODE_EXPANDED) -> tuple[set, dict]:
        t.settings["mode"] = mode
        got: set = set()
        kw: dict = {}

        def details(self, p_, t_, mis_parts, ins_parts, *a, **k):
            got.update(int(x) for m in mis_parts for x in m[0])
            kw.update(k, insertions=bool(ins_parts), reads=len(mis_parts))

        img = QImage(1000, 600, QImage.Format.Format_ARGB32_Premultiplied)
        p = QPainter(img)
        import numpy as np

        # every read carries one 8 bp insertion, so the insertion side shows too
        with um.patch.object(type(c), "_paint_read_details", details), \
                um.patch.object(gtv, "_insertion_arrays",
                                lambda it: (np.array([130]), np.array([8]))):
            c._paint_alignment_rows(p, t, 0, 0, 8000)
        p.end()
        return got, kw

    try:
        lp.mismatch_window.setValue(100)             # the setting reaches the canvas
        assert c.mismatch_window_bp == 100_000 and c._mismatches_wide()
        assert 150 in drawn()[0] and 150 in drawn(gtv.MODE_SQUISHED)[0]
        t.settings["show_mismatches"] = False        # track menu
        got, kw = drawn()
        assert not got and kw["insertions"] is True
        t.settings["show_mismatches"] = True
        t.settings["show_insertions"] = False
        got, kw = drawn()
        assert 150 in got and kw["insertions"] is False
        t.settings["show_mismatches"] = False
        t.settings["show_insertions"] = False
        assert drawn() == (set(), {})
        t.settings.pop("show_mismatches", None)
        t.settings.pop("show_insertions", None)
        assert drawn()[1]["min_ins"] == 6            # by default only insertions > 5 bp
        lp.ins_over.setValue(0)
        assert c.ins_over == 0 and drawn()[1]["min_ins"] == 1
        assert lp.ins_over.text() == "> 0 bp" and lp.mismatch_window.text() == "up to 100 kb"
        assert lp.gap_over.text() == "> 5 bp" and c.gap_over == 5
        lp.gap_over.setValue(12)
        assert c.gap_over == 12 and lp.marks()["gap_over"] == 12
        t.settings["show_gaps"] = False
        assert t.settings["show_gaps"] is False
        t.settings.pop("show_gaps", None)
        lp.mismatch_window.setValue(0)               # mismatches: not shown at all
        assert not c._mismatches_wide()
        got, kw = drawn()
        assert got == set() and kw["insertions"] is True   # insertions still at read level
        assert lp.mismatch_window.text() == "Not show"
        lp.mismatch_window.setValue(5)               # narrower than this view
        assert not c._mismatches_wide()
        got, kw = drawn()
        assert got == set() and kw["insertions"] is True
    finally:
        panel._apply_marks(READ_MARKS_DEFAULT)
        t.settings["mode"] = gtv.MODE_EXPANDED
    panel.close()


def test_track_menu_can_hide_mismatches_and_insertions(qapp, genome, tmp_path):
    from PySide6.QtWidgets import QMenu

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    i = next(k for k, x in enumerate(panel.canvas.tracks) if x.kind == gt.KIND_ALIGNMENT)
    t = panel.canvas.tracks[i]
    def _mark_act(menu: QMenu, label: str):
        marks = next(a.menu() for a in menu.actions() if a.text() == "Marks on reads")
        return next(a for a in marks.actions() if a.text() == label)

    for label, key in (("Show mismatches", "show_mismatches"),
                       ("Show insertions", "show_insertions"),
                       ("Highlight gap", "show_gaps"),
                       ("Shade secondary alignments", "shade_secondary")):
        menu = QMenu()
        panel._fill_track_menu(menu, i)
        act = _mark_act(menu, label)
        assert act.isCheckable() and act.isChecked()
        act.toggle()
        assert t.settings.get(key) is False
        menu = QMenu()
        panel._fill_track_menu(menu, i)
        act = _mark_act(menu, label)
        assert not act.isChecked()
        act.toggle()
        assert t.settings.get(key) is True
    panel.close()


def test_gap_lines_are_drawn_only_in_the_gaps(qapp, genome, tmp_path):
    """Gaps: a read's deletions and splices (a dark line each) are drawn per
    gap, never across its blocks (that showed through faded MAPQ 0 bars as a line
    over the read); the track menu Highlight gap turns them off."""
    import unittest.mock as um

    from PySide6.QtCore import QLineF
    from PySide6.QtGui import QImage, QPainter

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    c.show_range(100, 220)
    _wait_reads(qapp, c)
    it = c._placed(t, 100, 221, shown_only=True)[0][0]
    blocks = ((100, 120, 0), (140, 150, 20), (170, 190, 30))

    def lines_by_colour() -> dict:
        got: dict = {}
        img = QImage(1000, 600, QImage.Format.Format_ARGB32_Premultiplied)
        p = QPainter(img)
        orig = QPainter.drawLines

        def grab(self, ls, *a):
            if isinstance(ls, list) and ls and isinstance(ls[0], QLineF):
                got.setdefault(self.pen().color().name(), []).extend(
                    (round(ln.x1()), round(ln.x2())) for ln in ls)
            return orig(self, ls, *a)

        fill = gtv._fill_rects_fast

        def blocks_of(p_, fx, fy, fw, fh, fc):
            sel = fc == gtv._INTRON_FILL.rgba()
            got.setdefault("splice blocks", []).extend(
                (round(a), round(a + b)) for a, b in zip(fx[sel], fw[sel]))
            return fill(p_, fx, fy, fw, fh, fc)

        it._nst = frozenset({150})                   # 150-170 is a splice (N)
        it._gp = None                                # drawn already: from its record
        # made-up blocks: the read's own marks (worked out from its record) are not used
        with um.patch.object(type(it), "ref_blocks", blocks), \
                um.patch.object(gtv, "_prime_marks", lambda *a, **k: None), \
                um.patch.object(c, "_placed", lambda *a, **k: [(it, 0)]), \
                um.patch.object(gtv, "_fill_rects_fast", blocks_of), \
                um.patch.object(QPainter, "drawLines", grab):
            c._paint_alignment_rows(p, t, 0, 100, 220)
        p.end()
        it._nst = None
        return got

    x = lambda bp: round(c.x_of(bp))  # noqa: E731
    got = lines_by_colour()
    assert got[gtv._DEL_LINE.name()] == [(x(120), x(140)), (x(150), x(170))]
    assert not got.get("splice blocks")
    assert "#3d7be0" not in got                      # no thin blue splice line any more
    c.gap_over = 30                                  # both gaps (20 bp) are short now
    try:
        got = lines_by_colour()
        assert gtv._DEL_LINE.name() not in got and not got.get("splice blocks")
        # both stay open (never filled with the read's colour), joined by a light line
        assert sorted(got[gtv._GAP_FAINT.name()]) == [(x(120), x(140)), (x(150), x(170))]
        c.gap_over = 5
        t.settings["show_gaps"] = False              # track menu: nothing highlighted
        got = lines_by_colour()
        assert gtv._DEL_LINE.name() not in got and not got.get("splice blocks")
        assert len(got[gtv._GAP_FAINT.name()]) == 2
    finally:
        t.settings.pop("show_gaps", None)
        c.gap_over = 5
    panel.close()


def test_splice_starts_come_from_the_cigar():
    from editbrowser.widgets.genome_tracks_view import _splice_starts

    class Seg:
        cigartuples = [(0, 10), (2, 3), (0, 5), (3, 100), (0, 10)]   # 10M3D5M100N10M

    class It:
        start, seg, _nst = 1000, Seg(), None

    assert _splice_starts(It()) == frozenset({1018})


def test_paf_cs_gaps_highlight_like_bam_without_mismatches(qapp, genome, tmp_path):
    """PAF cs gaps (deletion / intron) use the same Highlight gap path as BAM CIGAR,
    even when Show mismatches is off (cs used to expand only for mismatch paint)."""
    import unittest.mock as um

    from PySide6.QtCore import QLineF
    from PySide6.QtGui import QImage, QPainter

    from editbrowser.widgets import genome_tracks_view as gtv

    paf = tmp_path / "gaps.paf"
    # 10 match, 20 bp deletion (-), 10 match, 100 bp intron (~), 10 match
    paf.write_text(
        "r1\t50\t0\t50\t+\tchr1\t10000\t100\t250\t50\t50\t60\ttp:A:P\t"
        "cs:Z::10-aaaaaaaaaaaaaaaaaaaa:10~gt100ac:10\n")
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    t = gt.open_track(paf)
    c.add_track(t)
    c.show_range(90, 260)
    qapp.processEvents()
    it = next(i for i, _r in t.fetch("chr1", 90, 260))
    t.settings["show_mismatches"] = False
    t.settings["show_gaps"] = True
    c.gap_over = 5
    got: dict = {}
    img = QImage(1000, 400, QImage.Format.Format_ARGB32_Premultiplied)
    p = QPainter(img)
    orig = QPainter.drawLines

    def grab(self, ls, *a):
        if isinstance(ls, list) and ls and isinstance(ls[0], QLineF):
            got.setdefault(self.pen().color().name(), []).extend(
                (round(ln.x1()), round(ln.x2())) for ln in ls)
        return orig(self, ls, *a)

    fill = gtv._fill_rects_fast

    def blocks_of(p_, fx, fy, fw, fh, fc):
        sel = fc == gtv._INTRON_FILL.rgba()
        got.setdefault("splice blocks", []).extend(
            (round(a), round(a + b)) for a, b in zip(fx[sel], fw[sel]))
        return fill(p_, fx, fy, fw, fh, fc)

    with um.patch.object(c, "_placed", lambda *a, **k: [(it, 0)]), \
            um.patch.object(gtv, "_fill_rects_fast", blocks_of), \
            um.patch.object(QPainter, "drawLines", grab):
        c._paint_alignment_rows(p, t, 0, 90, 260)
    p.end()
    x = lambda bp: round(c.x_of(bp))  # noqa: E731
    # a deletion and a splice: both a dark line
    assert got[gtv._DEL_LINE.name()] == [(x(110), x(130)), (x(140), x(240))]
    assert not got.get("splice blocks")
    panel.close()


RM_OUT = """   SW   perc perc perc  query      position in query           matching       repeat              position in  repeat
score   div. del. ins.  sequence    begin     end    (left)    repeat         class/family         begin  end (left)   ID

  781   20.6  9.6  3.4  chr1          101      400 (9600) C TRIM24-00463   LTR/TRIM              (2052)    320      1    1
  539   21.4  6.9  5.0  chr1         1001     1216 (8784) + Elbe3-2        Ty3_gypsy/OTA/Athila     363    582  (6976)   2 *
"""


def test_repeatmasker_out_and_its_table_open_as_repeat_tracks(tmp_path):
    """RepeatMasker .out (and the same table tab-separated, as Galaxy writes it,
    with no "+" column) open as repeat tracks: name, class/family as the type,
    strand, and divergence / position in the repeat for the hover card."""
    from editbrowser.backends import alignment_style as style

    out = tmp_path / "genome.fa.out"
    out.write_text(RM_OUT)
    tab = tmp_path / "hits.tabular"
    tab.write_text(
        "SW score\t% div.\t% del.\t% ins.\tquery sequence\tpos in  query: begin\tend\t"
        "(left)\trepeat\tclass/family\tpos in repeat: begin\tend\t(left)\tID\n\n"
        "781\t20.6\t9.6\t3.4\tchr1\t101\t400\t(9600)\tC\tTRIM24-00463\tLTR/TRIM\t(2052)\t"
        "320\t1\t1\n"
        "539\t21.4\t6.9\t5.0\tchr1\t1001\t1216\t(8784)\tElbe3-2\tTy3_gypsy/OTA/Athila\t363\t"
        "582\t(6976)\t2\t*\n")
    for path in (out, tab):
        assert gt.track_kind_for(path) == "repeatmasker"
        t = gt.open_track(path)
        assert isinstance(t, gt.RepeatMaskerTrack) and t.kind == gt.KIND_ANNOTATION
        a, b = t._chroms["chr1"].items
        assert (a.start, a.end, a.strand, a.name, a.kind) == (100, 400, "-", "TRIM24-00463",
                                                              "LTR/TRIM")
        assert (b.start, b.end, b.strand, b.kind) == (1000, 1216, "+", "Ty3_gypsy/OTA/Athila")
        rows = dict(style.details(b, chrom="chr1"))
        assert rows["Divergence"] == "21.4 %" and rows["In repeat"] == "363–582 (6976)"
        assert rows["Overlaps a higher-scoring hit"] == "yes"
        assert dict(style.details(a))["In repeat"] == "1–320 (2052)"
    blast = tmp_path / "hits.tsv"
    blast.write_text("q1\tchr1\t99.0\t100\t1\t0\t1\t100\t201\t300\t1e-50\t180\n")
    assert gt.track_kind_for(blast) == "blast"          # BLAST tables stay BLAST



def test_repeat_track_shows_its_types_colours_under_its_name(qapp, genome, tmp_path):
    """A RepeatMasker track's name column keys the colours of the repeat types in the
    file (one row per colour, most hits first; unknown types share a grey "Other")."""
    from editbrowser.widgets.genome_tracks_view import GenomeTracksMixin, _type_color

    out = tmp_path / "genome.fa.out"
    out.write_text(RM_OUT + RM_OUT.splitlines()[3].replace("LTR/TRIM", "Class_II/Subclass_2/"
                                                           "Helitron") + "\n"
                   + RM_OUT.splitlines()[3].replace("LTR/TRIM", "45S_rDNA/18S_rDNA") + "\n")
    t = gt.open_track(out)
    assert t.kind_counts["LTR/TRIM"] == 1

    class V:
        type_colors: dict = {}
        _repeat_legend = GenomeTracksMixin._repeat_legend

    rows = V()._repeat_legend(t)
    names = [n for _c, n in rows]
    # RepeatViewer's categories and colours: retrotransposons, DNA transposons, others
    assert names == ["LTR (Ty3_gypsy)", "Helitron", "Other"]
    from editbrowser.backends.te_classes import TE_CATEGORY_COLORS

    assert [c for c, _n in rows][:2] == [TE_CATEGORY_COLORS["LTR"],
                                          TE_CATEGORY_COLORS["Helitron"]]
    assert _type_color("Ty3_gypsy/OTA/Athila", {}).name() == TE_CATEGORY_COLORS["LTR"]
    assert _type_color("TIR/PIF_Harbinger", {}).name() == TE_CATEGORY_COLORS["DNA"]


def test_ins_tick_width_uses_length_classes():
    """Zoomed-out insertion marks: discrete length classes; >3 kb is the widest (4.5 px)."""
    from editbrowser.widgets.genome_tracks_view import INS_TICK_MAX, _ins_tick_width

    assert _ins_tick_width(30) == 1.5          # 0–50
    assert _ins_tick_width(50) == 2.0          # 50–100
    assert _ins_tick_width(200) == 2.5         # 100–500
    assert _ins_tick_width(750) == 3.2         # 500–1000
    assert _ins_tick_width(2000) == 3.8        # 1000–3000
    assert _ins_tick_width(3000) == INS_TICK_MAX
    assert _ins_tick_width(10_000) == INS_TICK_MAX
    assert _ins_tick_width(30) < _ins_tick_width(200) < _ins_tick_width(2000) < \
        _ins_tick_width(5000)


def test_overlapping_insertion_ticks_keep_the_larger_one():
    """Two nearby small insertions on one read must not paint as one fat bar: keep
    the longer insertion's mark only (not a sum of widths)."""
    import numpy as np

    from editbrowser.widgets.genome_tracks_view import (_collapse_overlapping_ins,
                                                       _ins_tick_width)

    # same row, centres 2 px apart — 1.5 + 2.0 px ticks would touch / merge
    ip = np.array([100, 101, 500], dtype=np.int64)
    il = np.array([30, 80, 40], dtype=np.int64)
    iy = np.array([10.0, 10.0, 10.0])
    ix = np.array([50.0, 52.0, 200.0])
    widths = np.array([_ins_tick_width(n) for n in il], dtype=np.float64)
    ip2, il2, iy2, ix2, w2 = _collapse_overlapping_ins(ip, il, iy, ix, widths)
    assert list(il2) == [80, 40] and list(ip2) == [101, 500]
    assert list(ix2) == [52.0, 200.0]
    assert list(w2) == [_ins_tick_width(80), _ins_tick_width(40)]
    # farther apart: both kept
    ix = np.array([50.0, 80.0, 200.0])
    ip2, il2, *_rest = _collapse_overlapping_ins(ip, il, iy, ix, widths)
    assert sorted(il2.tolist()) == [30, 40, 80]


def test_read_labels_are_drawn_over_the_tiles_at_screen_size(qapp, genome, tmp_path):
    """Insertion and deletion lengths are not baked into the tiles: they are kept in
    bases and drawn over them each frame (like gene names), so a zoom that stretches
    the tiles keeps the text's shape; the nearest scale's labels stand in meanwhile."""
    import unittest.mock as um

    import numpy as np
    from PySide6.QtGui import QImage, QPainter

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    c.show_range(100, 220)
    _wait_reads(qapp, c)
    bk = c._col_keys[id(t)]
    sink = gtv._new_label_sink(0)
    sink["i"].append((np.array([150]), np.array([10.0]), np.array([33])))
    sink["d"].append((np.array([120]), np.array([140]), np.array([30.0])))
    sink["body"] = 9
    labels = gtv._pack_label_sink(sink)
    other = (*bk[:2], bk[2] * 0.8, *bk[3:], 0)            # a tile of the scale before
    c._tile_labels = {other: labels}

    def texts() -> list:
        got: list = []
        img = QImage(1000, 600, QImage.Format.Format_ARGB32_Premultiplied)
        p = QPainter(img)
        orig = QPainter.drawText

        def grab(self, *a):
            got.append(a[-1])
            return orig(self, *a)

        with um.patch.object(QPainter, "drawText", grab):
            c._paint_read_labels(p, t, 0, 400)
        p.end()
        return got

    with um.patch.object(c, "_tile_cache", {}):              # tiles still missing
        assert sorted(texts()) == ["20", "33"]
    assert gtv._pack_label_sink(gtv._new_label_sink(0)) is None
    panel.close()


def test_extract_insertion_sequences_of_one_track_in_the_selected_region(
        qapp, genome, tmp_path, monkeypatch):
    """Right-click a read track > Extract insertion sequences: the inserted bases of
    that track's reads in the selected region (longer than the Insertions size) go
    to <bam>_<chrom>_<start>-<end>_insertions.fa beside the BAM."""
    pysam = pytest.importorskip("pysam")
    from PySide6.QtWidgets import QMessageBox

    seq = "ACGT" * 2500
    lines = ["@SQ\tSN:chr1\tLN:10000"]
    for i in range(4):
        p = 100 + i * 5                        # 40 matched, then the insertion, then 40
        ins = ("GGGGCCCCAA" if i < 3 else "TT")
        read = seq[p:p + 40] + ins + seq[p + 40:p + 80]
        lines.append(f"r{i}\t{16 if i == 1 else 0}\tchr1\t{p + 1}\t60\t40M{len(ins)}I40M\t"
                     f"*\t0\t0\t{read}\t*")
    sam = tmp_path / "ins.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "ins.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    _session, panel = _open_bam(qapp, genome, bam)
    c = panel.canvas
    c.show_range(80, 260)
    _wait_reads(qapp, c)
    i = next(k for k, x in enumerate(c.tracks) if x.kind == gt.KIND_ALIGNMENT)
    c.set_region_selection(139, 148)        # insertions after 140, 145 (150, 155 out)
    monkeypatch.setattr(QMessageBox, "exec", lambda self: 0)
    panel._extract_insertions(i)
    out = tmp_path / "ins_chr1_140-148_insertions.fa"
    text = out.read_text()
    assert text.count(">") == 2 and "GGGGCCCCAA" in text
    assert ">r0 chr1:140 length=10 strand=+" in text and ">r1 chr1:145 length=10 strand=-" in text
    c.set_region_selection(100, 300)        # the 2 bp one stays under the size (5)
    panel._extract_insertions(i)
    text = (tmp_path / "ins_chr1_101-300_insertions.fa").read_text()
    assert text.count(">") == 3 and "TT\n" not in text
    from PySide6.QtWidgets import QMenu

    menu = QMenu()
    panel._fill_track_menu(menu, i)
    act = next(x for x in menu.actions() if x.text() == "Extract insertion sequences…")
    assert act.isEnabled()
    c.set_region_selection(None)
    menu = QMenu()
    panel._fill_track_menu(menu, i)
    act = next(x for x in menu.actions() if x.text() == "Extract insertion sequences…")
    assert not act.isEnabled()
    panel.close()


def test_zooming_in_and_out_keeps_the_selection_in_place(qapp, tmp_path):
    """Zoom out and back in many times: the selected region stays where it was on
    screen (the whole-pixel scroll position used to make the view creep sideways)."""
    fa = tmp_path / "big.fa"
    seq = "ACGT" * 1_250_000
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 100] for i in range(0, len(seq), 100)) + "\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [])
    panel = cv.ContigViewPanel(session)
    panel.resize(1300, 600)
    panel.show()
    qapp.processEvents()
    c = panel.canvas
    c.show_range(2_496_394, 2_500_970)
    c.set_region_selection(2_500_813, 2_500_880)
    mid = (2_500_813 + 2_500_880) / 2
    x0 = c.x_of(mid)
    for _ in range(6):
        for _k in range(7):
            c.zoom(0.66)
        for _k in range(7):
            c.zoom(1.5)
    qapp.processEvents()
    assert abs(c.x_of(mid) - x0) <= 2
    c.set_region_selection(None)                  # the pointer's base stays put too
    x = c.label_w + 300.0
    bp = c.bp_at(x)
    for _ in range(6):
        for _k in range(7):
            c.zoom(0.66, x)
        for _k in range(7):
            c.zoom(1.5, x)
    assert abs(c.x_of(bp) - x) <= 2
    panel.close()


def test_zoom_to_bases_on_a_very_long_chromosome_keeps_the_scroll_bar_in_range(
        qapp, genome, monkeypatch):
    """On a 231 Mb chromosome the bases at 12 px each are wider than a scroll bar can
    hold (2^31 px): the double-click zoom to the bases raised OverflowError and PySide
    crashed the app. The scroll bar now counts in units of several pixels there, so
    the zoom is not capped: a 669 Mb scaffold reaches its bases and the closest zoom."""
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [])
    panel = cv.ContigViewPanel(session)
    panel.resize(1300, 600)
    panel.show()
    qapp.processEvents()
    c = panel.canvas
    h = c.horizontalScrollBar()
    for length, bp in ((231_497_844, 200_000_000), (668_890_000, 600_000_000)):
        monkeypatch.setattr(c.model, "length", length, raising=False)
        c.fit()
        c.show_base(bp, zoom_to_letters=True)
        assert c.ppb >= cv.LETTER_PPB and c.ppb * length > 2**31     # wider than 32 bits
        assert c._hunit > 1 and h.maximum() <= 2**31 - 1
        mid = c.label_w + c._data_w() / 2
        assert abs(c.bp_at(mid) - bp) <= c._hunit / c.ppb + 2
        c.zoom(4.0, mid)                           # on to the closest zoom, no error
        assert c.ppb == cv.MAX_PPB and h.maximum() <= 2**31 - 1
        assert abs(c.bp_at(mid) - bp) <= c._hunit / c.ppb + 2
        c._set_hpx(10 ** 13)                       # the far end is reachable
        assert c.visible_span()[1] >= length - 2
    monkeypatch.undo()
    panel.close()


def test_collapsed_reads_always_show_every_gap_as_a_blue_block(qapp, genome, tmp_path):
    """Collapsed (qian): deletions and splices of any size are light-blue blocks,
    whatever Highlight gap and the Gaps size say (those are for the other modes)."""
    import unittest.mock as um

    from PySide6.QtGui import QImage, QPainter

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    c.show_range(100, 220)
    _wait_reads(qapp, c)
    it = c._placed(t, 100, 221, shown_only=True)[0][0]
    blocks = ((100, 120, 0), (122, 150, 20), (170, 190, 30))     # a 2 bp deletion
    it._gp = None                                # drawn already: from its record
    t.settings["mode"] = gtv.MODE_COLLAPSED
    t.settings["show_gaps"] = False
    c.gap_over = 50
    got = []
    orig = gtv._fill_rects_fast

    def spy(p, x, y, w, h, colors):
        got.extend(zip(x.tolist(), w.tolist(), colors.tolist()))
        return orig(p, x, y, w, h, colors)

    img = QImage(1000, 600, QImage.Format.Format_ARGB32_Premultiplied)
    p = QPainter(img)
    with um.patch.object(type(it), "ref_blocks", blocks), \
            um.patch.object(gtv, "_prime_marks", lambda *a, **k: None), \
            um.patch.object(c, "_placed", lambda *a, **k: [(it, 0)]), \
            um.patch.object(gtv, "_fill_rects_fast", spy):
        c._paint_alignment_rows(p, t, 0, 100, 220)
    p.end()
    blue = [(round(x), round(x + w)) for x, w, col in got
            if col == gtv._INTRON_FILL.rgba()]
    x = lambda bp: round(c.x_of(bp))  # noqa: E731
    assert blue == [(x(120), x(122)), (x(150), x(170))]


def test_mismatches_set_to_not_show_are_hidden_even_at_close_zoom(qapp, genome, tmp_path):
    """Display > Mismatches 0 reads "Not show" (qian): no mismatch marks at any zoom."""
    import unittest.mock as um

    from PySide6.QtGui import QImage, QPainter

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = next(x for x in c.tracks if x.kind == gt.KIND_ALIGNMENT)
    c.show_range(100, 160)                      # close zoom: letters
    _wait_reads(qapp, c)
    seen = []

    def paint(window_bp):
        seen.clear()
        c.mismatch_window_bp = window_bp
        img = QImage(1000, 600, QImage.Format.Format_ARGB32_Premultiplied)
        p = QPainter(img)
        with um.patch.object(c, "_paint_read_details",
                             lambda _p, _t, mis, ins, *a, **k: seen.append(len(mis))):
            c._paint_alignment_rows(p, t, 0, 100, 160)
        p.end()
        return sum(seen)

    assert paint(100_000) > 0
    assert paint(0) == 0


def test_read_and_junction_colours_are_fixed_whatever_the_gene_colours(qapp, genome):
    """Display > Strand + / − colours only the genes: reads and junction arcs keep
    their fixed colours (qian 2026-11-20, as IGV)."""
    from editbrowser.backends import alignment_style as style

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    try:
        c.set_ann_style({"forward": "#aa0000", "reverse": "#0000aa"})
        assert (style.FWD, style.REV) == ("#f1dca8", "#b6cee7")
        assert dict((t, col) for col, t in style.legend(style.COLOR_STRAND)) == \
            {"forward": "#f1dca8", "reverse": "#b6cee7"}
        assert c.junction_colors()[:2] == ("#d9a21b", "#3f7fbf")
    finally:
        c.set_ann_style({})
        panel.close()


def test_a_clicked_bookmark_keeps_the_curate_list_selected_background(qapp):
    """Clicking a bookmark gives its row the light blue rounded background of the
    Curate list; it moves to the next row clicked and survives a rebuild."""
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    from editbrowser.widgets import genome_navigator as gn
    from editbrowser.widgets.genome_navigator import Bookmark

    r = gn.NavigatorRail()
    r.resize(320, 600)
    r.show()
    r.show_page("bookmarks")
    went = []
    r.goRequested.connect(lambda *a: went.append(a))
    same = dict(name="bgh01384", chrom="scaffold_6", start=3876138, end=3876139)
    r.set_bookmarks([Bookmark(**same, color=gn.BOOKMARK_COLORS[0]),
                     Bookmark(**same, color=gn.BOOKMARK_COLORS[1]),
                     Bookmark(name="b", chrom="scaffold_2", start=5, end=90)])
    qapp.processEvents()
    rows = [r.bm_box.itemAt(k).widget() for k in range(3)]
    assert not any(w.property("current") for w in rows)
    QTest.mouseClick(rows[1], Qt.MouseButton.LeftButton, pos=QPoint(20, 8))
    assert went and [bool(w.property("current")) for w in rows] == [False, True, False]
    QTest.mouseClick(rows[2], Qt.MouseButton.LeftButton, pos=QPoint(20, 8))
    assert [bool(w.property("current")) for w in rows] == [False, False, True]
    r.set_bookmarks(list(r.bookmarks))          # rebuilt rows: still the same one
    qapp.processEvents()
    rows = [r.bm_box.itemAt(k).widget() for k in range(3)]
    assert [bool(w.property("current")) for w in rows] == [False, False, True]


def test_removed_tracks_come_back_with_undo_and_remove_all_asks_first(
        qapp, genome, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")},
                                       {"path": str(genome.parent / "r.paf")}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 600)
    panel.show()
    _wait_tracks(qapp, panel, 2)
    names = [t.name for t in panel.canvas.tracks]
    # one track (Delete key / track menu): the notice offers Undo, it goes back in place
    panel.canvas.tracksRemoveRequested.emit([0])
    assert [t.name for t in panel.canvas.tracks] == names[1:]
    assert panel._undo_bar.isVisible() and "a.gff3" in panel._undo_bar._label.text()
    assert panel._track_undo_text() == "Undo remove track"
    panel._undo_bar._btn.click()
    assert [t.name for t in panel.canvas.tracks] == names
    assert not panel._undo_bar.isVisible()
    saved = gt.read_session(session)
    assert [x["name"] for x in saved["tracks"]] == names
    # Remove all asks first: Cancel keeps every track
    answer = {"text": "Cancel"}

    def press(box):
        next(b for b in box.buttons() if b.text() == answer["text"]).click()
        return 0

    monkeypatch.setattr(QMessageBox, "exec", press)
    panel._remove_all_tracks()
    assert [t.name for t in panel.canvas.tracks] == names
    answer["text"] = "Remove all"
    panel._remove_all_tracks()
    assert panel.canvas.tracks == []
    assert panel._track_undo_text() == f"Undo remove {len(names)} tracks"
    panel._undo_track_removal()
    assert [t.name for t in panel.canvas.tracks] == names
    assert panel._track_undo_text() == ""


def test_bases_coming_for_a_part_remake_only_the_read_tiles_there(qapp, genome, tmp_path):
    """A web genome's bases come part by part. Each part used to drop every tile of
    every track (the whole page baked again while scrolling); now only the read
    tiles over that part go, and a tile still being made from the old bases is
    not kept when it lands."""
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.show_range(100, 400)
    _wait_reads(qapp, c)
    c.viewport().repaint()
    qapp.processEvents()
    assert c._tile_cache
    epoch = c._tiles_epoch
    tw = float(c.TILE_PX)

    def span_of(key):
        return key[-1] * tw / key[2], (key[-1] + 1) * tw / key[2]

    keys = list(c._tile_cache)
    far = max(span_of(k)[1] for k in keys) + 10 * max(span_of(k)[1] - span_of(k)[0] for k in keys)
    c._reference_parts_changed([(int(far), int(far) + 100)])
    assert set(keys) <= set(c._tile_cache) and c._tiles_epoch == epoch   # nothing there
    a, b = span_of(keys[0])
    c._tile_bake_pending.add(keys[0][:-1] + (keys[0][-1] + 1,))
    c._reference_parts_changed([(int(a), int(b))])
    assert keys[0] not in c._tile_cache and c._tiles_epoch == epoch
    assert keys[0][:-1] + (keys[0][-1] + 1,) in c._bake_void
    from PySide6.QtGui import QImage
    img = QImage(4, 4, QImage.Format.Format_ARGB32_Premultiplied)
    c._on_tile_baked(keys[0][:-1] + (keys[0][-1] + 1,), img, epoch)
    assert keys[0][:-1] + (keys[0][-1] + 1,) not in c._tile_cache        # old bases: dropped
    _wait_reads(qapp, c)
    end = time.monotonic() + 15                     # baked in the background: on a busy
    while keys[0] not in c._tile_cache and time.monotonic() < end:   # machine it takes longer
        c.viewport().repaint()
        qapp.processEvents()
        time.sleep(0.02)
    assert keys[0] in c._tile_cache                                        # made again


def test_session_starts_on_the_saved_place_without_reading_the_first_sequence(
        qapp, tmp_path, monkeypatch):
    """Reopening a session read the first sequence (a whole chromosome from the
    FASTA, or a web genome's) and then went to the saved place on another one."""
    fa = tmp_path / "two.fa"
    fa.write_text(">chrA\n" + "ACGT" * 500 + "\n>chrB\n" + "TTGCA" * 400 + "\n")
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [], "chrB:101-300")
    built = []
    orig = cv.ContigViewPanel._browser_model

    def spy(self, entry):
        built.append(entry["id"])
        return orig(self, entry)

    monkeypatch.setattr(cv.ContigViewPanel, "_browser_model", spy)
    panel = cv.ContigViewPanel(session)
    panel.resize(900, 600)
    panel.show()
    qapp.processEvents()
    assert built == ["chrB"]
    assert panel.canvas.model.ref_id == "chrB" and panel._contig.currentData() == "chrB"
    a, b = panel.canvas.visible_span()
    assert a < 300 and b > 101
    panel.close()


def test_zoom_stays_at_the_mouse_unless_a_marked_spot_is_in_view(qapp, genome):
    """A wheel zoom keeps the base under the mouse. A marked spot in view is where
    zooms stay; one scrolled out of view no longer pulls every zoom back to it. The
    − / + buttons zoom around the middle (the mouse is on the button), not the last
    place the mouse crossed the tracks."""
    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    c.show_range(2000, 4000)
    x = c.label_w + 150.0
    assert c._zoom_anchor(x)[1] == x                       # no mark: the mouse
    c.set_region_selection(3000, 3010)                      # a mark in view wins
    bp, ax = c._zoom_anchor(x)
    assert abs(bp - 3005) < 1 and ax != x
    c.set_region_selection(9000, 9010)                      # scrolled out of view
    assert c._zoom_anchor(x)[1] == x
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtGui import QCursor, QNativeGestureEvent, QPointingDevice

    c.set_region_selection(None)
    vp = c.viewport()
    # a pinch zooms at the mouse pointer, even when its own position says otherwise
    QCursor.setPos(vp.mapToGlobal(QPoint(int(x), 300)))
    bp0 = c.bp_at(x)
    far = QPointF(c.label_w + 600, 300)
    ev = QNativeGestureEvent(Qt.NativeGestureType.ZoomNativeGesture,
                             QPointingDevice.primaryPointingDevice(), 2, far, far,
                             QPointF(vp.mapToGlobal(far.toPoint())), 0.3, QPointF(0, 0))
    qapp.sendEvent(vp, ev)
    assert abs(c.bp_at(x) - bp0) <= 1
    # the small two-finger scrolls macOS sends along with a pinch do not move the view
    from PySide6.QtGui import QWheelEvent

    def scroll(dx):
        w = QWheelEvent(QPointF(x, 300), QPointF(vp.mapToGlobal(QPoint(int(x), 300))),
                        QPoint(dx, 0), QPoint(dx * 4, 0), Qt.MouseButton.NoButton,
                        Qt.KeyboardModifier.NoModifier, Qt.ScrollPhase.ScrollUpdate, False)
        qapp.sendEvent(vp, w)

    begin = QNativeGestureEvent(Qt.NativeGestureType.BeginNativeGesture,
                                QPointingDevice.primaryPointingDevice(), 2, far, far,
                                QPointF(vp.mapToGlobal(far.toPoint())), 0.0, QPointF(0, 0))
    qapp.sendEvent(vp, begin)
    h0 = c._hpx()
    scroll(40)
    assert c._hpx() == h0
    c._pinch_until = 0.0                                   # the pinch long over
    scroll(40)
    assert c._hpx() != h0                                  # scrolling works again
    c.set_region_selection(9000, 9010)
    c._pointer_x = x                                        # mouse crossed the tracks
    QCursor.setPos(c.viewport().mapToGlobal(QPoint(-500, -500)))   # now on a button
    mid = c.label_w + c._data_w() / 2
    assert c._zoom_anchor(None)[1] == mid                   # a button: the middle


def test_gene_names_follow_the_view_on_a_plain_gff(qapp, genome):
    """A plain GFF names a gene in the middle of the part of it in view, like the
    editing track, so a long gene keeps its name while scrolling (qian 2026-12-13)."""
    from PySide6.QtGui import QColor

    gff = genome.parent / "long.gff3"
    gff.write_text("chr1\t.\tgene\t101\t9900\t.\t+\t.\tID=g1;Name=LongGeneName\n")
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(gff)}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 400)
    panel.show()
    _wait_tracks(qapp, panel, 1)
    c = panel.canvas
    t = c.tracks[0]
    top, h = c._extra_spans[0]
    base = c.palette().color(c.palette().ColorRole.Base)
    st = c.ann_style()
    y0 = int(top + st["model_h"] + 2)
    y1 = int(top + st["model_h"] + st["label_pt"] + 5)

    def name_columns():
        img = c.viewport().grab().toImage()
        dpr = img.devicePixelRatio()
        cols = []
        for x in range(c.label_w + 1, c.viewport().width() - 1):
            for y in range(y0, y1):
                if QColor(img.pixel(int(x * dpr), int(y * dpr))).lightness() \
                        < base.lightness() - 80:
                    cols.append(x)
                    break
        return cols

    for start in (300, 2500, 6000):
        c.show_range(start, start + 1500)
        for _ in range(20):
            qapp.processEvents()
        assert c._names_live(t, *c.visible_span())
        cols = name_columns()
        assert cols, f"no name in view at {start}"
        mid = (c.label_w + c.viewport().width()) / 2
        assert abs((cols[0] + cols[-1]) / 2 - mid) < 40
    # a view with very many features keeps the names in the tiles
    c.LIVE_NAMES_MAX = -1
    c._names_live_memo = {}
    assert not c._names_live(t, *c.visible_span())


def test_zooming_in_never_stretches_the_reads_far(qapp, genome, tmp_path):
    """While zooming, the reads shown are the last tiles stretched. A long zoom in
    stretched them many times over (read arrows grew long, then went back once the
    zoom stopped, qian 2026-12-13); now tiles at the new zoom are made mid-zoom, by
    workers drawing at their tile's zoom, the same as the window would."""
    import math

    from PySide6.QtGui import QImage

    from editbrowser.widgets import genome_tracks_view as gtv

    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    t = c.tracks[0]
    c.show_range(0, 1500)
    _wait_reads(qapp, c)
    vp = c.viewport()
    mid = (c.label_w + vp.width()) / 2
    worst = 1.0
    made = {}
    for _ in range(12):
        c.zoom(1.15, mid)
        vp.repaint()
        assert c._zoom_live
        end = time.time() + 0.05
        while time.time() < end:
            qapp.processEvents()
        levels = {k[2] for k in c._tile_cache if k[0] == id(t)}
        near = min(levels, key=lambda v: abs(math.log(v / c.ppb)))
        worst = max(worst, c.ppb / near)
        made[c.ppb] = c._hpx()
    assert worst < 1.4
    assert not gtv.PPB_PINS
    # a tile made mid-zoom is the tile the window draws at that zoom
    key = next(k for k in c._tile_cache if k[0] == id(t) and k[2] in made
               and k[2] != c.ppb)
    c._end_zoom_preview()
    pm = c._tile_cache[key]
    c.ppb = key[2]
    c.horizontalScrollBar().setValue(int(made[key[2]] / getattr(c, "_hunit", 1)))
    tw = c.TILE_PX
    k = key[-1]
    x = c.label_w + k * tw - c._hpx()
    ref = c._bake_tile_pixmap(t, max(0, int(k * tw / c.ppb) - 1),
                              int((k + 1) * tw / c.ppb) + 2, x, 0,
                              int(pm.height() / pm.devicePixelRatio()), tw,
                              pm.devicePixelRatio(), 1.0, vp.font(), None)
    fmt = QImage.Format.Format_RGBA8888
    assert pm.toImage().convertToFormat(fmt) == ref.toImage().convertToFormat(fmt)


def test_a_transcript_name_is_not_red_only_because_the_view_is_small(qapp, tmp_path,
                                                                      monkeypatch):
    """The name's checks used the reads of the view's own stretch: zoomed in on one
    exon, the reads splicing the intron farther away were not counted and the name
    went red with an ✕ ("no read support"), then white again zoomed out (qian
    2026-12-13). The name now judges the whole transcript, as the Curate card does."""
    from PySide6.QtGui import QPainter

    from tests.test_gene_editor import _add_reads, _track
    from tests.test_gene_editor import browser as _browser_fixture

    panel = _browser_fixture.__wrapped__(qapp, tmp_path)
    browser = next(panel)
    c = browser.canvas
    t = _track(browser)
    browser.genes.run(lambda: t.doc.predict_cds("t1", c._reference_bases()), t)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    rows += [f"r{k}\t0\tchr1\t1151\t60\t50M200N50M\t*\t0\t0\t{'C' * 100}\t*"
             for k in range(6)]
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.set_ann_style({"label": "below"})
    pens = []
    orig = QPainter.drawText

    def spy(self, *a):
        if len(a) >= 3 and isinstance(a[-1], str) and a[-1].endswith("t1"):
            pens.append(self.pen().color().name())
        return orig(self, *a)

    monkeypatch.setattr(QPainter, "drawText", spy)
    for s, e in ((900, 1700), (1550, 1600)):
        c.show_range(s, e)
        for _ in range(5):
            qapp.processEvents()
        assert c.read_introns(*c.visible_span()) is not None
        pens.clear()
        c.viewport().repaint()
        assert pens and "#d7191c" not in pens, (s, e, pens)
    c.set_ann_style({})
    try:
        next(panel)
    except StopIteration:
        pass


def test_a_selected_transcripts_frame_stays_off_its_name(qapp, tmp_path, monkeypatch):
    """The dashed frame round a selected transcript (2 px below the model) ran over
    the tops of the letters of its name; the name now starts below it."""
    from PySide6.QtCore import QRectF, Qt
    from PySide6.QtGui import QPainter

    from tests.test_gene_editor import _track
    from tests.test_gene_editor import browser as _browser_fixture

    gen = _browser_fixture.__wrapped__(qapp, tmp_path)
    browser = next(gen)
    c = browser.canvas
    t = _track(browser)
    c.set_ann_style({"label": "below"})
    c.show_range(900, 1700)
    t.selected = ["t1"]
    frames, names = [], []
    orig_rect, orig_text = QPainter.drawRect, QPainter.drawText

    def spy_rect(self, *a):
        if self.pen().style() == Qt.PenStyle.DashLine and a and isinstance(a[0], QRectF):
            frames.append(a[0])
        return orig_rect(self, *a)

    def spy_text(self, *a):
        if len(a) >= 3 and isinstance(a[0], QRectF) and str(a[-1]).endswith("t1"):
            names.append(a[0])
        return orig_text(self, *a)

    monkeypatch.setattr(QPainter, "drawRect", spy_rect)
    monkeypatch.setattr(QPainter, "drawText", spy_text)
    c.viewport().repaint()
    assert frames and names
    frame = max(frames, key=lambda r: r.width())
    name = min((r for r in names if frame.left() <= r.center().x() <= frame.right()
                and r.top() > frame.top()), key=lambda r: r.top())
    # the frame's pen is 1.5 px wide, centred on its edge
    assert name.top() >= frame.bottom() + 0.75
    c.set_ann_style({})
    try:
        next(gen)
    except StopIteration:
        pass


def test_a_selected_exons_frame_follows_its_utr_and_cds(qapp, tmp_path):
    """The selected exon's frame was a full-height box, so its UTR looked like CDS
    and the ORF's start and end were hard to see (dark mode, qian 2026-12-13); it
    now steps down to the thin UTR height."""
    from PySide6.QtCore import QPointF

    from tests.test_gene_editor import _track
    from tests.test_gene_editor import browser as _browser_fixture

    gen = _browser_fixture.__wrapped__(qapp, tmp_path)
    browser = next(gen)
    c = browser.canvas
    t = _track(browser)
    browser.genes.run(lambda: t.doc.predict_cds("t1", c._reference_bases()), t)
    c.show_range(950, 1650)
    it = next(it for it, _r in t.fetch("chr1", 950, 1650) if it.info.get("_tid") == "t1")
    s, e, _q = it.blocks[0]
    cds0 = min(a for a, _b in it.thick)
    assert s < cds0 < e                               # the exon has a 5' UTR
    body_h = c.ann_style()["model_h"]
    path = c._exon_outline(it, s, e, 0.0, body_h)
    near_top = 1.5
    assert not path.contains(QPointF(c.x_of((s + cds0) / 2), near_top))   # UTR: thin
    assert path.contains(QPointF(c.x_of((cds0 + e) / 2), near_top))       # CDS: full
    assert path.contains(QPointF(c.x_of((s + cds0) / 2), 1 + body_h / 2))
    try:
        next(gen)
    except StopIteration:
        pass


def test_wheel_on_linux_and_windows_scrolls_and_ctrl_zooms(qapp, genome, tmp_path,
                                                           monkeypatch):
    """Linux / Windows (a remote trackpad arrives as plain wheel steps): the wheel
    scrolls up and down, Shift + wheel and a sideways wheel move along the sequence,
    Ctrl + wheel zooms; the zoom slider does not take the arrow keys."""
    import sys

    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtWidgets import QSlider

    monkeypatch.setattr(sys, "platform", "linux")
    _session, panel = _open_bam(qapp, genome, _snp_bam(tmp_path))
    c = panel.canvas
    c.resize(800, 300)
    qapp.processEvents()
    c.show_range(4000, 5000)      # room on both sides (2000-6000 hit the end under load)
    qapp.processEvents()
    x = c.label_w + 200.0

    def wheel(angle, mod=Qt.KeyboardModifier.NoModifier):
        c.wheelEvent(QWheelEvent(QPointF(x, 100), QPointF(x, 100), QPoint(0, 0), angle,
                                 Qt.MouseButton.NoButton, mod,
                                 Qt.ScrollPhase.NoScrollPhase, False))
        qapp.processEvents()

    ppb, h = c.ppb, c.horizontalScrollBar().value()
    wheel(QPoint(0, -120))
    assert c.ppb == ppb and c.horizontalScrollBar().value() == h     # no zoom, no pan
    v = c.verticalScrollBar()                       # one notch: a big step (qian 2026-12-16)
    v.setRange(0, 20000)
    v.setValue(0)
    wheel(QPoint(0, -120))
    from editbrowser.widgets.contig_view import WHEEL_NOTCH_VIEW

    assert v.value() >= int((c.viewport().height() - c.header_h()) * WHEEL_NOTCH_VIEW) - 1
    wheel(QPoint(0, 120))
    assert v.value() == 0
    wheel(QPoint(-120, 0))
    assert c.ppb == ppb and c.horizontalScrollBar().value() > h      # sideways: right
    h = c.horizontalScrollBar().value()
    wheel(QPoint(0, 120), Qt.KeyboardModifier.ShiftModifier)
    assert c.ppb == ppb and c.horizontalScrollBar().value() < h      # Shift: left
    wheel(QPoint(0, 120), Qt.KeyboardModifier.ControlModifier)
    assert c.ppb > ppb * 1.2                                         # Ctrl: zoom in
    for sl in panel.findChildren(QSlider):
        if sl.objectName() == "annotationZoomSlider":
            assert sl.focusPolicy() != Qt.FocusPolicy.StrongFocus
    panel.close()


def test_position_line_goes_when_the_pointer_leaves_without_a_leave(qapp, genome, monkeypatch):
    """The blue position line and its ruler tag go once the pointer is out of the
    view: on a Leave sent to the viewport only (the GPU view's own window does
    that), and even when no Leave comes at all (qian 2026-12-16: line stuck after
    moving up over the toolbar)."""
    import time

    from PySide6.QtCore import QEvent
    from PySide6.QtWidgets import QApplication

    _session, panel = _browser(qapp, genome)
    c = panel.canvas
    panel.resize(1000, 500)
    panel.show()
    qapp.processEvents()
    c.show_range(0, 400)
    qapp.processEvents()
    x = float(c.label_w + 150)
    inside = [True]
    monkeypatch.setattr(c, "_pointer_in_view", lambda: inside[0])

    def wait(s):
        end = time.monotonic() + s
        while time.monotonic() < end:
            qapp.processEvents()
            time.sleep(0.01)

    c.set_ruler_hover(x)
    wait(0.4)
    assert c._ruler_hover == x               # pointer still over the view: it stays
    inside[0] = False
    wait(0.4)
    assert c._ruler_hover is None            # no Leave came: it goes anyway
    assert not c._hover_watch.isActive()
    inside[0] = True
    c.set_ruler_hover(x)
    inside[0] = False
    QApplication.sendEvent(c.viewport(), QEvent(QEvent.Type.Leave))
    assert c._ruler_hover is None            # a Leave on the viewport alone
