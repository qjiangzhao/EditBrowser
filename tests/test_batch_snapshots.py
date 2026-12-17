"""File › Batch snapshots…: a picture of each region of a list (qian 2026-12-14)."""

from __future__ import annotations

import pytest

from editbrowser.backends import genome_tracks as gt
from editbrowser.widgets import batch_snapshots as bs


def _wait(qapp, cond, ms: int = 8000) -> bool:
    from PySide6.QtCore import QElapsedTimer

    t = QElapsedTimer()
    t.start()
    while not cond() and t.elapsed() < ms:
        qapp.processEvents()
    return cond()


# ------------------------------------------------------------------ the list


def test_lines_are_positions_bed_lines_or_names():
    chroms = {"chr1": 10_000, "chr2": 5_000}

    def find(text):
        return ("chr2", 99, 900, "GeneA") if text.lower() == "genea" else None

    text = ("# a comment\n"
            "chr1:1,001-2,000\n"
            "chr1:3001-4000  my variant\n"
            "chr2\t100\t200\tpeak1\t0\t+\n"
            "chr1 500 600\n"
            "GeneA\n"
            "1000-1100\n"
            "chr1:9,500-20,000\n"
            "chrX:1-100\n"
            "nothing here\n")
    regions, skipped = bs.parse_regions(text, chroms, find, default_chrom="chr2")
    got = [(r.name, r.chrom, r.start, r.end) for r in regions]
    assert got == [("", "chr1", 1000, 2000), ("my variant", "chr1", 3000, 4000),
                   ("peak1", "chr2", 100, 200), ("", "chr1", 500, 600),
                   ("GeneA", "chr2", 99, 900), ("", "chr2", 999, 1100),
                   ("", "chr1", 9499, 10_000)]
    assert len(skipped) == 2 and "chrX" in skipped[0] and "nothing here" in skipped[1]


def test_sequence_names_match_as_in_the_browser():
    regions, skipped = bs.parse_regions("1:100-200\n", {"chr1": 1000})
    assert not skipped and regions[0].chrom == "chr1"


def test_room_around_and_file_names():
    r = bs.Region("GeneA", "chr1", 1000, 2000)
    assert bs.padded(r, ("pct", 10)) == (900, 2100)
    assert bs.padded(r, ("bp", 5000), length=4000) == (0, 4000)
    assert bs.padded(r, ("bp", 0)) == (1000, 2000)
    stems = bs.file_stems([r, bs.Region("", "chr1", 0, 50), bs.Region("a/b c", "x", 0, 1)])
    assert stems == ["001_GeneA", "002_chr1_1-50", "003_a_b_c"]
    assert bs.padded(r, ("pct", 10)) == (900, 2100)


def test_the_page_steps_through_the_pictures(tmp_path):
    shots = [("001_GeneA.png", bs.Region("GeneA", "chr1", 0, 100), ""),
             ("002_x.pdf", bs.Region("", "chr2", 5, 6), "saved before all reads were in")]
    page = bs.write_index(tmp_path, shots, "Snapshots of g.fa").read_text()
    for part in ('id="prev"', 'id="next"', 'id="count"', 'id="list"', 'id="find"',
                 'id="all"', "ArrowRight", "ArrowLeft", "of ${SHOTS.length}",
                 '"file": "002_x.pdf"', '"where": "chr2:6"', "before all reads",
                 "<title>Snapshots of g.fa</title>"):
        assert part in page, part
    assert "\u00b7" not in page and "&middot;" not in page


def test_one_position_gets_room_and_its_own_name():
    one = bs.Region("bgh01384", "scaffold_6", 3876138, 3876139)
    assert one.locus() == "scaffold_6:3876139"
    a, b = bs.padded(one, ("pct", 10))
    assert b - a >= bs.MIN_VIEW and a <= 3876138 < b
    assert bs.padded(one, ("bp", 0)) == (3876138, 3876139)
    assert bs.file_stems([bs.Region("", "scaffold_6", 9, 10)]) == ["001_scaffold_6_10"]


def test_only_an_empty_folder(tmp_path):
    assert bs.folder_problem(tmp_path / "new") == ""
    (tmp_path / "e").mkdir()
    (tmp_path / "e" / ".DS_Store").write_text("")
    assert bs.folder_problem(tmp_path / "e") == ""
    (tmp_path / "e" / "a.png").write_text("x")
    assert "not empty" in bs.folder_problem(tmp_path / "e")
    # opening again after a run: a new dated folder beside the last one
    fresh = bs.fresh_folder(str(tmp_path / "e"))
    assert fresh.parent == tmp_path and fresh.name.startswith("snapshots_")
    assert not fresh.exists()
    assert bs.fresh_folder(str(tmp_path / "new")) == tmp_path / "new"


# ------------------------------------------------------------------ the window


def _bam(tmp_path):
    pysam = pytest.importorskip("pysam")
    seq = "ACGT" * 3000
    lines = ["@SQ\tSN:chr1\tLN:12000"]
    for i in range(60):
        p = 100 + i * 150
        lines.append(f"r{i}\t0\tchr1\t{p + 1}\t60\t80M\t*\t0\t0\t{seq[p:p + 80]}\t*")
    sam = tmp_path / "s.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "s.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    return bam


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
    bam = _bam(tmp_path)
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}},
                                   {"path": str(bam), "name": "s.bam", "settings": {}}])
    w = GenomeBrowserWindow(session, fa)
    w.resize(1200, 800)
    w.open_session()
    assert _wait(qapp, lambda: w.panel.canvas.model is not None
                 and len(w.panel.canvas.tracks) >= 2)
    yield w
    snap = getattr(w, "_batch_snapshots", None)
    if snap is not None:
        snap.close()
    w.close()


def test_file_and_bookmarks_menus_open_the_window(qapp, win):
    from editbrowser.widgets.genome_navigator import Bookmark

    win.file_menu.aboutToShow.emit()
    texts = [a.text() for a in win.file_menu.actions()]
    assert texts.index("Batch snapshots…") == texts.index("Export image…") + 1
    win.panel._bookmarks.append(Bookmark("BM1", "chr1", 2000, 2500))
    win.bookmarks_menu.aboutToShow.emit()
    act = next(a for a in win.bookmarks_menu.actions()
               if a.text() == "Export bookmarks to pictures…")
    assert act.isEnabled()
    act.trigger()
    w = win._batch_snapshots
    assert w.isVisible() and w.box.toPlainText() == "chr1:2001-2500  BM1"
    act.trigger()                       # not listed twice
    assert w.box.toPlainText() == "chr1:2001-2500  BM1"
    assert "1 region" in w.count.text()


def test_start_saves_a_picture_of_each_region(qapp, win, tmp_path, monkeypatch):
    out = tmp_path / "shots"
    w = bs.open_batch_snapshots(win)
    w.folder = out
    w.box.setPlainText("chr1:1001-1600  first\nGeneA\nchr1:5,000-5,400\nchrZ:1-10\n")
    w.update_count()
    assert "3 regions" in w.count.text() and "1 line not understood" in w.count.text()
    c = win.panel.canvas
    c.show_range(8000, 9000)
    before = c.visible_span()
    seen = []
    real = bs.view_ready

    def ready(canvas):
        ok = real(canvas)
        seen.append(ok)
        return ok

    monkeypatch.setattr(bs, "view_ready", ready)
    w.start()                           # the question about the bad line: Yes (conftest)
    assert w.run is not None and w.close_btn.text() == "Stop"
    assert _wait(qapp, lambda: w.run is None, 30000)
    names = sorted(p.name for p in out.iterdir())
    assert names == ["001_first.png", "002_GeneA.png", "003_chr1_5000-5400.png",
                     "index.html"]
    assert all((out / n).stat().st_size > 1000 for n in names if n.endswith(".png"))
    assert "Saved 3 pictures" in w.status.text() and w.show_btn.isVisible()
    # no red "not empty" note for the folder just filled (qian 2026-12-14): the
    # next run gets a new folder beside it; Show in folder opens this one
    assert w.folder_note.isHidden() and w.start_btn.isEnabled()
    assert w.folder != out and w.folder.parent == out.parent and not w.folder.exists()
    opened = []
    import editbrowser.widgets.busco_run as br
    monkeypatch.setattr(br, "reveal", opened.append)
    w.reveal()
    assert opened == [out / "index.html"]
    assert seen and seen[-1] is True
    assert c.visible_span() == pytest.approx(before, abs=2)     # back where it was
    from PySide6.QtGui import QImage

    img = QImage(str(out / "001_first.png"))
    assert img.width() == 2 * c.viewport().width()


def test_stop_keeps_what_was_saved(qapp, win, tmp_path):
    out = tmp_path / "shots"
    w = bs.open_batch_snapshots(win)
    w.folder = out
    w.box.setPlainText("\n".join(f"chr1:{1 + i * 500}-{400 + i * 500}" for i in range(10)))
    w.start()
    assert _wait(qapp, lambda: out.exists() and any(out.iterdir()), 15000)
    w.close_or_stop()
    assert w.run is None and "Stopped." in w.status.text()
    n = len(list(out.iterdir()))
    assert 1 <= n < 10 and (out / "index.html").exists()   # the page of those saved


def test_reads_are_in_before_the_picture(qapp, win, tmp_path):
    """The picture waits for the reads of the place (a deep BAM takes a while)."""
    c = win.panel.canvas
    bam = next(t for t in c.tracks if t.kind == gt.KIND_ALIGNMENT)
    c.show_range(3000, 3500)
    assert _wait(qapp, lambda: bs.view_ready(c), 10000)
    assert bam.loaded_near(c.model.ref_id, 3000, 3500)


def test_jumps_are_not_stops_for_back(qapp, win, tmp_path):
    c = win.panel.canvas
    c.show_range(8000, 9000)
    qapp.processEvents()
    hist = list(c.__dict__.get("_view_history", []))
    nav = win.panel._nav_history
    stops = (nav.can_back(), nav.can_forward(), len(win.panel._recent))
    w = bs.open_batch_snapshots(win)
    w.folder = tmp_path / "shots"
    w.box.setPlainText("chr1:1001-1600\nchr1:3001-3600\n")
    w.start()
    assert _wait(qapp, lambda: w.run is None, 20000)
    assert list(c.__dict__.get("_view_history", [])) == hist
    assert (nav.can_back(), nav.can_forward(), len(win.panel._recent)) == stops
    assert not c._restoring_view and not win.panel._nav_applying


def test_a_closed_tab_ends_the_run(qapp, win, tmp_path):
    w = bs.open_batch_snapshots(win)
    w.folder = tmp_path / "shots"
    w.box.setPlainText("\n".join(f"chr1:{1 + i * 500}-{400 + i * 500}" for i in range(10)))
    w.start()
    run = w.run
    run._step = lambda: (_ for _ in ()).throw(RuntimeError("deleted"))
    assert _wait(qapp, lambda: w.run is None, 5000)
    assert "Stopped." in w.status.text()


def test_a_folder_with_files_is_refused(qapp, win, tmp_path, monkeypatch):
    out = tmp_path / "busy"
    out.mkdir()
    (out / "old.png").write_text("x")
    w = bs.open_batch_snapshots(win)
    w.folder = out
    w._show_folder()
    assert not w.folder_note.isHidden() and "not empty" in w.folder_note.text()
    assert not w.start_btn.isEnabled()
    w.box.setPlainText("chr1:1001-1600\n")
    w.start()
    assert w.run is None and sorted(p.name for p in out.iterdir()) == ["old.png"]
    monkeypatch.setattr(bs.dialogs, "ask_text", lambda *a, **k: ("run2", True))
    w.new_folder()
    assert w.folder == out / "run2" and w.folder.is_dir()
    assert w.folder_note.isHidden() and w.start_btn.isEnabled()


def test_lines_are_added_once(qapp, win):
    from editbrowser.widgets.genome_navigator import Bookmark

    for _ in range(3):
        win.panel._bookmarks.append(Bookmark("bgh01384", "chr1", 2000, 2001))
    w = bs.open_batch_snapshots(win)
    w.box.clear()
    w.add_bookmarks()
    assert w.box.toPlainText() == "chr1:2001  bgh01384"
    # 3 bookmarks, 1 line: the count line says why (qian 2026-12-14)
    assert w.count.text() == "1 region (2 bookmarks at the same place left out)"
    w.box.clear()
    w.update_count()
    assert w.count.text() == "No regions yet."


def test_bookmarks_by_group(qapp, win):
    """qian 2026-12-14: pick which group of bookmarks to export."""
    from editbrowser.widgets.genome_navigator import Bookmark

    p = win.panel
    p._bookmarks[:] = [Bookmark("a1", "chr1", 100, 200, group="genes"),
                       Bookmark("a2", "chr1", 300, 400, group="genes"),
                       Bookmark("v1", "chr1", 500, 501, group="variants"),
                       Bookmark("loose", "chr1", 700, 800)]
    w = bs.open_batch_snapshots(win)
    w.box.clear()
    w.refresh_sources()
    assert w.bm_btn.text() == "Bookmarks (4) ▾"
    menu = w.group_menu(p)
    texts = [a.text() for a in menu.actions() if a.text()]
    assert texts[0] == "All groups (4)" and "genes (2)" in texts
    assert "variants (1)" in texts and "No group (1)" in texts
    next(a for a in menu.actions() if a.text() == "variants (1)").trigger()
    assert w.box.toPlainText() == "chr1:501  v1"
    next(a for a in menu.actions() if a.text() == "No group (1)").trigger()
    assert w.box.toPlainText().splitlines() == ["chr1:501  v1", "chr1:701-800  loose"]
    w.box.clear()
    w.add_bookmarks(None)                      # All groups
    assert len(w.box.toPlainText().splitlines()) == 4


def test_folder_buttons_keep_their_text(qapp, win, tmp_path):
    """qian 2026-12-14: Change and New folder were cut by a long folder path."""
    from PySide6.QtWidgets import QPushButton

    w = bs.open_batch_snapshots(win)
    w.folder = tmp_path / ("a_very_long_folder_name_" * 6) / "snapshots_2026-12-14_1105"
    w._show_folder()
    w.resize(w.minimumSizeHint().width(), w.height())
    for _ in range(5):
        qapp.processEvents()
    for b in w.findChildren(QPushButton):
        if b.isVisible():
            assert b.width() >= b.sizeHint().width(), b.text()
    lbl = w.folder_lbl
    assert lbl.full_text() == bs._short(w.folder) and "…" in lbl.text()
    assert lbl.toolTip() == str(w.folder)


def test_export_bookmarks_fills_the_shown_group_without_a_menu(qapp, win):
    """qian 2026-12-14: no group menu dropping open by itself."""
    from editbrowser.widgets.genome_navigator import Bookmark

    p = win.panel
    p._bookmarks[:] = [Bookmark("a1", "chr1", 100, 200, group="genes"),
                       Bookmark("v1", "chr1", 500, 501, group="variants")]
    if hasattr(p, "show_bookmark_group"):
        p.show_bookmark_group("variants")
    w = bs.snapshot_bookmarks(win)
    for _ in range(5):
        qapp.processEvents()
    assert w.box.toPlainText() == "chr1:501  v1"
    assert getattr(w, "_group_menu", None) is None
