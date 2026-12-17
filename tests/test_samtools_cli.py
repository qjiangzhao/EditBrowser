"""samtools / pysam: convert, sort, index, and auto-prep on open_track."""

from __future__ import annotations

from pathlib import Path

import pytest

from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import samtools_cli as st


def _sam_text(*, so: str = "coordinate") -> str:
    return (f"@HD\tVN:1.6\tSO:{so}\n@SQ\tSN:c1\tLN:200\n"
            "r1\t0\tc1\t11\t60\t5M2D5M1I4M\t*\t0\t0\tACGTAACGTATTTTT\t*\tNM:i:4\n"
            "r2\t16\tc1\t41\t30\t3S10M\t*\t0\t0\tNNNACGTACGTAC\t*\n"
            "r3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n")


def _unsorted_sam_text() -> str:
    # reverse read order so SO:unsorted is honest
    return ("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:200\n"
            "r2\t16\tc1\t41\t30\t3S10M\t*\t0\t0\tNNNACGTACGTAC\t*\n"
            "r1\t0\tc1\t11\t60\t5M2D5M1I4M\t*\t0\t0\tACGTAACGTATTTTT\t*\tNM:i:4\n")


@pytest.fixture(autouse=True)
def _need_backend():
    if not (gt.pysam_available() or st.windows_samtools()):
        pytest.skip("pysam or bundled Windows samtools required")


def test_backend_name():
    name = st.backend_name()
    assert name in ("pysam", "samtools (bundled)")


def test_convert_sort_index(tmp_path):
    sam = tmp_path / "reads.sam"
    sam.write_text(_unsorted_sam_text())
    bam = st.convert_to_bam(sam)
    assert bam.is_file() and bam.suffix == ".bam"
    assert st.needs_index_prep(bam)
    sorted_bam = st.sort_bam(bam)
    assert sorted_bam.is_file()
    assert sorted_bam.name.endswith(".sorted.bam")
    st.index_bam(sorted_bam)
    assert gt.bam_index_path(sorted_bam) is not None
    assert not st.needs_index_prep(sorted_bam)


def test_ensure_indexed_from_sam(tmp_path):
    sam = tmp_path / "a.sam"
    sam.write_text(_unsorted_sam_text())
    steps = []
    out = st.ensure_indexed_bam(sam, progress=steps.append)
    assert out.suffix.lower() == ".bam"
    assert gt.bam_index_path(out) is not None
    assert not st.needs_index_prep(out)
    assert any("Convert" in s for s in steps)
    assert any("sorted BAM" in s for s in steps)        # converted and sorted in one go
    assert any("Index" in s for s in steps)


def test_unsorted_sam_is_sorted_before_index(tmp_path):
    """Header SO≠coordinate → convert, sort to *.sorted.bam, then index."""
    sam = tmp_path / "a.sam"
    sam.write_text(_unsorted_sam_text())
    assert not st._header_sorted_coordinate(st.convert_to_bam(sam))
    out = st.ensure_indexed_bam(sam)
    assert out.name.endswith(".sorted.bam")
    assert st._header_sorted_coordinate(out)
    assert gt.bam_index_path(out) is not None


def test_ensure_indexes_sorted_bam_in_place(tmp_path):
    sam = tmp_path / "a.sam"
    sam.write_text(_sam_text(so="coordinate"))
    bam = st.convert_to_bam(sam)
    # coordinate-sorted SAM → BAM keeps SO:coordinate; index in place
    assert gt.bam_index_path(bam) is None
    out = st.ensure_indexed_bam(bam)
    assert out == bam
    assert gt.bam_index_path(bam) is not None


def test_ensure_sorts_unsorted_bam(tmp_path):
    sam = tmp_path / "a.sam"
    sam.write_text(_unsorted_sam_text())
    bam = st.convert_to_bam(sam)
    out = st.ensure_indexed_bam(bam)
    assert out.name.endswith(".sorted.bam")
    assert gt.bam_index_path(out) is not None
    assert out != bam


def test_open_track_requires_index_for_bam(tmp_path):
    """Indexing is a UI step now — open_track does not silently sort/index."""
    sam = tmp_path / "a.sam"
    sam.write_text(_unsorted_sam_text())
    bam = st.convert_to_bam(sam)
    if not gt.pysam_available():
        pytest.skip("no pysam (Windows): a BAM with no index is read whole, by design")
    with pytest.raises(gt.TrackError, match="no index"):
        gt.open_track(bam)


def test_a_sam_opens_as_its_bam_through_rust(tmp_path):
    """SAM text has no index: it is converted once to a sorted, indexed BAM and read
    by the Rust reader; the next open reuses that BAM."""
    sam = tmp_path / "a.sam"
    sam.write_text(_unsorted_sam_text())
    assert st.needs_index_prep(sam)
    t = gt.open_track(sam)
    assert isinstance(t, gt.IndexedBamTrack) and t._rs_bam() is not None
    assert t.path == tmp_path / "a.sorted.bam"
    assert [i.name for i, _r in t.fetch("c1", 0, 200)] == ["r1", "r2"]
    assert not st.needs_index_prep(sam)
    made = t.path.stat().st_mtime_ns
    assert gt.open_track(sam).path == t.path and t.path.stat().st_mtime_ns == made


def test_open_track_after_ensure_indexed(tmp_path):
    sam = tmp_path / "a.sam"
    sam.write_text(_unsorted_sam_text())
    bam = st.ensure_indexed_bam(sam)
    t = gt.open_track(bam)
    assert isinstance(t, gt.IndexedBamTrack)
    assert [i.name for i, _r in t.fetch("c1", 0, 200)] == ["r1", "r2"]


def test_tools_menu_has_samtools(qapp, tmp_path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">c1\n" + ("A" * 200) + "\n")
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    win = GenomeBrowserWindow(tmp_path / "ref.fa_browser.ebsession", fasta)
    try:
        titles = [a.text().replace("&", "") for a in win.menuBar().actions()]
        assert titles.index("Tools") == titles.index("Help") - 1   # last before Help
        assert win.samtools_menu is not None
        assert [a.text() for a in win.samtools_menu.actions()] == [
            "Index…", "Sort…", "Convert to BAM…"]
    finally:
        win.close()


def test_load_tracks_asks_then_indexes_without_a_coverage_prompt(
        qapp, tmp_path, monkeypatch):
    """Add BAM without index → confirm → progress → track; no coverage question
    ("Show coverage" builds the bigWig when it is wanted)."""
    import time

    from PySide6.QtWidgets import QMessageBox

    from editbrowser.widgets import contig_view as cv

    fa = tmp_path / "g.fa"
    fa.write_text(">c1\n" + ("A" * 200) + "\n")
    sam = tmp_path / "reads.sam"
    sam.write_text(_unsorted_sam_text())
    bam = st.convert_to_bam(sam)
    session = tmp_path / "s.rvgb"
    gt.write_session(session, fa, [])
    panel = cv.ContigViewPanel(session)
    panel.resize(800, 400)
    panel.show()
    qapp.processEvents()

    asks = []
    monkeypatch.setattr(panel, "_ask_index_alignments",
                        lambda paths: asks.append([p.name for p in paths]) or True)
    monkeypatch.setattr(QMessageBox, "exec", lambda self: pytest.fail(
        f"asked: {self.text()}"))

    panel._load_tracks([bam], remember=True)
    t0 = time.time()
    while time.time() - t0 < 15:
        qapp.processEvents()
        if panel.canvas.tracks:
            break
        time.sleep(0.05)
    assert asks and asks[0] == [bam.name]
    assert len(panel.canvas.tracks) == 1
    assert isinstance(panel.canvas.tracks[0], gt.IndexedBamTrack)
    assert gt.bam_index_path(panel.canvas.tracks[0].path) is not None
    t0 = time.time()
    while time.time() - t0 < 1:
        qapp.processEvents()
        time.sleep(0.05)
    assert not hasattr(panel, "_offer_coverage_build")
    panel.close()


def test_load_tracks_cancel_index_skips_bam(qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from editbrowser.widgets import contig_view as cv

    fa = tmp_path / "g.fa"
    fa.write_text(">c1\n" + ("A" * 200) + "\n")
    sam = tmp_path / "reads.sam"
    sam.write_text(_sam_text())
    bam = st.convert_to_bam(sam)
    session = tmp_path / "s.rvgb"
    gt.write_session(session, fa, [])
    panel = cv.ContigViewPanel(session)
    panel.show()
    qapp.processEvents()
    monkeypatch.setattr(panel, "_ask_index_alignments", lambda _p: False)
    infos = []
    monkeypatch.setattr(QMessageBox, "information",
                        lambda *a, **k: infos.append(a[1] if len(a) > 1 else a))
    panel._load_tracks([bam], remember=True)
    qapp.processEvents()
    assert panel.canvas.tracks == []
    assert infos
    panel.close()


def test_an_existing_bam_in_the_folder_is_opened_instead(tmp_path):
    """A SAM with a BAM of the same name beside it: that BAM opens (indexed first
    when it has no index), nothing is converted."""
    sam = tmp_path / "a.sam"
    sam.write_text(_unsorted_sam_text())
    bam = st.ensure_indexed_bam(st.convert_to_bam(sam))      # a.bam -> a.sorted.bam
    for f in (bam, *tmp_path.glob("a.sorted.bam.*")):
        f.replace(tmp_path / f.name.replace("a.sorted.bam", "a.bam"))   # Windows: over a.bam
    (tmp_path / "a.bam.bai").unlink()                      # no index yet
    assert st.converted_bam(sam) == tmp_path / "a.bam"
    assert st.needs_index_prep(sam)                        # only indexing
    got = st.ensure_indexed_bam(sam)
    assert got == tmp_path / "a.bam" and gt.bam_index_path(got) is not None
    assert not (tmp_path / "a.sorted.bam").exists()
    assert not st.needs_index_prep(sam)
    assert gt.open_track(sam).path == got


def test_a_cram_is_converted_to_bam_and_read_by_rust(tmp_path):
    import random

    pysam = pytest.importorskip("pysam")
    ref = "".join(random.Random(1).choice("ACGT") for _ in range(5000))
    fa = tmp_path / "g.fa"
    fa.write_text(">c1\n" + ref + "\n")
    pysam.faidx(str(fa))
    rows = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:c1\tLN:5000"]
    rows += [f"r{i}\t0\tc1\t{p + 1}\t60\t50M\t*\t0\t0\t{ref[p:p + 50]}\t*"
             for i, p in enumerate((100, 300, 2000))]
    sam = tmp_path / "x.sam"
    sam.write_text("\n".join(rows) + "\n")
    cram = tmp_path / "a.cram"
    pysam.view("-C", "-T", str(fa), "-o", str(cram), str(sam), catch_stdout=False)
    sam.unlink()
    assert st.needs_conversion(cram) and st.needs_index_prep(cram)
    t = gt.open_track(cram, reference_fasta=fa)
    assert t.path == tmp_path / "a.sorted.bam" and t._rs_bam() is not None
    assert [i.name for i, _r in t.fetch("c1", 0, 5000)] == ["r0", "r1", "r2"]
    assert not st.needs_index_prep(cram)
