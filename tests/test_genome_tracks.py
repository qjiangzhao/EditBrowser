"""Genome browser tracks: parsers, interval index, coverage, BAM readers."""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pytest

from editbrowser.backends import genome_tracks as gt


def _item(s, e, **kw):
    return gt.TrackItem(s, e, **kw)


def test_chrom_index_query_and_rows():
    ix = gt.ChromIndex([_item(0, 100), _item(50, 60), _item(200, 300), _item(10, 500)])
    assert sorted(ix.items[i].start for i in ix.query(150, 210)) == [10, 200]
    assert ix.query(600, 700) == []
    assert sorted(ix.items[i].start for i in ix.query(55, 56)) == [0, 10, 50]
    rows, n = ix.lanes()
    assert n == 3
    # overlapping items never share a row
    for a in range(len(ix.items)):
        for b in range(a + 1, len(ix.items)):
            if rows[a] == rows[b]:
                assert ix.items[a].end + 2 <= ix.items[b].start or \
                    ix.items[b].end + 2 <= ix.items[a].start


def test_coverage_bins_exact():
    starts = np.array([0, 10, 60], dtype=np.int64)
    ends = np.array([100, 20, 70], dtype=np.int64)
    cov = gt.coverage_bins(starts, ends, 10, length=100)
    assert cov.tolist() == [1, 2, 1, 1, 1, 1, 2, 1, 1, 1]
    cov64 = gt.coverage_bins(np.array([5]), np.array([200]), 64)
    assert cov64[0] == pytest.approx(59 / 64)
    assert cov64[1] == pytest.approx(1.0)


def test_items_coverage_respects_blocks():
    it = _item(0, 100, blocks=[(0, 10, 0), (90, 100, 10)])
    cov = gt.items_coverage([it], 0, 100, 100)
    assert cov[5] == 1 and cov[50] == 0 and cov[95] == 1


def test_match_chrom():
    names = ["Chr1", "chr2.1", "scaffold_9"]
    assert gt.match_chrom(names, "Chr1") == "Chr1"
    assert gt.match_chrom(names, "1") == "Chr1"
    assert gt.match_chrom(names, "chr2") == "chr2.1"
    assert gt.match_chrom(names, "9") == "scaffold_9"
    assert gt.match_chrom(names, "chr3") is None


def test_parse_locus():
    assert gt.parse_locus("chr5:35,618,000-35,630,000") == ("chr5", 35618000, 35630000)
    assert gt.parse_locus("chr5:100") == ("chr5", 100, 100)
    assert gt.parse_locus("hello") is None


def test_gff_exons_under_gene_become_implied_transcript(tmp_path):
    """NCBI-style exons parented to the gene must not draw as green exon ticks."""
    gff = tmp_path / "implied.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "c1\t.\tgene\t101\t1000\t.\t+\t.\tID=g1;Name=GeneA\n"
        "c1\t.\texon\t101\t300\t.\t+\t.\tParent=g1\n"
        "c1\t.\texon\t701\t1000\t.\t+\t.\tParent=g1\n"
        "c1\t.\tCDS\t201\t300\t.\t+\t0\tParent=g1\n"
        "c1\t.\tCDS\t701\t800\t.\t+\t2\tParent=g1\n")
    t = gt.open_track(gff)
    got = {it.name: it for it, _row in t.fetch("c1", 0, 10_000)}
    assert "GeneA" in got
    assert not any((it.kind or "").lower() == "exon" for it, _ in t.fetch("c1", 0, 10_000))
    tx = next(it for it, _ in t.fetch("c1", 0, 10_000) if it.blocks)
    assert tx.blocks == [(100, 300, 0), (700, 1000, 0)]
    assert tx.thick == [(200, 300), (700, 800)]
    assert tx.info.get("Parent") == "g1"


def test_gff_open_reports_progress(tmp_path):
    gff = tmp_path / "prog.gff3"
    lines = ["##gff-version 3\n"]
    for i in range(200):
        lines.append(f"c1\t.\tgene\t{i * 10 + 1}\t{i * 10 + 8}\t.\t+\t.\tID=g{i};Name=G{i}\n")
    gff.write_text("".join(lines))
    seen: list[tuple[str, float]] = []
    t = gt.open_track(gff, progress=lambda status, frac: seen.append((status, frac)))
    assert t.kind == gt.KIND_ANNOTATION
    assert seen[0][0] == "Opening…"
    assert any(s == "Reading…" for s, _ in seen)
    assert seen[-1] == ("Done", 1.0)
    assert max(f for _s, f in seen) == 1.0


def test_gff_gene_models(tmp_path):
    gff = tmp_path / "a.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "c1\t.\tregion\t1\t999999\t.\t.\t.\tID=c1\n"
        "c1\t.\tgene\t101\t1000\t.\t+\t.\tID=g1;Name=GeneA\n"
        "c1\t.\tmRNA\t101\t1000\t.\t+\t.\tID=t1;Parent=g1;Name=GeneA.1\n"
        "c1\t.\texon\t101\t300\t.\t+\t.\tParent=t1\n"
        "c1\t.\texon\t701\t1000\t.\t+\t.\tParent=t1\n"
        "c1\t.\tCDS\t201\t300\t.\t+\t0\tParent=t1\n"
        "c1\t.\tCDS\t701\t800\t.\t+\t2\tParent=t1\n"
        "c1\t.\tLTR_retrotransposon\t2001\t7000\t.\t-\t.\tID=te1;Name=Gypsy-1\n"
        "c1\t.\tmatch\t50\t9000\t.\t+\t.\tID=aln1\n")
    t = gt.open_track(gff)
    assert t.kind == gt.KIND_ANNOTATION
    got = {it.name: it for it, _row in t.fetch("c1", 0, 10_000)}
    # region / match dropped like the editing track; genes + TE kept
    assert set(got) == {"GeneA", "GeneA.1", "Gypsy-1"}
    assert got["GeneA"].info.get("_gid") == "g1"
    tx = got["GeneA.1"]
    assert tx.blocks == [(100, 300, 0), (700, 1000, 0)]
    assert tx.thick == [(200, 300), (700, 800)]
    assert got["Gypsy-1"].strand == "-"
    assert t.find("gypsy")[0][1].name == "Gypsy-1"
    # gene block packing: gene on a row, its transcript on the next
    rows = {name: row for name, (_it, row) in
            ((it.name, (it, row)) for it, row in t.fetch("c1", 0, 10_000))}
    assert rows["GeneA.1"] == rows["GeneA"] + 1


def test_gtf_without_transcript_lines(tmp_path):
    gtf = tmp_path / "a.gtf"
    gtf.write_text(
        'c1\tx\texon\t1\t50\t.\t-\t.\tgene_id "g"; transcript_id "t1"; gene_name "Foo";\n'
        'c1\tx\texon\t81\t100\t.\t-\t.\tgene_id "g"; transcript_id "t1"; gene_name "Foo";\n')
    t = gt.open_track(gtf)
    (it, _row), = t.fetch("c1", 0, 200)
    assert (it.start, it.end, it.name) == (0, 100, "Foo")
    assert len(it.blocks) == 2


def test_bed_track(tmp_path):
    bed = tmp_path / "a.bed"
    bed.write_text("c1\t10\t20\tTE1\t0\t+\nc1\t30\t40\tTE2\t0\t-\n")
    t = gt.open_track(bed)
    assert [(i.start, i.end) for i, _r in t.fetch("c1", 0, 100)] == [(10, 20), (30, 40)]


def test_paf_track_and_cs(tmp_path):
    paf = tmp_path / "a.paf"
    paf.write_text(
        "r1\t30\t0\t30\t+\tc1\t1000\t100\t130\t27\t30\t60\ttp:A:P\tcs:Z::10*ag:5-tt:5+c:8\n"
        "r2\t50\t0\t50\t-\tc1\t1000\t500\t550\t50\t50\t0\ttp:A:S\n"
        "r3\t40\t0\t40\t+\tc1\t1000\t200\t320\t40\t40\t60\ttp:A:P\t"
        "cs:Z::10~gt100ac:10-aaaa:10\n")
    t = gt.open_track(paf)
    by_name = {i.name: i for i, _r in t.fetch("c1", 0, 1000)}
    r1, r2, r3 = by_name["r1"], by_name["r2"], by_name["r3"]
    assert r1.score == pytest.approx(0.9) and r1.mapq == 60 and not r1.secondary
    assert r2.secondary and r2.strand == "-"
    gt.cs_details(r1)
    assert r1.mism == [(110, "G")]
    assert r1.ins == [123]
    assert r1.blocks == [(100, 116, 0), (118, 131, 0)]
    assert r1._nst == frozenset()                 # only a deletion (-), not a splice
    gt.cs_details(r3)
    assert r3._nst == frozenset({210})            # ~ intron start; - deletion is not
    assert r3.blocks == [(200, 210, 0), (310, 320, 0), (324, 334, 0)]
    cov = t.coverage("c1", 0, 1000, 1000)
    assert cov[105] == 1 and cov[300] == 0 and cov[520] == 1


def test_blast_track_sides(tmp_path):
    f = tmp_path / "hits.outfmt6"
    f.write_text("TE1\tchr1\t95.5\t100\t3\t1\t1\t100\t5100\t5001\t1e-40\t180\n"
                 "TE2\tchr2\t80.0\t50\t5\t0\t11\t60\t201\t250\t1e-10\t60\n")
    assert gt.track_kind_for(f) == "blast"
    t = gt.open_track(f, reference_names=["chr1", "chr2"])
    assert t.genome_side == "subject"
    (it, _r), = t.fetch("chr1", 0, 10_000)
    assert (it.start, it.end, it.strand, it.name) == (5000, 5100, "-", "TE1")
    assert it.score == pytest.approx(0.955)
    q = gt.BlastTrack(f, genome_side="query")
    assert q.chrom_names() == ["TE1", "TE2"]


def _sam_text():
    return ("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:200\n"
            "r1\t0\tc1\t11\t60\t5M2D5M1I4M\t*\t0\t0\tACGTAACGTATTTTT\t*\tNM:i:4\n"
            "r2\t16\tc1\t41\t30\t3S10M\t*\t0\t0\tNNNACGTACGTAC\t*\n"
            "r3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n")


def test_sam_track(tmp_path):
    sam = tmp_path / "a.sam"
    sam.write_text(_sam_text())
    t = gt.open_track(sam)
    items = [i for i, _r in t.fetch("c1", 0, 200)]
    assert [i.name for i in items] == ["r1", "r2"]
    r1, r2 = items
    assert (r1.start, r1.end) == (10, 26)
    assert r1.blocks == [(10, 15, 0), (17, 22, 5), (22, 26, 11)]
    assert r1.ins == [22]
    assert r1.score == pytest.approx(1 - 4 / 17)
    assert r2.strand == "-" and r2.blocks == [(40, 50, 3)]
    ref = "A" * 200
    mism = gt.mismatches_against(r2, ref, 0, 200)
    assert mism[0] == (40, "C") or mism[0][0] == 41   # ACGT… vs AAAA…


def _write_bam(tmp_path, index=True):
    pysam = pytest.importorskip("pysam")
    sam = tmp_path / "a.sam"
    sam.write_text(_sam_text())
    bam = tmp_path / "a.bam"
    pysam.sort("-o", str(bam), str(sam))
    if index:
        pysam.index(str(bam))
    return bam


def test_memory_bam_matches_sam(tmp_path):
    bam = _write_bam(tmp_path, index=False)
    t = gt.MemoryBamTrack(bam)
    items = [i for i, _r in t.fetch("c1", 0, 200)]
    assert [i.name for i in items] == ["r1", "r2"]
    assert items[0].blocks == [(10, 15, 0), (17, 22, 5), (22, 26, 11)]
    assert items[0].seq == "ACGTAACGTATTTTT"
    assert items[0].score == pytest.approx(1 - 4 / 17)
    with pytest.raises(gt.TrackError):
        gt.MemoryBamTrack(bam, limit=10)


def test_indexed_bam_window_and_cache(tmp_path):
    bam = _write_bam(tmp_path)
    t = gt.open_track(bam)
    assert isinstance(t, gt.IndexedBamTrack)
    assert [i.name for i, _r in t.fetch("c1", 0, 200)] == ["r1", "r2"]
    assert [i.name for i, _r in t.fetch("c1", 45, 46)] == ["r2"]
    # wide window: no reads, coverage only once the cache is built
    assert t.fetch("c1", 0, gt.BAM_READ_WINDOW + 1) == []
    assert t.coverage("c1", 0, gt.BAM_READ_WINDOW + 1, 10) is None
    out = gt.build_bam_coverage(bam, bin_size=10)
    assert out.is_file()
    t.reload_coverage()
    cov = t.coverage("c1", 0, gt.BAM_READ_WINDOW + 1, 10)
    assert cov is not None and cov.max() > 0
    assert gt.load_coverage_cache(bam)["c1"][1] == pytest.approx(0.8)
    # same file scanned junctions: none → unspliced / DNA
    assert t.has_junction_cache() and not t.has_spliced_reads()
    assert t.junctions("c1", 0, gt.BAM_READ_WINDOW + 1).shape == (0, 5)
    _cov, _junc, n = gt.load_bam_caches(bam)
    assert n == 0
    # zoomed in: live depth (not 1 kb cache means) so bars match "depth max"
    t.fetch("c1", 0, 200)
    live = t.coverage("c1", 0, 200, 50)
    assert live is not None and live.max() >= 1
    assert t.coverage_peak("c1", 0, 200) >= live.max() - 1e-6
    # zoomed out: peak comes from the bigWig (not 0 → "depth max 1" / solid grey)
    t._region = None
    wide = gt.BAM_READ_WINDOW + 1
    assert t.coverage_peak("c1", 0, wide) > 0
    assert t.coverage_peak("c1", 0, wide) == pytest.approx(
        float(t.coverage("c1", 0, wide, 512).max()), rel=1e-5)


def test_coverage_cache_is_shared_across_hardlinked_bams(tmp_path):
    """mapped2.bam hard-linked to mapped.bam should see the same bigWig without
    computing coverage again."""
    import os

    bam = _write_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=10)
    link = tmp_path / "mapped2.bam"
    os.link(bam, link)
    bai = bam.with_suffix(bam.suffix + ".bai")
    if bai.is_file():
        os.link(bai, link.with_suffix(link.suffix + ".bai"))
    # load by the link name: finds the original's cache (or a linked copy)
    data = gt.load_coverage_cache(link)
    assert data is not None and data["c1"][1] == pytest.approx(0.8)
    t = gt.open_track(link)
    assert isinstance(t, gt.IndexedBamTrack)
    cov = t.coverage("c1", 0, gt.BAM_READ_WINDOW + 1, 10)
    assert cov is not None and cov.max() > 0


def test_build_coverage_without_pysam(tmp_path, monkeypatch):
    bam = _write_bam(tmp_path, index=False)
    monkeypatch.setattr(gt, "pysam_available", lambda: False)
    out = gt.build_bam_coverage(bam, bin_size=10)
    data = gt.load_coverage_cache(bam)
    assert out.is_file() and data["__bin__"] == 10
    assert data["c1"][1] == pytest.approx(0.8)   # r1 blocks 10-15 and 17-20 in bin 10-19


def test_session_roundtrip(tmp_path):
    ref = tmp_path / "g.fa"
    ref.write_text(">c1\nACGT\n")
    bed = tmp_path / "a.bed"
    bed.write_text("c1\t0\t2\tx\n")
    path = gt.session_path_for(ref)
    assert path.name == "g.fa_browser.ebsession"
    gt.write_session(path, ref, [gt.open_track(bed)], "c1:1-4")
    data = gt.read_session(path)
    assert data["reference"] == str(ref) and data["tracks"][0]["path"] == str(bed)
    assert gt.session_path_for(ref).name == "g.fa_browser_2.ebsession"


def test_fasta_index_reports_progress_and_can_cancel(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">c1\n" + "ACGT" * 4000 + "\n")
    seen = []
    gt.fasta_index(fa, progress=lambda done, total: seen.append((done, total)))
    assert seen and seen[-1][0] == seen[-1][1] == fa.stat().st_size
    # a current index is read as-is and does not build again
    again = []
    idx = gt.fasta_index(fa, progress=lambda done, total: again.append(done))
    assert again == [] and idx["c1"].length == 16000

    def cancel():
        return True

    (tmp_path / "g.fa.fai").unlink()
    try:
        gt.fasta_index(fa, cancel=cancel)
    except gt.IndexCancelled:
        pass
    else:
        raise AssertionError("cancel should stop the index")
    assert not (tmp_path / "g.fa.fai").is_file()


def test_fasta_index_and_fetch(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">c1 desc\nACGTACGTAC\nGTACG\n>c2\nTTTT\nGG\n")
    idx = gt.fasta_index(fa)
    assert {k: v.length for k, v in idx.items()} == {"c1": 15, "c2": 6}
    assert (tmp_path / "g.fa.fai").is_file()
    assert gt.fetch_sequence(fa, idx["c1"]) == "ACGTACGTACGTACG"
    assert gt.fetch_sequence(fa, idx["c1"], 8, 12) == "ACGT"
    assert gt.fetch_sequence(fa, gt.fasta_index(fa)["c2"]) == "TTTTGG"


def test_pack_right_and_left_keep_existing_rows():
    last, first = [], []
    a = gt._pack_right(np.array([0, 5, 20]), np.array([10, 15, 30]), last, first)
    # IGV: row 0 gets 0–10 then 20–30; 5–15 needs row 1
    assert a == [0, 1, 0]
    b = gt._pack_right(np.array([31, 33]), np.array([40, 50]), last, first)
    assert len(b) == 2 and set(b) <= {0, 1, 2}
    c = gt._pack_left(np.array([-20, -10]), np.array([-2, -3]), last, first)
    assert len(c) == 2
    spans = {}
    for st, en, rr in zip([0, 5, 20, 31, 33, -20, -10], [10, 15, 30, 40, 50, -2, -3], a + b + c):
        spans.setdefault(rr, []).append((st, en))
    for row in spans.values():
        row.sort()
        assert all(x[1] <= y[0] for x, y in itertools.pairwise(row))


def test_pack_igv_puts_early_long_reads_on_top():
    """IGV pack: longest at the leftmost start lands on row 0 (waterfall)."""
    starts = np.array([0, 10, 50], dtype=np.int64)
    ends = np.array([200, 40, 80], dtype=np.int64)   # long at 0, shorts later
    rows, _n = gt.pack_rows(starts, ends)
    assert rows[0] == 0
    # the two shorts can share lower rows or sit after the long one on row 0
    assert rows[0] <= rows[1] and rows[0] <= rows[2]


def test_bam_rows_stay_put_while_panning(tmp_path):
    pysam = pytest.importorskip("pysam")
    import random

    rng = random.Random(3)
    lines = ["@SQ\tSN:c1\tLN:20000"]
    for i, s in enumerate(sorted(rng.randrange(0, 19800) for _ in range(800))):
        lines.append(f"r{i}\t0\tc1\t{s + 1}\t60\t100M\t*\t0\t0\t*\t*")
    sam = tmp_path / "p.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "p.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    t = gt.IndexedBamTrack(bam)
    t.TILE = 1000
    # load the whole span first: IGV-repack runs as tiles arrive; after that,
    # panning inside the loaded region must keep rows put
    t.fetch("c1", 2000, 12000)
    first = {it.name: row for it, row in t.fetch("c1", 5000, 6000)}
    serial = t.layout_version("c1", 5000, 6000)
    for s in range(4000, 9000, 250):
        t.fetch("c1", s, s + 1000)
    again = {it.name: row for it, row in t.fetch("c1", 5000, 6000)}
    assert again == first and t.layout_version("c1", 5000, 6000) == serial
    # every read in the window, none twice, and no overlaps in a row
    names = [it.name for it, _r in t.fetch("c1", 3000, 4000)]
    assert len(names) == len(set(names))
    expect = {f"r{i}" for i, ln in enumerate(lines[1:])
              if int(ln.split("\t")[3]) - 1 < 4000 and int(ln.split("\t")[3]) + 99 > 3000}
    assert set(names) == expect
    by_row: dict = {}
    for it, r in t.fetch("c1", 2000, 10000):
        by_row.setdefault(r, []).append((it.start, it.end))
    for spans in by_row.values():
        spans.sort()
        assert all(a[1] <= b[0] for a, b in itertools.pairwise(spans))


def test_chrom_index_orders_items_without_a_python_sort():
    items = [_item(30, 40), _item(10, 50), _item(10, 20), _item(5, 9)]
    ix = gt.ChromIndex(items)
    # by start, the longer first at the same start (long reads on top, as packed)
    assert [(it.start, it.end) for it in ix.items] == [(5, 9), (10, 50), (10, 20), (30, 40)]
    assert ix.starts.tolist() == [5, 10, 10, 30] and ix.ends.tolist() == [9, 50, 20, 40]
    in_order = [_item(1, 5), _item(2, 4), _item(2, 3)]
    same = list(in_order)
    gt.ChromIndex(in_order)
    assert all(a is b for a, b in zip(in_order, same))       # left as it was


def _many_reads_bam(tmp_path, n=3000, length=60000):
    pysam = pytest.importorskip("pysam")
    import random

    rng = random.Random(5)
    lines = [f"@SQ\tSN:c1\tLN:{length}"]
    for i, s in enumerate(sorted(rng.randrange(0, length - 200) for _ in range(n))):
        lines.append(f"r{i}\t0\tc1\t{s + 1}\t60\t100M\t*\t0\t0\t*\t*")
    sam = tmp_path / "m.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "m.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    return bam


def test_bam_never_blocks_while_drawing_and_says_when_a_tile_is_ready(tmp_path, monkeypatch):
    import threading
    import time

    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path))
    real = t._decode_tile
    gate = threading.Event()

    def slow(bam, key, tile):
        gate.wait(5)                     # a slow disk
        return real(bam, key, tile)

    monkeypatch.setattr(t, "_decode_tile", slow)
    ready = threading.Event()
    t.on_tile_ready = ready.set
    t0 = time.monotonic()
    with t.drawing():
        assert t.fetch("c1", 30000, 32000) == []           # nothing yet, no waiting
        assert not t.loaded_near("c1", 30000, 32000)
    assert time.monotonic() - t0 < 0.5
    gate.set()
    assert ready.wait(5)                                    # the view is told
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline:
        with t.drawing():
            got = t.fetch("c1", 30000, 32000)
        if got and t.tile_complete("c1", 30000, 32000):
            break
        time.sleep(0.02)
    assert got and t.loaded_near("c1", 30000, 32000)
    # outside drawing, a fetch waits for its reads as before
    assert t.fetch("c1", 1000, 3000)


def _draw_frames(t, start, end, frames):
    """``frames`` paints of [start, end): each lays out at most one decoded tile, in
    the row-layout worker (the window never packs rows itself).

    The fixed rows of the whole sequence (worked out in the background) are left
    out: when they came in they held the rows' lock during a frame, so that frame
    laid out nothing, and they moved every read, at a time that changed from run
    to run. These tests are about the tile-by-tile packing."""
    t._fixed_params = lambda key: None
    r = None
    for _ in range(frames):
        with t.drawing(deadline=0):
            r = t._region_for("c1", start, end)
        busy = t._layout_busy
        if busy is not None:
            busy.result(timeout=10)
    with t.drawing(deadline=0):
        return t._region_for("c1", start, end)


def test_drawing_packs_cached_tiles_to_cover_the_view(tmp_path):
    """Tiles already decoded go into the rows one per paint, off the window's thread,
    until the view is covered; a tile still decoding is not waited for."""
    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path, n=8000, length=100_000))
    key = t.resolve("c1")
    for tile in range(0, 4):
        t._cache.put((key, tile), t._decode_tile(t._bam, key, tile))
    r = _draw_frames(t, 10_000, 90_000, 6)
    assert r is not None
    assert r.covers(10_000, 90_000, 100_000)
    assert r.hi - r.lo <= 4

    t2 = gt.IndexedBamTrack(_many_reads_bam(tmp_path, n=2000, length=100_000))
    key2 = t2.resolve("c1")
    # Only the first tile is ready: lay out that one, do not wait on the rest.
    t2._cache.put((key2, 0), t2._decode_tile(t2._bam, key2, 0))
    with t2._lock:
        for k in list(t2._pending):
            t2._pending[k].cancel()
    r2 = t2._region
    for _ in range(3):
        with t2.drawing(deadline=0):
            t2._region_for("c1", 10_000, 90_000)
        if t2._layout_busy is not None:
            t2._layout_busy.result(timeout=10)
        r2 = t2._region
        if r2 is not None:
            break
    assert r2 is not None
    assert r2.lo == 0


def test_layout_version_stable_while_tiles_still_arrive(tmp_path):
    """Version must not jump when the next tile lands — that wiped painted columns."""
    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path, n=8000, length=100_000))
    key = t.resolve("c1")
    t._cache.put((key, 0), t._decode_tile(t._bam, key, 0))
    _draw_frames(t, 10_000, 90_000, 1)
    v1 = t.layout_version("c1", 10_000, 90_000)
    assert v1 != 0
    base = t.layout_base("c1", 10_000, 90_000)
    left = t.layout_version("c1", 10_000, 20_000)
    t._cache.put((key, 1), t._decode_tile(t._bam, key, 1))
    _draw_frames(t, 10_000, 90_000, 2)
    # the view's rows keep their version (no repack of what is drawn); only the
    # part the new tile reaches (from 25 kb) is drawn again
    assert t.layout_base("c1", 10_000, 90_000) == base
    assert t.layout_version("c1", 10_000, 20_000) == left


def test_deep_place_stays_hidden_after_reads_are_dropped(tmp_path):
    """Forgetting the chromosome when reads are dropped made the next frame show
    them again, so the coverage strip and the more-rows mark flipped every paint."""
    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path))
    key = t.resolve("c1")
    t.set_view_chrom("c1")
    t._probes[(key, 0)] = 1000.0
    t._want = None
    t._region = None
    assert not t.reads_visible(0, 50_000)
    t._want = None
    assert not t.reads_visible(0, 50_000)


def test_density_probe_does_not_block_the_caller(tmp_path, monkeypatch):
    """Deciding whether reads should show must not scan the BAM on this thread.

    That scan ran on every zoom step into the read window and froze the UI until
    it finished; the reads then appeared all at once.
    """
    import time

    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path))
    key = t.resolve("c1")
    t._want = (key, 0, 0)
    entered = []

    def slow(key_, tile):
        entered.append(time.monotonic())
        time.sleep(0.4)
        with t._lock:
            t._probes[(key_, tile)] = 1.0

    monkeypatch.setattr(t, "_probe_job", slow)
    t0 = time.monotonic()
    assert t.reads_visible(0, 1000)
    assert time.monotonic() - t0 < 0.15
    deadline = time.monotonic() + 2
    while time.monotonic() < deadline and (key, 0) not in t._probes:
        time.sleep(0.02)
    assert entered and entered[0] - t0 < 1
    assert t._probes[(key, 0)] == 1.0


def test_request_reads_queues_tiles_without_waiting(tmp_path, monkeypatch):
    """Jump into the read window: queue tiles now, do not decode on this thread."""
    import threading
    import time

    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path))
    real = t._decode_tile
    gate = threading.Event()
    monkeypatch.setattr(t, "_decode_tile",
                        lambda bam, key, tile: gate.wait(5) and real(bam, key, tile))
    t0 = time.monotonic()
    t.request_reads("c1", 30000, 32000)
    assert time.monotonic() - t0 < 0.2
    assert not t.loaded_near("c1", 30000, 32000)
    assert any(k[0] == t.resolve("c1") for k in t._pending)
    gate.set()
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline and not t.loaded_near("c1", 30000, 32000):
        time.sleep(0.02)
        with t.drawing():
            t.fetch("c1", 30000, 32000)
    assert t.loaded_near("c1", 30000, 32000)


def test_coverage_peak_is_remembered_per_region(tmp_path):
    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path))
    t.fetch("c1", 10000, 12000)
    r = t._region
    calls = []
    real = r.peak
    r.peak = lambda a, b: calls.append((a, b)) or real(a, b)
    p1 = t.coverage_peak("c1", 9000, 13000)
    p2 = t.coverage_peak("c1", 9000, 13000)
    assert p1 == p2 > 0 and len(calls) == 1
    assert p1 == float(r.depth(*calls[0]).max())     # per-tile depths: the same peak


def test_region_peak_and_rows_match_a_full_scan_at_any_window(tmp_path):
    """The per-tile peak and row counts used while scrolling give what summing the
    whole window gives, at windows of every size and position."""
    import random

    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path, n=8000, length=100_000))
    t.fetch("c1", 0, 100_000)
    r = t._region
    rng = random.Random(3)
    lo, hi = r.lo * r.tile, r.hi * r.tile
    for _ in range(300):
        a = rng.randrange(lo, hi - 1)
        b = min(hi, a + rng.choice([1, 77, 5_000, r.tile, 3 * r.tile]))
        assert r.peak(a, b) == float(r.depth(a, b).max())
        top = -1
        for ix in r._chunks_for(a, b):
            i0, i1 = ix.query_range(a, b)
            got = [int(r._lanes_of(ix)[i]) for i in range(i0, i1) if ix.ends[i] > a]
            top = max([top] + got)
        assert r.max_row(a, b) == top


def test_worker_prepares_tile_blocks_and_depth(tmp_path):
    """A tile read in the background arrives sorted, with its depth worked out, so
    adding it to the view while panning is cheap; the filter is applied there too."""
    import time

    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path))
    t._prefetch("c1", 1)
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline and t._cache.get(("c1", 1)) is None:
        time.sleep(0.01)
    items, _cut = t._cache.get(("c1", 1))
    assert items.prepared is not None
    _blk, (s0, depth) = items.prepared
    ix = gt.ChromIndex(list(items))
    assert s0 == t.TILE and (depth == ix.window_depth(s0, s0 + depth.size)).all()
    t.fetch("c1", t.TILE + 100, t.TILE + 2000)
    assert t._region.chunks[1]._depth[1] is depth          # used as is
    # with a read filter, the kept reads are prepared instead
    keep = lambda it: it.strand == "+"                     # noqa: E731
    pre = gt._prepare_tile(list(items), t.TILE, t.TILE, keep)
    assert pre.kept_for is keep and all(it.strand == "+" for it in pre.kept)
    assert pre.kept.prepared is not None


def test_bedgraph_signal_is_the_highest_value_per_column(tmp_path):
    p = tmp_path / "s.bedgraph"
    p.write_text("track type=bedGraph\nchr1\t0\t100\t1\nchr1\t100\t200\t5\n"
                 "chr1\t1000\t5000\t-2\n")
    t = gt.open_track(p)
    assert t.kind == gt.KIND_SIGNAL and t.format == "bedgraph"
    got = t.signal("chr1", 0, 6000, 6)
    assert got[0] == 5 and (got[1:5] == -2).all() and np.isnan(got[5])
    assert t.value_at("chr1", 150) == 5 and t.value_at("chr1", 600) is None
    assert t.fetch("chr1", 0, 100) == [] and t.row_count("chr1") == 0


def test_bigwig_signal_uses_the_file_zoom_levels(tmp_path):
    pyBigWig = pytest.importorskip("pyBigWig")
    p = tmp_path / "s.bw"
    bw = pyBigWig.open(str(p), "w")
    bw.addHeader([("chr1", 10000)])
    bw.addEntries(["chr1", "chr1"], [100, 5000], ends=[200, 5100], values=[3.0, 8.0])
    bw.close()
    t = gt.open_track(p)
    assert t.kind == gt.KIND_SIGNAL and t.format == "bigwig"
    got = t.signal("chr1", 0, 10000, 10)
    assert got[0] == 3 and got[5] == 8 and np.isnan(got[2])
    assert t.value_at("chr1", 150) == 3
    # zoomed past one base per column, and a view past the end of the sequence
    assert (t.signal("chr1", 150, 154, 8) == 3).all()
    tail = t.signal("chr1", 9000, 11000, 4)
    assert np.isnan(tail[2:]).all()


_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
##INFO=<ID=AF,Number=A,Type=Float,Description="AF">
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3
chr1\t120\t.\tAT\tA\t20\t.\tAF=0.25\tGT\t./.\t0|0\t0|1
chr1\t150\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1\t0/0
chr1\t500\trs3\tC\tT,G\t.\tq10\t.\tGT\t1/2\t0/0\t.
"""


def test_vcf_variants_and_genotypes(tmp_path):
    p = tmp_path / "v.vcf"
    p.write_text(_VCF)
    t = gt.open_track(p)
    assert t.kind == gt.KIND_VARIANT and t.samples == ["s1", "s2", "s3"]
    items, gts = t.variants("chr1", 0, 1000)
    assert [(it.start, it.end, it.name, it.kind) for it in items] == [
        (119, 121, "AT>A", "INDEL"), (149, 150, "rs1", "SNP"), (499, 500, "rs3", "SNP")]
    assert gts.tolist() == [[gt.GT_NOCALL, gt.GT_HOMREF, gt.GT_HET],
                            [gt.GT_HET, gt.GT_HOMALT, gt.GT_HOMREF],
                            [gt.GT_HET, gt.GT_HOMREF, gt.GT_NOCALL]]
    assert t.allele_freq(items[0], gts[0]) == 0.25            # from INFO AF
    assert t.allele_freq(items[1], gts[1]) == 0.5             # from the genotypes
    assert items[2].info["FILTER"] == "q10" and t.count("chr1") == 3
    assert t.search("rs3")[1] == 1
    assert gt.genotype_code("1") == gt.GT_HOMALT and gt.genotype_code(".") == gt.GT_NOCALL


def test_indexed_vcf_is_read_by_window(tmp_path):
    pysam = pytest.importorskip("pysam")
    p = tmp_path / "v.vcf"
    p.write_text(_VCF)
    pysam.tabix_index(str(p), preset="vcf", force=True)
    t = gt.open_track(tmp_path / "v.vcf.gz")
    assert t._vf is not None and t.chrom_names() == ["chr1"]
    items, gts = t.variants("chr1", 100, 200)
    assert [it.name for it in items] == ["AT>A", "rs1"]
    assert gts[1].tolist() == [gt.GT_HET, gt.GT_HOMALT, gt.GT_HOMREF]
    assert t.variants("chr1", 0, gt.VARIANT_WINDOW + 10)[0] == []    # too wide


def _spliced_bam(tmp_path):
    pysam = pytest.importorskip("pysam")
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]}
    out = tmp_path / "rna.bam"
    rows = [(100, [(0, 50), (3, 400), (0, 50)], "+")] * 3 + \
           [(120, [(0, 30), (3, 400), (0, 30), (3, 1000), (0, 40)], "-")] * 2 + \
           [(2000, [(0, 60)], None)]
    with pysam.AlignmentFile(str(out), "wb", header=hdr) as f:
        for k, (pos, cig, xs) in enumerate(sorted(rows, key=lambda r: r[0])):
            a = pysam.AlignedSegment()
            a.query_name, a.reference_id, a.reference_start = f"r{k}", 0, pos
            a.cigartuples = cig
            a.query_sequence = "A" * sum(n for op, n in cig if op == 0)
            a.mapping_quality = 60
            if xs:
                a.set_tag("XS", xs)
            f.write(a)
    pysam.index(str(out))
    return out


def test_splice_junctions_are_counted_per_strand(tmp_path):
    bam = _spliced_bam(tmp_path)
    t = gt.open_track(bam)
    j = t.junctions("chr1", 0, 5000).tolist()
    assert j == [[150, 550, 3, 2, 0], [580, 1580, 0, 2, 0]]
    assert t.junctions("chr1", 1600, 5000).tolist() == []
    # the junction track of the same file, kept in a session as such
    jt = gt.open_track(bam, settings={"view": "junctions"})
    assert jt.kind == gt.KIND_JUNCTION and jt.to_json()["settings"]["view"] == "junctions"
    assert jt.junctions("chr1", 0, 5000).shape == t.junctions("chr1", 0, 5000).shape
    # a SAM read's blocks give the same junctions (gap >= MIN_INTRON)
    it = gt.TrackItem(0, 900, blocks=[(0, 50, 0), (450, 500, 50), (505, 900, 100)])
    assert gt.item_junctions(it) == [(50, 450, 2)]


def test_coverage_build_parallel_matches_single_thread(tmp_path):
    bam = _spliced_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=100, workers=1)
    cov1, junc1, n1 = gt.load_bam_caches(bam)
    bins1 = cov1.bins("chr1")[0].tolist()
    cov1.close()
    # rebuild with several workers + small shards — same junctions and depth
    gt.bam_bigwig_path(bam).unlink()
    gt.bam_junctions_path(bam).unlink()
    gt.build_bam_coverage(bam, bin_size=100, workers=4, shard_bp=1500)
    cov2, junc2, n2 = gt.load_bam_caches(bam)
    assert n1 == n2 and junc1["chr1"].tolist() == junc2["chr1"].tolist()
    assert bins1 == cov2.bins("chr1")[0].tolist()


def test_coverage_build_writes_a_bigwig_and_junctions(tmp_path):
    """The build writes ``<bam>.bw`` (coverage) and, for spliced reads,
    ``<bam>.junctions.bed`` (one BED6 line per intron and strand, score = reads)."""
    bam = _spliced_bam(tmp_path)
    out = gt.build_bam_coverage(bam, bin_size=100)
    assert out == gt.bam_bigwig_path(bam) == bam.with_name("rna_rv.bw")
    bed = gt.bam_junctions_path(bam)
    assert bed == bam.with_name("rna_rv.junctions.bed")
    lines = [ln.split("\t") for ln in bed.read_text().splitlines()[1:]]
    assert [(c, s, e, n, st) for c, s, e, _nm, n, st in lines] == [
        ("chr1", "150", "550", "3", "+"), ("chr1", "150", "550", "2", "-"),
        ("chr1", "580", "1580", "2", "-")]
    assert not bam.with_name(bam.name + ".rvcov.npz").exists()
    cov, junc, n = gt.load_bam_caches(bam)
    assert out.is_file() and cov is not None and junc is not None
    assert cov.bins("chr1")[1] == 100 and "chr1" in cov
    assert junc["chr1"].tolist() == [[150, 550, 3, 2, 0], [580, 1580, 0, 2, 0]]
    assert n == 3 + 2 + 2   # supporting reads across both junctions
    t = gt.open_track(bam)
    assert isinstance(t, gt.IndexedBamTrack)
    assert t.has_junction_cache() and t.has_spliced_reads()
    # wide zoom uses the cache (no BAM tiles)
    wide = gt.BAM_READ_WINDOW + 1
    assert t.junctions("chr1", 0, wide).tolist() == [[150, 550, 3, 2, 0], [580, 1580, 0, 2, 0]]
    assert t.coverage("chr1", 0, wide, 100) is not None
    # hard-linked BAM shares the same file
    import os
    link = tmp_path / "rna2.bam"
    os.link(bam, link)
    bai = Path(str(bam) + ".bai")
    if bai.is_file():
        os.link(bai, Path(str(link) + ".bai"))
    cov2, junc2, n2 = gt.load_bam_caches(link)
    assert junc2 is not None and junc2["chr1"].tolist() == junc["chr1"].tolist()
    assert n2 == n


def test_bam_row_counts_and_shown_reads_match_a_full_fetch(tmp_path):
    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path))
    t.TILE = 5000
    for a, b in ((1000, 4000), (20000, 26000), (59000, 60000)):
        every = t.fetch("c1", a, b)
        assert t.max_row_in("c1", a, b) == max((r for _i, r in every), default=-1)
        for rows in (1, 3, 50):
            got = t.fetch_shown("c1", a, b, rows)
            want = [(i.name, r) for i, r in every if r < rows]
            assert sorted((i.name, r) for i, r in got) == sorted(want)


def test_bam_junctions_of_a_window_match_a_fresh_count(tmp_path):
    pysam = pytest.importorskip("pysam")
    lines = ["@SQ\tSN:c1\tLN:20000"]
    for i in range(30):
        s = 1000 + i * 300
        lines.append(f"r{i}\t0\tc1\t{s + 1}\t60\t50M200N50M\t*\t0\t0\t*\t*")
    sam = tmp_path / "j.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = tmp_path / "j.bam"
    pysam.sort("-o", str(bam), str(sam))
    pysam.index(str(bam))
    t = gt.IndexedBamTrack(bam)
    for a, b in ((1000, 3000), (2000, 5000), (1000, 3000), (8000, 9000)):
        got = t.junctions("c1", a, b)
        r = t._region_for("c1", a, b)
        want = gt._window_junctions(list(r._chunks_for(a, b)), a, b)
        assert got.tolist() == want.tolist()


def test_quiet_gc_leaves_full_collections_to_idle_moments():
    import gc

    from editbrowser.ui import gc_tuning

    old = gc.get_threshold()
    try:
        gc_tuning.quiet_gc()
        assert gc.get_threshold()[2] >= 1_000_000
        gc_tuning._last[0] = 0
        gc_tuning.collect_when_still()
        assert gc.get_freeze_count() > 0
        before = gc_tuning._last[0]
        gc_tuning.collect_when_still()             # too soon: nothing
        assert gc_tuning._last[0] == before
    finally:
        gc.unfreeze()
        gc.set_threshold(*old)


def test_coverage_bigwig_matches_the_reads_and_opens_as_a_track(tmp_path):
    """The bigWig holds each bin's mean depth; it opens as an ordinary bigWig track."""
    pysam = pytest.importorskip("pysam")
    bam = _spliced_bam(tmp_path)
    out = gt.build_bam_coverage(bam, bin_size=100)
    depth = np.zeros(10000)
    with pysam.AlignmentFile(str(bam)) as f:
        for r in f.fetch("chr1"):
            for s, e in r.get_blocks():
                depth[s:e] += 1
    want = depth.reshape(-1, 100).mean(axis=1)
    bins = gt.load_coverage_cache(bam)["chr1"]
    assert np.allclose(bins, want[:len(bins)], atol=1e-4) and not want[len(bins):].any()
    # wide views: the highest bin under each column
    cov, _j, _n = gt.load_bam_caches(bam)
    assert np.allclose(cov.profile("chr1", 0, 10000, 100), want, atol=1e-4)
    assert np.allclose(cov.profile("chr1", 0, 10000, 25), want.reshape(25, 4).max(axis=1),
                       atol=1e-4)
    pytest.importorskip("pyBigWig")
    sig = gt.open_track(out)
    assert sig.format == "bigwig" and sig.signal("chr1", 0, 2000, 20).max() > 0


def test_coverage_bigwig_written_without_pybigwig_is_the_same(tmp_path, monkeypatch):
    from editbrowser.backends import bigwig_io

    bam = _spliced_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=100)
    with_lib = gt.load_coverage_cache(bam)
    monkeypatch.setattr(bigwig_io, "_pbw", None)
    gt.build_bam_coverage(bam, bin_size=100)
    without = gt.load_coverage_cache(bam)
    assert with_lib.keys() == without.keys()
    for k in with_lib:
        assert np.allclose(with_lib[k], without[k])


def test_old_rvcov_cache_is_still_read(tmp_path):
    """A ``.rvcov.npz`` from before the bigWig still draws until it is rebuilt."""
    bam = _spliced_bam(tmp_path)
    prof = np.arange(30, dtype=np.float32)
    np.savez_compressed(bam.with_name(bam.name + ".rvcov.npz"), __bin__=np.array([100]),
                        __mtime__=np.array([bam.stat().st_mtime]),
                        __junc_ok__=np.array([1]), __junc_count__=np.array([4]),
                        __junc__chr1=np.array([[150, 550, 3, 1, 0]]), chr1=prof)
    cov, junc, n = gt.load_bam_caches(bam)
    assert "chr1" in cov and n == 4 and junc["chr1"].tolist() == [[150, 550, 3, 1, 0]]
    assert cov.profile("chr1", 0, 3000, 30).tolist() == prof.tolist()
    gt.build_bam_coverage(bam, bin_size=100)
    assert not bam.with_name(bam.name + ".rvcov.npz").exists()
    assert gt.bam_bigwig_path(bam).is_file()


def test_bigwig_io_reads_files_from_pybigwig(tmp_path):
    """The built-in reader gives the same maxima as the stored values."""
    pbw = pytest.importorskip("pyBigWig")
    from editbrowser.backends.bigwig_io import open_bigwig

    p = tmp_path / "x.bw"
    w = pbw.open(str(p), "w")
    w.addHeader([("a", 100000), ("b", 2000)], maxZooms=5)
    w.addEntries(["a"] * 3, [0, 100, 5000], ends=[50, 200, 6000], values=[1.0, 5.0, 9.0])
    w.addEntries("b", [10, 20, 30], values=[3.0, 4.0, 2.0], span=5)
    w.close()
    r = open_bigwig(p)
    assert r.chroms() == {"a": 100000, "b": 2000}
    assert r.max_profile("a", 0, 100000, 10).tolist()[:2] == [9.0, 0.0]
    assert r.max_profile("b", 0, 40, 8).tolist() == [0, 0, 3, 0, 4, 0, 2, 0]
    assert r.max_profile("missing", 0, 10, 2) is None


def test_dna_bam_gets_no_junction_bed(tmp_path):
    """No spliced reads: coverage only, and junctions count as scanned (none)."""
    bam = _write_bam(tmp_path)
    gt.bam_junctions_path(bam).write_text("c1\t1\t5\tJ\t1\t+\n")   # a stale one
    gt.build_bam_coverage(bam, bin_size=10)
    assert gt.bam_bigwig_path(bam).is_file() and not gt.bam_junctions_path(bam).exists()
    _cov, junc, n = gt.load_bam_caches(bam)
    assert junc == {} and n == 0


def test_junction_bed_reads_tophat_style_bed12(tmp_path):
    p = tmp_path / "j.bed"
    p.write_text('track name=junctions\n'
                 "chr1\t90\t610\tJUNC1\t7\t+\t90\t610\t255,0,0\t2\t60,60\t0,460\n")
    assert gt.read_junction_bed(p)["chr1"].tolist() == [[150, 550, 7, 0, 0]]


def test_read_track_without_coverage_or_junctions_still_loads(tmp_path):
    """Decoded tiles reach the rows from the read track itself. Before, only a
    coverage or junction track of the BAM put them there: a read track shown alone
    stayed at "Loading reads…" while its tiles were decoded."""
    import time

    bam = _spliced_bam(tmp_path)
    t = gt.open_track(bam)
    assert isinstance(t, gt.IndexedBamTrack)
    assert not t.loaded_near("chr1", 0, 3000)
    t.request_reads("chr1", 0, 3000)          # what the view does while drawing
    end = time.time() + 10
    while not t.loaded_near("chr1", 0, 3000) and time.time() < end:
        time.sleep(0.02)
    assert t.loaded_near("chr1", 0, 3000)
    assert len(t.fetch_loaded("chr1", 0, 3000)) == 6


def test_bigwig_track_reads_without_pybigwig_and_keeps_negative_values(tmp_path):
    from editbrowser.backends.bigwig_io import write_bigwig

    p = tmp_path / "x_rv.bw"
    write_bigwig(p, [("chr1", 1000)], {"chr1": np.array([0, 2, -3, 0] * 25, dtype=np.float32)}, 10)
    t = gt.open_track(p)
    assert t.kind == gt.KIND_SIGNAL and t.format == "bigwig"
    got = t.signal("chr1", 0, 40, 4)
    assert got[1] == 2 and got[2] == -3 and got[0] == 0
    assert np.isnan(t.signal("chr1", 990, 1010, 2)[1])      # past the end: no data


def test_gc_percent_bigwig_shows_the_mean_when_zoomed_out(tmp_path):
    """A GC percent bigWig holds one value per 5 bases (0, 20 ... 100 %): nearly every
    column of a wide view holds a 100 % window, so the highest value per column
    filled the whole track black. Its columns now show the mean (each base once);
    other bigWigs keep the highest value (coverage peaks), and either can be chosen."""
    from editbrowser.backends.bigwig_io import write_bigwig

    rng = np.random.default_rng(3)
    vals = rng.binomial(5, 0.4, 20_000).astype(np.float32) * 20      # 100 kb
    p = tmp_path / "gc5Base.bw"
    write_bigwig(p, [("chr1", 100_000)], {"chr1": vals}, 5)
    t = gt.open_track(p)
    assert t.summary() == "mean"
    wide = t.signal("chr1", 0, 100_000, 50)
    assert np.all(wide < 60) and np.all(wide > 20)
    per_base = np.repeat(vals, 5)
    assert np.allclose(wide, per_base.reshape(50, -1).mean(axis=1), atol=0.01)
    close = t.signal("chr1", 1000, 1040, 40)                       # 1 base a column
    assert np.array_equal(close, per_base[1000:1040])
    t.settings["summary"] = "max"
    assert np.mean(t.signal("chr1", 0, 100_000, 50) >= 80) > 0.9   # the old look
    other = tmp_path / "chip.bw"
    write_bigwig(other, [("chr1", 100_000)], {"chr1": vals}, 5)
    assert gt.open_track(other).summary() == "max"


def test_early_bam_bw_name_is_still_read_and_replaced(tmp_path):
    bam = _spliced_bam(tmp_path)
    gt.build_bam_coverage(bam, bin_size=100)
    gt.bam_bigwig_path(bam).rename(bam.with_name(bam.name + ".bw"))
    cov, _j, _n = gt.load_bam_caches(bam)
    assert cov is not None and "chr1" in cov
    cov.close()
    gt.build_bam_coverage(bam, bin_size=100)
    assert gt.bam_bigwig_path(bam).is_file() and not bam.with_name(bam.name + ".bw").exists()


def test_reads_are_limited_by_their_number_not_the_width(tmp_path, monkeypatch):
    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path, n=2000, length=100_000))
    W = gt.BAM_READ_WINDOW
    monkeypatch.setattr(t, "_density_near", lambda s, e: 0.2)        # sparse
    assert t.reads_visible(0, W) and not t.reads_visible(0, W + 1)
    assert t.read_span_here(0, W) == W and not t.reads_limited_by_depth(0, W)
    monkeypatch.setattr(t, "_density_near", lambda s, e: 40.0)       # deep
    span = int(t.VIEW_READ_BUDGET / 40.0)
    assert t.reads_visible(0, span) and not t.reads_visible(0, span + 100)
    assert t.read_span_here(0, W) == span and t.reads_limited_by_depth(0, W)
    monkeypatch.setattr(t, "_density_near", lambda s, e: None)       # not known yet
    assert t.reads_visible(0, gt.READS_UNKNOWN_DEPTH_SPAN)
    assert not t.reads_visible(0, gt.READS_UNKNOWN_DEPTH_SPAN + 1)
    # zoom note uses the Display limit (not the 100 kb unknown-depth gate)
    assert t.read_span_here(0, W) == W


def test_zoom_note_span_stays_put_while_density_probes_catch_up(tmp_path, monkeypatch):
    """Zooming a wide view used to flip 'Zoom in below 100 kb' ↔ depth limit while
    probes for tiles across the view were still pending."""
    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path, n=2000, length=100_000))
    t._view_key = "c1"
    deep = 40.0
    span = int(t.VIEW_READ_BUDGET / deep)
    monkeypatch.setattr(t, "_density_near", lambda s, e: deep)
    assert t.read_span_here(0, 500_000) == span
    assert t.reads_limited_by_depth(0, 500_000)
    # probes not ready on the next frame: keep the same note, never 100 kb
    monkeypatch.setattr(t, "_density_near", lambda s, e: None)
    assert t.read_span_here(0, 500_000) == span
    assert t.reads_limited_by_depth(0, 500_000)
    assert t.read_span_here(0, 500_000) != gt.READS_UNKNOWN_DEPTH_SPAN


def test_density_near_uses_partial_probes_on_a_wide_view(tmp_path, monkeypatch):
    """A view spanning many tiles must not forget known depth just because one
    probe across it is still pending (that made the zoom note flicker)."""
    t = gt.IndexedBamTrack(_many_reads_bam(tmp_path, n=2000, length=500_000))
    t._view_key = "c1"
    T = t.TILE
    # one tile already measured; others would need probes
    t._density[("c1", 0)] = 5.0
    calls = []

    def probe(key, tt):
        calls.append(tt)
        return None  # still pending

    monkeypatch.setattr(t, "_probe_density", probe)
    # > 4 tiles wide so the multi-probe branch runs
    assert t._density_near(0, 6 * T) == 5.0
    assert calls  # missing spots were queued


def test_bam_rows_stay_put_when_tiles_come_in_at_the_edges():
    """Scrolling a wide view of long reads: once the rows fill the view, tiles added
    at either edge never move a read already drawn, and only the base pairs the new
    reads reach count as changed (the rest of the picture is kept)."""
    import random
    T = 1000
    rnd = random.Random(3)

    def tile(t):
        out = []
        for _ in range(30):
            s = t * T + rnd.randrange(T)
            out.append(_item(s, s + rnd.randrange(200, 2500)))
        out.sort(key=lambda it: it.start)
        return out

    r = gt._BamRegion("chr1", 1, T)
    for t in range(5, 9):
        r.add_right(t, tile(t))
    rows = {id(it): row for it, row in r.query(0, 20 * T)}
    v_mid = r.version_for(6 * T, 7 * T)
    v_gap = r.version_for(7600, 8900)
    r.add_right(9, tile(9))
    r.add_left(4, tile(4))
    after = {id(it): row for it, row in r.query(0, 20 * T)}
    assert all(after[k] == v for k, v in rows.items())
    # no two reads in one row overlap
    by_row: dict = {}
    for it, row in r.query(0, 20 * T):
        by_row.setdefault(row, []).append((it.start, it.end))
    for spans in by_row.values():
        spans.sort()
        assert all(a[1] <= b[0] for a, b in zip(spans, spans[1:]))
    # between what the new tiles' reads reach (tile 4's end by 7.5 kb, tile 9's start
    # at 9 kb): unchanged, so the drawn picture there is kept
    assert r.version_for(7600, 8900) == v_gap
    assert r.version_for(9 * T, 10 * T) > v_mid
    assert r.version_for(5 * T, 6 * T) > v_mid
    r.drop_left(6)
    assert all(row == rows.get(id(it), row) for it, row in r.query(0, 20 * T))


def _long_and_short_bam(tmp_path, length=400_000, n=1500, pairs=False):
    """Sorted, indexed BAM of short reads and long ones (every fourth: 15-40 kb)."""
    import random

    pysam = pytest.importorskip("pysam")
    rnd = random.Random(1)
    lines = [f"@SQ\tSN:chr1\tLN:{length}"]
    for n_ in range(n):
        ln = rnd.randrange(15000, 40000) if n_ % 4 == 0 else rnd.randrange(500, 3000)
        p = rnd.randrange(0, length - ln)
        lines.append(f"r{n_}\t0\tchr1\t{p + 1}\t60\t{ln}M\t*\t0\t0\t*\t*")
    (tmp_path / "s.sam").write_text("\n".join(lines) + "\n")
    bam = tmp_path / "s.bam"
    pysam.sort("-o", str(bam), str(tmp_path / "s.sam"))
    pysam.index(str(bam))
    return bam


def _rows_at(t, s, e):
    """{read: row} of [s, e) once its reads are all in."""
    import time

    t._view_req = ("chr1", s, e)
    for _ in range(500):
        got = t.fetch("chr1", s, e)
        r = t._region
        if r is not None and r.covers(s, e, t._lengths["chr1"]):
            return {(it.name, it.start): row for it, row in got}
        time.sleep(0.01)
    raise AssertionError("reads never came in")


def _fixed_track(bam, pairs=False):
    import time

    from editbrowser.backends import alignment_style as style

    t = gt.IndexedBamTrack(bam)
    t.set_pairs(pairs)
    t.set_filter(*style.read_filter({}))
    t.request_reads("chr1", 100_000, 250_000)
    end = time.time() + 20
    while t.fixed_rows("chr1") is None and time.time() < end:
        time.sleep(0.02)
    assert t.fixed_rows("chr1") is not None
    return t


@pytest.mark.parametrize("pairs", [False, True])
def test_read_rows_are_fixed_long_reads_on_top_the_same_scrolled_or_jumped_to(tmp_path,
                                                                               pairs):
    """qian: long reads on top like IGV, and no read ever moves. Every read gets its
    row once, from all reads of the sequence (longest first, each in the lowest row
    free over its whole span): scrolling either way, stopping and jumping there all
    show the same rows."""
    bam = _long_and_short_bam(tmp_path)
    t = _fixed_track(bam, pairs)
    fx = t.fixed_rows("chr1")
    assert fx.longest_first
    seen: dict = {}
    view = 60_000
    for s in [*range(100_000, 300_000, 7_000), *range(300_000, 60_000, -9_000)]:
        for k, row in _rows_at(t, s, s + view).items():
            assert seen.setdefault(k, row) == row, f"{k} moved"
    assert t._region.fixed is fx
    for s in (70_000, 180_000, 290_000):                # jumped to from elsewhere
        j = _fixed_track(bam, pairs)
        for k, row in _rows_at(j, s, s + view).items():
            assert seen.get(k, row) == row
    # no two reads in one row overlap; a long read is never under a much shorter
    # one that overlaps it in more than a few rare places (IGV: about a third)
    got = list(t.fetch("chr1", 150_000, 210_000))
    by_row: dict = {}
    for it, row in got:
        by_row.setdefault(row, []).append((it.start, it.end))
    for spans in by_row.values():
        spans.sort()
        assert all(a[1] + 2 <= b[0] for a, b in zip(spans, spans[1:]))
    # a long read under a shorter one overlapping it: rarer than in IGV's rows of
    # the same view (IGV packs from the view's left edge)
    import numpy as np

    st = np.array([max(150_000, it.start) for it, _ in got])
    en = np.array([it.end for it, _ in got])
    order = np.lexsort((-(en - st), st))
    igv = np.empty(len(got), dtype=int)
    igv[order] = gt.pack_rows(st[order], en[order])[0]

    def under(rows):
        n = 0
        for i, (a, _) in enumerate(got):
            for j, (b, _) in enumerate(got):
                if (b.end - b.start) * 2 < a.end - a.start and b.start < a.end \
                        and b.end > a.start and rows[j] < rows[i]:
                    n += 1
        return n

    assert under([row for _, row in got]) < under(igv)


def test_reads_shown_before_the_fixed_rows_change_once_when_they_come(tmp_path,
                                                                      monkeypatch):
    """Until the rows of the sequence are worked out, tiles are packed onto the rows
    as they are (nothing drawn moves); then every read takes its fixed row, once."""
    import threading
    import time

    bam = _long_and_short_bam(tmp_path)
    t = gt.IndexedBamTrack(bam)
    gate = threading.Event()
    real = t._fixed_job
    monkeypatch.setattr(t, "_fixed_job", lambda p: (gate.wait(10), real(p)))
    told = threading.Event()
    t.on_tile_ready = told.set
    before = _rows_at(t, 150_000, 210_000)
    r = t._region
    assert r.fixed is None
    base = r.base
    more = _rows_at(t, 160_000, 220_000)                # a tile in: the others stay
    assert all(more[k] == v for k, v in before.items() if k in more)
    told.clear()
    gate.set()
    end = time.time() + 10
    while r.fixed is None and time.time() < end:
        time.sleep(0.02)
    assert told.is_set()
    assert t._region is r and r.fixed is not None and r.base != base
    fx = t.fixed_rows("chr1")
    after = _rows_at(t, 160_000, 220_000)
    for ix_t, ix in r.chunks.items():
        assert list(ix._lanes) == fx.rows_for(ix_t, ix)
    assert after


def test_a_tile_is_never_in_the_rows_without_its_rows():
    """A thread drawing while a tile was added found the tile before its rows were
    set (TypeError, swallowed: a picture tile went missing)."""
    T = 1000
    r = gt._BamRegion("chr1", 1, T)

    class _Chunks(dict):
        def __setitem__(self, k, ix):
            assert ix._lanes is not None
            super().__setitem__(k, ix)

    r.chunks = _Chunks()
    r.add_right(5, [_item(5000 + 30 * i, 5400 + 30 * i) for i in range(20)])
    r.add_left(4, [_item(4100, 5900), _item(4000, 4050)])
    assert len(r.query(0, 10 * T)) == 22


def test_decoded_reads_of_all_bam_tracks_share_one_memory_budget():
    """Each BAM track kept up to 800,000 decoded reads (six deep tracks: gigabytes).
    Now every track's cache shares one budget: the tile used longest ago, in any
    track, goes first, and the newest tile is always kept."""
    pool = gt._ReadMemory(budget=10 * gt._reads_bytes(list(range(100))))   # ten tiles
    a = gt._WindowCache(size=100, pool=pool)
    b = gt._WindowCache(size=100, pool=pool)
    tile = lambda: [_item(i, i) for i in range(100)]   # noqa: E731 - no aligned bases
    for k in range(6):
        a.put(("a", k), (tile(), False))
    a.get(("a", 0))                                    # used again: kept longer
    for k in range(6):
        b.put(("b", k), (tile(), False))
    assert pool.total <= pool.budget
    assert a.get(("a", 0)) is not None and a.get(("a", 1)) is None
    assert b.get(("b", 5)) is not None
    a.clear()
    b.clear()
    assert pool.total == 0


def test_packed_reads_count_at_their_size_until_drawn():
    """Compiled tiles keep reads packed (~400 bytes for a 150 bp read) and make Python
    objects only for the reads drawn. Counting every read as an object filled the
    shared budget at a third of it: eight RNA-seq tracks then dropped and re-read the
    same tiles on every zoom step (zooming took 160 ms a step instead of 40)."""
    n = 1000
    starts = np.arange(n, dtype=np.int64) * 10
    cols = (starts, starts + 150, np.zeros(n, np.int64), np.full(n, 60, np.int64))
    reads = gt._LazyReads(None, cols)
    packed = gt._reads_bytes(reads)
    assert packed == n * (gt._LAZY_READ_BYTES + 2 * 150)
    assert packed < 0.5 * (700 * n + 2 * 150 * n)          # the old count
    pool = gt._ReadMemory(budget=10**9)
    cache = gt._WindowCache(size=10, pool=pool)
    cache.put(("t", 0), (reads, False))
    assert pool.total == packed
    for k in range(200):                                   # drawn: objects made
        reads._memo[k] = object()
    assert cache.get(("t", 0))[0] is reads
    assert pool.total == packed + 200 * gt._ITEM_BYTES
    cache.clear()
    assert pool.total == 0
