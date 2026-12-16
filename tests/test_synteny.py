"""Two genomes linked by synteny: reading a PAF, mapping positions and genes, the
ribbon strip between the sides of a split window, following and copying a gene."""

from __future__ import annotations

from pathlib import Path

import pytest

from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import synteny as sy


def _paf_line(q, ql, qs, qe, strand, t, tl, ts, te, cigar=None) -> str:
    n = max(qe - qs, te - ts)
    cols = [q, ql, qs, qe, strand, t, tl, ts, te, n - 5, n, 60, "tp:A:P"]
    if cigar:
        cols.append("cg:Z:" + cigar)
    return "\t".join(map(str, cols)) + "\n"


@pytest.fixture
def paf(tmp_path) -> Path:
    # genome B (query) on genome A (target):
    #   A chr1 1000-3000 = B bchr1 500-2510, + strand, 10 bp inserted in B at A 2000
    #   A chr1 3500-5500 = B bchr2 0-2000, inverted
    p = tmp_path / "B_on_A.paf"
    p.write_text(_paf_line("bchr1", 5000, 500, 2510, "+", "chr1", 6000, 1000, 3000,
                           "1000M10I1000M")
                 + _paf_line("bchr2", 4000, 0, 2000, "-", "chr1", 6000, 3500, 5500,
                             "2000M")
                 + _paf_line("bchr1", 5000, 0, 400, "+", "chr1", 6000, 0, 400))  # short
    return p


A = {"chr1": 6000}
B = {"bchr1": 5000, "bchr2": 4000}


def test_paf_sides_are_found_from_the_names(paf):
    m = sy.SyntenyMap.read(paf, A, B)
    assert m.query_side == 1 and m.names == (["chr1"], ["bchr1", "bchr2"])
    assert len(m) == 2                     # the 400 bp alignment is left out
    flipped = sy.SyntenyMap.read(paf, B, A)
    assert flipped.query_side == 0
    assert flipped.map_pos(1, "chr1", 1000) == ("bchr1", 500, 1)
    with pytest.raises(sy.SyntenyError):
        sy.SyntenyMap.read(paf, {"x": 1}, {"y": 1})


def test_positions_map_base_by_base_through_the_cigar(paf):
    m = sy.SyntenyMap.read(paf, A, B)
    assert m.map_pos(0, "chr1", 1000) == ("bchr1", 500, 1)
    assert m.map_pos(0, "chr1", 2000) == ("bchr1", 1510, 1)     # after the insertion
    assert m.map_pos(1, "bchr1", 1505) == ("chr1", 2000, 1)     # inside it: its edge
    assert m.map_pos(0, "chr1", 3500) == ("bchr2", 1999, -1)    # inverted
    assert m.map_pos(1, "bchr2", 0) == ("chr1", 5499, -1)
    assert m.map_pos(0, "chr1", 3200)[0] == "bchr1"             # between: the nearest
    assert m.other_names(0, "chr1") == [("bchr1", 2000), ("bchr2", 2000)]


def test_blocks_overlap_and_chains(paf):
    m = sy.SyntenyMap.read(paf, A, B)
    b = m.blocks(0, "chr1", 2900, 3600)
    assert sorted(b.start.tolist()) == [1000, 3500]
    assert len(m.blocks(0, "chr1", 2900, 3600, other="bchr2")) == 1
    assert len(m.blocks(0, "chr1", 3100, 3400)) == 0
    c = m.blocks(0, "chr1", 0, 6000, chains=True)
    assert len(c) == 2 and sorted(c.strand.tolist()) == [-1, 1]


def test_a_gene_lifts_over_on_either_strand(paf):
    m = sy.SyntenyMap.read(paf, A, B)
    tr = gm.Transcript("t1", "+", exons=[(1100, 1200), (2100, 2200)],
                       cds=[(1150, 1200), (2100, 2150)])
    g = gm.Gene("g1", "chr1", transcripts=[tr])
    new, notes = sy.lift_gene(m, 0, g)
    assert new.seqid == "bchr1" and new.transcripts[0].strand == "+"
    assert new.transcripts[0].exons == [(600, 700), (1610, 1710)]
    assert new.transcripts[0].cds == [(650, 700), (1610, 1660)]
    assert notes == []
    tr2 = gm.Transcript("t2", "+", exons=[(3600, 3700), (3800, 3900)])
    new, _n = sy.lift_gene(m, 0, gm.Gene("g2", "chr1", transcripts=[tr2]))
    assert new.seqid == "bchr2" and new.transcripts[0].strand == "-"
    assert new.transcripts[0].exons == [(1600, 1700), (1800, 1900)]
    # across the insertion: the exon is longer on the other genome
    tr3 = gm.Transcript("t3", "+", exons=[(1950, 2050)])
    _g, notes = sy.lift_gene(m, 0, gm.Gene("g3", "chr1", transcripts=[tr3]))
    assert notes == ["Exon 1 is 10 bp longer."]
    with pytest.raises(sy.SyntenyError):
        sy.lift_gene(m, 0, gm.Gene("g4", "chr1", transcripts=[
            gm.Transcript("t4", "+", exons=[(3100, 3200)])]))


def test_a_gzipped_paf_keeps_its_cigars(paf, tmp_path):
    import gzip

    gz = tmp_path / "B_on_A.paf.gz"
    gz.write_bytes(gzip.compress(paf.read_bytes()))
    m = sy.SyntenyMap.read(gz, A, B)
    assert m.map_pos(0, "chr1", 2000) == ("bchr1", 1510, 1)


# ------------------------------------------------------------------ in the window


def _wait(qapp, cond, ms: int = 4000) -> bool:
    from PySide6.QtCore import QElapsedTimer

    t = QElapsedTimer()
    t.start()
    while not cond() and t.elapsed() < ms:
        qapp.processEvents()
    return cond()


@pytest.fixture
def isolated_settings(tmp_path, monkeypatch):
    from PySide6.QtCore import QSettings

    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope,
                      str(tmp_path / "settings"))
    QSettings().clear()
    yield
    QSettings().clear()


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


@pytest.fixture
def two_genomes(tmp_path, paf):
    a = tmp_path / "GenomeA.fa"
    a.write_text(">chr1\n" + "ACGT" * 1500 + "\n")
    b = tmp_path / "GenomeB.fa"
    b.write_text(">bchr1\n" + "ACGT" * 1250 + "\n>bchr2\n" + "ACGT" * 1000 + "\n")
    gff = tmp_path / "B.gff3"
    gff.write_text("bchr1\t.\tgene\t4001\t4500\t.\t+\t.\tID=bg1\n"
                   "bchr1\t.\tmRNA\t4001\t4500\t.\t+\t.\tID=bt1;Parent=bg1\n"
                   "bchr1\t.\texon\t4001\t4500\t.\t+\t.\tParent=bt1\n")
    session = tmp_path / "GenomeB.rvgb"     # a session (a FASTA opens alone)
    gt.write_session(session, b, [{"path": str(gff), "name": "B.gff3", "settings": {}}])
    return a, session


def _split(qapp, manager, a, b):
    manager.open_path(a)
    win = manager.windows[0]
    win.resize(1600, 1200)
    win.open_genome_in(b, "tab")           # two genome tabs; a in front
    win.activate(win._tab(0, win._panes[0]))
    return win


def _shown(qapp, win):
    assert _wait(qapp, lambda: all(t.loaded and t.panel.canvas.model is not None
                                   for t in win._visible_tabs()))
    return win._visible_tabs()


def test_ribbons_link_the_two_sides(qapp, manager, two_genomes, paf):
    from PySide6.QtCore import Qt

    a, b = two_genomes
    win = _split(qapp, manager, a, b)
    link = win.synteny_from_paf(str(paf), wait=True)
    top, bottom = _shown(qapp, win)        # the genome in front, the other one below
    assert top.reference == a and len(win._panes) == 2
    assert not win._panes[1].tabBar().isVisible()          # one tab row
    assert link is not None and link.ready and win.synteny is link
    assert win.splitter.orientation() == Qt.Orientation.Vertical
    assert win.splitter.widget(1) is link.strip
    assert link.tabs() == (top, bottom, 0)
    _wait(qapp, lambda: False, 200)
    # in step through the alignment: chr1 1500-2500 → bchr1 around 1000-2000
    top.panel.canvas.show_range(1500, 2500)
    qapp.processEvents()
    bc = bottom.panel.canvas
    assert bc.model.ref_id == "bchr1"
    mid = sum(bc.visible_span()) // 2
    assert abs(mid - 1510) < 60
    link._driven.clear()
    # the inverted block takes the other side to bchr2
    top.panel.canvas.show_range(4000, 5000)
    qapp.processEvents()
    assert bc.model.ref_id == "bchr2"
    link._driven.clear()
    top.panel.canvas.show_range(500, 3500)
    qapp.processEvents()
    link.strip.grab()                      # paints the ribbons
    assert link.strip._ribbons and link.strip._ribbons[0][1][3] == "bchr1"
    assert "chr1" in link.strip.describe(link.strip._ribbons[0][1])
    # remembered with the tabs
    assert win._layout()["synteny"]["paf"] == str(paf)
    # ribbons removed: the genome below is a tab of the row again
    win.remove_synteny()
    assert win.synteny is None and len(win._panes) == 1
    assert win.splitter.orientation() == Qt.Orientation.Horizontal
    assert len(win.genome_tabs()) == 2 and win.genome_tabs()[0].reference == a


def test_a_gene_is_copied_to_the_other_genome(qapp, manager, two_genomes, paf):
    a, b = two_genomes
    win = _split(qapp, manager, a, b)
    link = win.synteny_from_paf(str(paf), wait=True)
    top, bottom = _shown(qapp, win)
    tr = gm.Transcript("t1", "+", exons=[(1100, 1200), (2100, 2200)])
    gene = gm.Gene("gA1", "chr1", attrs={"Name": "GeneA1"}, transcripts=[tr])
    # no edit track on the other genome yet: nothing copied (it says how)
    assert link.copy_gene(top, gene) == []
    assert _wait(qapp, lambda: len(bottom.panel.canvas.tracks) > 0)
    bottom.panel.genes.start_editing(0)
    assert _wait(qapp, lambda: bottom.panel.genes.track() is not None)
    got = link.copy_gene(top, gene)
    assert got
    t = bottom.panel.genes.track()
    g, x = t.doc.find(got[0])
    assert g.seqid == "bchr1" and x.exons == [(600, 700), (1610, 1710)]
    assert "GenomeA.fa" in g.attrs.get("copied_from", "")
    assert bottom.panel.canvas.model.ref_id == "bchr1"


def test_the_ribbon_strip_notes_genomes_not_in_front(qapp, manager, two_genomes, paf,
                                                    tmp_path):
    a, b = two_genomes
    win = _split(qapp, manager, a, b)
    link = win.synteny_from_paf(str(paf), wait=True)
    _shown(qapp, win)
    c = tmp_path / "GenomeC.fa"
    c.write_text(">chr1\n" + "ACGT" * 100 + "\n")
    win.open_genome_in(c, "tab")           # on the side in front, over one of the two
    qapp.processEvents()
    assert link.tabs() is None
    _ribbons, note = link.strip._collect()
    assert "GenomeA.fa" in note and "GenomeB.fa" in note
