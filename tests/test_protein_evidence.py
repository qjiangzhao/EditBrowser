"""Proteins aligned to the genome (miniprot GFF) as evidence: the hits, the card's
protein line and the checks comparing a transcript's CDS with the best protein."""
from __future__ import annotations

from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import protein_evidence as pe
from editbrowser.backends.protein_evidence import ProteinHit


def _tx(cds, strand="+", exons=None):
    exons = exons or [(cds[0][0] - 50, cds[0][1])] + cds[1:-1] + [(cds[-1][0],
                                                                   cds[-1][1] + 50)] \
        if len(cds) > 1 else [(cds[0][0] - 50, cds[0][1] + 50)]
    return gm.Transcript("t1", strand, exons=exons, cds=list(cds))


def _hit(cds, name="P1", strand="+", qs=1, qe=None, qlen=None, ident=0.9):
    aa = sum(e - s for s, e in cds) // 3
    return ProteinHit(cds[0][0], cds[-1][1], strand, name, list(cds), ident, qs,
                      qe or aa, qlen or aa, "p.gff",
                      [(cds[k][1], cds[k + 1][0]) for k in range(len(cds) - 1)])


def _miniprot(path, rows):
    """rows: (protein, qlen, qstart0, qend, strand, cds parts 0-based)."""
    out = ["##gff-version 3"]
    for k, (name, qlen, qs, qe, strand, cds) in enumerate(rows, 1):
        s, e = cds[0][0], cds[-1][1]
        out.append(f"##PAF\t{name}\t{qlen}\t{qs}\t{qe}\t{strand}\tchr1\t6000\t{s}\t{e}\t1\t1\t0")
        out.append(f"chr1\tminiprot\tmRNA\t{s + 1}\t{e}\t500\t{strand}\t.\t"
                   f"ID=MP{k:06d};Rank=1;Identity=0.9200;Target={name} {qs + 1} {qe}")
        for a, b in cds:
            out.append(f"chr1\tminiprot\tCDS\t{a + 1}\t{b}\t500\t{strand}\t0\t"
                       f"Parent=MP{k:06d};Rank=1;Target={name} 1 2")
    path.write_text("\n".join(out) + "\n")
    return path


def test_a_matching_protein_agrees_and_gives_no_warning():
    cds = [(1100, 1200), (1400, 1505)]
    t = _tx(cds)
    hits = [_hit(cds)]
    assert pe.check(t, hits) == []
    assert pe.summary(t, hits) == "Protein P1: 100% of it aligned, 90% identity, CDS agrees"
    assert pe.summary(t, []) == "No protein matches the CDS"
    assert pe.summary(t, None) is None              # no protein track: no line


def test_protein_going_on_past_the_cds_on_either_strand():
    cds = [(1100, 1200), (1400, 1505)]
    longer = [(1040, 1200), (1400, 1505)]           # 60 bp more on the left
    got = [i.text for i in pe.check(_tx(cds), [_hit(longer)])]
    assert got == ["Protein P1 starts 20 aa earlier (start missing, or gene split)"]
    got = [i.text for i in pe.check(_tx(cds, "-"), [_hit(longer, strand="-")])]
    assert got == ["Protein P1 goes on 20 aa further (end missing, or gene split)"]
    # the other strand's protein is not this gene's
    assert pe.check(_tx(cds), [_hit(longer, strand="-")]) == []


def test_cds_going_on_past_a_complete_protein():
    cds = [(1000, 1200), (1400, 1505)]
    prot = [(1100, 1200), (1400, 1505)]
    got = [i.text for i in pe.check(_tx(cds), [_hit(prot)])]
    assert got == ["CDS starts 33 aa before protein P1 (start too early?)"]
    # a protein aligned only from its middle says nothing about our start
    assert pe.check(_tx(cds), [_hit(prot, qs=40, qlen=200)]) == []


def test_introns_one_has_and_the_other_not():
    cds = [(1100, 1505)]
    prot = [(1100, 1200), (1400, 1505)]
    t = _tx(cds)
    got = [i.text for i in pe.check(t, [_hit(prot)])]
    assert got == ["Protein P1 splices 1,201–1,400; the model does not"]
    got = [i.text for i in pe.check(_tx(prot), [_hit(cds)])]
    assert got == ["Intron 1,201–1,400 not in protein P1"]
    # a frameshift (short gap) in the protein's CDS is not an intron
    hit = pe._hit_of(gt.TrackItem(1100, 1505, "+", "MP1", "mRNA",
                                  info={"Target": "P1 1 130"},
                                  thick=[(1100, 1300), (1302, 1505)]), {}, "x")
    assert hit.cds == [(1100, 1505)] and hit.introns == []
    assert pe.check(t, [hit]) == []


def test_two_proteins_on_two_halves_mean_two_genes_joined():
    cds = [(1000, 1300), (1600, 1900)]
    a, b = _hit([(1000, 1300)], "PA"), _hit([(1600, 1900)], "PB")
    got = [i.text for i in pe.check(_tx(cds), [a, b])]
    assert got[0] == "Proteins PA and PB match separate parts: maybe two genes"
    assert not any(x.startswith("CDS goes on") for x in got)


def test_protein_track_from_a_miniprot_gff(tmp_path):
    p = _miniprot(tmp_path / "prot.gff", [("P1", 80, 0, 80, "+",
                                           [(1040, 1200), (1400, 1480)])])
    t = gt.open_track(p)
    assert pe.protein_tracks([t]) == [t]
    hits = pe.protein_hits([t], "chr1", 1000, 1600)
    assert [(h.protein, h.qlen, h.qstart, h.qend, h.cds) for h in hits] == \
        [("P1", 80, 1, 80, [(1040, 1200), (1400, 1480)])]
    assert pe.protein_hits([t], "chr1", 3000, 3100) == []
    assert pe.protein_hits([], "chr1", 1000, 1600) is None
    # an ordinary gene GFF is not a protein track; an EST match without CDS neither
    g = tmp_path / "genes.gff3"
    g.write_text("chr1\t.\tgene\t1001\t1600\t.\t+\t.\tID=g1\n"
                 "chr1\t.\tmRNA\t1001\t1600\t.\t+\t.\tID=t1;Parent=g1\n"
                 "chr1\t.\texon\t1001\t1600\t.\t+\t.\tParent=t1\n"
                 "chr1\t.\tcDNA_match\t2001\t2600\t.\t+\t.\tID=m1;Target=est1 1 600\n")
    assert pe.protein_tracks([gt.open_track(g)]) == []


def test_check_transcript_takes_proteins_and_keys_them_apart():
    cds = [(1100, 1200), (1400, 1505)]
    t = _tx(cds)
    hits = [_hit([(1040, 1200), (1400, 1505)])]
    got = gm.check_transcript(t, None, None, prot=hits)
    assert [i.text for i in got] == ["Protein P1 starts 20 aa earlier (start missing, "
                                     "or gene split)"]
    assert gm.issue_key(got[0]).startswith("protein:")
    assert gm.check_transcript(t, None, None) == []
    from editbrowser.widgets.gene_review import issue_kind
    assert issue_kind(got[0].text) == "protein"
    assert issue_kind("Intron 1,201–1,400 not in protein P1") == "protein"


def test_split_partner_names_the_other_gene():
    a = gm.Gene("g1", "chr1", transcripts=[_tx([(1100, 1400)])])
    b = gm.Gene("g2", "chr1", attrs={"Name": "GeneB"},
                transcripts=[gm.Transcript("t2", "+", exons=[(1600, 2000)],
                                           cds=[(1650, 1950)])])
    hits = [_hit([(1100, 1400), (1650, 1950)])]
    assert pe.split_partner(a.transcripts[0], hits, [a, b]) == "GeneB"
    assert pe.split_partner(a.transcripts[0], [_hit([(1100, 1400)])], [a, b]) is None


def test_card_shows_the_protein_line_and_warning(qapp, tmp_path):
    from tests.test_gene_editor import _track, _wait  # noqa: F401 - fixtures' helpers
    from editbrowser.widgets import contig_view as cv

    seq = list("C" * 6000)
    seq[1100:1103] = "ATG"
    seq[1200:1202] = "GT"
    seq[1398:1400] = "AG"
    seq[1501:1504] = "TAA"
    seq = "".join(seq)
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    ann = tmp_path / "ann.gff3"
    ann.write_text("chr1\t.\tgene\t1001\t1600\t.\t+\t.\tID=g1;Name=GeneA\n"
                   "chr1\t.\tmRNA\t1001\t1600\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t1001\t1200\t.\t+\t.\tParent=t1\n"
                   "chr1\t.\texon\t1401\t1600\t.\t+\t.\tParent=t1\n"
                   "chr1\t.\tCDS\t1101\t1200\t.\t+\t0\tParent=t1\n"
                   "chr1\t.\tCDS\t1401\t1504\t.\t+\t2\tParent=t1\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    try:
        _wait(qapp, panel, 1)
        panel.genes.start_editing(0)
        _wait(qapp, panel, 2)
        panel.canvas.show_range(800, 1800)
        qapp.processEvents()
        t = _track(panel)
        t.select("t1")
        panel.genes.refresh()
        p = panel.genes.panel
        rows = [p.issues.item(i).text() for i in range(p.issues.count())]
        assert not any("rotein" in r for r in rows)            # no protein track: off
        prot = _miniprot(tmp_path / "prot.gff",
                         [("P1", 88, 0, 88, "+", [(1040, 1200), (1400, 1504)])])
        panel.canvas.add_track(gt.open_track(prot))
        qapp.processEvents()
        panel.genes.refresh()
        rows = [p.issues.item(i).text() for i in range(p.issues.count())]
        assert any(r.startswith("Protein P1 starts 20 aa earlier") for r in rows)
        assert "Protein P1: 100% of it aligned, 92% identity" in p.evidence.text()
        g = panel.genes
        g.review.schedule()
        g.review.finish_now()
        kinds = {k for fs in g.review.flags.values() for f in fs if f.tid == "t1"
                 for k in f.kinds}
        assert "protein" in kinds
        c = panel.canvas
        it = next(x for x, _row in t.fetch(c.model.ref_id, 1000, 1600)
                  if x.info.get("_tid") == "t1")
        assert c._gene_flagged(t, it, support=None)
        assert "protein" in t._flag_kinds["t1"]
        # double-click the ✕ protein line: the protein lies on t1's exons, so the CDS
        # is taken from it
        t.select("t1")
        panel.genes.refresh()
        row = next(p.issues.item(i) for i in range(p.issues.count())
                   if p.issues.item(i).text().startswith("Protein P1"))
        assert "Double-click to take the CDS from protein P1: 1,041–1,504" in row.toolTip()
        p._fix_issue(row)
        gene = t.doc.genes["g1"]
        assert len(gene.transcripts) == 1
        assert gene.transcripts[0].cds == [(1040, 1200), (1400, 1504)]
        panel.genes.undo()
        # a protein with an exon t1 lacks: its model joins the gene as an isoform
        panel.canvas.remove_track(panel.canvas.tracks.index(
            next(x for x in panel.canvas.tracks if x.path == prot)))
        prot2 = _miniprot(tmp_path / "prot2.gff",
                          [("P2", 98, 0, 98, "+", [(1040, 1200), (1300, 1330),
                                                    (1400, 1504)])])
        panel.canvas.add_track(gt.open_track(prot2))
        qapp.processEvents()
        t.select("t1")
        panel.genes.refresh()
        row = next(p.issues.item(i) for i in range(p.issues.count())
                   if p.issues.item(i).text().startswith("Protein P2"))
        assert "Double-click to add protein P2's model" in row.toolTip()
        p._fix_issue(row)
        gene = t.doc.genes["g1"]
        assert len(gene.transcripts) == 2
        assert gene.transcripts[1].exons == [(1040, 1200), (1300, 1330), (1400, 1504)]
    finally:
        panel.close()


def test_cds_fix_when_only_the_cds_ends_differ():
    t = gm.Transcript("t1", "+", exons=[(1000, 1200), (1400, 1600)],
                      cds=[(1100, 1200), (1400, 1505)])
    hit = _hit([(1040, 1200), (1400, 1502)])
    seq = "C" * 1502 + "TAA" + "C" * 500
    assert pe.cds_fix(t, hit, lambda s, e: seq[s:e]) == (1040, 1505)   # + its stop
    assert pe.cds_fix(t, hit) == (1040, 1502)
    # the protein has an exon the model lacks: no CDS fix (add it as an isoform)
    other = _hit([(1040, 1200), (1300, 1350), (1400, 1502)])
    assert pe.cds_fix(t, other) is None
    assert pe.cds_fix(t, _hit([(1100, 1200), (1400, 1505)])) is None   # same already


def test_card_names_the_gene_a_protein_also_covers():
    from editbrowser.widgets.gene_editor import name_split_partner

    class _Doc:
        def __init__(self, genes):
            self.genes = genes

        def genes_on(self, seqid):
            return list(self.genes)

    class _Track:
        def __init__(self, doc):
            self.doc = doc

    a = gm.Gene("g1", "chr1", transcripts=[gm.Transcript("t1", "+", exons=[(1000, 1500)],
                                                         cds=[(1100, 1400)])])
    b = gm.Gene("g2", "chr1", attrs={"Name": "GeneB"},
                transcripts=[gm.Transcript("t2", "+", exons=[(1600, 2000)],
                                           cds=[(1650, 1950)])])
    hits = [_hit([(1100, 1400), (1650, 1950)])]
    t = a.transcripts[0]
    issues = pe.check(t, hits)
    assert issues[0].text == ("Protein P1 goes on 100 aa further (end missing, or gene "
                              "split)")
    got = name_split_partner(t, a, hits, _Track(_Doc([a, b])), issues)
    assert got[0].text == ("Protein P1 goes on 100 aa further (end missing, or gene "
                           "split: it covers GeneB too)")
    assert name_split_partner(t, a, hits, _Track(_Doc([a])), issues) == issues
