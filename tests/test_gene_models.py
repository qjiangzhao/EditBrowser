"""Editing gene models: reading, every kind of edit, undo, the journal and saving."""

from __future__ import annotations

import json

import pytest

from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt

#         0         1         2         3         4         5
#         012345678901234567890123456789012345678901234567890123456789
GENOME = ("CCCCATGAAACCCGTCCCCCCCCCAGTTTGGGTAACCCCCCCCCCCCCCCCCCCCCCCCC")
GFF = """##gff-version 3
# a comment that stays
chr1\t.\tgene\t5\t36\t.\t+\t.\tID=g1;Name=GeneA
chr1\t.\tmRNA\t5\t36\t.\t+\t.\tID=t1;Parent=g1;Name=A.1;Note=kept%3Bhere
chr1\t.\texon\t5\t13\t.\t+\t.\tID=e1;Parent=t1
chr1\t.\texon\t26\t36\t.\t+\t.\tID=e2;Parent=t1
chr1\t.\tCDS\t5\t13\t.\t+\t0\tID=c1;Parent=t1
chr1\t.\tCDS\t26\t34\t.\t+\t0\tID=c1;Parent=t1
chr1\t.\tpolyA_site\t36\t36\t.\t+\t.\tParent=t1
chr1\t.\trepeat_region\t40\t50\t.\t+\t.\tID=r1
chr1\t.\tgene\t52\t58\t.\t-\t.\tID=g2
chr1\t.\tmRNA\t52\t58\t.\t-\t.\tID=t2;Parent=g2
chr1\t.\texon\t52\t58\t.\t-\t.\tID=e3;Parent=t2
"""


def fetch(s, e):
    return GENOME[max(0, s):max(0, e)]


@pytest.fixture
def doc(tmp_path):
    p = tmp_path / "a.gff3"
    p.write_text(GFF)
    return gm.GeneDocument(p)


def test_reads_genes_and_transcripts(doc):
    assert sorted(doc.genes) == ["g1", "g2"]
    g, t = doc.find("t1")
    assert g.name == "GeneA" and t.name == "A.1"
    assert t.exons == [(4, 13), (25, 36)]
    assert t.cds == [(4, 13), (25, 34)]
    assert t.introns() == [(13, 25)]


def test_an_untouched_file_comes_back_line_for_line(doc):
    assert doc.text() == GFF


def test_only_the_edited_gene_is_written_anew(doc):
    doc.set_exon_edge("t1", 1, "end", 38)
    text = doc.text()
    assert "# a comment that stays" in text
    assert "ID=r1" in text and "ID=e3;Parent=t2" in text      # the rest as it was
    assert "ID=e1;Parent=t1" not in text
    assert "chr1\t.\texon\t26\t38\t.\t+\t.\tID=t1.exon2;Parent=t1" in text
    assert "Note=kept%3Bhere" in text and "polyA_site" in text
    assert "chr1\t.\tgene\t5\t38\t" in text                    # the gene grew with it


def test_exon_edge_cannot_cross_a_neighbour(doc):
    with pytest.raises(gm.EditError):
        doc.set_exon_edge("t1", 0, "end", 25)
    with pytest.raises(gm.EditError):
        doc.set_exon_edge("t1", 1, "start", 13)
    assert doc.find("t1")[1].exons == [(4, 13), (25, 36)]


def test_cds_follows_the_exons(doc):
    # without a reference: clip the old CDS to the new exons (legacy behaviour)
    doc.set_exon_edge("t1", 1, "start", 27)
    assert doc.find("t1")[1].cds == [(4, 13), (27, 34)]
    doc.set_exon_edge("t1", 0, "start", 1)      # a longer UTR leaves the CDS alone
    assert doc.find("t1")[1].cds == [(4, 13), (27, 34)]


def test_moving_an_intron_redoes_cds_prediction(tmp_path):
    # ATG AAC | CCG TAA over GT..AG; changing the intron re-runs longest ORF in the
    # same undo step as the structure edit (not a separate "Predict CDS").
    genome = "TTATGAAC" + "GTTTTTAG" + "CCGTAATT"
    p = tmp_path / "a.gff3"
    p.write_text("c\t.\tgene\t1\t24\t.\t+\t.\tID=g\n"
                 "c\t.\tmRNA\t1\t24\t.\t+\t.\tID=t;Parent=g\n"
                 "c\t.\texon\t1\t8\t.\t+\t.\tParent=t\n"
                 "c\t.\texon\t17\t24\t.\t+\t.\tParent=t\n")
    d = gm.GeneDocument(p)
    f = lambda s, e: genome[s:e]                        # noqa: E731
    d.predict_cds("t", f)
    before = d.find("t")[1].cds
    assert before == [(2, 8), (16, 22)]
    d.set_intron("t", 0, 5, 17, fetch=f)
    after = d.find("t")[1].cds
    assert after != before and d.find("t")[1].exons == [(0, 5), (17, 24)]
    assert d.done[-1].label == "Move intron"
    d.undo()
    assert d.find("t")[1].cds == before


def test_undo_and_redo_restore_the_lines(doc):
    doc.delete_exon("t1", 0)
    doc.delete_transcript("t2")
    assert "g2" not in doc.genes
    assert doc.undo() == "Delete transcript"
    assert doc.undo() == "Delete exon"
    assert doc.text() == GFF
    assert doc.redo() == "Delete exon"
    assert len(doc.find("t1")[1].exons) == 1
    assert doc.can_redo()
    doc.flip_strand("t2")
    assert not doc.can_redo()


def test_exon_commands(doc):
    doc.add_exon("t1", 16, 20)
    assert doc.find("t1")[1].exons == [(4, 13), (16, 20), (25, 36)]
    doc.merge_exons("t1", 1)
    assert doc.find("t1")[1].exons == [(4, 13), (16, 36)]
    doc.split_exon("t1", 22, 24)
    assert doc.find("t1")[1].exons == [(4, 13), (16, 22), (24, 36)]
    with pytest.raises(gm.EditError):
        doc.split_exon("t1", 4, 6)
    with pytest.raises(gm.EditError):
        doc.delete_exon("t2", 0)


def test_cds_commands(doc):
    doc.clear_cds("t1")
    assert not doc.find("t1")[1].cds
    doc.set_cds_bound("t1", 7, "start")
    doc.set_cds_bound("t1", 30, "stop")
    assert doc.find("t1")[1].cds == [(7, 13), (25, 31)]
    with pytest.raises(gm.EditError):
        doc.set_cds_bound("t1", 18, "start")      # in the intron
    doc.set_cds_bound("t2", 56, "start")          # minus strand: first base is the right end
    assert doc.find("t2")[1].cds == [(51, 57)]


def test_longest_orf():
    assert gm.longest_orf("CCATGAAATAACC") == (2, 11)
    assert gm.longest_orf("CCATGAAA") == (2, 8)         # runs off the end
    assert gm.longest_orf("CCCCCC") is None


def test_predict_cds_across_an_intron(tmp_path):
    #  ATG AAC | CCG TAA spliced over an intron of GT..AG
    genome = "TTATGAAC" + "GTTTTTAG" + "CCGTAATT"
    p = tmp_path / "a.gff3"
    p.write_text("c\t.\tgene\t1\t24\t.\t+\t.\tID=g\n"
                 "c\t.\tmRNA\t1\t24\t.\t+\t.\tID=t;Parent=g\n"
                 "c\t.\texon\t1\t8\t.\t+\t.\tParent=t\n"
                 "c\t.\texon\t17\t24\t.\t+\t.\tParent=t\n")
    d = gm.GeneDocument(p)
    f = lambda s, e: genome[s:e]                        # noqa: E731
    d.predict_cds("t", f)
    t = d.find("t")[1]
    assert t.cds == [(2, 8), (16, 22)]
    assert t.protein(f) == "MNP*"
    assert gm.check_transcript(t, f) == []
    assert "CDS\t17\t22\t.\t+\t0" in d.text()


def test_predict_cds_on_the_minus_strand(tmp_path):
    genome = gm.reverse_complement("TTATGAACCCGTAATT")
    p = tmp_path / "a.gff3"
    p.write_text("c\t.\tgene\t1\t16\t.\t-\t.\tID=g\n"
                 "c\t.\tmRNA\t1\t16\t.\t-\t.\tID=t;Parent=g\n"
                 "c\t.\texon\t1\t16\t.\t-\t.\tParent=t\n")
    d = gm.GeneDocument(p)
    f = lambda s, e: genome[s:e]                        # noqa: E731
    d.predict_cds("t", f)
    t = d.find("t")[1]
    assert t.protein(f) == "MNP*"
    assert "five_prime_UTR\t15\t16" in d.text() and "three_prime_UTR\t1\t2" in d.text()


def test_phases_on_written_cds(tmp_path):
    p = tmp_path / "a.gff3"
    p.write_text("c\t.\tmRNA\t1\t30\t.\t+\t.\tID=t\n"
                 "c\t.\tCDS\t1\t10\t.\t+\t0\tParent=t\n"
                 "c\t.\tCDS\t21\t30\t.\t+\t2\tParent=t\n")
    d = gm.GeneDocument(p)
    d.set_tag("t", "TBD")
    lines = [ln.split("\t") for ln in d.text().splitlines() if "\tCDS\t" in ln]
    assert [ln[7] for ln in lines] == ["0", "2"]


def test_splice_sites_and_checks(doc):
    t = doc.find("t1")[1]
    site = gm.splice_sites(t, fetch)[0]
    assert (site.donor, site.acceptor) == ("GT", "CA") and not site.canonical
    texts = [i.text for i in gm.check_transcript(t, fetch)]
    assert any("not GT…AG" in x for x in texts)


def test_missing_read_support_is_an_issue_only_when_rna_is_loaded():
    t = gm.Transcript("x", "+", exons=[(0, 10), (20, 30)])
    intron = (10, 20)
    assert gm.check_transcript(t, None) == []
    assert gm.check_transcript(t, None, support=None) == []
    texts = [i.text for i in gm.check_transcript(t, None, support={})]
    assert any("no read support" in x for x in texts)
    assert gm.check_transcript(t, None, support={intron: 3}) == []


def test_splice_sites_on_the_minus_strand():
    t = gm.Transcript("x", "-", exons=[(0, 4), (12, 16)])
    seq = "AAAACTGGGGACAAAA"       # the intron reads CT…AC here: GT…AG on the minus strand
    site = gm.splice_sites(t, lambda s, e: seq[s:e])[0]
    assert (site.donor, site.acceptor, site.canonical) == ("GT", "AG", True)


def test_only_gt_ag_is_canonical_unless_extras_are_allowed():
    t = gm.Transcript("x", "+", exons=[(0, 4), (12, 16)], kind="transcript")
    # intron 4–12: GC…AG
    seq = "AAAAGCXXXXAGAAAA"
    fetch = lambda s, e: seq[s:e]
    site = gm.splice_sites(t, fetch)[0]
    assert (site.donor, site.acceptor) == ("GC", "AG") and not site.canonical
    assert any("not GT…AG" in i.text for i in gm.check_transcript(t, fetch))
    want = gm.resolve_canonical_sites(accept_gc_ag=True)
    site = gm.splice_sites(t, fetch, allowed=want)[0]
    assert site.canonical and gm.check_transcript(t, fetch, allowed=want) == []
    # AT–AC stays wrong until that option is on
    seq2 = list("AAAAGTXXXXAGAAAA")
    seq2[4:6], seq2[10:12] = list("AT"), list("AC")
    fetch2 = lambda s, e, s2="".join(seq2): s2[s:e]
    assert not gm.splice_sites(t, fetch2, allowed=want)[0].canonical
    both = gm.resolve_canonical_sites(accept_gc_ag=True, accept_at_ac=True)
    assert gm.splice_sites(t, fetch2, allowed=both)[0].canonical
    assert gm.format_splice_pairs(both) == "GT…AG / GC…AG / AT…AC"


def test_internal_stop_and_frame_are_flagged():
    seq = "ATGTAAAAAC"
    t = gm.Transcript("x", "+", exons=[(0, 10)], cds=[(0, 10)])
    texts = " ".join(i.text for i in gm.check_transcript(t, lambda s, e: seq[s:e]))
    assert "Stop codon inside" in texts and "whole number" in texts


def test_new_copy_rename_and_delete(doc):
    tid = doc.new_gene("chr1", "+", [(40, 50)], name="My gene")
    g, t = doc.find(tid)
    assert g.id == "My_gene" and g.name == "My gene"
    copy_id = doc.copy_transcript("t1")
    assert doc.find(copy_id)[0].id == "g1"
    doc.rename_transcript("t1", "A.renamed")
    assert "ID=A.renamed.exon1;Parent=A.renamed" in doc.text()
    assert "polyA_site\t36\t36\t.\t+\t.\tParent=A.renamed" in doc.text()
    with pytest.raises(gm.EditError):
        doc.rename_transcript(copy_id, "A.renamed")
    doc.rename_gene("g1", "G1")
    assert doc.find(copy_id)[0].id == "G1"


def test_a_new_gene_lands_in_order(doc):
    doc.new_gene("chr1", "+", [(37, 39)], name="mid")
    ids = [ln.split("ID=")[1].split(";")[0] for ln in doc.text().splitlines()
           if "\tgene\t" in ln]
    assert ids == ["g1", "mid", "g2"]
    doc.new_gene("chr2", "-", [(1, 5)], name="elsewhere")
    assert "chr2\tEditBrowser\tgene\t2\t5" in doc.text()


def test_split_and_merge(doc):
    new = doc.split_transcript("t1", 20)
    g1, t1 = doc.find("t1")
    g2, t2 = doc.find(new)
    assert t1.exons == [(4, 13)] and t2.exons == [(25, 36)]
    assert g1.id != g2.id and not t1.cds and not t2.cds     # the CDS was across the cut
    doc.merge_transcripts(["t1", new])
    assert doc.find("t1")[1].exons == [(4, 13), (25, 36)]
    assert g2.id not in doc.genes
    with pytest.raises(gm.EditError):
        doc.merge_transcripts(["t1", "t2"])                 # other strand


def test_merge_genes(doc):
    doc.merge_genes(["g1", "g2"])
    assert doc.find("t2")[0].id == "g1" and "g2" not in doc.genes


def test_attributes_and_tags(doc):
    doc.set_attributes("t1", {"Note": "a;b", "Name": "New"})
    assert "Note=a%3Bb" in doc.text()
    doc.set_tag("t1", "TBD")
    assert doc.find("t1")[1].tag == "TBD"
    assert "status=TBD" in doc.text()


def test_save_and_read_again(doc):
    doc.set_exon_edge("t1", 1, "end", 38)
    assert doc.unsaved == 1
    doc.save()
    assert doc.unsaved == 0
    again = gm.GeneDocument(doc.path)
    assert again.find("t1")[1].exons == [(4, 13), (25, 38)]
    assert again.text() == doc.text()
    assert not again.unsaved


def test_the_journal_brings_back_unsaved_edits(doc):
    doc.delete_exon("t1", 0)
    doc.set_tag("t2", "TBD")
    doc.undo()
    again = gm.GeneDocument(doc.path)          # as if the app had stopped here
    assert len(again.find("t1")[1].exons) == 1
    assert not again.find("t2")[1].tag
    assert again.unsaved == 3
    assert again.can_undo() and again.can_redo()
    assert again.redo()
    assert again.find("t2")[1].tag == "TBD"


def test_undo_goes_back_past_a_save_and_a_restart(doc):
    doc.delete_exon("t1", 0)
    doc.save()
    again = gm.GeneDocument(doc.path)
    assert again.undo() == "Delete exon"
    assert len(again.find("t1")[1].exons) == 2


def test_a_half_written_journal_line_is_ignored(doc):
    doc.delete_exon("t1", 0)
    import sqlite3

    con = sqlite3.connect(str(doc.journal.path), isolation_level=None)
    con.execute("INSERT INTO edit_log(entry) VALUES (?)", ('{"kind": "edit", "lab',))
    con.close()
    assert len(gm.GeneDocument(doc.path).find("t1")[1].exons) == 1


def test_journal_is_a_readable_record(doc):
    doc.delete_exon("t1", 0)
    rows = [json.loads(x) for x in doc.journal.text().splitlines()]
    assert [r["kind"] for r in rows] == ["saved", "edit"]
    assert rows[1]["label"] == "Delete exon" and rows[1]["time"]
    assert rows[1]["after"]["g1"]["transcripts"][0]["exons"] == [[25, 36]]


def test_a_file_changed_elsewhere_sets_the_history_aside(doc):
    doc.delete_exon("t1", 0)
    doc.path.write_text(GFF.replace("GeneA", "GeneB"))
    again = gm.GeneDocument(doc.path)
    assert again.genes["g1"].name == "GeneB" and not again.can_undo()
    assert any("set aside" in w for w in again.warnings)


def test_gtf_is_read_and_written_as_gff3(tmp_path):
    p = tmp_path / "a.gtf"
    p.write_text(
        'c\t.\tgene\t1\t40\t.\t+\t.\tgene_id "G"; gene_name "Foo";\n'
        'c\t.\ttranscript\t1\t40\t.\t+\t.\tgene_id "G"; transcript_id "T";\n'
        'c\t.\texon\t1\t10\t.\t+\t.\tgene_id "G"; transcript_id "T"; exon_number "1";\n'
        'c\t.\texon\t21\t40\t.\t+\t.\tgene_id "G"; transcript_id "T"; exon_number "2";\n'
        'c\t.\tCDS\t4\t10\t.\t+\t0\tgene_id "G"; transcript_id "T";\n'
        'c\t.\tCDS\t21\t30\t.\t+\t2\tgene_id "G"; transcript_id "T";\n'
        'c\t.\tstop_codon\t31\t33\t.\t+\t0\tgene_id "G"; transcript_id "T";\n')
    d = gm.GeneDocument(p, journal=False)
    g, t = d.find("T")
    assert g.name == "Foo" and t.exons == [(0, 10), (20, 40)]
    assert t.cds == [(3, 10), (20, 33)]
    target = gm.start_curation(p)
    assert target.name == "a.eb_curated.gff3"
    assert gm.GeneDocument(target).find("T")[1].cds == [(3, 10), (20, 33)]


def test_gtf_without_transcript_lines(tmp_path):
    p = tmp_path / "a.gtf"
    p.write_text('c\t.\texon\t1\t10\t.\t-\t.\tgene_id "G"; transcript_id "T";\n')
    assert gm.GeneDocument(p, journal=False).find("T")[1].strand == "-"


def test_other_shapes_of_gff3(tmp_path):
    p = tmp_path / "a.gff3"
    p.write_text(
        "c\t.\tgene\t1\t30\t.\t+\t.\tID=direct\n"       # CDS right under the gene
        "c\t.\tCDS\t1\t30\t.\t+\t0\tParent=direct\n"
        "c\t.\tmRNA\t40\t60\t.\t+\t.\tID=lonely\n"      # no gene line
        "c\t.\tCDS\t41\t50\t.\t+\t0\tParent=lonely\n"
        "c\t.\tfive_prime_UTR\t40\t40\t.\t+\t.\tParent=lonely\n"
        "c\t.\tthree_prime_UTR\t51\t60\t.\t+\t.\tParent=lonely\n"
        "c\t.\tgene\t70\t90\t.\t+\t.\tID=shared\n"
        "c\t.\tmRNA\t70\t90\t.\t+\t.\tID=s1;Parent=shared\n"
        "c\t.\tmRNA\t70\t90\t.\t+\t.\tID=s2;Parent=shared\n"
        "c\t.\texon\t70\t90\t.\t+\t.\tParent=s1,s2\n"
        "##FASTA\n>c\nACGT\n")
    d = gm.GeneDocument(p, journal=False)
    assert d.find("direct.t1")[1].exons == [(0, 30)]
    assert d.find("lonely")[1].exons == [(39, 60)]
    assert d.find("s2")[1].exons == [(69, 90)]
    assert d.text().endswith("##FASTA\n>c\nACGT\n")
    assert d.text() == "##gff-version 3\n" + p.read_text()
    d.delete_transcript("s1")
    assert d.find("s2")[1].exons == [(69, 90)]
    assert "s1" not in d.text()
    assert d.text().endswith("##FASTA\n>c\nACGT\n")


def test_a_file_without_genes_is_refused(tmp_path):
    p = tmp_path / "a.gff3"
    p.write_text("c\t.\trepeat_region\t1\t30\t.\t+\t.\tID=r\n")
    with pytest.raises(gm.gt.TrackError):
        gm.GeneDocument(p)


def test_start_curation_keeps_the_source_and_resumes(tmp_path):
    source = tmp_path / "ann.gff3"
    source.write_text(GFF)
    work = gm.start_curation(source)
    assert work.name == "ann.eb_curated.gff3" and work.read_text() == GFF
    d = gm.GeneDocument(work)
    d.delete_exon("t1", 0)
    d.save()
    assert source.read_text() == GFF
    assert gm.start_curation(source) == work
    assert len(gm.GeneDocument(work).find("t1")[1].exons) == 1


def test_blocks_of_closes_small_deletions():
    from editbrowser.backends.genome_tracks import TrackItem

    it = TrackItem(0, 500, "+", blocks=[(0, 100, 0), (103, 200, 0), (400, 500, 0)])
    assert gm.blocks_of(it) == [(0, 200), (400, 500)]


def test_track_follows_the_edits(tmp_path):
    p = tmp_path / "ann.eb_curated.gff3"
    p.write_text(GFF)
    t = gm.GeneEditTrack(p)
    assert t.name == "ann (editing)" and t.settings["editable"]
    assert len([it for it, _r in t.fetch("chr1", 0, 60) if "_tid" in it.info]) == 2
    t.select("t1", exon=1)
    t.doc.delete_exon("t1", 0)
    t.sync()
    assert t.exon is None
    assert [it.blocks for it, _r in t.fetch("chr1", 0, 20) if "_tid" in it.info] == []
    t.doc.delete_transcript("t1")
    t.sync()
    assert not t.selected
    tid = t.doc.new_gene("chr9", "+", [(0, 10)])
    t.sync()
    assert [it.info.get("_tid") for it, _r in t.fetch("chr9", 0, 10)] == [None, tid]
    assert t.neighbour_gene("chr1", 0, 1).id == "g2"
    assert t.search("g2")[0][0][1].info.get("_gid") == "g2"      # the gene first


def test_two_views_of_one_working_copy_share_its_edits(tmp_path):
    """A second view of the same file (a split side) edits the same document: an
    edit or an undo made through one shows in the other once it catches up, and the
    journal is written once. A file changed outside is read again."""
    p = tmp_path / "ann.eb_curated.gff3"
    p.write_text(GFF)
    a = gm.GeneEditTrack(p)
    b = gm.GeneEditTrack(p)
    assert a.doc is b.doc and not b.behind()
    a.doc.delete_transcript("t1")
    a.sync()
    assert b.behind()
    assert any(it.info.get("_tid") == "t1" for it, _r in b.fetch("chr1", 0, 60))
    assert b.catch_up() and not b.behind()
    assert not any(it.info.get("_tid") == "t1" for it, _r in b.fetch("chr1", 0, 60))
    b.doc.undo()                      # undone from the other view
    b.sync()
    assert a.catch_up()
    assert any(it.info.get("_tid") == "t1" for it, _r in a.fetch("chr1", 0, 60))
    a.doc.save()
    assert gm.GeneEditTrack(p).doc is a.doc        # saved: still the same file
    p.write_text(GFF + "chr2\t.\tgene\t1\t30\t.\t+\t.\tID=gx\n")
    assert gm.GeneEditTrack(p).doc is not a.doc    # changed outside: read again


def test_has_gene_models(tmp_path):
    a = tmp_path / "a.gff3"
    a.write_text(GFF)
    b = tmp_path / "b.gff3"
    b.write_text("c\t.\trepeat_region\t1\t30\t.\t+\t.\tID=r\n")
    assert gm.has_gene_models(a) and not gm.has_gene_models(b)
    assert not gm.has_gene_models(tmp_path / "x.bed")


def test_set_exon_and_make_intron(tmp_path):
    #   exon 0-60 holds a GT at 20 and an AG ending at 40
    genome = "C" * 20 + "GT" + "C" * 16 + "AG" + "C" * 20
    p = tmp_path / "a.gff3"
    p.write_text("c\t.\tgene\t1\t60\t.\t+\t.\tID=g\nc\t.\tmRNA\t1\t60\t.\t+\t.\tID=t;Parent=g\n"
                 "c\t.\texon\t1\t60\t.\t+\t.\tParent=t\n")
    d = gm.GeneDocument(p, journal=False)
    f = lambda s, e: genome[s:e]                        # noqa: E731
    assert d.make_intron("t", 30, f) == (20, 40)
    assert d.find("t")[1].exons == [(0, 20), (40, 60)]
    assert d.done[-1].label == "Make intron"
    with pytest.raises(gm.EditError):
        d.make_intron("t", 5, f)
    d.set_exon("t", 0, 2, 18)
    assert d.find("t")[1].exons[0] == (2, 18)
    with pytest.raises(gm.EditError):
        d.set_exon("t", 0, 2, 45)


def test_type_info_and_history(doc):
    doc.set_type("g1", "Pseudogene")
    g, t = doc.find("t1")
    assert g.kind == "pseudogene" and t.kind == "pseudogenic_transcript" and not t.cds
    doc.set_info("t1", {"Name": "GeneA", "symbol": "gA"},
                 {"Name": "A.1", "status": "Approved", "Note": ["one, two", "three"],
                  "Dbxref": ["Pfam:PF1"]})
    text = doc.text()
    assert "Note=one%2C two,three" in text and "symbol=gA" in text and "status=Approved" in text
    assert doc.find("t1")[1].tag == "Approved"
    hist = doc.gene_history("g1")
    assert [e.label for _k, e in hist] == ["Type: Pseudogene", "Edit information"]
    doc.revert_gene("g1", hist[0][0])
    assert doc.find("t1")[1].kind == "mRNA" and doc.done[-1].label == "Revert gene"
    doc.delete_gene("g2")
    k = doc.gene_history("g2")[-1][0]
    doc.revert_gene("g2", k)
    assert "g2" in doc.genes


def test_review_against_reads(doc):
    t = doc.find("t1")[1]                        # intron 13-25, exons 4-13 and 25-36
    ev = gm.review(t, [], {(13, 25): 4}, {4, 13})
    assert (ev.supported, ev.introns, ev.matched, ev.edges) == (1, 1, 2, 4)
    ev = gm.review(t, [], {(11, 27): 9, (12, 26): 2}, set())
    assert ev.supported == 0 and ev.suggestions[0].kind == "move"
    doc.set_intron("t1", 0, 11, 27)
    assert doc.find("t1")[1].exons == [(4, 11), (27, 36)]
    t = doc.find("t1")[1]
    ev = gm.review(t, [], {(11, 27): 9, (29, 33): 5}, set())
    iso = [s for s in ev.suggestions if s.kind == "isoform"]
    assert iso and (iso[0].start, iso[0].end) == (29, 33)
    new = doc.add_isoform_with_intron("t1", 29, 33)
    assert doc.find(new)[1].exons == [(4, 11), (27, 29), (33, 36)]
    assert doc.done[-1].label == "Isoform from reads"
    assert gm.review(doc.find("t1")[1], [doc.find(new)[1]], {(29, 33): 5}, set()).suggestions == []


def test_a_new_gene_gets_its_orf_and_strand(tmp_path):
    p = tmp_path / "a.gff3"
    p.write_text(GFF)
    d = gm.GeneDocument(p, journal=False)
    genome = "CC" + gm.reverse_complement("ATGAAACCCGGGTAA") + "CC"
    f = lambda s, e: genome[s:e]                        # noqa: E731
    tid = d.new_gene("chr9", ".", [(0, len(genome))], fetch=f)
    t = d.find(tid)[1]
    assert t.strand == "-" and t.cds == [(2, 17)] and t.protein(f) == "MKPG*"
    assert len(d.done) == 1                              # one step to undo
    tid = d.new_gene("chr9", ".", [(0, 6)], fetch=lambda s, e: "CCCCCC"[s:e])
    assert d.find(tid)[1].cds == [] and d.find(tid)[1].strand == "."


def test_make_intron_within_a_window_and_from_reads(tmp_path):
    #   GT at 100 and 140, AG ending at 160 and 400
    genome = list("C" * 500)
    genome[100:102] = "GT"
    genome[140:142] = "GT"
    genome[158:160] = "AG"
    genome[398:400] = "AG"
    genome = "".join(genome)
    p = tmp_path / "a.gff3"
    p.write_text("c\t.\tgene\t1\t500\t.\t+\t.\tID=g\nc\t.\tmRNA\t1\t500\t.\t+\t.\tID=t;Parent=g\n"
                 "c\t.\texon\t1\t500\t.\t+\t.\tParent=t\n")
    d = gm.GeneDocument(p, journal=False)
    f = lambda s, e: genome[s:e]                        # noqa: E731
    assert d.make_intron("t", 150, f, window=300) == (140, 160)
    d.undo()
    with pytest.raises(gm.EditError):
        d.make_intron("t", 300, f, window=50)            # nothing that near
    assert d.make_intron("t", 150, f, window=300, reads={(100, 400): 7}) == (100, 400)


def test_duplicate_gene(doc):
    tid = doc.duplicate_gene("g1")
    g, t = doc.find(tid)
    assert g.id == "g1_copy" and tid == "g1_copy.1" and g.name == "GeneA copy"
    assert t.exons == doc.find("t1")[1].exons and t.cds == doc.find("t1")[1].cds
    assert "ID=g1_copy;" in doc.text() and doc.text().count("ID=t1;") == 1
    doc.undo()
    assert "g1_copy" not in doc.genes


def test_improve_intron_moves_to_reads_or_gt_ag(tmp_path):
    # exons 101–200 and 301–400 → intron 200–300; GT…AG at 210–290
    p = tmp_path / "i.gff3"
    p.write_text("##gff-version 3\n"
                 "chr1\t.\tgene\t101\t400\t.\t+\t.\tID=g\n"
                 "chr1\t.\tmRNA\t101\t400\t.\t+\t.\tID=t;Parent=g\n"
                 "chr1\t.\texon\t101\t200\t.\t+\t.\tParent=t\n"
                 "chr1\t.\texon\t301\t400\t.\t+\t.\tParent=t\n")
    doc = gm.GeneDocument(p)
    seq = list("N" * 500)
    seq[210:212] = list("GT")
    seq[288:290] = list("AG")
    fetch = lambda s, e: "".join(seq[s:e])
    got = doc.improve_intron("t", 0, fetch, edge_window=40)
    assert got == (210, 290)
    assert doc.find("t")[1].exons == [(100, 210), (290, 400)]
    # wrong intron again; reads win over the nearby GT…AG
    doc.set_intron("t", 0, 200, 300, fetch=fetch)
    reads = {(220, 280): 12, (210, 290): 2}
    got = doc.improve_intron("t", 0, fetch, reads=reads, edge_window=40)
    assert got == (220, 280)
    assert doc.find("t")[1].exons == [(100, 220), (280, 400)]
    with pytest.raises(gm.EditError, match="already"):
        doc.improve_intron("t", 0, fetch, reads=reads, edge_window=40)


def test_best_intron_prefers_consensus_splice_sites():
    # click at 60; a weak GT…AG pair (12-110) and a strong one (30 GTAAGT … CTTTTTTTTCAG 95)
    seq = list("A" * 150)
    seq[12:14] = "GT"
    seq[108:110] = "AG"
    seq[27:36] = "CAGGTAAGT"                   # MAG|GTAAGT, intron from 30
    seq[80:95] = "TTCTTTTTTTTTCAG"             # pyrimidine tract then CAG, intron to 95
    seq = "".join(seq)
    assert gm.best_intron(seq, 1000, "+", 1060, 1000, 1150, 40) == (1030, 1095)
    rc = gm.reverse_complement(seq)            # the same gene on the minus strand
    got = gm.best_intron(rc, 1000, "-", 1000 + 149 - 60, 1000, 1150, 40)
    assert got == (1000 + 150 - 95, 1000 + 150 - 30)
    assert gm.best_intron(seq, 1000, "+", 1060, 1050, 1070, 40) is None   # window too small


def test_genes_keep_their_rows_after_edits(tmp_path):
    rows = ["##gff-version 3"]
    spans = [(1, 100), (50, 150), (120, 200), (300, 400), (350, 450)]
    for k, (a, b) in enumerate(spans, 1):
        rows += [f"c\t.\tgene\t{a}\t{b}\t.\t+\t.\tID=g{k}",
                 f"c\t.\tmRNA\t{a}\t{b}\t.\t+\t.\tID=t{k};Parent=g{k}",
                 f"c\t.\texon\t{a}\t{b}\t.\t+\t.\tParent=t{k}"]
    p = tmp_path / "a.eb_curated.gff3"
    p.write_text("\n".join(rows) + "\n")
    t = gm.GeneEditTrack(p)

    def bases():
        return {it.info["_gid"]: r for it, r in t.fetch("c", 0, 500) if "_gid" in it.info}

    before = bases()
    t.doc.copy_transcript("t4")            # g4 grows by a row
    t.sync()
    after = bases()
    assert after["g4"] == before["g4"]
    unaffected = [g for g in before if g not in ("g4", "g5")]
    assert all(after[g] == before[g] for g in unaffected)
    t.doc.copy_transcript("t1")
    t.sync()
    assert bases()["g1"] == before["g1"]


def test_transcript_ids_stay_unique(tmp_path):
    """A gene put back by Revert, or a copy, never shares a transcript ID with another
    gene (it used to, and the drawn track then kept a deleted transcript)."""
    p = tmp_path / "a.eb_curated.gff3"
    p.write_text(GFF)
    t = gm.GeneEditTrack(p)
    d = t.doc
    first = d.duplicate_gene("g1")                  # g1_copy with g1_copy.1
    d.delete_gene("g1_copy")
    k = d.gene_history("g1_copy")[-1][0]
    second = d.duplicate_gene("g1")                 # g1_copy again, g1_copy.1 again
    d.revert_gene("g1_copy", k)                     # the first copy, back
    ids = [x.id for g in d.genes.values() for x in g.transcripts]
    assert len(ids) == len(set(ids))
    t.sync()
    d.delete_gene(d.tx_gene[second] if second in d.tx_gene else "g1_copy")
    t.sync()
    for ix in t._chroms.values():
        for it in ix.items:
            assert it.info.get("_tid") is None or it.info["_tid"] in d.tx_gene
    assert first


def _one_exon(tmp_path, genome):
    p = tmp_path / "a.gff3"
    p.write_text(f"c\t.\tgene\t1\t{len(genome)}\t.\t+\t.\tID=g\n"
                 f"c\t.\tmRNA\t1\t{len(genome)}\t.\t+\t.\tID=t;Parent=g\n"
                 f"c\t.\texon\t1\t{len(genome)}\t.\t+\t.\tParent=t\n")
    return gm.GeneDocument(p, journal=False)


def test_split_prefers_the_read_intron_even_off_the_click(tmp_path):
    genome = "C" * 1000
    d = _one_exon(tmp_path, genome)
    f = lambda s, e: genome[s:e]                        # noqa: E731
    # the click (500) is just outside the read intron 300-480: still that intron
    assert d.make_intron("t", 500, f, window=300, reads={(300, 480): 6}) == (300, 480)


def test_marked_region_moves_to_nearby_splice_sites_or_stays(tmp_path):
    seq = list("C" * 1000)
    seq[310:316] = "GTAAGT"                             # donor 10 bp right of the mark
    seq[580:600] = "TTTTTTTTTTTTTTTTTCAG"               # acceptor ending 600
    genome = "".join(seq)
    d = _one_exon(tmp_path, genome)
    f = lambda s, e: genome[s:e]                        # noqa: E731
    assert d.make_intron("t", 450, f, span=(300, 590)) == (310, 600)
    d2 = _one_exon(tmp_path, genome)
    with pytest.raises(gm.EditError):                   # nothing near the mark's ends
        d2.make_intron("t", 450, f, span=(100, 800))
    d3 = _one_exon(tmp_path, genome)                    # reads near the ends win
    assert d3.make_intron("t", 450, f, span=(300, 590), reads={(305, 595): 3}) == (305, 595)


def test_split_takes_the_nearest_well_supported_read_intron(tmp_path):
    genome = "C" * 1000
    d = _one_exon(tmp_path, genome)
    f = lambda s, e: genome[s:e]                        # noqa: E731
    reads = {(300, 340): 8, (400, 460): 30, (355, 365): 1}
    assert d.make_intron("t", 350, f, window=300, reads=reads) == (300, 340)


def test_predict_isoforms_from_junctions():
    t = gm.Transcript("t1", "+", exons=[(1000, 1200), (1400, 1600), (1800, 2000)])
    g = gm.Gene("g1", "chr1", transcripts=[t])
    junctions = {(1200, 1400): 200, (1600, 1800): 180,    # the model's own introns
                 (1200, 1800): 40,                        # skips exon 2
                 (1200, 1450): 25,                        # a later acceptor
                 (1450, 1500): 12,                        # inside exon 2
                 (1600, 1810): 2,                         # too few reads
                 (5000, 5200): 99}                        # outside the gene
    found = gm.predict_isoforms(g, junctions)
    kinds = {c.kind: c for c in found}
    assert set(kinds) == {"exon skipping", "alternative 3' site", "intron in an exon"}
    assert kinds["exon skipping"].exons == [(1000, 1200), (1800, 2000)]
    assert "exon 2" in kinds["exon skipping"].text
    assert kinds["alternative 3' site"].exons == [(1000, 1200), (1450, 1600), (1800, 2000)]
    assert kinds["intron in an exon"].exons == [(1000, 1200), (1400, 1450), (1500, 1600),
                                                (1800, 2000)]
    # its share: 40 of every read spliced at its donor (1200: 200+40+25) or acceptor
    # (1800: 180 more)
    assert abs(kinds["exon skipping"].share - 40 / 445) < 1e-9
    assert [c.share for c in found] == sorted((c.share for c in found), reverse=True)
    # on the minus strand the same moved end is the donor
    t.strand = "-"
    assert any(c.kind == "alternative 5' site" for c in gm.predict_isoforms(g, junctions))
    # depth through an intron: intron retention
    t.strand = "+"
    ret = [c for c in gm.predict_isoforms(g, junctions, depth=lambda a, b: 150.0 if
                                          (a, b) == (1600, 1800) else 0.0)
           if c.kind == "intron retention"]
    assert ret and ret[0].exons == [(1000, 1200), (1400, 2000)]
    # an isoform the gene has already is not offered again
    g.transcripts.append(gm.Transcript("t2", "+", exons=[(1000, 1200), (1800, 2000)]))
    assert all(c.kind != "exon skipping" for c in gm.predict_isoforms(g, junctions))


def test_predict_isoforms_from_a_chosen_transcript():
    t1 = gm.Transcript("t1", "+", exons=[(1000, 1200), (1400, 1600), (1800, 2000)])
    t2 = gm.Transcript("t2", "+", exons=[(1000, 1200), (1800, 2000)])
    g = gm.Gene("g1", "chr1", transcripts=[t1, t2])
    junctions = {(1200, 1400): 200, (1600, 1800): 180, (1200, 1800): 40,
                 (1200, 1450): 25}
    got = gm.predict_isoforms(g, junctions, base=t1)
    assert {c.based_on for c in got} == {"t1"}
    # t2 is t1 skipping exon 2 already: not offered again
    assert all(c.kind != "exon skipping" for c in got)
    # only t1's own structure matters, not how the other transcripts were edited
    t2.exons = [(1000, 1200), (1850, 2000)]
    again = gm.predict_isoforms(g, junctions, base=t1)
    assert {c.based_on for c in again} == {"t1"}
    assert any(c.kind == "exon skipping" for c in again)


def test_assemble_isoforms_from_reads_alone():
    import numpy as np

    cov = np.zeros(1200)                       # depth over 900..2100
    for a, b in ((1050, 1200), (1400, 1600), (1800, 1950)):
        cov[a - 900:b - 900] = 50
    cov[1500 - 900:1520 - 900] = 50
    g = gm.Gene("g1", "chr1", transcripts=[gm.Transcript(
        "t1", "+", exons=[(1000, 1200), (1400, 1600), (1800, 2000)])])
    junctions = {(1200, 1400): 40, (1600, 1800): 30, (1200, 1800): 20}
    got = gm.assemble_isoforms(g, junctions, cov, 900)
    # the annotated chain is there already; skipping exon 2 is new, with its ends
    # where the depth starts and stops
    assert [c.exons for c in got] == [[(1050, 1200), (1800, 1950)]]
    assert got[0].kind == "read-based" and got[0].reads == 20
    assert abs(got[0].share - 20 / 90) < 1e-9
    # no transcript at all: the full chain comes too, best supported first
    g.transcripts[0].exons = [(1000, 2000)]
    got = gm.assemble_isoforms(g, junctions, cov, 900)
    assert [c.exons for c in got] == [[(1050, 1200), (1400, 1600), (1800, 1950)],
                                      [(1050, 1200), (1800, 1950)]]


def test_assemble_keeps_strong_junctions_outside_the_deepest_pileup():
    """A hot 3' exon must not hide upstream exons that have clear splice evidence
    but lower depth (coverage proportion alone used to drop them)."""
    import numpy as np

    # gene 1000..3000; left exons depth 40 (≥ flank floor 10), right hotspot 2000
    # thr = 0.1 * 500 = 50 → left fails the proportion cut, but junctions are strong
    cov = np.zeros(2200)
    for a, b, d in ((1000, 1200, 40), (1400, 1600, 40), (2500, 2800, 2000)):
        cov[a - 900:b - 900] = d
    g = gm.Gene("g1", "chr1", transcripts=[gm.Transcript(
        "t1", "+", exons=[(1000, 2800)])])
    junctions = {(1200, 1400): 80, (1600, 2500): 500}
    got = gm.assemble_isoforms(g, junctions, cov, 900)
    assert got and got[0].exons == [(1000, 1200), (1400, 1600), (2500, 2800)]
    assert got[0].reads == 80
    # below the flank floor: left exons stay out
    for a, b in ((1000, 1200), (1400, 1600)):
        cov[a - 900:b - 900] = 5
    assert gm.assemble_isoforms(g, junctions, cov, 900) == []


def test_an_intron_most_reads_splice_elsewhere_is_not_supported():
    from editbrowser.backends import gene_models as gm

    t = gm.Transcript("t", strand="-", exons=[(100, 200), (252, 400)])
    # 16 reads splice 3 bases to the left, 2 at the model's own ends
    sup = {(197, 252): 16, (200, 252): 2}
    assert gm.intron_supported(sup, 200, 252) == 0
    texts = [i.text for i in gm.check_transcript(t, None, sup)]
    assert any("weak read support" in x and "198–252" in x for x in texts)
    ev = gm.review(t, [], sup, set())
    assert ev.supported == 0 and ev.suggestions[0].start == 197
    # a minor junction beside a strong exact one: still supported
    assert gm.intron_supported({(200, 252): 16, (197, 252): 2}, 200, 252) == 16
    assert ev.suggestions[0].text.startswith("Improve intron 1: reads splice 198–252")
    # its share counts every read splicing across the intron: 16 of 18
    assert ev.suggestions[0].share == pytest.approx(16 / 18)
    assert ev.suggestions[0].text.endswith("(16 reads, 89%)")


@pytest.mark.parametrize("strand", ["+", "-"])
def test_isoform_change_names_every_kind(strand):
    """Each kind of change a predicted isoform can have is named by itself (exons
    and introns counted 5' to 3' of the closest transcript)."""
    t = gm.Transcript("t1", strand, exons=[(0, 100), (200, 300), (400, 500), (600, 700)])
    g = gm.Gene("g", "chr1", strand, transcripts=[t])
    rest = [(400, 500), (600, 700)]
    n1, n2 = (1, 2) if strand == "+" else (3, 3)      # intron 1 / exon 2 of the + gene
    cases = {
        "skips exon": [(0, 100)] + rest,
        "deletes intron": [(0, 300)] + rest,
        f"other splice site of intron {n1}": [(0, 100), (220, 300)] + rest,
        f"other splice site of intron {n1} ": [(0, 80), (200, 300)] + rest,
        f"new exon in intron {n1}": [(0, 100), (130, 160), (200, 300)] + rest,
        f"new intron in exon {n2}": [(0, 100), (200, 250), (270, 300)] + rest,
        "other start or end": [(-300, -200), (200, 300)] + rest,
        "other start or end ": [(50, 100), (200, 300), (400, 500), (600, 650)],
    }
    for want, ex in cases.items():
        introns = tuple((a[1], b[0]) for a, b in zip(ex, ex[1:]))
        got, closest = gm._against_annotation(g, ex, introns)
        assert want.strip() in got and closest == "t1", (want, got)
        assert "new splice junction" not in got


def test_te_overlap_names_the_main_te_type(tmp_path):
    """With a RepeatMasker .out loaded, a transcript whose CDS TEs cover 30% or more
    gets a ✕ "Overlaps TE" naming the TE type covering most of it; simple repeats do
    not count, and without a RepeatMasker track the check is off (qian 2026-11-24)."""
    out = tmp_path / "genome.fa.out"
    out.write_text(
        "   SW   perc perc perc  query      position in query           matching   "
        "repeat              position in  repeat\n"
        "score   div. del. ins.  sequence    begin     end    (left)    repeat     "
        "class/family         begin  end (left)   ID\n\n"
        "  781   20.6  9.6  3.4  chr1          1101     1250 (9600) C TRIM24   "
        "Ty3_gypsy/OTA/Athila (2052)    320      1    1\n"
        "  539   21.4  6.9  5.0  chr1          1251     1300 (8784) + Elbe3    "
        "DNA/hAT-Ac            363    582 (6976)    2\n"
        "  300   10.0  0.0  0.0  chr1          1401     1600 (8784) + (AT)n    "
        "Simple_repeat            1    200    (0)    3\n")
    rm = gt.open_track(out)
    t = gm.Transcript("t", strand="+", exons=[(1000, 1300), (1400, 1600)],
                      cds=[(1000, 1300), (1400, 1600)])
    hits = gm.te_hits([rm], "chr1", t.start, t.end)
    assert sorted(h[2] for h in hits) == ["DNA/hAT-Ac", "Ty3_gypsy/OTA/Athila"]
    assert gm.te_hits([], "chr1", 0, 10) is None              # no .out: off
    assert gm.te_hits([rm], "Chr1", t.start, t.end) == hits   # chr names matched
    texts = [i.text for i in gm.check_transcript(t, None, None, te=hits)]
    # 200 of 500 CDS bases (40%), Ty3_gypsy covering most
    assert "Overlaps TE: 40% of CDS (LTR/Ty3_gypsy)" in texts
    assert not [x for x in gm.check_transcript(t, None, None, te=hits, te_share=0.5)
                if x.text.startswith("Overlaps TE")]
    assert not [x for x in gm.check_transcript(t, None, None, te=hits, te_share=0)
                if x.text.startswith("Overlaps TE")]
    nc = gm.Transcript("n", strand="+", kind="ncRNA", exons=[(1100, 1300)])
    assert gm.te_overlap(nc, hits).text == "Overlaps TE: 100% of exons (LTR/Ty3_gypsy)"


def test_the_edit_history_is_in_the_gvcs_file(doc):
    """qian 2026-11-30: one SQLite file for the history, alone or in a team: the
    edits are rows in <file>.gvcs; an old <file>.journal is read in once."""
    doc.delete_exon("t1", 0)
    assert doc.journal.path.name == doc.path.name + "_history_db.sqlite" and doc.journal.exists()
    assert not doc.path.with_name(doc.path.name + ".journal").exists()
    # an old journal file (as before 2026-11-30) comes in, then is gone
    text = doc.journal.text()
    doc.journal.path.unlink()
    old = doc.path.with_name(doc.path.name + ".journal")
    old.write_text(text)
    again = gm.GeneDocument(doc.path)
    assert not old.exists() and again.journal.exists()
    assert len(again.find("t1")[1].exons) == 1 and again.can_undo()


def test_a_team_repository_and_the_edit_history_share_the_file(doc):
    """The team's save points (genome_vcs) and the edit rows live side by side; a
    curator's history file becomes the team's file at Start a team."""
    from genome_vcs.repository import Repository

    doc.delete_exon("t1", 0)
    doc.save()
    repo = Repository.init(doc.path, "Anna")      # adopts the history file
    assert repo.path == doc.journal.path and repo.log()
    repo.close()
    again = gm.GeneDocument(doc.path)
    assert again.can_undo() and again.undo() == "Delete exon"
    assert Repository.find(doc.path) is not None


def test_an_old_gvcs_history_is_renamed_and_kept(doc):
    """qian 2026-12-05: <file>.gvcs is now <file>_history_db.sqlite; an old file is
    renamed the first time it is opened and no edit is lost."""
    doc.delete_exon("t1", 0)
    new = doc.journal.path
    old = doc.path.with_name(doc.path.name + ".gvcs")
    new.rename(old)
    again = gm.GeneDocument(doc.path)
    assert again.journal.path == new and new.is_file() and not old.exists()
    assert again.can_undo() and len(again.find("t1")[1].exons) == 1


def test_an_old_gvcs_never_overwrites_a_new_history(tmp_path):
    from genome_vcs.repository import history_path

    work = tmp_path / "a.eb_curated.gff3"
    work.write_text(GFF)
    new = work.with_name(work.name + "_history_db.sqlite")
    old = work.with_name(work.name + ".gvcs")
    new.write_bytes(b"new")
    old.write_bytes(b"old")
    assert history_path(work) == new and new.read_bytes() == b"new" and old.exists()


def test_curated_copy_names(tmp_path):
    """The edit copy is <name>.eb_curated.gff3; an older <name>.curated.gff3 is used
    again, and either opens for editing at once (is_working_copy)."""
    src = tmp_path / "ann.gff3"
    src.write_text(GFF)
    assert gm.curated_path(src).name == "ann.eb_curated.gff3"
    old = tmp_path / "ann.curated.gff3"
    old.write_text(GFF)
    assert gm.curated_path(src) == old and gm.curated_path(old) == old
    assert gm.is_working_copy(old) and not gm.is_working_copy(src)
    assert gm.curated_stem("ann.eb_curated.gff3") == "ann" == gm.curated_stem(old.name)
    plain = tmp_path / "other.gff3"
    plain.write_text(GFF)
    plain.with_name("other.gff3_history_db.sqlite").write_bytes(b"")
    assert gm.is_working_copy(plain)


def test_gb_curated_copies_still_open(tmp_path):
    """qian 2026-12-21: copies are now <name>.eb_curated.gff3; a copy made before
    (<name>.gb_curated.gff3) is used again, opens for editing and is never renamed."""
    src = tmp_path / "ann.gff3"
    src.write_text(GFF)
    gb = tmp_path / "ann.gb_curated.gff3"
    gb.write_text(GFF)
    assert gm.curated_path(src) == gb and gm.curated_path(gb) == gb
    assert gm.is_working_copy(gb) and gm.curated_stem(gb.name) == "ann"
    assert gm.curated_mark("ann.gb_curated.gff3") == 3
    assert gm.curated_mark("ann.eb_curated.gff3") == 3
    new = tmp_path / "ann.eb_curated.gff3"
    new.write_text(GFF)
    assert gm.curated_path(src) == new          # the new name wins once it exists
