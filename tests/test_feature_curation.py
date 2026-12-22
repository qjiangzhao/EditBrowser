"""Curating plain features (repeats, satellites, TEs) with the gene editor."""

import time

import pytest

from editbrowser.backends import feature_curation as fc
from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt

REPEATMASKER = (
    '##gff-version 2\n'
    'chr1\tRepeatMasker\tsimilarity\t101\t900\t12.3\t+\t.\tTarget "Motif:Gypsy-7" 1 800\n'
    'chr1\tRepeatMasker\tsimilarity\t2001\t3000\t5.0\t-\t.\tTarget "Motif:CroSat1" 1 170\n'
    'chr2\tRepeatMasker\tsimilarity\t10\t500\t1.1\t+\t.\tTarget "Motif:Copia-2" 5 400\n')
GFF3 = (
    '##gff-version 3\n##sequence-region chr1 1 10000\n'
    'chr1\tTideCluster\tsatellite\t501\t1500\t.\t.\t.\tID=TRC_1;Name=CroSat1;repeat=170\n'
    'chr1\tTideCluster\tsatellite\t4001\t4800\t.\t.\t.\tID=TRC_1;Name=dup id\n'
    'chr1\tEDTA\tLTR_retrotransposon\t6000\t9000\t77\t-\t.\tName=Gypsy;Note=intact\n'
    'chr1\tEDTA\texon\t6000\t6100\t.\t-\t.\tParent=nothing\n'
    'chr1\tEDTA\tlong_terminal_repeat\t6000\t6300\t.\t-\t.\tParent=x\n')


def test_attributes_of_both_gff_generations():
    pairs, gff3 = fc.gff3_attributes("ID=a;Name=b c; Note=x%3By")
    assert gff3 and pairs == [("ID", "a"), ("Name", "b c"), ("Note", "x%3By")]
    pairs, gff3 = fc.gff3_attributes('Target "Motif:AluY" 1 300')
    assert not gff3 and pairs[0] == ("Name", "AluY") and pairs[1][0] == "Note"
    assert fc.gff3_attributes(".") == ([], False)


def test_working_copy_of_a_repeat_file_opens_in_the_gene_editor(tmp_path):
    src = tmp_path / "rep.out.gff"
    src.write_text(REPEATMASKER)
    with pytest.raises(gt.TrackError):
        gm.GeneDocument(src, journal=False)               # as before: no gene models
    target = gm.start_curation(src)
    assert target.name == "rep.out.eb_curated.gff3" and fc.is_wrapped(target)
    assert not fc.is_wrapped(src) and src.read_text() == REPEATMASKER   # untouched
    doc = gm.GeneDocument(target, journal=False)
    assert len(doc.genes) == 3 and doc.seqids() == ["chr1", "chr2"]
    g = doc.genes["similarity_2.gene"]
    t = g.transcripts[0]
    assert (t.id, t.kind, t.strand, t.exons, t.cds) == (
        "similarity_2", "similarity", "-", [(2000, 3000)], [])
    assert t.attrs["Name"] == "CroSat1" and t.score == "5.0"
    assert gm.check_transcript(t, None) == []             # nothing to "fix" in a repeat
    assert gm.start_curation(src) == target               # goes on where it stopped


def test_ids_are_made_unique_and_parts_of_other_features_left_out(tmp_path):
    src = tmp_path / "mixed.gff3"
    src.write_text(GFF3)
    target = tmp_path / "w.gff3"
    assert fc.wrap_features(src, target) == 3
    doc = gm.GeneDocument(target, journal=False)
    ids = sorted(t.id for g in doc.genes.values() for t in g.transcripts)
    assert ids == ["LTR_retrotransposon_1", "TRC_1", "satellite_1"]
    assert "##sequence-region chr1 1 10000" in target.read_text()
    ltr = doc.genes["LTR_retrotransposon_1.gene"].transcripts[0]
    assert ltr.kind == "LTR_retrotransposon" and ltr.attrs["Note"] == "intact"
    empty = tmp_path / "none.gff3"
    empty.write_text("##gff-version 3\n")
    assert fc.wrap_features(empty, tmp_path / "no.gff3") == 0
    assert not (tmp_path / "no.gff3").exists()
    with pytest.raises(gt.TrackError):
        gm.start_curation(empty)


def test_edit_save_and_plain_features_again(tmp_path):
    src = tmp_path / "rep.out.gff"
    src.write_text(REPEATMASKER)
    target = gm.start_curation(src)
    doc = gm.GeneDocument(target, journal=False)
    doc.set_exon_edge("similarity_1", 0, "end", 950)       # the array is longer than called
    doc.set_tag("similarity_2", "Approved")
    doc.delete_gene("similarity_3.gene")
    doc.save()
    again = gm.GeneDocument(target, journal=False)
    assert again.genes["similarity_1.gene"].transcripts[0].exons == [(100, 950)]
    assert len(again.genes) == 2 and fc.is_wrapped(target)
    out = tmp_path / "plain.gff3"
    assert fc.unwrap_features(target, out) == 2
    rows = [ln.split("\t") for ln in out.read_text().splitlines() if not ln.startswith("#")]
    assert [(r[0], r[2], r[3], r[4], r[6]) for r in rows] == [
        ("chr1", "similarity", "101", "950", "+"), ("chr1", "similarity", "2001", "3000", "-")]
    assert "ID=similarity_1" in rows[0][8] and ".gene" not in rows[0][8]
    assert "Name=Gypsy-7" in rows[0][8] and "Approved" in rows[1][8]
    # a plain file opens as an ordinary annotation track
    t = gt.open_track(out)
    assert t.count("chr1") == 2


def test_history_of_a_repeat_annotation_with_genome_vcs(tmp_path):
    from genome_vcs.repository import Repository

    src = tmp_path / "rep.out.gff"
    src.write_text(REPEATMASKER)
    target = gm.start_curation(src)
    repo = Repository.init(target, "AYusuf")
    doc = gm.GeneDocument(target, journal=False)
    doc.set_exon_edge("similarity_1", 0, "end", 950)
    doc.save()
    changed = repo.status()
    assert len(changed) == 1                               # one feature, not the file
    repo.commit("longer array")
    assert len(repo.log()) == 2 and repo.status() == []


def test_edit_button_on_a_repeat_track_opens_it_for_editing(qapp, tmp_path):
    pytest.importorskip("PySide6")
    from editbrowser.widgets import contig_view as cv

    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n>chr2\n" + "ACGT" * 500 + "\n")
    src = tmp_path / "rep.out.gff"
    src.write_text(REPEATMASKER)
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [{"path": str(src)}])
    panel = cv.ContigViewPanel(session)
    panel.show()

    def wait(n):
        for _ in range(500):
            if len(panel.canvas.tracks) >= n:
                break
            qapp.processEvents()
            time.sleep(0.01)
        qapp.processEvents()

    wait(1)
    assert len(panel.canvas.tracks) == 1
    panel.genes.start_editing(0)
    wait(2)
    edit = [t for t in panel.canvas.tracks if getattr(t, "editable", False)]
    assert len(edit) == 1 and len(edit[0].doc.genes) == 3
    assert edit[0].path.name == "rep.out.eb_curated.gff3" and src.read_text() == REPEATMASKER
    assert not panel.grab().toImage().isNull()
    panel.close()


def test_tools_menu_exports_the_edited_repeats_as_plain_features(qapp, tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    from editbrowser.app import WindowManager
    from editbrowser.widgets import analysis_tools as at

    said = []
    monkeypatch.setattr(QMessageBox, "information",
                        staticmethod(lambda _p, _t, text, *a, **k: said.append(text)))
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "ACGT" * 2500 + "\n>chr2\n" + "ACGT" * 500 + "\n")
    src = tmp_path / "rep.out.gff"
    src.write_text(REPEATMASKER)
    m = WindowManager()
    assert m.open_reference(fa)
    win = m.windows[0]
    # in Curation › Export, not Tools (qian 2026-11-30)
    assert "Export curated features…" not in [a.text() for a in win.tools_menu.actions()]
    at.export_plain_features(win)                       # nothing open for editing yet
    assert "No repeat or feature annotation" in said[-1]
    win.panel._load_tracks([src])
    for _ in range(400):
        if win.panel.canvas.tracks:
            break
        qapp.processEvents()
        time.sleep(0.01)
    win.panel.genes.start_editing(0)
    for _ in range(400):
        if len(win.panel.canvas.tracks) >= 2:
            break
        qapp.processEvents()
        time.sleep(0.01)
    edit = next(t for t in win.panel.canvas.tracks if getattr(t, "editable", False))
    edit.doc.set_exon_edge("similarity_1", 0, "end", 950)
    out = tmp_path / "plain.gff3"
    monkeypatch.setattr(QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a, **k: (str(out), "")))
    win.panel.genes.fill_menu(win.curation_menu)
    exp = next(a.menu() for a in win.curation_menu.actions() if a.text() == "Export")
    act = next(a for a in exp.actions() if a.text() == "Export repeats as plain features…")
    act.trigger()
    assert "3 features written" in said[-1]
    rows = [ln.split("\t") for ln in out.read_text().splitlines() if not ln.startswith("#")]
    assert rows[0][3:5] == ["101", "950"] and len(rows) == 3
    win.close()
