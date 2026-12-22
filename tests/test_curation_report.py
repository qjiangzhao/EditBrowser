"""The curation report (genome_vcs/report.py) and its window (widgets/curation_report.py):
every recorded change by transcript and by position, and before / after pictures
(qian 2026-11-25)."""

from pathlib import Path

from genome_vcs import Repository
from genome_vcs import report as rp
from tests.test_genome_vcs import GFF, edit


def _ann(tmp_path) -> Path:
    p = tmp_path / "a" / "genes.eb_curated.gff3"
    p.parent.mkdir(parents=True)
    p.write_text(GFF)
    return p


def test_rows_by_transcript_and_by_position(tmp_path):
    ann = _ann(tmp_path)
    repo = Repository.init(ann, "qian")
    edit(ann, "exon\t2000\t3000\t.\t+\t.\tParent=g1.t1",
         "exon\t2100\t3000\t.\t+\t.\tParent=g1.t1")
    edit(ann, "ID=g1.t1;Parent=g1", "ID=g1.t1;Parent=g1;status=Approved;approved_by=qian")
    repo.commit("exon 2 and approve")
    edit(ann, "chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t2;Parent=g1\n"
              "chr1\tsrc\texon\t1000\t3000\t.\t+\t.\tParent=g1.t2\n", "")
    edit(ann, "ID=g2.t1;Parent=g2", "ID=g2.t1;Parent=g2;Note=check%20me")
    repo.commit("drop t2")
    # an edit not in a save point yet is in the report too
    edit(ann, "exon\t5000\t6000\t.\t-\t.\tParent=g2.t1",
         "exon\t5000\t5400\t.\t-\t.\tParent=g2.t1\nchr1\tsrc\texon\t5600\t6000\t.\t-\t.\t"
         "Parent=g2.t1")

    rep = rp.build(repo)
    whats = {(r.transcript, r.what) for r in rep.rows}
    assert ("g1.t1", "Exon 2 changed") in whats
    assert ("g1.t1", "Status") in whats
    assert ("g1.t2", "Transcript removed") in whats
    assert ("g2.t1", "Note") in whats
    ex = next(r for r in rep.rows if r.what == "Exon 2 changed")
    assert (ex.before, ex.after, ex.seqid, ex.start, ex.end) == \
        ("2,000-3,000", "2,100-3,000", "chr1", 2000, 3000)
    assert ex.note == "left edge +100 bp" and ex.who == "qian" and ex.kind == rp.EXON
    st = next(r for r in rep.rows if r.what == "Status")
    assert (st.before, st.after, st.note) == ("(none)", "Approved", "approved by: qian")
    note = next(r for r in rep.rows if r.kind == rp.NOTE)
    assert note.after == "check me"
    # g2 is on the minus strand: the exon at 5,000 is the 3' one, exon 2
    unsaved = [r for r in rep.rows if r.commit == rp.NOT_SAVED]
    assert {r.what for r in unsaved} >= {"Exon 2 (was 1) changed", "Exon 1 added",
                                         "Exon count"}

    tree = rep.by_transcript()
    assert [g for g, _t in tree] == ["g1", "g2"]
    assert [t for t, _r in tree[0][1]] == ["g1.t1", "g1.t2"]
    pos = rep.by_position()
    assert [r.start for r in pos] == sorted(r.start for r in pos)
    s = rep.summary()
    assert s["genes"] == 2 and s["people"] == ["qian"] and s["transcripts"] == 3
    # filters
    assert {r.gene for r in rep.filtered("g2").rows} == {"g2"}
    assert all(r.kind == rp.EXON for r in rep.filtered(kind=rp.EXON).rows)
    # before / after: as the team started and now
    trail = rep.genes["g1"]
    assert "g1.t2" in trail.start and "g1.t2" not in trail.now
    assert [m["id"] for m in rp.model_of(trail.start)] == ["g1.t1", "g1.t2"]
    a, b = rp.model_of(trail.start)[0], rp.model_of(trail.now)[0]
    assert rp.changed_bases(a, b) == ([], [(2000, 2099)])
    assert "g2" not in rp.build(repo, working=False).genes or \
        rp.build(repo, working=False).genes["g2"].steps
    # files
    tsv = rp.to_tsv(rep)
    assert tsv.splitlines()[0].split("\t") == list(rp.COLUMNS)
    assert len(tsv.splitlines()) == len(rep.rows) + 1
    page = rp.to_html(rep)
    assert page.count("<svg") == 2 and "Exon 2 changed" in page
    # only some genes
    assert {r.gene for r in rp.build(repo, genes={"g1"}).rows} == {"g1"}


def test_two_curators_report_says_who_and_skips_what_sync_only_carried(tmp_path):
    ann = _ann(tmp_path)
    qian = Repository.init(ann, "qian")
    shared = qian.make_shared(tmp_path / "shared" / "team.gvcs")
    qian.create_branch("curator/qian")
    qian.switch("curator/qian")
    lee = Repository.clone(shared, tmp_path / "lee", "lee")
    lee.create_branch("curator/lee")
    lee.switch("curator/lee")
    edit(ann, "exon\t2000\t3000\t.\t+\t.\tParent=g1.t1",
         "exon\t2050\t3000\t.\t+\t.\tParent=g1.t1")
    qian.commit("qian's edits")
    qian.push()
    edit(lee.working, "ID=g2\n", "ID=g2;Name=lee_name\n")
    lee.commit("lee's edits")
    lee.push()
    qian.fetch()
    assert qian.merge("curator/lee").kind in ("merged", "fast-forward")
    rep = rp.build(qian, working=False)
    who = {(r.gene, r.who) for r in rep.rows}
    assert who == {("g1", "qian"), ("g2", "lee")}      # once each, by who made it
    assert not any(r.sync for r in rep.rows)


def test_report_window(qapp, tmp_path, monkeypatch):
    from editbrowser.widgets import curation_report as cr

    ann = _ann(tmp_path)
    repo = Repository.init(ann, "qian")
    edit(ann, "exon\t2000\t3000\t.\t+\t.\tParent=g1.t1",
         "exon\t2100\t3000\t.\t+\t.\tParent=g1.t1")
    repo.commit("move")
    went = []
    d = cr.ReportDialog(None, repo, go_to=lambda g, t: went.append((g, t)))
    assert d.tree.topLevelItemCount() == 1                    # g1
    g1 = d.tree.topLevelItem(0)
    assert g1.text(0) == "g1" and g1.child(0).text(0) == "g1.t1"
    d.tree.setCurrentItem(g1.child(0).child(0))
    assert d.view.gene == "g1"
    assert d.view.rows and not d.view.grab().isNull()
    d.mode.setCurrentIndex(1)                                 # by position
    assert d.tree.topLevelItemCount() == 1
    assert d.tree.topLevelItem(0).text(0).startswith("chr1:2,000")
    d.tree.setCurrentItem(d.tree.topLevelItem(0))
    d.compare.setCurrentIndex(1)                              # this change
    assert d.view.labels[0].startswith("Before")
    d._go()
    assert went == [("g1", "g1.t1")]
    d.search.setText("nothing like this")
    assert d.tree.topLevelItemCount() == 0
    d.search.setText("")
    out = tmp_path / "r.tsv"
    monkeypatch.setattr(cr.QFileDialog, "getSaveFileName",
                        lambda *a, **k: (str(out), "Table (*.tsv)"))
    d._export()
    assert out.read_text().startswith("Chromosome\t")
    out2 = tmp_path / "r.html"
    monkeypatch.setattr(cr.QFileDialog, "getSaveFileName",
                        lambda *a, **k: (str(out2), "Web page (*.html)"))
    d._export()
    assert "<svg" in out2.read_text()


def test_report_in_the_curation_menu_and_in_history(qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMenu

    from editbrowser.widgets import curation_report as cr
    from editbrowser.widgets import team_ui
    from tests.test_team_curation_v3 import _two

    bob, alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    a = alice.genes
    a.go_to_transcript("t1")
    a.toggle_approve()
    assert a.team.sync()
    m = QMenu()
    a.team.fill_curation(m)
    top = [x.text() for x in m.actions() if x.text()]
    assert top.index("Curation report…") == top.index("History…") + 1
    shown = []
    monkeypatch.setattr(cr.ReportDialog, "show", lambda self: shown.append(self))
    a.team.curation_report()
    [d] = shown
    rows = d.full.rows
    assert any(r.transcript == "t1" and r.kind == rp.STATUS and r.after == "Approved"
               and r.who == "Alice" for r in rows), rows
    went = []
    monkeypatch.setattr(a, "go_to_transcript", lambda tid: went.append(tid))
    d.go_to("g1", "")
    assert went == ["t1"]
    # History has a Report… button; it opens the report for its gene
    h = team_ui.HistoryDialog(a.team, a.team.repo(), "g1")
    assert h.report_btn.objectName() == "helpButton"
    h.report_btn.click()
    qapp.processEvents()
    assert len(shown) == 2 and shown[1].search.text() == "g1"
