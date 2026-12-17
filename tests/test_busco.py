"""BUSCO genes on the gene models: a lineage's HMMs searched against the edit track's
proteins (pyhmmer), the calls (complete, duplicated, fragmented, missing), the track,
and the check that follows edits."""
from __future__ import annotations

import random
from pathlib import Path

import pytest

from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import protein_domains as pd

pyhmmer = pytest.importorskip("pyhmmer")
from editbrowser.backends import busco  # noqa: E402

_AA = "ACDEFGHIKLMNPQRSTVWY"
_CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT",
          "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTT", "M": "ATG", "N": "AAT",
          "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT",
          "W": "TGG", "Y": "TAT"}


def _proteins(n=4, length=300, seed=7):
    rnd = random.Random(seed)
    return {f"{k + 1}at1": "M" + "".join(rnd.choice(_AA) for _ in range(length - 1))
            for k in range(n)}


def _lineage(tmp_path, prots):
    """A small lineage: one HMM built from each protein, cutoff a quarter of its own score."""
    from pyhmmer.easel import Alphabet, TextSequence
    from pyhmmer.plan7 import Background, Builder

    ab = Alphabet.amino()
    root = tmp_path / "test_odb10"
    (root / "hmms").mkdir(parents=True)
    builder, bg = Builder(ab), Background(ab)
    cut, lens, links, anc = [], [], [], []
    for bid, p in prots.items():
        seq = TextSequence(name=bid.encode(), sequence=p).digitize(ab)
        hmm, _prof, _opt = builder.build(seq, bg)
        hmm.name = bid.encode() if isinstance(hmm.name, bytes) else bid
        with open(root / "hmms" / f"{bid}.hmm", "wb") as fh:
            hmm.write(fh)
        cut.append(f"{bid}\t1.0")
        lens.append(f"{bid}\t0\t20\t{len(p)}")
        links.append(f"{bid}\tProtein {bid}\thttps://example.org/{bid}")
        anc.append(f">{bid}\n{p}")
    (root / "lengths_cutoff").write_text("\n".join(lens) + "\n")
    (root / "links_to_ODB10.txt").write_text("\n".join(links) + "\n")
    (root / "ancestral").write_text("\n".join(anc) + "\n")
    (root / "scores_cutoff").write_text("".join(f"{bid}\t0\n" for bid in prots))
    lin = busco.read_lineage(root)
    own = busco.search(lin, prots)
    (root / "scores_cutoff").write_text("".join(
        f"{bid}\t{own[bid].score * 0.25:.2f}\n" for bid in prots))
    busco._LINEAGES.clear()
    busco._RESCORED.clear()
    return busco.read_lineage(root)


def _genome(tmp_path, genes):
    """genes: (gene ID, protein): one exon each, 200 bp apart, on chr1 +."""
    seq, gff, at = "C" * 100, ["##gff-version 3"], 100
    for gid, p in genes:
        cds = "".join(_CODON[a] for a in p) + "TAA"
        s, e = at, at + len(cds)
        seq += cds + "C" * 200
        gff += [f"chr1\t.\tgene\t{s + 1}\t{e}\t.\t+\t.\tID={gid};Name={gid}",
                f"chr1\t.\tmRNA\t{s + 1}\t{e}\t.\t+\t.\tID={gid}.t1;Parent={gid}",
                f"chr1\t.\texon\t{s + 1}\t{e}\t.\t+\t.\tParent={gid}.t1",
                f"chr1\t.\tCDS\t{s + 1}\t{e}\t.\t+\t0\tParent={gid}.t1"]
        at = e + 200
    ann = tmp_path / "ann.gff3"
    ann.write_text("\n".join(gff) + "\n")
    return gm.GeneDocument(ann, journal=False), (lambda s, e: seq[s:e])


def test_read_lineage_and_find_it_in_a_busco_downloads_folder(tmp_path):
    lin = _lineage(tmp_path, _proteins(2))
    assert lin.ids() == ["1at1", "2at1"]
    assert lin.length["1at1"] == (300.0, 20.0)
    assert lin.describe("2at1") == "Protein 2at1"
    dl = tmp_path / "busco_downloads" / "lineages"
    dl.mkdir(parents=True)
    (tmp_path / "test_odb10").rename(dl / "test_odb10")
    assert busco.find_lineages(tmp_path) == [dl / "test_odb10"]
    assert busco.find_lineages(dl / "test_odb10") == [dl / "test_odb10"]
    with pytest.raises(ValueError):
        busco.read_lineage(tmp_path)


def test_calls_complete_duplicated_fragmented_and_missing(tmp_path):
    prots = _proteins(4)
    lin = _lineage(tmp_path, prots)
    p1, p2, p3 = prots["1at1"], prots["2at1"], prots["3at1"]
    doc, fetch = _genome(tmp_path, [("gA", p1), ("gB", p2), ("gC", p2),
                                    ("gD", p3[:120])])
    done = busco.run(doc, fetch, lin.path)
    res = done.result
    assert res.status == {"1at1": "S", "2at1": "D", "3at1": "F", "4at1": "M"}
    assert res.summary() == "C:50.0%[S:25.0%,D:25.0%],F:25.0%,M:25.0%,n:4"
    assert res.missing() == ["4at1"]
    assert busco.missing_fasta(lin, ["4at1"]).startswith(">4at1 Protein 4at1\nM")
    # the card's warnings
    tx = {t.id: t for g in doc.genes.values() for t in g.transcripts}
    table = done.notes
    assert busco.check(tx["gA.t1"], fetch, table) == []
    assert [i.text for i in busco.check(tx["gB.t1"], fetch, table)] == [
        "BUSCO Protein 2at1 (2at1): the same protein is also in gC"]
    got = [i.text for i in busco.check(tx["gD.t1"], fetch, table)]
    assert len(got) == 1 and got[0].startswith(
        "BUSCO Protein 3at1 (3at1) fragmented: the protein matches ")
    assert got[0].endswith(" of about 300 aa")
    from editbrowser.widgets.gene_review import issue_kind
    assert all(issue_kind(i) == "protein" for i in got)


def test_the_check_follows_edits(tmp_path):
    prots = _proteins(2)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"])])
    done = busco.run(doc, fetch, lin.path)
    t = doc.genes["gA"].transcripts[0]
    table = done.notes
    assert busco.check(t, fetch, table) == []
    # the CDS starts 600 bp later: only a part of the protein is left
    s, e = t.cds[0][0], t.cds[-1][1]
    cut = gm.Transcript(t.id, "+", exons=list(t.exons), cds=[(s + 600, e)])
    got = [i.text for i in busco.check(cut, fetch, table)]
    assert len(got) == 1 and "fragmented" in got[0]
    # a frame shift: the protein no longer matches at all
    shift = gm.Transcript(t.id, "+", exons=list(t.exons), cds=[(s + 1, e - 2)])
    assert [i.text for i in busco.check(shift, fetch, table)] == [
        "BUSCO Protein 1at1 (1at1) lost: the protein no longer matches it"]
    # through check_transcript, with the domain notes table
    assert any(i.text.endswith("no longer matches it")
               for i in gm.check_transcript(shift, fetch, None, domains=table))


def test_two_genes_joined_are_much_too_long(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"] + prots["2at1"][1:]
                                     + prots["3at1"][1:])])
    done = busco.run(doc, fetch, lin.path)
    t = doc.genes["gA"].transcripts[0]
    got = [i.text for i in busco.check(t, fetch, done.notes)]
    assert len(got) == 1 and got[0].endswith(
        ": protein 898 aa, about 300 expected (two genes joined?)")
    assert busco._is_accession("A7E4A8_SCLS1") and not busco._is_accession("Kinase")


def test_the_busco_track_carries_the_notes_beside_domains(tmp_path):
    prots = _proteins(2)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"][:100])])
    done = busco.run(doc, fetch, lin.path)
    out = tmp_path / ("ann" + busco.BUSCO_SUFFIX)
    out.write_text("\n".join(done.lines) + "\n")
    busco.current_lineage = None
    notes = pd.read_notes(out)
    assert notes[busco.LINEAGE_KEY] == str(lin.path)
    assert busco.current_lineage == str(lin.path)
    assert set(notes) == {busco.LINEAGE_KEY, "gA.t1", "gB.t1"}
    track = gt.open_track(out)
    assert pd.is_domain_track(track)
    items = [it for ix in track._chroms.values() for it in ix.items]
    assert sorted(it.name for it in items) == ["Protein 1at1", "Protein 2at1"]
    # an old InterProScan .domains.gff3 adds no notes (removed 2026-12-14)
    t = doc.genes["gA"].transcripts[0]
    dom = tmp_path / ("ips" + pd.DOMAINS_SUFFIX)
    dom.write_text("##gff-version 3\n##domains\tgA.t1\tPF1|Kinase|4|10\n"
                   "chr1\tPfam\tprotein_domain\t110\t130\t.\t+\t.\tID=d1;Name=Kinase\n")
    both = pd.notes([track, gt.open_track(dom)])
    assert busco.has_busco(both["gA.t1"]) and "PF1" not in both["gA.t1"]
    assert pd.check(t, fetch, both) == []
    cut = gm.Transcript(t.id, "+", exons=list(t.exons), cds=[(t.cds[0][0] + 60,
                                                             t.cds[-1][1])])
    assert pd.check(cut, fetch, both) == []   # 20 aa shorter is still a complete BUSCO


def _wait_tracks(qapp, panel, n, timeout=10.0):
    import time

    t0 = time.time()
    while (len(panel.canvas.tracks) < n or not panel._tracks_btn.isEnabled()) \
            and time.time() - t0 < timeout:
        qapp.processEvents()
    qapp.processEvents()


def test_busco_window_and_curate_line_follow_the_models(qapp, tmp_path):
    from editbrowser.widgets import busco_run
    from editbrowser.widgets import contig_view as cv

    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    # gA complete, gB a fragment, 3at1 coded in the genome under gC with a wrong frame
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"][:110]),
                                    ("gC", prots["3at1"])])
    ann = tmp_path / "ann.gff3"
    text = ann.read_text().split("\n")
    for i, ln in enumerate(text):           # gC's CDS one base on: the frame is off
        if ln.startswith("chr1\t.\tCDS") and "Parent=gC.t1" in ln:
            f = ln.split("\t")
            f[3], f[4] = str(int(f[3]) + 1), str(int(f[4]) - 2)
            text[i] = "\t".join(f)
    ann.write_text("\n".join(text))
    seq = fetch(0, 10 ** 6)
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60))
                  + "\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    try:
        _wait_tracks(qapp, panel, 1)
        panel.genes.start_editing(0)
        _wait_tracks(qapp, panel, 2)
        e = panel.genes
        e._quiet = True
        w = e.open_busco()
        assert w.parent() is None and w.isWindow()   # not kept above the browser
        assert w.live is None and not w.start.isHidden() and w.table.isHidden()
        from PySide6.QtWidgets import QLabel

        assert w.start_text.text() == "No BUSCO result yet for this gene track"
        # two ways only (qian 2026-11-30): a run of your own first, then the check
        # here; BUSCO's website linked, no command, no "Check the genome"
        assert w.open_btn.text() == "Open a BUSCO run…"
        assert w.start_btn.text() == "Run protein mode…" and w.start_btn.isEnabled()
        assert w.open_btn.mapTo(w, w.open_btn.rect().topLeft()).x() < \
            w.start_btn.mapTo(w, w.start_btn.rect().topLeft()).x()      # side by side
        assert not hasattr(w, "tool_btn") and not hasattr(busco_run, "run_busco_tool")
        texts = [x.text() for x in w.start.findChildren(QLabel)]
        assert any("busco.ezlab.org" in x and "transcriptome mode" in x for x in texts)
        # no gene track list in the window: the track is asked for at Check and
        # Open, every time (qian 2026-11-30); Cancel there does nothing
        assert not hasattr(w, "track_box")
        # Run protein mode: the track and the lineage in one window (qian)
        asked = []
        real_choose = busco_run.choose_run
        busco_run.choose_run = lambda _p, items, start=0: \
            asked.append((list(items), start))
        try:
            w.run_again()
        finally:
            busco_run.choose_run = real_choose
        assert asked and asked[0][0] == [e.track().name, "ann.gff3"]
        assert asked[0][1] == 0
        assert w.live is None
        # with the progress window, as in the app (closing it at the end once
        # counted as Stop, and the finished run was thrown away)
        out = e.check_busco(lin.path, wait=False)
        assert out == busco_run.out_path(e.track().path, "test_odb10")
        _wait_tracks(qapp, panel, 3)
        assert busco_run.busco_track(e) is not None
        line = e.panel.list.busco
        line.update_now()
        assert line.text() == "BUSCO 33.3%, 1 fragmented, 1 missing ›"
        # results found beside the annotation even when no BUSCO track is open (the
        # track loads later, or the app was restarted): never the start page again
        real = busco_run.busco_track
        busco_run.busco_track = lambda _e: None
        try:
            e.__dict__.pop("_busco_live", None)
            e.__dict__.pop("_busco_opening", None)
            assert busco_run.results_file(e) == out
            w.update_now(False)
            assert w.live is not None and w.start.isHidden()
        finally:
            busco_run.busco_track = real
        w.update_now(True)
        assert w.find_btn.isEnabled()
        assert w.source_lbl.text().startswith("ann (editing): Gene model check, test_odb10 (this "
                                              "track's proteins")
        assert w.start.isHidden() and not w.table.isHidden()
        shown = {r.busco: r.status for r in w._shown}
        assert shown == {"1at1": "S", "2at1": "F", "3at1": "M"}          # All
        # only BUSCO's categories (qian 2026-11-30)
        assert [t for t, _k in busco_run.SHOW] == ["All", "Complete", "Duplicated",
                                                   "Fragmented", "Missing"]
        # find the missing one: inside gC, whose frame is off
        cands = busco_run.find_missing(e, w.live.saved, wait=True)
        assert cands is not None and cands.exists()
        w.update_now(True)
        row = next(i for i, r in enumerate(w._shown) if r.busco == "3at1")
        assert w.table.item(row, 2).text() == "gC"
        assert w.table.item(row, 4).text().startswith("Inside this gene")
        w.go(row)
        t = e.track()
        assert t.primary()[0].id == "gC"
        e.refresh()
        p = e.panel
        rows = [p.issues.item(i).text() for i in range(p.issues.count())]
        assert any("matches the genome here" in r for r in rows), rows
        # fix the frame: 3at1 complete at once, in the window and the line
        g = t.doc.genes["gC"]
        tr = g.transcripts[0]
        a, b = tr.cds[0][0] - 1, tr.cds[-1][1] + 2
        e.run(lambda: t.doc.set_cds(tr.id, a, b), t)
        line.update_now()
        assert line.text() == "BUSCO 66.7%, 1 fragmented ›"
        w.update_now(False)
        row = next(i for i, r in enumerate(w._shown) if r.busco == "3at1")
        assert w._shown[row].status == "S"
        assert w.table.item(row, 4).text() == "Was missing"
        # check the other gene track (the annotation as loaded, not edited): its
        # own result beside it, listed here, not drawn and no ✕ marks
        e.__dict__[busco_run.TARGET_KEY] = str(ann)
        w.update_now(True)
        assert busco_run.target(e).path == ann and w.live is None
        assert not w.start.isHidden()
        n_tracks = len(panel.canvas.tracks) if hasattr(panel, "canvas") else None
        view_out = e.check_busco(lin.path, wait=True)
        assert view_out == tmp_path / ("ann.test_odb10" + busco.BUSCO_SUFFIX)
        w.update_now(True)
        assert w.live is not None and w.live.saved.path == view_out
        assert w.track_btn.isHidden() and w.find_btn.isHidden()
        assert {r.busco: r.status for r in w.rows}["3at1"] == "M"   # gC's frame is off
        if n_tracks is not None:
            assert len(panel.canvas.tracks) == n_tracks             # not drawn
        # never mixed up with the edited copy's results (ann.curated.*)
        assert busco_run.all_results(busco_run.target(e)) == [view_out]
        w.go(next(k for k, r in enumerate(w._shown) if r.genes))
        # the Result list holds both tracks' results, each naming its track; picking
        # one goes back to the copy being edited
        texts = [w.result_box.itemText(k) for k in range(w.result_box.count())]
        assert any(x.startswith("ann.gff3: ") for x in texts)
        assert any(x.startswith(e.track().name + ": ") for x in texts)
        w._pick_result(next(k for k in range(w.result_box.count())
                            if w.result_box.itemData(k) == str(out)))
        assert busco_run.target(e) is e.track()
        assert w.live.saved.path == out
        assert {r.busco: r.status for r in w.rows}["3at1"] == "S"
        w.close()
    finally:
        panel.close()


def _write(tmp_path, done):
    out = tmp_path / ("ann" + busco.BUSCO_SUFFIX)
    out.write_text("\n".join(done.lines) + "\n")
    return out


def test_saved_results_come_back_and_follow_edits_live(tmp_path):
    prots = _proteins(4)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"]),
                                    ("gC", prots["2at1"]), ("gD", prots["3at1"][:120]),
                                    ("gE", "M" + "AKLV" * 50)])
    done = busco.run(doc, fetch, lin.path)
    saved = busco.read_saved(_write(tmp_path, done))
    assert saved.status == {"1at1": "S", "2at1": "D", "3at1": "F", "4at1": "M"}
    assert saved.genes["2at1"] == sorted(saved.genes["2at1"]) or set(
        saved.genes["2at1"]) == {"gB", "gC"}
    assert saved.summary.startswith("BUSCO test_odb10: C:50.0%")
    live = busco.Live(saved)
    fo = lambda t, g: fetch                                         # noqa: E731
    rows = {r.busco: r for r in live.refresh(doc, fo)}
    assert {b: r.status for b, r in rows.items()} == saved.status
    assert live.summary() == "C:50.0%[S:25.0%,D:25.0%],F:25.0%,M:25.0%,n:4"
    assert busco.ROW_NAMES[rows["3at1"].status] == "Fragmented"
    assert rows["3at1"].expected == 300 and rows["3at1"].genes == ["gD"]
    # delete gC: 2at1 is single now
    doc.delete_gene("gC")
    # gE now codes for 4at1 (a gene added since BUSCO ran): no longer missing
    gE = doc.genes["gE"].transcripts[0]
    seq = fetch(0, 10 ** 6)
    s0 = gE.cds[0][0]
    cds4 = "".join(_CODON[a] for a in prots["4at1"]) + "TAA"
    seq2 = seq[:s0] + cds4 + seq[s0 + len(cds4):]
    fetch2 = lambda s, e: seq2[s:e]                                 # noqa: E731
    gE.cds = [(s0, s0 + len(cds4))]
    gE.exons = [(s0, s0 + len(cds4))]
    rows = {r.busco: r for r in live.refresh(doc, lambda t, g: fetch2)}
    assert rows["2at1"].status == "S" and rows["2at1"].genes == ["gB"]
    assert rows["4at1"].status == "S" and rows["4at1"].genes == ["gE"]
    assert live.counts()["M"] == 0


def test_find_where_a_missing_busco_gene_is(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    # 3at1 is in the genome (two exons, an intron of 90 bp) but has no gene
    cds = "".join(_CODON[a] for a in prots["3at1"]) + "TAA"
    rnd = random.Random(3)
    filler = "".join(rnd.choice("ACGT") for _ in range(3000)).replace("ATG", "ACG")
    intron = "GTAAGT" + "TTAATTAATTAA" * 7 + "TTTTAG"
    genome = filler + cds[:450] + intron + cds[450:] + filler
    got = busco.scan_genome(lin, ["3at1", "2at1"], [("chr1", genome)], cpus=1)
    assert [c.busco for c in got] == ["3at1"]
    c = got[0]
    assert c.seqid == "chr1" and c.strand == "+"
    assert abs(c.start - 3000) < 30 and abs(c.end - (3000 + len(cds) + len(intron) - 3)) < 30
    assert len(c.parts) == 2
    # on the minus strand too
    from editbrowser.backends.gene_models import reverse_complement
    got = busco.scan_genome(lin, ["3at1"], [("chr1", reverse_complement(genome))], cpus=1)
    assert got and got[0].strand == "-"
    lines = busco.candidate_lines(lin, got)
    path = tmp_path / ("ann.test_odb10" + busco.MISSING_SUFFIX)
    path.write_text("\n".join(lines) + "\n")
    assert busco.read_candidates(path)["3at1"][0] == "chr1"
    track = gt.open_track(path)
    assert not pd.is_domain_track(track)


def test_a_gene_whose_model_misses_the_busco_in_its_genome_gets_a_cross(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    # gA holds 1at1; gB lies where 3at1 is coded, but its CDS is one base off (frame)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["3at1"])])
    tB = doc.genes["gB"].transcripts[0]
    good = list(tB.cds)
    tB.cds = [(good[0][0] + 1, good[-1][1] - 2)]
    done = busco.run(doc, fetch, lin.path)
    assert done.result.status["3at1"] == "M"
    out = _write(tmp_path, done)
    seq = fetch(0, 10 ** 6)
    cands = busco.scan_genome(lin, done.result.missing(), [("chr1", seq)], cpus=1)
    assert [c.busco for c in cands] == ["3at1"]
    assert busco.overlapping_gene(doc, cands[0]) == "gB"
    assert busco.note_candidates(out, doc, lin, cands) == 1
    assert busco.note_candidates(out, doc, lin, cands) == 1          # replaced, not added
    notes = pd.read_notes(out)
    assert notes["gB.t1"].count("BUSCO:3at1 G") == 1
    assert [i.text for i in busco.check(tB, fetch, notes)] == [
        "BUSCO Protein 3at1 (3at1) matches the genome here, but not this protein "
        "(wrong exons or frame?)"]
    live = busco.Live(busco.read_saved(out))
    rows = {r.busco: r for r in live.refresh(doc, lambda t, g: fetch)}
    assert rows["3at1"].status == "M" and live.hints == {"3at1": "gB"}
    # the curator fixes the frame: no ✕, and the BUSCO is complete
    tB.cds = good
    assert busco.check(tB, fetch, notes) == []
    rows = {r.busco: r for r in live.refresh(doc, lambda t, g: fetch)}
    assert rows["3at1"].status == "S" and rows["3at1"].genes == ["gB"]


def test_a_right_model_just_under_the_cutoff_is_noted_not_crossed(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["3at1"])])
    tB = doc.genes["gB"].transcripts[0]
    full = busco.raw_score(lin, "3at1", tB.protein(fetch).rstrip("*"))
    assert full > 0
    lin.cutoff["3at1"] = full + 3                   # BUSCO's cutoff: 3 bits too strict
    assert busco.score_one(lin, "3at1", tB.protein(fetch)) is None     # "missing"
    cands = busco.scan_genome(lin, ["3at1"], [("chr1", fetch(0, 10 ** 6))], cpus=1)
    assert [c.busco for c in cands] == ["3at1"]
    out = tmp_path / ("ann.test_odb10" + busco.BUSCO_SUFFIX)
    out.write_text(f"##gff-version 3\n{busco.LINEAGE_KEY}\t{lin.path}\n"
                   "chr1\tBUSCO\tregion\t1\t2\t.\t+\t.\tID=x\n")
    assert busco.note_candidates(out, doc, lin, cands,
                                 protein_of=lambda t, g: t.protein(fetch)) == 1
    notes = pd.read_notes(out)
    assert "BUSCO:3at1 W" in notes["gB.t1"]
    assert busco.check(tB, fetch, notes) == []      # no ✕: the model is right


_HEAD = ("# BUSCO version is: 5.7.1 \n"
         "# The lineage dataset is: test_odb10 (Creation date: 2024-01-08, number of "
         "genomes: 5, number of BUSCOs: 4)\n")


def test_a_busco_runs_genome_mode_table_is_read_onto_the_models(tmp_path):
    prots = _proteins(4)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"]),
                                    ("gC", prots["2at1"])])
    gA, gB = doc.genes["gA"], doc.genes["gB"]
    run = tmp_path / "busco_out" / "run_test_odb10"
    run.mkdir(parents=True)
    rows = [
        f"1at1\tComplete\tchr1\t{gA.start + 1}\t{gA.end}\t+\t612.3\t300\turl\tProtein 1",
        f"2at1\tDuplicated\tchr1\t{gB.start + 1}\t{gB.end}\t+\t600.0\t300\turl\tProtein 2",
        f"2at1\tDuplicated\tchr1\t{doc.genes['gC'].start + 1}\t{doc.genes['gC'].end}\t+"
        "\t590.0\t300\turl\tProtein 2",
        "3at1\tComplete\tchr1\t50001\t50900\t-\t500.0\t300\turl\tProtein 3",   # no model
        "4at1\tMissing"]
    (run / "full_table.tsv").write_text(
        _HEAD + "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\t"
        "Length\tOrthoDB url\tDescription\n" + "\n".join(rows) + "\n")
    table = busco.read_full_table(busco.find_full_table(tmp_path / "busco_out"))
    assert table.genome_mode and table.lineage == "test_odb10" and len(table.rows) == 5
    lines, miss, counts = busco.import_table(doc, table, lin)
    assert counts["no_model"] == 1 and counts["matched"] == 3
    out = tmp_path / ("ann.test_odb10" + busco.BUSCO_SUFFIX)
    out.write_text("\n".join(lines) + "\n")
    saved = busco.read_saved(out)
    assert saved.status == {"1at1": "S", "2at1": "D", "3at1": "M", "4at1": "M"}
    assert saved.source.startswith("genome mode")
    live = busco.Live(saved)
    rows = {r.busco: r for r in live.refresh(doc, lambda t, g: fetch)}
    assert rows["1at1"].status == "S" and rows["2at1"].status == "D"
    assert rows["3at1"].status == "M"
    mpath = tmp_path / ("ann.test_odb10" + busco.MISSING_SUFFIX)
    mpath.write_text("\n".join(miss) + "\n")
    assert busco.read_candidates(mpath)["3at1"][:3] == ("chr1", 50000, 50900)
    # the duplicate is a ✕ on the model, as after our own search
    texts = [i.text for i in busco.check(gB.transcripts[0], fetch, pd.read_notes(out))]
    assert any("also in gC" in x for x in texts), texts
    assert busco.partner_label({"gB": "x", "gC": "y"}, "gC", "gB") == "y"
    # two copies with the same name (qian 2026-11-30: both bgh00853): the other
    # one's ID, never "also in" its own name
    gB.attrs["Name"] = doc.genes["gC"].attrs["Name"] = "same"
    lines, _m, _c = busco.import_table(doc, table, lin)
    out.write_text("\n".join(lines) + "\n")
    texts = [i.text for i in busco.check(gB.transcripts[0], fetch, pd.read_notes(out))]
    assert any(x.endswith("also in gC") for x in texts), texts


def test_a_busco_runs_protein_mode_table_maps_by_transcript_id(tmp_path):
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"])])
    path = tmp_path / "full_table.tsv"
    path.write_text(
        _HEAD + "# Busco id\tStatus\tSequence\tScore\tLength\tOrthoDB url\tDescription\n"
        "1at1\tComplete\tgA.t1\t612.3\t300\turl\tProtein 1\n"
        "2at1\tFragmented\tgB\t200.0\t120\turl\tProtein 2\n"
        "3at1\tComplete\tnot_here\t500.0\t300\turl\tProtein 3\n")
    table = busco.read_full_table(path)
    assert not table.genome_mode
    lines, _miss, counts = busco.import_table(doc, table, lin)
    assert counts["unmatched"] == 1 and counts["no_model"] == 0
    out = tmp_path / ("ann.test_odb10" + busco.BUSCO_SUFFIX)
    out.write_text("\n".join(lines) + "\n")
    saved = busco.read_saved(out)
    assert saved.status == {"1at1": "S", "2at1": "F", "3at1": "M"}
    texts = [i.text for i in busco.check(doc.genes["gB"].transcripts[0], fetch,
                                         pd.read_notes(out))]
    assert any("fragmented" in x for x in texts), texts
    assert busco.lineage_for_table(table, [str(lin.path)]) == lin.path


def test_a_transcriptome_run_maps_by_transcript_id(tmp_path):
    """qian 2026-11-30: a transcriptome mode table has places, but on transcripts:
    its rows go to the transcripts they name, not to genome positions."""
    prots = _proteins(3)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"])])
    run = tmp_path / "run_test_odb10"
    run.mkdir()
    path = run / "full_table.tsv"
    path.write_text(
        _HEAD + "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore"
        "\tLength\tOrthoDB url\tDescription\n"
        "1at1\tComplete\tgA.t1\t1\t903\t+\t612.3\t300\turl\tProtein 1\n"
        "2at1\tFragmented\tgB.t1\t4\t366\t+\t200.0\t120\turl\tProtein 2\n"
        "3at1\tComplete\tTRINITY_DN1_c0_g1_i1\t1\t900\t-\t500.0\t300\turl\tP3\n")
    table = busco.read_full_table(path)
    assert busco.run_mode(table, doc) == "transcriptome"
    lines, _miss, counts = busco.import_table(doc, table, lin)
    assert counts["mode"] == "transcriptome" and counts["unmatched"] == 1
    assert counts["no_model"] == 0
    out = tmp_path / ("ann.test_odb10" + busco.BUSCO_SUFFIX)
    out.write_text("\n".join(lines) + "\n")
    saved = busco.read_saved(out)
    assert saved.status == {"1at1": "S", "2at1": "F", "3at1": "M"}
    assert not saved.genome
    assert saved.label() == ("Gene model check, test_odb10 (imported BUSCO run, "
                             "transcriptome mode)")
    # BUSCO's short summary says the mode when it is there
    (run / "short_summary.specific.test_odb10.x.txt").write_text(
        "# BUSCO version is: 5.7.1\n# Summarized benchmarking in BUSCO notation for "
        "file x.fa\n# BUSCO was run in mode: euk_tran\n")
    assert busco.run_mode(table, doc) == "transcriptome"


def test_a_genome_run_opens_beside_the_check_of_the_models(qapp, tmp_path):
    """A BUSCO genome mode run of your own opens as a genome check, kept apart from
    a check of the models; both are listed, either shown, and either removed."""
    from editbrowser.widgets import busco_run
    from editbrowser.widgets import contig_view as cv

    prots = _proteins(2)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"])])
    gA = doc.genes["gA"]
    seq = fetch(0, 10 ** 6)
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60))
                  + "\n")
    ann = tmp_path / "ann.gff3"
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    run = tmp_path / "busco_out" / "run_test_odb10"
    run.mkdir(parents=True)
    (run / "full_table.tsv").write_text(
        _HEAD + "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\t"
        "Length\tOrthoDB url\tDescription\n"
        f"1at1\tComplete\tchr1\t{gA.start + 1}\t{gA.end}\t+\t612.3\t300\turl\tP1\n"
        f"2at1\tFragmented\tchr1\t{doc.genes['gB'].start + 1}\t{doc.genes['gB'].end}"
        "\t+\t100.0\t100\turl\tP2\n")
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    try:
        _wait_tracks(qapp, panel, 1)
        panel.genes.start_editing(0)
        _wait_tracks(qapp, panel, 2)
        e = panel.genes
        e._quiet = True
        w = e.open_busco()
        out = busco_run.import_run(e, run, lineage_path=lin.path)
        # kept apart from a check of the models
        assert out == busco_run.out_path(e.track().path, "test_odb10.genome")
        saved = busco.read_saved(out)
        assert saved.status == {"1at1": "S", "2at1": "F"}
        assert saved.source.startswith("genome mode") and saved.genome
        w.update_now(True)
        assert w.live is not None and w.start.isHidden()
        assert w.source_lbl.text().startswith("ann (editing): Genome check, test_odb10 (imported "
                                              "BUSCO run, genome mode")
        assert w.find_btn.isHidden()           # a genome check finds those itself
        # a check of the models too: both listed, either shown
        models = e.check_busco(lin.path, wait=True)
        assert models == busco_run.out_path(e.track().path, "test_odb10")
        w.update_now(True)
        assert w.source_lbl.text() == "Result:" and w.result_box.count() == 2
        assert w.live.saved.path == models and not w.find_btn.isHidden()
        # the two checks agree here; where they do not, the note says so
        r1 = next(r for r in w.rows if r.busco == "1at1")
        assert w._other_note(r1) == ""
        import dataclasses
        w.other = dataclasses.replace(w.other, genes=dict(w.other.genes, **{"1at1": []}))
        w.other_cands = {"1at1": ("chr1", 70000, 71000, 500.0, "")}
        assert w._other_note(r1) == "Genome check: at chr1:70,001 (no gene model there)"
        w.other = dataclasses.replace(w.other, genes=dict(w.other.genes, **{"1at1": ["gB"]}))
        assert w._other_note(r1) == f"Genome check: on {w._gene_name('gB')}"
        # a duplicated BUSCO: each click on its row goes to the next copy, and the
        # right-click menu lists them (qian 2026-11-30)
        import types
        dup = types.SimpleNamespace(busco="2at1", status="D", genes=["gA", "gB"])
        w._shown = [dup]
        w.go(0)
        assert w._copy_at == ("2at1", 0) and e.track().primary()[0].id == "gA"
        w.go(0)
        assert w._copy_at == ("2at1", 1) and e.track().primary()[0].id == "gB"
        assert w.empty.text().startswith("Copy 2 of 2: ")
        w.go(0)
        assert w._copy_at == ("2at1", 0)
        w.go_copy(dup, 1)
        assert e.track().primary()[0].id == "gB"
        assert w._place("gA") == f"chr1:{gA.start + 1:,}"
        w.fill()
        # Remove deletes a result (and its track); the other one shows then
        assert w.remove_btn.isVisible() and w.track_btn.isVisible()
        w._pick_result(next(k for k in range(2) if w.result_box.itemData(k) == str(models)))
        w._remove_result(ask=False)
        assert not models.exists() and w.live.saved.path == out
        assert "Genome check" in w.source_lbl.text()
        i = next(k for k in range(2) if w.result_box.itemData(k) == str(out))
        assert "Genome check" in w.result_box.itemText(i)
        w._pick_result(i)
        assert w.live.saved.path == out
        # a protein mode run: the user chooses the gene track its IDs belong to,
        # every time, with how many match (qian 2026-11-30)
        prun = tmp_path / "prot_out" / "run_test_odb10"
        prun.mkdir(parents=True)
        (prun / "full_table.tsv").write_text(
            _HEAD + "# Busco id\tStatus\tSequence\tScore\tLength\tOrthoDB url\t"
            "Description\n1at1\tComplete\tgA.t1\t612.3\t300\turl\tP1\n"
            "2at1\tComplete\tgB.t1\t600.0\t300\turl\tP2\n")
        asked = []

        def choose(_parent, _q, _info, items, start=0):
            asked.append(list(items))
            return next(k for k, x in enumerate(items) if "(editing)" not in x)

        e._quiet = False
        real_choose = busco_run.choose_track
        busco_run.choose_track = choose
        try:
            pout = busco_run.import_run(e, prun, lineage_path=lin.path)
        finally:
            busco_run.choose_track = real_choose
            e._quiet = True
        assert len(asked) == 1 and len(asked[0]) == 2
        assert all(x.endswith("2 of 2 proteins match") for x in asked[0])
        assert pout == tmp_path / ("ann.test_odb10" + busco.BUSCO_SUFFIX)
        assert busco_run.target(e).path == ann
        w.update_now(True)
        assert w.source_lbl.text().startswith("ann.gff3: ") or any(
            w.result_box.itemText(k).startswith("ann.gff3: ")
            for k in range(w.result_box.count()))
        assert w.live.saved.label().endswith("(imported BUSCO run, protein mode)")
        w.close()
    finally:
        panel.close()


def test_busco_results_without_features_open_as_an_empty_track(tmp_path):
    """qian 2026-11-30: a BUSCO results file with notes but no matched part (no
    features) gave "No features found" each time the session opened."""
    out = tmp_path / ("ann.leotiomycetes_odb10" + busco.BUSCO_SUFFIX)
    out.write_text("##gff-version 3\n# BUSCO leotiomycetes_odb10\n"
                   "##domains t1 BUSCO:1at1 M\n")
    t = gt.open_track(out)
    assert t.chrom_names() == [] and t.count("chr1") == 0
    plain = tmp_path / "empty.gff3"
    plain.write_text("##gff-version 3\n")
    with pytest.raises(gt.TrackError):            # any other empty file: still said
        gt.open_track(plain)


def test_the_lineage_window_lists_what_is_on_this_computer(qapp, tmp_path, monkeypatch):
    """qian 2026-11-30: make the lineage database easy: the lineages in
    busco_downloads and in added folders are listed, the last one picked first."""
    from PySide6.QtCore import QSettings

    from editbrowser.widgets import busco_run

    monkeypatch.setattr(busco_run, "lineage_home", lambda: tmp_path / "busco_downloads")
    monkeypatch.setattr(busco_run, "default_home", lambda: tmp_path / "busco_downloads")
    s = QSettings()
    for k in (busco_run.LINEAGE_KEY, busco_run.FOLDERS_KEY):
        s.remove(k)
    prots = _proteins(2)
    home = tmp_path / "busco_downloads" / "lineages"
    home.mkdir(parents=True)
    a = _lineage(home, prots)                     # test_odb10 in busco_downloads
    other = tmp_path / "mine"
    other.mkdir()
    b = _lineage(other, prots)
    b = b.path.rename(other / "other_odb12")
    try:
        d = busco_run.LineageDialog(None)
        assert [d.list.item(i).text() for i in range(d.list.count())] == [
            "test_odb10   (2 genes)"]
        busco_run.remember_folder(other)
        s.setValue(busco_run.LINEAGE_KEY, str(b))
        d.fill()
        names = [d.list.item(i).text().split()[0] for i in range(d.list.count())]
        assert names == ["test_odb10", "other_odb12"]
        assert d.chosen() == b                    # the last one used is picked
        assert a.path.name == "test_odb10"
    finally:
        for k in (busco_run.LINEAGE_KEY, busco_run.FOLDERS_KEY):
            s.remove(k)


def test_the_lineage_list_shows_paths_and_its_right_click(qapp, tmp_path, monkeypatch):
    """qian 2026-11-30: each lineage's path under its name; right-click Copy path,
    Reveal in Finder, Remove from list, Move to Trash; Add local database brings a
    removed one back; a failed download says how to get one by hand."""
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication, QFileDialog

    from editbrowser.widgets import busco_run

    monkeypatch.setattr(busco_run, "default_home", lambda: tmp_path / "busco_downloads")
    s = QSettings()
    keys = (busco_run.LINEAGE_KEY, busco_run.FOLDERS_KEY, busco_run.HOME_KEY,
            busco_run.HIDDEN_KEY)
    for k in keys:
        s.remove(k)
    home = tmp_path / "busco_downloads" / "lineages"
    home.mkdir(parents=True)
    a = _lineage(home, _proteins(2)).path
    new = tmp_path / "db"
    new.mkdir()
    b = _lineage(new, _proteins(2)).path.rename(new / "b_odb12")
    try:
        d = busco_run.LineageDialog(None)
        assert [d.list.item(i).data(256) for i in range(d.list.count())] == [str(a)]
        assert isinstance(d.list.itemDelegate(), busco_run._TwoLines)
        monkeypatch.setattr(QFileDialog, "getExistingDirectory",
                            staticmethod(lambda *_a, **_k: str(new)))
        d.add_folder()
        names = [d.list.item(i).text().split()[0] for i in range(d.list.count())]
        assert names == ["test_odb10", "b_odb12"]
        QApplication.clipboard().setText("")
        d.remove(b)                                   # out of the list, files kept
        assert [d.list.item(i).text().split()[0] for i in range(d.list.count())] == [
            "test_odb10"] and b.is_dir()
        d.add_folder()                                # back again
        assert d.list.count() == 2
        hint = busco_run.manual_hint("x")
        assert "busco-data.ezlab.org/v5/data/lineages/" in hint
        assert "Add local database" in hint
        # Run protein mode: gene tracks on top, the same lineage list below, Run
        r = busco_run.LineageDialog(None, tracks=["ann (editing)", "other.gff"],
                                    track_start=1)
        assert r.chosen_track() == 1 and r.use.text() == "Run"
        assert r.windowTitle() == "Run protein mode" and r.list.count() == 2
        # BUSCO's list loads in the background: a spinner line, no busy cursor
        import threading
        import time

        from PySide6.QtWidgets import QApplication as _A

        go = threading.Event()
        monkeypatch.setattr(busco_run, "find_busco_exe", lambda: None)
        monkeypatch.setattr(busco_run, "available_lineages",
                            lambda _e: (go.wait(5), (["x_odb12"], {"x_odb12": "1"}))[1])
        got = []
        monkeypatch.setattr(d, "_pick_download", lambda *a: got.append(a))
        d.download()
        assert not d.loading.isHidden() and "Loading" in d.loading.text()
        assert not d.dl.isEnabled() and _A.overrideCursor() is None
        go.set()
        end = time.time() + 5
        while not got and time.time() < end:
            qapp.processEvents()
            time.sleep(0.02)
        assert got and got[0][1] == ["x_odb12"] and d.loading.isHidden()
        assert d.dl.isEnabled()
    finally:
        for k in keys:
            s.remove(k)


def test_odb12_hmms_named_without_their_taxon_still_count(tmp_path):
    """qian 2026-11-30: fungi_odb12 gave 1,122 Missing: its HMM files say NAME 100051
    for 100051at4751.hmm. Hits carry the file's ID; with no lengths_cutoff a match
    is complete when it covers 80% of the HMM (BUSCO 6); a copy below 85% of the
    best score is not a duplicate."""
    from pyhmmer.plan7 import HMMFile

    prots = _proteins(2)
    lin = _lineage(tmp_path, prots)
    for bid in prots:                               # odb12 style: no taxon in NAME
        f = lin.path / "hmms" / f"{bid}.hmm"
        f.write_text(f.read_text().replace(f"NAME  {bid}", "NAME  " + bid[:-3]))
        with HMMFile(str(f)) as fh:
            assert fh.read().name in (bid[:-3], bid[:-3].encode())
    (lin.path / "lengths_cutoff").unlink()
    busco._HMMS.clear()
    busco._LINEAGES.clear()
    lin = busco.read_lineage(lin.path)
    a, b = list(prots)
    half = prots[a][: len(prots[a]) // 2]
    got = busco.search(lin, {"t1": prots[a], "t2": half, "t3": prots[b]})
    assert got["t1"].busco == a and got["t3"].busco == b
    res = busco.classify(lin, got, {"t1": "g1", "t2": "g2", "t3": "g3"})
    assert res.status[a] == "S" and res.genes[a] == ["g1"]    # g2 too weak a copy
    assert res.status[b] == "S"
    only_half = busco.classify(lin, {"t2": got["t2"]}, {"t2": "g2"})
    assert only_half.status[a] == "F"                         # half the HMM covered
    assert got["t1"].length >= 0.8 * lin.expected(a)


def test_download_window_has_the_list_and_where_it_is_saved(qapp, tmp_path,
                                                            monkeypatch):
    """qian 2026-11-30: the folder a lineage is saved to (the last one first) with
    Change… in the Download window; the list filters as you type; the lineage list
    comes from BUSCO's server file, plain names only, with their checksums."""
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QDialog, QFileDialog, QLineEdit, QListWidget

    from editbrowser.widgets import busco_run, dialogs

    names, dates = busco_run.parse_versions(
        "fungi_odb12\t2026-05-22\t" + "a" * 32 + "\tEukaryota\tlineages\n"
        "fungi_odb12.2\t2026-05-13\t" + "b" * 32 + "\tEukaryota\tlineages\n"
        "ajellomycetaceae_odb12\t2026-05-22\t" + "c" * 32 + "\tEukaryota\tlineages\n"
        "placement_files\t2026-01-01\t" + "d" * 32 + "\tx\tplacement_files\n")
    assert names == ["ajellomycetaceae_odb12", "fungi_odb12"]
    assert dates["fungi_odb12"] == "2026-05-22" and busco_run._MD5["fungi_odb12"] == "a" * 32
    s = QSettings()
    s.setValue(busco_run.HOME_KEY, str(tmp_path / "last"))
    other = tmp_path / "other"
    other.mkdir()
    seen = {}

    def run(d):
        seen["where"] = [x.text() for x in d.findChildren(QLabel)
                         if x.text().startswith("Saved to")]
        d.findChild(QLineEdit).setText("ajello")
        lst = d.findChild(QListWidget)
        seen["shown"] = [lst.item(i).text() for i in range(lst.count())
                         if not lst.item(i).isHidden()]
        ch = [b for b in d.findChildren(QPushButton) if b.text() == "Change…"][0]
        ch.click()
        seen["after"] = [x.text() for x in d.findChildren(QLabel)
                         if x.text().startswith("Saved to")]
        return QDialog.DialogCode.Accepted

    from PySide6.QtWidgets import QLabel, QPushButton

    monkeypatch.setattr(dialogs.Dialog, "exec", run)
    monkeypatch.setattr(QFileDialog, "getExistingDirectory",
                        staticmethod(lambda *_a, **_k: str(other)))
    try:
        got = busco_run.choose_download(None, names)
    finally:
        s.remove(busco_run.HOME_KEY)
    assert seen["where"] == [f"Saved to {tmp_path / 'last' / 'lineages'}"]
    assert seen["shown"] == ["ajellomycetaceae_odb12"]
    assert seen["after"] == [f"Saved to {other / 'lineages'}"]
    assert got == ("ajellomycetaceae_odb12", other)


def test_expected_length_comes_from_the_hmm_without_lengths(tmp_path):
    """qian 2026-11-30: fungi_odb12 showed "1,172 of 0": with no usable
    lengths_cutoff the expected length is the HMM's own length."""
    prots = _proteins(2)
    lin = _lineage(tmp_path, prots)
    assert lin.expected("1at1") == len(prots["1at1"])
    (lin.path / "lengths_cutoff").write_text("")
    bare = busco.read_lineage(lin.path)
    assert bare.length == {}
    assert abs(bare.expected("1at1") - len(prots["1at1"])) <= 5
    (lin.path / "lengths_cutoff").write_text("1at1\t25\t310\n")      # three columns
    assert busco.read_lineage(lin.path).length["1at1"] == (310.0, 25.0)


def test_lineage_list_falls_back_to_curl_on_a_certificate_error(monkeypatch):
    """qian 2026-11-30: a Python without certificates (python.org on macOS) gave
    CERTIFICATE_VERIFY_FAILED; curl uses the computer's own certificates."""
    import ssl
    import urllib.error
    import urllib.request

    from editbrowser.widgets import busco_run

    def bad(*_a, **_k):
        raise urllib.error.URLError(ssl.SSLCertVerificationError(
            1, "[SSL: CERTIFICATE_VERIFY_FAILED] certificate verify failed"))

    monkeypatch.setattr(urllib.request, "urlopen", bad)
    seen = []
    monkeypatch.setattr(busco_run, "_curl", lambda url, *a, **k: seen.append(url) or
                        b"fungi_odb12\t2025-01-01\thash\tfungi\tlineages\n")
    names, dates = busco_run.available_lineages(None)
    assert names == ["fungi_odb12"] and dates["fungi_odb12"] == "2025-01-01"
    assert seen == [f"{busco_run.DATA_URL}/file_versions.tsv"]


def test_a_bed_of_transcripts_is_a_gene_track_for_busco(tmp_path):
    """qian 2026-11-30: a protein / transcriptome run can belong to a GFF, GTF or
    BED: a BED12 (blocks, thick part = CDS) is read as genes for BUSCO."""
    from editbrowser.widgets import busco_run

    prots = _proteins(2)
    lin = _lineage(tmp_path, prots)
    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"])])
    bed = tmp_path / "models.bed"
    lines = []
    for gid in ("gA", "gB"):
        g = doc.genes[gid]
        # two blocks on one exon's halves: a BED12 the way tools write them
        mid = (g.start + g.end) // 2
        lines.append("\t".join(["chr1", str(g.start), str(g.end), f"{gid}.t1", "0", "+",
                                str(g.start), str(g.end), "0", "2",
                                f"{mid - g.start},{g.end - mid},",
                                f"0,{mid - g.start},"]))
    bed.write_text("track name=x\n" + "\n".join(lines) + "\n")
    assert busco_run.bed_has_models(bed)
    assert not busco_run.bed_has_models(tmp_path / "ann.gff3")
    plain = tmp_path / "plain.bed"
    plain.write_text("chr1\t10\t20\tte1\n")
    assert not busco_run.bed_has_models(plain)
    gff = busco_run.bed_as_gff3(bed)
    got = gm.GeneDocument(gff, journal=False)
    tx = got.find("gA.t1")[1]
    assert tx.protein(fetch).rstrip("*") == prots["1at1"]   # blocks joined
    assert busco_run.out_path(bed, "test_odb10").name == "models.test_odb10.busco.gff3"
    # a protein mode table names the BED's transcripts
    path = tmp_path / "full_table.tsv"
    path.write_text(
        _HEAD + "# Busco id\tStatus\tSequence\tScore\tLength\tOrthoDB url\tDescription\n"
        "1at1\tComplete\tgA.t1\t612.3\t300\turl\tProtein 1\n"
        "2at1\tComplete\tgB.t1\t600.0\t300\turl\tProtein 2\n")
    table = busco.read_full_table(path)
    lines2, _m, counts = busco.import_table(got, table, lin)
    assert counts["matched"] == 2 and counts["unmatched"] == 0


def _genome_only(qapp, tmp_path, prots):
    from editbrowser.widgets import contig_view as cv

    doc, fetch = _genome(tmp_path, [("gA", prots["1at1"]), ("gB", prots["2at1"])])
    seq = fetch(0, 10 ** 6)
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60))
                  + "\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    qapp.processEvents()
    return panel, doc


def _wait_for(qapp, cond, timeout=10.0):
    import time

    t0 = time.time()
    while not cond() and time.time() - t0 < timeout:
        qapp.processEvents()
    return cond()


def test_run_protein_mode_offers_a_gene_file_when_none_is_open(qapp, tmp_path,
                                                                monkeypatch):
    """qian 2026-12-11: with only a genome open, both BUSCO buttons did nothing (they
    were disabled but looked live). Run protein mode now asks for a GFF3 / GTF, opens
    it and goes on."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    from editbrowser.widgets import busco_run

    panel, _doc = _genome_only(qapp, tmp_path, _proteins(2))
    ann = tmp_path / "ann.gff3"
    asked = []
    monkeypatch.setattr(QMessageBox, "exec", lambda self: asked.append(self.text()) or 0)
    monkeypatch.setattr(QMessageBox, "clickedButton", lambda self: next(
        b for b in self.buttons() if b.text().startswith("Add a gene file")))
    monkeypatch.setattr(QFileDialog, "getOpenFileName",
                        staticmethod(lambda *a, **k: (str(ann), "")))
    ran = []
    monkeypatch.setattr(busco_run, "ask_run",
                        lambda editor: ran.append(busco_run.target(editor)) or None)
    try:
        e = panel.genes
        w = e.open_busco()
        assert busco_run.gene_tracks(e) == []
        assert w.start_text.text() == "No gene track open"
        assert w.open_btn.isEnabled() and w.start_btn.isEnabled()    # never dead
        w.start_btn.click()
        assert asked == ["No gene track is open"]
        assert _wait_for(qapp, lambda: ran)
        assert ran[0] is not None and Path(ran[0].path) == ann
        w.update_now(True)
        assert w.start_text.text() == "No BUSCO result yet for this gene track"
        w.close()
    finally:
        panel.close()
        panel.deleteLater()
        qapp.processEvents()


def test_a_genome_run_opens_with_no_gene_track(qapp, tmp_path, monkeypatch):
    """qian 2026-12-11: Open a BUSCO run must not ask for a gene file first. A genome
    mode run opens straight away as a track of its BUSCO genes."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    from editbrowser.widgets import busco_run

    prots = _proteins(2)
    panel, doc = _genome_only(qapp, tmp_path, prots)
    gA = doc.genes["gA"]
    run = tmp_path / "busco_out" / "run_test_odb10"
    run.mkdir(parents=True)
    rows = [f"1at1\tComplete\tchr1\t{gA.start + 1}\t{gA.end}\t+\t612.3\t300\turl\tP 1",
            "2at1\tMissing"]
    (run / "full_table.tsv").write_text(
        _HEAD + "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\t"
        "Length\tOrthoDB url\tDescription\n" + "\n".join(rows) + "\n")
    told = []
    monkeypatch.setattr(QMessageBox, "information",
                        staticmethod(lambda _p, _t, text, *a, **k: told.append(text)))
    monkeypatch.setattr(QMessageBox, "exec", lambda self: pytest.fail(self.text()))
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(
        lambda *a, **k: (str(run / "full_table.tsv"), "")))
    try:
        e = panel.genes
        w = e.open_busco()
        w.open_btn.click()
        out = tmp_path / ("g.fa.test_odb10.genome" + busco.BUSCO_SUFFIX)
        assert out.exists()
        text = out.read_text()
        assert "BUSCO_complete" in text and "busco=1at1" in text and "2at1" not in \
            text.split("\n", 3)[-1]
        assert _wait_for(qapp, lambda: any(str(getattr(x, "path", "")) == str(out)
                                           for x in panel.canvas.tracks))
        assert busco_run.gene_tracks(e) == []          # not taken for gene models
        assert told and "Complete 50.0%" in told[0] and "missing 1" in told[0]
        assert w.start_text.text().startswith("BUSCO run open as a track: complete 50.0%")
        w.close()
    finally:
        panel.close()
        panel.deleteLater()
        qapp.processEvents()


def test_a_protein_run_with_no_gene_track_asks_its_annotation(qapp, tmp_path,
                                                             monkeypatch):
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    from editbrowser.widgets import busco_run

    panel, _doc = _genome_only(qapp, tmp_path, _proteins(2))
    ann = tmp_path / "ann.gff3"
    table = tmp_path / "full_table.tsv"
    table.write_text(_HEAD + "# Busco id\tStatus\tSequence\tScore\tLength\t"
                     "OrthoDB url\tDescription\n1at1\tComplete\tgA.t1\t612.3\t300\t"
                     "url\tP 1\n2at1\tMissing\n")
    asked = []
    monkeypatch.setattr(QMessageBox, "exec", lambda self: asked.append(self.text()) or 0)
    monkeypatch.setattr(QMessageBox, "clickedButton", lambda self: next(
        b for b in self.buttons() if b.text().startswith("Choose annotation")))
    files = [str(table), str(ann)]
    monkeypatch.setattr(QFileDialog, "getOpenFileName",
                        staticmethod(lambda *a, **k: (files.pop(0), "")))
    again = []
    real = busco_run.import_run

    def spy(editor, path=None, *a, **k):
        if path is not None:
            again.append(path)
            return None
        return real(editor, path, *a, **k)
    monkeypatch.setattr(busco_run, "import_run", spy)
    try:
        e = panel.genes
        assert real(e) is None
        assert asked == ["Choose the annotation these proteins came from"]
        assert _wait_for(qapp, lambda: again)
        assert Path(again[0]) == table
        assert [Path(x.path) for x in busco_run.gene_tracks(e)] == [ann]
    finally:
        panel.close()
        panel.deleteLater()
        qapp.processEvents()


def test_disabled_footer_buttons_look_disabled():
    from PySide6.QtGui import QColor

    from editbrowser.widgets.help_dialogs import _button_qss

    qss = _button_qss("helpButton", {"win": QColor("#ececec"), "dark": False})
    assert "QPushButton#helpButton:disabled" in qss
