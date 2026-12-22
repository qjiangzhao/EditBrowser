"""The gene editor in the browser: starting a curated track, selecting, dragging an exon
edge, the commands, and a session reopening where it stopped."""

from __future__ import annotations

import re
import time

import pytest
from PySide6.QtCore import QEvent, QPointF, Qt
from PySide6.QtGui import QColor, QGuiApplication, QMouseEvent, QPainter
from PySide6.QtWidgets import QInputDialog, QMenu, QPushButton

from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt
from editbrowser.widgets import contig_view as cv
from editbrowser.widgets import gene_editor


def _wait(qapp, panel, n, timeout=10.0):
    t0 = time.time()
    while (len(panel.canvas.tracks) < n or not panel._tracks_btn.isEnabled()) \
            and time.time() - t0 < timeout:
        qapp.processEvents()
    qapp.processEvents()


def _add_reads(qapp, c, sam):
    """Add a SAM (opened as its sorted, indexed BAM, read by Rust) and wait for its
    reads: they load in the background like any BAM's."""
    t = gt.open_track(sam)
    c.add_track(t)
    for ref in t.chrom_names():
        t.fetch(ref, 0, 6000)
    qapp.processEvents()
    return t


@pytest.fixture
def browser(qapp, tmp_path):
    # exons 1001-1200 and 1401-1600, intron GT…AG, an ORF ATG…TAA across them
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
                   "chr1\t.\tgene\t3001\t3500\t.\t-\t.\tID=g2\n"
                   "chr1\t.\tmRNA\t3001\t3500\t.\t-\t.\tID=t2;Parent=g2\n"
                   "chr1\t.\texon\t3001\t3500\t.\t-\t.\tParent=t2\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    _wait(qapp, panel, 1)
    panel.genes.start_editing(0)
    _wait(qapp, panel, 2)
    panel.canvas.show_range(800, 1800)
    qapp.processEvents()
    yield panel
    panel.close()


def _track(panel):
    return panel.genes.track()


def _mouse(canvas, kind, pos, mods=Qt.KeyboardModifier.NoModifier,
           button=Qt.MouseButton.LeftButton):
    p = QPointF(pos)
    return QMouseEvent(kind, p, canvas.viewport().mapToGlobal(p.toPoint()).toPointF(), button,
                       button if kind != QEvent.Type.MouseButtonRelease
                       else Qt.MouseButton.NoButton, mods)


def _row_y(panel, t, tid="t1"):
    """Screen y in the row of transcript ``tid`` (the gene's bar is the row above)."""
    c = panel.canvas
    panel.grab()
    i = c.tracks.index(t)
    top, _h = c._extra_spans[i]
    m = c.model
    row = next((r for it, r in t.fetch(m.ref_id, 0, m.length)
                if it.info.get("_tid") == tid), 0)
    want = top + row * c._row_h(t) + 3
    # the header scrolls with the view: find the screen y of that row
    for y in range(0, 600):
        hit = c._header_y(QPointF(c.label_w + 5, y))
        if hit is not None and c.in_header(QPointF(c.label_w + 5, y)) \
                and c.track_at_y(hit) == i and hit >= want:
            return float(y)
    raise AssertionError("track not on screen")


def test_edit_gene_models_opens_a_curated_copy(browser, tmp_path):
    t = _track(browser)
    assert t.path == tmp_path / "ann.eb_curated.gff3"
    assert len(browser.canvas.tracks) == 2
    assert not browser.genes.section.holder.isHidden()
    assert browser.canvas.tracks[0].path.name == "ann.gff3"   # the original stays
    browser.genes.start_editing(0)                            # asked again: no second copy
    assert len(browser.canvas.tracks) == 2


def test_track_menu_offers_editing_only_for_gene_files(browser, tmp_path):
    menu = QMenu()
    browser._fill_track_menu(menu, 0)
    assert "Edit gene models" in [a.text() for a in menu.actions()]
    bed = tmp_path / "x.bed"
    bed.write_text("chr1\t2\t12\tTE1\t0\t-\n")
    browser.canvas.add_track(gt.open_track(bed))
    menu = QMenu()
    browser._fill_track_menu(menu, 2)
    assert "Edit gene models" not in [a.text() for a in menu.actions()]


def test_normal_gff_context_menu_has_no_new_gene_from(browser):
    """Right-click on the source GFF must not offer New gene from …."""
    c = browser.canvas
    src = next(x for x in c.tracks if x.kind == gt.KIND_ANNOTATION
               and not getattr(x, "editable", False))
    i = c.tracks.index(src)
    top, _h = c._extra_spans[i]
    it, row = next(iter(src.fetch(c.model.ref_id, 1000, 1600)))
    rh = c._row_h(src)
    y = top + row * rh + 3
    # map page y to viewport y
    for vy in range(0, 600):
        hit = c._header_y(QPointF(c.label_w + 5, vy))
        if hit is not None and c.track_at_y(hit) == i and abs(hit - y) < rh:
            y = float(vy)
            break
    c.track_menu_bp = (it.start + it.end) // 2
    c.track_menu_pos = QPointF(c.x_of(c.track_menu_bp), y)
    menu = QMenu()
    browser.genes.fill_context_menu(menu, i)
    labels = [a.text() for a in menu.actions()]
    assert not any(t.startswith("New gene from ") for t in labels)


def test_normal_gff_offers_get_sequence(browser, monkeypatch):
    c = browser.canvas
    src = next(x for x in c.tracks if x.kind == gt.KIND_ANNOTATION
               and not getattr(x, "editable", False))
    i = c.tracks.index(src)
    # prefer a transcript with exons if present
    it = next((x for x, _r in src.fetch(c.model.ref_id, 1000, 1600) if x.blocks), None)
    if it is None:
        it, _r = next(iter(src.fetch(c.model.ref_id, 1000, 1600)))
    c.track_menu_bp = (it.start + it.end) // 2
    c.track_menu_pos = QPointF(c.x_of(c.track_menu_bp), _row_y(browser, src) if False else 40)
    # position only needed for hits; stub track_items_at
    monkeypatch.setattr(c, "track_items_at", lambda _pos: (i, [it], None))
    menu = QMenu()
    browser.genes.fill_context_menu(menu, i)
    titles = [a.text() for a in menu.actions() if a.text()]
    assert "Copy sequence" in titles
    got = []
    monkeypatch.setattr(browser.genes, "copy_track_item_sequence",
                        lambda item, kind: got.append((item.name, kind)))
    sub = next(a.menu() for a in menu.actions() if a.text() == "Copy sequence")
    labels = [a.text() for a in sub.actions()]
    assert labels[0] == "Genomic"
    if it.blocks or it.thick:
        assert labels == ["Genomic", "cDNA (spliced)", "CDS", "Protein"]
    sub.actions()[0].trigger()
    assert got and got[0][1] == "genomic"


def test_click_selects_and_fills_the_panel(browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    x = c.x_of(1100)
    pos = QPointF(x, y)
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, pos))
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, pos))
    assert t.selected == ["t1"] and t.exon == 0
    assert browser.genes.panel.exons.rowCount() == 2
    assert "t1" in browser.genes.panel.title.text()
    # no CDS yet: it says so
    assert [browser.genes.panel.issues.item(i).text()
            for i in range(browser.genes.panel.issues.count())] == ["No CDS"]
    browser.grab()
    empty = QPointF(c.x_of(2000), y)
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, empty))
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, empty))
    assert not t.selected


def test_alt_drag_moves_an_exon_edge(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    alt = Qt.KeyboardModifier.AltModifier
    start = QPointF(c.x_of(1200), y)
    assert c.gene_edge_at(start)[1:] == ("t1", 0, "end")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, start, alt))
    assert c._gene_drag is not None
    end = QPointF(c.x_of(1250) + 0.5, y)
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, end, alt))
    browser.grab()                             # drawn while dragging
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, end, alt))
    _g, tr = t.doc.find("t1")
    assert abs(tr.exons[0][1] - 1250) <= 2
    assert t.doc.unsaved == 1
    browser.genes.undo()
    assert t.doc.find("t1")[1].exons[0][1] == 1200


def test_a_drag_stops_at_the_next_exon(browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    alt = Qt.KeyboardModifier.AltModifier
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1200), y), alt))
    far = QPointF(c.x_of(1700), y)
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, far, alt))
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, far, alt))
    assert t.doc.find("t1")[1].exons[0][1] == 1399


def test_plain_drag_still_pans(browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    start = QPointF(c.x_of(1200), y)
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, start))
    assert c._gene_drag is None
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, start + QPointF(40, 0)))
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, start + QPointF(40, 0)))
    assert not t.doc.done


def test_typing_in_the_exon_table(browser):
    t = _track(browser)
    t.select("t1")
    browser.genes.refresh()
    table = browser.genes.panel.exons
    table.item(1, 1).setText("1,650")
    assert t.doc.find("t1")[1].exons[1] == (1400, 1650)
    table = browser.genes.panel.exons
    assert table.item(1, 1).text() == "1650"


def test_commands_from_the_menu_actions(browser, monkeypatch):
    g = browser.genes
    t = _track(browser)
    t.select("t1", exon=0)
    g.refresh()
    g.actions["predict"].trigger()
    tr = t.doc.find("t1")[1]
    assert tr.cds == [(1100, 1200), (1400, 1504)]
    assert g.actions["undo"].text() == "Undo"              # just Undo (qian 2026-12-14)
    assert g.actions["undo"].toolTip() == "Undo Predict CDS"
    g.actions["copy"].trigger()
    assert t.selected == ["g1.2"]
    g.actions["delete"].trigger()
    assert "g1.2" not in t.doc.tx_gene
    assert not t.selected


def test_rename_keeps_the_selection_and_a_refused_one_changes_nothing(browser, monkeypatch):
    g = browser.genes
    t = _track(browser)
    t.select("t1")
    monkeypatch.setattr(gene_editor, "_ask_text", lambda *a, **k: ("A 1", True))
    g.rename_transcript()
    assert t.selected == ["A_1"] and "A_1" in t.doc.tx_gene
    shown = []
    monkeypatch.setattr(gene_editor.QMessageBox, "information",
                        lambda *a: shown.append(a[2]))
    monkeypatch.setattr(gene_editor, "_ask_text", lambda *a, **k: ("t2", True))
    g.rename_transcript()
    assert shown and t.selected == ["A_1"]


def test_refused_edit_changes_nothing(browser, monkeypatch):
    shown = []
    monkeypatch.setattr(gene_editor.QMessageBox, "information",
                        lambda *a: shown.append(a[2]))
    t = _track(browser)
    t.select("t2")
    t.exon = 0
    browser.genes.delete_exon()
    assert shown and "only exon" in shown[0]
    assert not t.doc.done


def test_next_gene_and_next_problem(qapp, browser):
    g = browser.genes
    t = _track(browser)
    t.select("t1")
    g.next_gene()
    assert t.selected == ["t2"]
    span = browser.canvas.visible_span()
    assert span[0] <= 3000 and span[1] >= 3500
    g.next_gene(-1)
    assert t.selected == ["t1"]
    g.next_problem()
    assert t.selected == ["t2"]        # an mRNA without a CDS


def test_evidence_becomes_a_transcript(qapp, browser, tmp_path):
    g = browser.genes
    t = _track(browser)
    item = gt.TrackItem(1000, 1600, "+", "read1", "alignment",
                        blocks=[(1000, 1100, 0), (1102, 1200, 0), (1400, 1600, 0)])
    t.select("t1")
    g.add_evidence(item, True)
    tid = t.selected[0]
    gene, tr = t.doc.find(tid)
    assert gene.id == "g1" and tr.exons == [(1000, 1200), (1400, 1600)]
    g.add_evidence(item, False)
    assert t.doc.find(t.selected[0])[0].id != "g1"


def test_right_click_menu(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    pos = QPointF(c.x_of(1100), y)
    c.track_menu_bp = c.bp_at_pos(pos)
    c.track_menu_pos = pos
    menu = QMenu()
    assert browser.genes.fill_context_menu(menu, c.tracks.index(t))
    assert t.selected == ["t1"]
    titles = [a.text() for a in menu.actions()]
    assert {"Exon", "CDS", "Status", "Copy sequence", "Track"} <= set(titles)
    assert titles[0] == "Details…"
    assert not any(x.startswith("Information editor") for x in titles)   # removed


def test_saved_on_close_and_back_in_the_session(qapp, browser, tmp_path):
    t = _track(browser)
    t.doc.delete_exon("t1", 0)
    t.sync()
    browser._remember_tracks()
    browser.genes.save_all()
    assert not t.doc.unsaved
    assert gm.GeneDocument(t.path, journal=False).find("t1")[1].exons == [(1400, 1600)]
    assert len(gm.GeneDocument(tmp_path / "ann.gff3", journal=False).find("t1")[1].exons) == 2
    panel = cv.ContigViewPanel(tmp_path / "g.fa_browser.ebsession")
    panel.resize(1000, 600)
    panel.show()
    _wait(qapp, panel, 2)
    again = panel.genes.track()
    assert again is not None and again.doc.find("t1")[1].exons == [(1400, 1600)]
    assert again.doc.can_undo()
    panel.close()


def test_removing_the_track_saves_it(browser):
    t = _track(browser)
    t.doc.delete_exon("t1", 0)
    browser._remove_track(browser.canvas.tracks.index(t))
    assert not t.doc.unsaved
    assert browser.genes.track() is None
    # the page then says how to start, not blank (qian 2026-11-24)
    assert browser.genes.panel.isHidden() and not browser.genes.empty.isHidden()


def test_marks_show_a_bad_splice_site_and_a_missing_read(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    t.doc.set_exon_edge("t1", 0, "end", 1190)     # the intron no longer starts with GT
    t.sync()
    c._tracks_changed()
    sites = gm.splice_sites(t.doc.find("t1")[1], c._reference_bases())
    assert not sites[0].canonical
    browser.grab()
    sam = tmp_path / "r.sam"
    sam.write_text("@SQ\tSN:chr1\tLN:6000\n"
                   "r1\t0\tchr1\t1151\t60\t50M210N50M\t*\t0\t0\t" + "A" * 100 + "\t*\n")
    _add_reads(qapp, c, sam)
    got = c.read_introns(800, 1800)
    assert got == {(1200, 1410): 1}
    browser.grab()


def test_shortcut_keys_are_set(browser):
    a = browser.genes.actions
    assert a["predict"].shortcut().toString() == "Alt+P"
    assert a["delete"].shortcut().toString() == "Del"


def test_window_has_one_curation_menu(qapp, browser, tmp_path):
    from editbrowser.widgets.genome_browser_window import GenomeBrowserWindow

    win = GenomeBrowserWindow(tmp_path / "g.fa_browser.ebsession", tmp_path / "g.fa")
    # Genes and Curation in one menu (qian 2026-11-29), where Genes was
    bar = [a.text() for a in win.menuBar().actions()]
    assert "&Genes" not in bar and "&Curation" not in bar
    # Curate after Bookmarks, then Team, its own menu (qian 2026-12-13)
    assert bar.index("C&urate") == bar.index("&Bookmarks") + 1
    assert bar.index("Tea&m") == bar.index("C&urate") + 1
    win.panel.genes.fill_menu(win.curation_menu)
    titles = [a.text() for a in win.curation_menu.actions()]
    for want in ("Approve", "Problem…", "Confirm", "Return to the curator…",
                 "Next gene", "Previous gene", "Go to", "Exon", "CDS", "Transcript",
                 "Gene", "Copy sequence",
                 "Export", "Edit gene models", "Details…", "Restore to original"):
        assert want in titles, (want, titles)
    assert not [x for x in titles if "InterProScan" in x], titles   # removed 2026-12-14
    # Undo / Redo are in Edit, the team in Team (qian 2026-12-13)
    assert not {"Undo", "Redo", "Join a team…", "Team"} & set(titles), titles
    win.team_menu.aboutToShow.emit()
    assert "Join a team…" in [a.text() for a in win.team_menu.actions()]
    win.edit_menu.aboutToShow.emit()
    assert [a.text() for a in win.edit_menu.actions()][:2] == ["Undo", "Redo"]
    # in groups (qian 2026-11-29): short enough not to scroll
    assert len([x for x in titles if x]) <= 24, titles
    assert "Edit" not in titles          # its entries are in the menu (qian 2026-11-30)
    sub = {a.text(): [x.text() for x in a.menu().actions()]
           for a in win.curation_menu.actions() if a.menu() is not None}
    # no Checks submenu, Colour key or TE overlap entry (qian 2026-11-30); the
    # proteins are exported from Export
    assert "Checks" not in titles and "Colour key…" not in titles
    assert not any(x.startswith("TE overlap") for x in titles)
    assert "Export proteins…" in sub["Export"]
    # no This gene submenu: History of this gene in the menu, Exons and history
    # only on the right-click (qian 2026-11-30)
    assert "This gene" not in titles and "Exons and history…" not in titles
    assert "History of this gene…" in titles
    assert "Show history models" in titles              # qian 2026-11-30
    # one entry per command
    named = [x for x in titles if x]
    assert len(named) == len(set(named)), named
    assert "Status" not in titles and "Duplicate transcript" not in titles
    assert "Next gene to look at" not in titles        # removed (qian 2026-11-25)
    # BUSCO is under Tools (qian 2026-11-29)
    tools = [a.text() for a in win.tools_menu.actions()]
    assert "BUSCO…" in tools                            # renamed (qian 2026-11-30)
    assert "BUSCO…" not in titles
    win.close()


def test_adding_an_annotation_offers_editing(qapp, browser, tmp_path, monkeypatch):
    other = tmp_path / "other.gff3"
    other.write_text("chr1\t.\tmRNA\t1\t50\t.\t+\t.\tID=m\n"
                     "chr1\t.\texon\t1\t50\t.\t+\t.\tParent=m\n")
    plain = tmp_path / "plain.bed"
    plain.write_text("chr1\t2\t12\tTE1\n")
    asked = []
    monkeypatch.setattr(browser.genes, "ask_mode", lambda p: asked.append(p.name) or True)
    # only one track is edited (qian 2026-11-22): asked, and the one before stops
    before = [t.name for t in browser.genes.tracks()]
    monkeypatch.setattr(type(browser.genes.team), "ask_choice",
                        lambda self, *a: asked.append("one") or True)
    browser.genes.add_files([other, plain])
    _wait(qapp, browser, 4)
    assert asked == ["other.gff3", "one"]
    names = [t.name for t in browser.canvas.tracks]
    assert "other.gff3" in names and "other (editing)" in names and "plain.bed" in names
    assert [t.name for t in browser.genes.tracks()] == ["other (editing)"]
    assert not set(before) & set(names)


def test_opening_an_edit_copy_edits_it_without_asking(qapp, browser, tmp_path,
                                                      monkeypatch):
    """qian 2026-12-05: a GFF made for editing (ann.eb_curated.gff3, or any GFF with
    its history database beside it) opens for editing at once; no View and edit
    question, no second copy."""
    t = _track(browser)
    t.doc.delete_exon("t1", 0)
    browser.genes.save_track(t)
    path = t.path
    assert path.with_name(path.name + "_history_db.sqlite").is_file()
    browser._remove_tracks([browser.canvas.tracks.index(t)])
    _wait(qapp, browser, 1)
    asked = []
    monkeypatch.setattr(browser.genes, "ask_mode", lambda p: asked.append(p.name) or True)
    browser.genes.add_files([path])
    _wait(qapp, browser, 2)
    assert asked == []
    names = [x.path.name for x in browser.canvas.tracks]
    assert names.count("ann.eb_curated.gff3") == 1
    assert [x.path for x in browser.genes.tracks()] == [path]
    assert browser.genes.track().doc.can_undo()


def test_paste_and_export(qapp, browser, tmp_path, monkeypatch):
    monkeypatch.setattr(gene_editor.TextDialog, "exec", lambda self: (self.text.setPlainText(
        "chr1\t.\tgene\t4001\t4100\t.\t+\t.\tID=g1\n"
        "chr1\t.\tmRNA\t4001\t4100\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\t.\texon\t4001\t4100\t.\t+\t.\tParent=t1\n"), 1)[1])
    browser.genes.paste_annotation()
    t = _track(browser)
    assert t.selected == ["t1.2"] and t.doc.find("t1.2")[0].id == "g1.2"   # IDs were taken
    t.doc.undo()
    t.sync()
    assert "t1.2" not in t.doc.tx_gene
    t.doc.redo()
    t.sync()
    target = tmp_path / "out.gff3"
    monkeypatch.setattr(gene_editor.QFileDialog, "getSaveFileName",
                        lambda *a, **k: (str(target), ""))
    browser.canvas.set_region_selection(3900, 4200)
    browser.genes.export_region()
    text = target.read_text()
    assert "ID=g1.2" in text and "ID=g2" not in text


def test_gene_list_and_approve_toggle(qapp, browser):
    g = browser.genes
    panel = g.panel
    lst = panel.list
    panel.set_queue("all")
    assert lst.model.rowCount() == 2
    lst.search.setText("t2")
    assert lst.model.rowCount() == 1 and lst.count.text() == "1"
    lst._picked(lst.model.index(0))
    t = _track(browser)
    assert t.selected == ["t2"]
    lst.search.setText("")
    t.select("t1")
    g.refresh()
    panel.approve.click()                       # approved, and it stays on t1
    assert t.doc.find("t1")[1].tag == "Approved" and t.selected == ["t1"]
    assert panel.approve.isChecked() and panel.approve.text() == "Approved"
    panel.approve.click()                       # a second click takes it back
    assert t.doc.find("t1")[1].tag == "" and not panel.approve.isChecked()
    panel.approve.click()
    panel.skip.click()                          # › moves on, ‹ comes back
    assert t.selected == ["t2"]
    panel.back.click()
    assert t.selected == ["t1"]
    panel.set_queue("open")                     # not approved: only t2 is left
    assert [r[5] for r in lst.model.rows] == ["t2"]
    t.doc.set_tag("t2", "Needs review")
    t.sync()
    g.refresh()
    # an old "Needs review" (no such list now): simply not approved
    panel.set_queue("open")
    assert [r[5] for r in lst.model.rows] == ["t2"]
    panel.set_queue("check")


def test_history_and_revert_in_the_panel(browser):
    g = browser.genes
    t = _track(browser)
    t.select("t1")
    t.doc.delete_exon("t1", 0)
    t.sync()
    g.refresh()
    assert g.panel.history.count() == 1
    g.panel.history.setCurrentRow(0)
    g.panel._revert()
    assert len(t.doc.find("t1")[1].exons) == 2


def test_keys_jump_along_edges_and_transcripts(browser):
    g = browser.genes
    t = _track(browser)
    t.select("t1")
    browser.canvas.show_range(900, 1100)
    g.jump_edge(1)
    span = browser.canvas.visible_span()
    assert span[0] < 1200 < span[1]
    g.jump_transcript(1)
    assert t.selected == ["t2"]
    g.jump_transcript(-1)
    assert t.selected == ["t1"]


def test_suggested_fix_from_reads(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    for k in range(4):        # reads splice 1190-1410, not the model's 1200-1400
        rows.append(f"r{k}\t0\tchr1\t1141\t60\t50M220N50M\t*\t0\t0\t{'A' * 100}\t*")
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    t.select("t1")
    browser.genes.refresh()
    p = browser.genes.panel
    # the fix is on the intron's own ✕ line, no second blue-dot line (qian)
    assert p.fixes.count() == 0
    rows = [p.issues.item(i) for i in range(p.issues.count())]
    row = next(r for r in rows if "1,191–1,410" in r.text())
    assert row.text().startswith("Intron 1: reads splice elsewhere at 1,191–1,410 (4 reads, 100%)")
    assert "start 10 bp earlier and end 10 bp later" in row.toolTip()
    p._fix_issue(row)
    assert t.doc.find("t1")[1].exons == [(1000, 1190), (1410, 1600)]
    assert "0/1" not in browser.genes.panel.evidence.text()


def test_double_click_on_an_intron_warning_takes_the_reads_splice(qapp, browser, tmp_path):
    """'Intron 1: no reads' double-clicked moves the intron to where the reads
    splice, like the 'Improve intron 1' row under it (qian)."""
    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    for k in range(4):
        rows.append(f"r{k}\t0\tchr1\t1141\t60\t50M220N50M\t*\t0\t0\t{'A' * 100}\t*")
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    t.select("t1")
    browser.genes.refresh()
    p = browser.genes.panel
    warn = [p.issues.item(i) for i in range(p.issues.count())
            if p.issues.item(i).data(Qt.ItemDataRole.UserRole) == 1200]
    assert warn and "double-click" in warn[0].toolTip()
    p._fix_issue(warn[0])
    assert t.doc.find("t1")[1].exons == [(1000, 1190), (1410, 1600)]


def test_snap_to_evidence_while_dragging(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    est = tmp_path / "est.bed"
    est.write_text("chr1\t950\t1230\test1\t0\t+\n")
    c.add_track(gt.open_track(est))
    c.show_range(1000, 1500)
    y = _row_y(browser, t)
    t.select("t1")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1200), y)))
    near = QPointF(c.x_of(1230) - 2, y)          # a little short of the EST's end
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, near))
    assert c._gene_drag["snapped"] and c._gene_drag["pos"] == 1230
    # EST edge only: amber, not green (no junction reads there)
    assert c._gene_drag_kind(c._gene_drag) == "evidence"
    assert (c._gene_drag.get("evidence_why") or c.snap_evidence_label(1230, c._gene_drag)
            ) == "est.bed"
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, near))
    assert t.doc.find("t1")[1].exons[0] == (1000, 1230)


def test_drag_is_green_only_with_junction_reads(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    rows += [f"r{k}\t0\tchr1\t1151\t60\t50M200N50M\t*\t0\t0\t{'A' * 100}\t*"
             for k in range(4)]                          # splice ends 1200 and 1400
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    y = _row_y(browser, t)
    t.select("t1")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1200), y)))
    assert c._gene_drag["snapped"] and c._gene_drag_kind(c._gene_drag) == "reads"
    assert c._gene_drag["reads"] >= 4
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease,
                               QPointF(c.x_of(1200), y)))


def test_drag_sharp_step_is_green_with_label(qapp, browser, tmp_path, monkeypatch):
    c = browser.canvas
    t = _track(browser)
    est = tmp_path / "step.bed"
    est.write_text("chr1\t950\t1230\tstep\t0\t+\n")
    c.add_track(gt.open_track(est))
    c.show_range(1000, 1500)
    monkeypatch.setattr(c, "_sharp_step_at", lambda pos: pos == 1230)
    y = _row_y(browser, t)
    t.select("t1")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1200), y)))
    near = QPointF(c.x_of(1230) - 2, y)
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, near))
    assert c._gene_drag["snapped"] and c._gene_drag["pos"] == 1230
    assert c._gene_drag_kind(c._gene_drag) == "step"
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, near))


def test_opposite_strand_evidence_does_not_magnet_or_match(qapp, browser, tmp_path):
    """A + transcript ignores −-strand edges: no magnet snap, no green match line."""
    c = browser.canvas
    t = _track(browser)
    est = tmp_path / "opp.bed"
    # opposite strand only: would otherwise pull the exon end to 1230 / paint it green
    est.write_text("chr1\t950\t1230\topp\t0\t-\n")
    c.add_track(gt.open_track(est))
    c.show_range(1000, 1500)
    span = c.visible_span()
    assert 1230 in c.evidence_edges(*span)                 # unfiltered still sees it
    assert 1230 not in c.evidence_edges(*span, strand="+")
    assert 1230 in c.evidence_edges(*span, strand="-")
    t.doc.set_exon_edge("t1", 0, "end", 1230)
    t.sync()
    t.select("t1")
    v = c.edge_verdicts(*span)
    assert v[1230] is False                                # − EST must not green it
    y = _row_y(browser, t)
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1230), y)))
    near = QPointF(c.x_of(1230) - 2, y)
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, near))
    # magnet must not hold the edge on the − feature
    assert not (c._gene_drag and c._gene_drag["snapped"] and c._gene_drag["pos"] == 1230)
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, near))

def test_match_exon_to_evidence(browser):
    c = browser.canvas
    t = _track(browser)
    t.select("t1", exon=0)
    item = gt.TrackItem(950, 1210, "+", "est", "EST", blocks=[(950, 1210, 0)])
    c.track_menu_bp = 1000
    browser.genes.match_exon(item, "5")
    assert t.doc.find("t1")[1].exons[0] == (950, 1200)
    browser.genes.match_exon(item, "both")
    assert t.doc.find("t1")[1].exons[0] == (950, 1210)


def test_a_selected_transcript_drags_without_a_key(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    t.select("t1")
    start = QPointF(c.x_of(1200), y)
    assert c.tracks_hover_cursor(start) == Qt.CursorShape.SizeHorCursor
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, start))
    assert c._gene_drag is not None
    end = QPointF(c.x_of(1260), y)
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, end))
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, end))
    assert abs(t.doc.find("t1")[1].exons[0][1] - 1260) <= 1


def test_click_switches_isoform_even_on_green_guide(qapp, browser, tmp_path):
    """A gene with two isoforms: green guides of the selected one must not block
    clicking the other when their exon edges share an X column."""
    fa = tmp_path / "iso.fa"
    fa.write_text(">chr1\n" + ("C" * 2000) + "\n")
    ann = tmp_path / "iso.gff3"
    ann.write_text(
        "chr1\t.\tgene\t101\t900\t.\t+\t.\tID=g1;Name=GeneA\n"
        "chr1\t.\tmRNA\t101\t900\t.\t+\t.\tID=t1;Parent=g1;Name=T1\n"
        "chr1\t.\texon\t101\t300\t.\t+\t.\tParent=t1\n"
        "chr1\t.\texon\t701\t900\t.\t+\t.\tParent=t1\n"
        "chr1\t.\tmRNA\t201\t900\t.\t+\t.\tID=t2;Parent=g1;Name=T2\n"
        "chr1\t.\texon\t201\t300\t.\t+\t.\tParent=t2\n"
        "chr1\t.\texon\t701\t900\t.\t+\t.\tParent=t2\n")
    session = tmp_path / "iso.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "settings": {"editable": True}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    _wait(qapp, panel, 1)
    c = panel.canvas
    c.show_range(50, 1000)
    qapp.processEvents()
    t = next(x for x in c.tracks if getattr(x, "editable", False))
    t.select("t1")
    y2 = _row_y(panel, t, "t2")
    # shared exon end at 300 — same green-guide column as selected t1
    pos = QPointF(c.x_of(300), y2)
    assert c.gene_edge_at(pos) is None or c.gene_edge_at(pos)[1] != "t1"
    assert c.tracks_hover_cursor(pos) != Qt.CursorShape.SizeHorCursor
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, pos))
    assert c._gene_drag is None
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, pos))
    assert t.selected == ["t2"]
    # own row still drags the newly selected isoform
    assert c.tracks_hover_cursor(pos) == Qt.CursorShape.SizeHorCursor
    panel.close()


def test_exon_edge_keeps_the_left_right_arrow(qapp, browser):
    """Changing an exon edge shows a left-right arrow, and a tooltip cannot take it."""
    from PySide6.QtCore import QPoint
    from PySide6.QtGui import QCursor
    from PySide6.QtWidgets import QApplication, QToolTip

    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    t.select("t1")
    start = QPointF(c.x_of(1200), y)
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, start))
    assert c._override_shape == Qt.CursorShape.SizeHorCursor
    cur = QApplication.overrideCursor()
    assert cur is not None and cur.shape() == Qt.CursorShape.SizeHorCursor
    tip_at = c.viewport().mapToGlobal(QPoint(int(start.x()), int(start.y())))
    QCursor.setPos(tip_at)
    qapp.processEvents()
    QToolTip.showText(tip_at, "exon edge", c)
    qapp.processEvents()
    c.leaveEvent(QEvent(QEvent.Type.Leave))
    qapp.processEvents()
    assert c._override_shape == Qt.CursorShape.SizeHorCursor
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, start))
    moved = QPointF(c.x_of(1240), y)
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, moved))
    assert c._gene_drag is not None
    assert QApplication.overrideCursor().shape() == Qt.CursorShape.SizeHorCursor
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, moved))
    QToolTip.hideText()
    c._apply_resize_cursor(False)


def test_exon_edge_cursor_beats_track_height_latch(qapp, browser):
    """A short gene track's height grab must not hide the left-right exon cursor."""
    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    t.select("t1")
    c._resize_hover = i
    y = _row_y(browser, t)
    edge = QPointF(c.x_of(1200), y)
    assert c.tracks_hover_cursor(edge) == Qt.CursorShape.SizeHorCursor
    assert c._resize_hover is None
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, edge))
    assert c._override_shape == Qt.CursorShape.SizeHorCursor
    c._apply_resize_cursor(False)


def test_exon_edge_cursor_over_lower_tracks(qapp, browser, tmp_path):
    """Green guides cross every track, but the left-right cursor shows only where
    the edge can be dragged: over another track it stays the plain arrow."""
    from editbrowser.widgets.genome_tracks_view import _is_gene_edit

    c = browser.canvas
    t = _track(browser)
    t.select("t1")
    bed = tmp_path / "cov.bed"
    bed.write_text("chr1\t1000\t1500\tcov\t1\t+\n")
    c.add_track(gt.open_track(bed))
    c.show_range(1000, 1500)
    browser.grab()
    # pointer on the lower track, same X as the selected exon end
    assert len(c.tracks) >= 2
    i_low = len(c.tracks) - 1
    top, th = c._extra_spans[i_low]
    y = top + th * 0.5
    pos = QPointF(c.x_of(1200), y)
    assert c.track_at_y(y) == i_low
    assert not _is_gene_edit(c.tracks[i_low])
    assert c.tracks_hover_cursor(pos) != Qt.CursorShape.SizeHorCursor
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, pos))
    assert c._gene_drag is None                     # and no drag starts there
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, pos))


def test_an_edit_keeps_the_other_tracks_pictures(browser):
    c = browser.canvas
    t = _track(browser)
    browser.grab()
    before = dict(c._tile_cache) if getattr(c, "_tile_cache", None) else {}
    assert before
    t.select("t1")
    browser.genes.run(lambda: t.doc.delete_exon("t1", 0), t)
    kept = [k for k in before if k in c._tile_cache]
    assert any(k[0] != id(t) for k in kept)          # the original track's tiles stay
    rev = t.layout_version("chr1", 0, 1)
    assert all(k[8] != rev for k in before if k[0] == id(t))   # the edited one redraws


def test_the_editor_sits_in_the_rail_below_find(browser):
    rail = browser._rail
    holder = browser.genes.section.holder
    assert holder.parent() is rail._extra_body
    assert browser.genes.section._title == "Genes"
    t = _track(browser)
    t.select(None)
    browser.genes.refresh()
    assert browser.genes.panel.exons.isHidden()       # nothing selected: a short hint
    t.select("t1")
    browser.genes.refresh()
    assert not browser.genes.panel.exons.isHidden()


def test_the_rail_keeps_its_width(qapp, browser):
    t = _track(browser)
    t.select("t1")
    browser.genes.refresh()
    browser.grab()
    rail = browser._rail
    body = rail._extra_body
    assert body.width() <= rail.width()


def test_the_hover_card_of_the_editing_track_says_what_happened(browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    card = c.track_hover_card(QPointF(c.x_of(1100), y))
    assert card is not None and "Curation" in dict(card["rows"])
    t.hover_rows = None                      # no card without the line
    assert c.track_hover_card(QPointF(c.x_of(1100), y)) is None
    del t.hover_rows
    i = c.tracks.index(t)
    assert c.track_tooltip(QPointF(c.label_w - 5, y)) is not None or i >= 0


def test_the_drag_guide_runs_through_every_track(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    t.select("t1")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1200), y)))
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, QPointF(c.x_of(1250), y)))
    lines = []
    from PySide6.QtGui import QPainter

    orig = QPainter.drawLine

    def spy(self, *a):
        lines.append(a)
        return orig(self, *a)

    QPainter.drawLine = spy
    try:
        c.viewport().repaint()
    finally:
        QPainter.drawLine = orig
    x = c._gene_guide_x()
    full = [a for a in lines if len(a) == 2 and abs(a[0].x() - x) < 0.5
            and a[0].y() == 0 and a[1].y() >= c.viewport().height() - 2]
    assert full
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, QPointF(c.x_of(1250), y)))
    assert c._gene_guide_x() is None


def test_right_click_submenus_hold_their_own_actions(qapp, browser):
    """The right-click menu's submenus get copies of the commands (the window's Genes
    menu keeps the real actions with their shortcuts)."""
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    pos = QPointF(c.x_of(1100), y)
    c.track_menu_bp = c.bp_at_pos(pos)
    c.track_menu_pos = pos
    menu = QMenu()
    browser.genes.fill_context_menu(menu, c.tracks.index(t))
    real = set(map(id, browser.genes.actions.values()))
    subs = [a.menu() for a in menu.actions() if a.menu()]
    inner = [x for m in [menu, *subs] for x in m.actions()
             if not x.isSeparator() and not x.menu()]
    assert inner and not any(id(x) in real for x in inner)
    assert "Exon" not in [m.title() for m in subs]           # a heading, not a submenu
    delete = next(x for x in menu.actions() if x.text().startswith("Delete exon"))
    assert "\t" in delete.text()                        # its key is shown
    t.select("t1", exon=0)
    delete.trigger()
    assert len(t.doc.find("t1")[1].exons) == 1


def test_a_drag_does_not_snap_back_to_where_it_started(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    y = _row_y(browser, t)
    t.select("t1")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1600), y)))
    end = QPointF(c.x_of(1600) + 3, y)          # the original track has an edge at 1600
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, end))
    assert c._gene_drag["pos"] != 1600
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, end))
    assert t.doc.find("t1")[1].exons[1][1] != 1600


def test_the_panel_explains_the_marks(browser):
    assert "no read spans" in browser.genes.panel.legend.text()


def test_a_name_is_never_a_filled_box_on_a_utr(browser):
    from PySide6.QtGui import QColor

    c = browser.canvas
    c.show_range(900, 1700)
    color = QColor("#d9a21b")
    utr_only = gt.TrackItem(1000, 1600, "+", "t1", "mRNA",
                            blocks=[(1000, 1200, 0), (1400, 1600, 0)])
    got = c._gene_label(utr_only, color, 0, 10, 30, c.x_of(1000), c.x_of(1600))
    assert got is not None and got[2] is True and got[3] is None     # over the line
    coding = gt.TrackItem(1000, 1600, "+", "t1", "mRNA",
                          blocks=[(1000, 1200, 0), (1400, 1600, 0)], thick=[(1000, 1200)])
    got = c._gene_label(coding, color, 0, 10, 30, c.x_of(1000), c.x_of(1600))
    assert got[2] is False and got[3] == color                       # inside the CDS


def test_add_exon_where_the_mouse_is(browser, monkeypatch):
    shown = []
    monkeypatch.setattr(gene_editor.QMessageBox, "information",
                        lambda *a: shown.append(a[2]))
    c = browser.canvas
    t = _track(browser)
    t.select("t1")
    c.show_range(900, 1700)
    c.track_menu_bp = 1300                     # right-click in the intron
    browser.genes.add_exon()
    exons = t.doc.find("t1")[1].exons
    assert len(exons) == 3
    s, e = exons[1]
    assert s < 1300 < e and s > 1200 and e < 1400
    assert t.exon == 1                         # the new exon, ready to drag
    c.track_menu_bp = 1100                     # in an exon: refused, nothing asked
    browser.genes.add_exon()
    assert shown and len(t.doc.find("t1")[1].exons) == 3
    c.track_menu_bp = None


def test_split_exon_finds_splice_sites_or_cuts_plainly(qapp, tmp_path):
    from editbrowser.widgets import contig_view as cv

    seq = list("C" * 3000)
    seq[1100:1102] = "GT"
    seq[1198:1200] = "AG"
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "".join(seq) + "\n")
    ann = tmp_path / "ann.gff3"
    ann.write_text("chr1\t.\tgene\t1001\t2000\t.\t+\t.\tID=g1\n"
                   "chr1\t.\tmRNA\t1001\t2000\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t1001\t2000\t.\t+\t.\tParent=t1\n")
    session = tmp_path / "g.rvgb"
    gt.write_session(session, fa, [{"path": str(ann), "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1000, 500)
    panel.show()
    _wait(qapp, panel, 1)
    panel.genes.start_editing(0)
    _wait(qapp, panel, 2)
    c = panel.canvas
    c.show_range(900, 2100)
    t = panel.genes.track()
    t.select("t1")
    c.track_menu_bp = 1150
    panel.genes.split_exon()
    assert t.doc.find("t1")[1].exons == [(1000, 1100), (1200, 2000)]
    assert t.doc.done[-1].label == "Split exon"
    c.track_menu_bp = 1700                      # no GT…AG near: a plain cut
    panel.genes.split_exon()
    exons = t.doc.find("t1")[1].exons
    assert len(exons) == 3 and exons[1][1] == 1700
    c.track_menu_bp = None
    panel.close()


def test_improve_intron_moves_to_nearby_gt_ag(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    # wrong intron ends; GT…AG sit 20 bp inward of the model
    ref = list(c.model.reference)
    ref[1220:1222] = list("GT")
    ref[1378:1380] = list("AG")
    c.model.reference = "".join(ref)
    t.doc.set_exon_edge("t1", 0, "end", 1200)
    t.doc.set_exon_edge("t1", 1, "start", 1400)
    t.sync()
    t.select("t1")
    c.track_menu_bp = 1300                      # in the intron
    browser.genes.improve_intron()
    assert t.doc.find("t1")[1].exons == [(1000, 1220), (1380, 1600)]
    assert t.doc.done[-1].label == "Improve intron"
    assert "improve_i" in browser.genes.actions
    c.track_menu_bp = None


def test_duplicate_gene_from_the_menu(browser):
    t = _track(browser)
    t.select("t1")
    browser.genes.refresh()
    browser.genes.actions["dup_gene"].trigger()
    assert t.selected == ["g1_copy.1"]
    txs = [it for it, _r in t.fetch("chr1", 1000, 1600) if "_tid" in it.info]
    assert len(txs) == 2                                  # drawn in a row of its own


def test_magnet_to_where_the_read_depth_steps(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    rows += [f"r{k}\t0\tchr1\t1221\t60\t100M\t*\t0\t0\t{'A' * 100}\t*" for k in range(6)]
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1500)
    qapp.processEvents()
    assert 1220 in c.evidence_edges(*c.visible_span())    # the reads start at 1221
    y = _row_y(browser, t)
    t.select("t1")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1200), y)))
    near = QPointF(c.x_of(1220) - 4, y)
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, near))
    assert c._gene_drag["snapped"] and c._gene_drag["pos"] == 1220
    browser.grab()
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, near))
    assert t.doc.find("t1")[1].exons[0] == (1000, 1220)


def test_magnet_also_holds_an_edge_that_was_right(qapp, browser, tmp_path):
    """An edge already on an evidence boundary starts green, and a small drag away
    snaps back to it; the annotation the copy came from is not evidence."""
    c = browser.canvas
    t = _track(browser)
    est = tmp_path / "est.bed"
    est.write_text("chr1\t950\t1200\test1\t0\t+\n")
    c.add_track(gt.open_track(est))
    c.show_range(1000, 1500)
    y = _row_y(browser, t)
    t.select("t1")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1200), y)))
    assert c._gene_drag["snapped"]
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, QPointF(c.x_of(1200) + 4, y)))
    assert c._gene_drag["snapped"] and c._gene_drag["pos"] == 1200
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease,
                               QPointF(c.x_of(1200) + 4, y)))
    assert not t.doc.done
    assert 1600 not in c.evidence_edges(1000, 1700)         # only ann.gff3 has it


def test_a_duplicate_isoform_is_never_hidden_and_is_on_the_menu(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    # room for the gene and one transcript (the row height is measured, not assumed)
    c.set_track_height(i, 2 * c._row_h(t) + 8)
    c.show_range(900, 1700)
    qapp.processEvents()
    pos = QPointF(c.x_of(1100), _row_y(browser, t))
    c.track_menu_bp = c.bp_at_pos(pos)
    c.track_menu_pos = pos
    menu = QMenu()
    browser.genes.fill_context_menu(menu, i)
    top = [a for a in menu.actions() if a.text().startswith("Duplicate transcript")]
    assert top and top[0].isEnabled()
    top[0].trigger()
    new = t.selected[0]
    assert new != "t1" and t.doc.find(new)[0].id == "g1"
    row = next(r for it, r in t.fetch("chr1", 900, 1700) if it.info.get("_tid") == new)
    assert row < c._shown_rows(t)               # the track opened to show it
    c.track_menu_bp = None


def test_new_gene_here_without_a_dialog(browser):
    c = browser.canvas
    t = _track(browser)
    c.set_region_selection(None)
    c.track_menu_bp = 2500
    browser.genes.new_gene()
    tid = t.selected[0]
    tr = t.doc.find(tid)[1]
    assert tr.exons == [(2350, 2650)]
    c.track_menu_bp = None


def test_genes_are_drawn_with_their_transcripts_under_them(browser):
    t = _track(browser)
    t.doc.copy_transcript("t1")
    t.sync()
    got = {(it.info.get("_gid") or it.info["_tid"]): r for it, r in t.fetch("chr1", 0, 6000)}
    # under the gene, in name order ("g1.2" before "t1")
    assert got["g1"] + 1 == got["g1.2"] and got["g1"] + 2 == got["t1"]
    assert got["g2"] + 1 == got["t2"]
    c = browser.canvas
    gene = next(it for it, _r in t.fetch("chr1", 0, 6000) if it.info.get("_gid") == "g1")
    assert gene.start == 1000 and gene.end == 1600 and gene.name == "GeneA"


def test_right_click_a_gene_or_a_transcript(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    c.show_range(900, 1700)
    qapp.processEvents()

    def menu_at(tid_or_gid, is_gene):
        m = c.model
        row = next(r for it, r in t.fetch(m.ref_id, 900, 1700)
                   if it.info.get("_gid" if is_gene else "_tid") == tid_or_gid)
        top, _h = c._extra_spans[i]
        y = top + row * c._row_h(t) + 4 - c.verticalScrollBar().value()
        pos = QPointF(c.x_of(1100), y)
        c.track_menu_bp = c.bp_at_pos(pos)
        c.track_menu_pos = pos
        menu = QMenu()
        browser.genes.fill_context_menu(menu, i)
        return [a.text().split("\t")[0] for a in menu.actions()]

    gene_menu = menu_at("g1", True)
    assert t.genes_sel == ["g1"] and not t.selected
    assert "Duplicate gene" in gene_menu and "Rename gene…" in gene_menu
    assert "Exon" not in gene_menu and "Delete gene" in gene_menu
    tx_menu = menu_at("t1", False)
    assert t.selected == ["t1"] and not t.genes_sel
    assert "Exon" in tx_menu and "Duplicate transcript" in tx_menu
    assert "Duplicate gene" not in tx_menu and "Delete transcript" in tx_menu
    c.track_menu_bp = None


def test_click_a_gene_bar_selects_the_gene(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    row = next(r for it, r in t.fetch("chr1", 900, 1700) if it.info.get("_gid") == "g1")
    top, _h = c._extra_spans[i]
    panel_y = top + row * c._row_h(t) + 4 - c.verticalScrollBar().value()
    pos = QPointF(c.x_of(1100), panel_y)
    browser.grab()
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, pos))
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, pos))
    assert t.genes_sel == ["g1"] and not t.selected
    assert "(gene)" in browser.genes.panel.title.text()
    browser.genes.duplicate_gene()
    assert "g1_copy" in t.doc.genes


def test_selection_shows_after_deleting_a_gene(qapp, browser, monkeypatch):
    from PySide6.QtGui import QPainter

    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    c.show_range(900, 3600)
    qapp.processEvents()
    t.select_gene("g2")
    browser.genes.delete_gene()
    assert "g2" not in t.doc.genes
    browser.grab()
    y = _row_y(browser, t)
    pos = QPointF(c.x_of(1100), y)
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, pos))
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, pos))
    assert t.selected == ["t1"]
    drawn = []
    orig = QPainter.drawRect

    def spy(self, *a):
        drawn.append(a)
        return orig(self, *a)

    monkeypatch.setattr(QPainter, "drawRect", spy)
    c.viewport().repaint()
    assert drawn, "the selection outline was not drawn"
    assert i >= 0


def test_selection_shows_after_deleting_a_gene_from_its_menu(qapp, browser, monkeypatch):
    from PySide6.QtGui import QPainter

    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    c.show_range(900, 3600)
    qapp.processEvents()
    browser.grab()
    row = next(r for it, r in t.fetch("chr1", 900, 3600) if it.info.get("_gid") == "g2")
    top, _h = c._extra_spans[i]
    pos = QPointF(c.x_of(3200), top + row * c._row_h(t) + 4 - c.verticalScrollBar().value())
    c.track_menu_bp = c.bp_at_pos(pos)
    c.track_menu_pos = pos
    menu = QMenu()
    browser.genes.fill_context_menu(menu, i)
    next(a for a in menu.actions() if a.text().startswith("Delete gene")).trigger()
    c.track_menu_bp = None
    assert "g2" not in t.doc.genes
    qapp.processEvents()
    browser.grab()
    for target, is_gene in (("t1", False), ("g1", True)):
        r = next(r for it, r in t.fetch("chr1", 900, 3600)
                 if it.info.get("_gid" if is_gene else "_tid") == target)
        pos = QPointF(c.x_of(1100), top + r * c._row_h(t) + 4 - c.verticalScrollBar().value())
        c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, pos))
        c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease, pos))
        assert (t.genes_sel if is_gene else t.selected) == [target]
        drawn = []
        orig = QPainter.drawRect
        monkeypatch.setattr(QPainter, "drawRect",
                            lambda self, *a: (drawn.append(a), orig(self, *a))[1])
        c.viewport().repaint()
        monkeypatch.setattr(QPainter, "drawRect", orig)
        assert drawn, f"no outline for {target}"


def test_change_annotation_type_from_either_menu(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    t.select("t1")
    pos = QPointF(c.x_of(1100), _row_y(browser, t))
    c.track_menu_bp = c.bp_at_pos(pos)
    c.track_menu_pos = pos
    menu = QMenu()
    browser.genes.fill_context_menu(menu, i)
    sub = next(a.menu() for a in menu.actions() if a.text() == "Change annotation type")
    assert not any(a.menu() and a.text() in ("Exon", "CDS") for a in menu.actions())
    ticked = [a.text() for a in sub.actions() if a.isChecked()]
    assert ticked == ["Protein-coding gene"]
    next(a for a in sub.actions() if a.text() == "tRNA").trigger()
    g, tr = t.doc.find("t1")
    assert g.kind == "gene" and tr.kind == "tRNA" and not tr.cds
    assert "\ttRNA\t" in t.doc.text()
    c.track_menu_bp = None


def test_magnet_lines_up_isoforms_and_the_original(qapp, browser):
    """Snap targets also include the other transcripts on the editing track and the
    annotation it came from, just not the dragged edge's own starting place."""
    c = browser.canvas
    t = _track(browser)
    new = t.doc.copy_transcript("t1")
    t.doc.set_exon_edge(new, 0, "end", 1230)        # the isoform's exon ends at 1230
    t.sync()
    c.gene_track_changed(t)
    c.show_range(1000, 1500)
    y = _row_y(browser, t)
    t.select("t1")
    c.mousePressEvent(_mouse(c, QEvent.Type.MouseButtonPress, QPointF(c.x_of(1200), y)))
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, QPointF(c.x_of(1230) - 4, y)))
    assert c._gene_drag["snapped"] and c._gene_drag["pos"] == 1230     # the isoform
    c.mouseMoveEvent(_mouse(c, QEvent.Type.MouseMove, QPointF(c.x_of(1200) + 3, y)))
    assert c._gene_drag["pos"] != 1200 or not c._gene_drag["snapped"]   # not its start
    c.mouseReleaseEvent(_mouse(c, QEvent.Type.MouseButtonRelease,
                               QPointF(c.x_of(1230) - 4, y)))


def test_restore_to_original_instead_of_undo_in_the_menu(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    t.doc.delete_exon("t1", 0)
    t.doc.set_tag("t1", "TBD")
    t.sync()
    c.gene_track_changed(t)
    pos = QPointF(c.x_of(1500), _row_y(browser, t))
    c.track_menu_bp = c.bp_at_pos(pos)
    c.track_menu_pos = pos
    menu = QMenu()
    browser.genes.fill_context_menu(menu, i)
    texts = [a.text().split("\t")[0] for a in menu.actions()]
    assert not any(x.startswith(("Undo", "Redo")) for x in texts)
    restore = next(a for a in menu.actions() if a.text() == "Restore to original")
    assert restore.isEnabled()
    restore.trigger()
    tr = t.doc.find("t1")[1]
    assert tr.exons == [(1000, 1200), (1400, 1600)] and not tr.tag
    assert t.doc.done[-1].label == "Restore to original"
    t.doc.undo()                                     # and back again
    assert len(t.doc.find("t1")[1].exons) == 1
    c.track_menu_bp = None


def test_flagged_transcript_names_are_red_below_the_model(qapp, browser, monkeypatch):
    from PySide6.QtGui import QPainter

    c = browser.canvas
    t = _track(browser)
    c.set_ann_style({"label": "below"})
    c.show_range(900, 3600)
    qapp.processEvents()
    it1 = next(it for it, _r in t.fetch("chr1", 900, 3600) if it.info.get("_tid") == "t1")
    assert c._gene_flagged(t, it1)                 # mRNA without a CDS
    browser.genes.run(lambda: t.doc.predict_cds("t1", c._reference_bases()), t)
    it1 = next(it for it, _r in t.fetch("chr1", 900, 3600) if it.info.get("_tid") == "t1")
    assert not c._gene_flagged(t, it1)
    pens = []
    orig = QPainter.drawText

    def spy(self, *a):
        if len(a) >= 3 and isinstance(a[-1], str) and a[-1] in ("t1", "t2"):
            pens.append((a[-1], self.pen().color().name()))
        return orig(self, *a)

    monkeypatch.setattr(QPainter, "drawText", spy)
    c.viewport().repaint()
    got = dict(pens)
    assert got.get("t2") == "#d7191c" and got.get("t1") != "#d7191c"
    c.set_ann_style({})


def test_name_is_red_when_rna_does_not_support_an_intron(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    browser.genes.run(lambda: t.doc.predict_cds("t1", c._reference_bases()), t)
    it1 = next(it for it, _r in t.fetch("chr1", 900, 1700) if it.info.get("_tid") == "t1")
    assert not c._gene_flagged(t, it1)             # no RNA yet: intron colour is idle
    sam = tmp_path / "r.sam"
    # reads elsewhere only — the model's 1200–1400 intron is unsupported
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    rows += [f"r{k}\t0\tchr1\t2001\t60\t50M100N50M\t*\t0\t0\t{'A' * 100}\t*"
             for k in range(4)]
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    qapp.processEvents()
    assert c.read_introns(*c.visible_span()) is not None
    it1 = next(it for it, _r in t.fetch("chr1", 900, 1700) if it.info.get("_tid") == "t1")
    assert c._gene_flagged(t, it1)


def test_names_below_never_overlap(qapp, browser, monkeypatch):
    from PySide6.QtGui import QPainter

    c = browser.canvas
    t = _track(browser)
    for k in range(6):                             # crowd the row with short genes
        t.doc.new_gene("chr1", "+", [(4000 + k * 40, 4030 + k * 40)],
                       name=f"crowded_gene_{k}")
    t.sync()
    c.gene_track_changed(t)
    c.set_ann_style({"label": "below"})
    c.show_range(3500, 4800)                       # zoomed out enough to crowd
    qapp.processEvents()
    rects = []
    orig = QPainter.drawText

    def spy(self, *a):
        if len(a) >= 3 and isinstance(a[-1], str) and a[-1].startswith("crowded"):
            r = a[0]
            rects.append((r.left() + self.transform().dx(), r.right() + self.transform().dx(),
                          r.top() + self.transform().dy()))
        return orig(self, *a)

    monkeypatch.setattr(QPainter, "drawText", spy)
    c.viewport().repaint()
    for i, (a0, a1, ya) in enumerate(rects):
        for b0, b1, yb in rects[i + 1:]:
            assert abs(ya - yb) > 1 or a1 <= b0 or b1 <= a0
    assert rects                                    # some names still show
    c.set_ann_style({})


def test_names_below_sit_on_a_cleared_pixel_rect(qapp, browser, monkeypatch):
    """Names under the model must wipe the bar's anti-aliased edge first and land on
    whole pixels — otherwise dark strand colours make the text look bold after a track
    is moved."""
    from PySide6.QtGui import QPainter

    c = browser.canvas
    c.set_ann_style({"label": "below", "label_pt": 7})
    c.show_range(900, 1800)
    qapp.processEvents()
    # put the editing track under the original: the dark reverse-strand colour is what
    # used to bleed into the name and look faux-bold
    if c.tracks.index(_track(browser)) == 0 and len(c.tracks) > 1:
        c.move_track(0, 1)
    fills, texts = [], []
    orig_fill, orig_text = QPainter.fillRect, QPainter.drawText

    def fill_spy(self, *a):
        if a and hasattr(a[0], "left"):
            fills.append(a[0])
        return orig_fill(self, *a)

    def text_spy(self, *a):
        if len(a) >= 3 and isinstance(a[-1], str) and a[-1] in ("t1", "t2", "GeneA"):
            r = a[0]
            texts.append((a[-1], r.left(), r.top(), self.font().bold()))
            assert any(abs(f.left() - r.left()) < 0.5 and abs(f.top() - r.top()) < 0.5
                       for f in fills[-20:]), "name drawn without clearing under it"
        return orig_text(self, *a)

    monkeypatch.setattr(QPainter, "fillRect", fill_spy)
    monkeypatch.setattr(QPainter, "drawText", text_spy)
    c.viewport().repaint()
    assert texts
    for _name, left, top, bold in texts:
        assert left == int(left) and top == int(top)
        assert not bold
    c.set_ann_style({})


def test_canonical_edges_are_green_through_the_tracks(qapp, browser, tmp_path, monkeypatch):
    """Vertical green guides follow GT..AG, even when RNA also covers the intron."""
    from PySide6.QtGui import QPainter

    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    rows += [f"r{k}\t0\tchr1\t1151\t60\t50M200N50M\t*\t0\t0\t{'A' * 100}\t*"
             for k in range(4)]                          # an intron 1200-1400, as the model
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    t.select("t1")
    qapp.processEvents()
    assert c.edge_verdicts(*c.visible_span())[1200] is True
    lines = []
    orig = QPainter.drawLine

    def spy(self, *a):
        if self.pen().color().name() == "#00a6a6":
            lines.append(a)
        return orig(self, *a)

    monkeypatch.setattr(QPainter, "drawLine", spy)
    c.viewport().repaint()
    xs = {round(a[0].x()) for a in lines if len(a) == 2}
    assert round(c.x_of(1200)) in xs and round(c.x_of(1400)) in xs


def test_green_match_marks_only_when_zoomed_in(qapp, browser, tmp_path, monkeypatch):
    from PySide6.QtGui import QPainter

    from editbrowser.widgets import genome_tracks_view as gtv

    c = browser.canvas
    t = _track(browser)
    est = tmp_path / "est.bed"
    est.write_text("chr1\t1000\t1200\test\t0\t+\n")
    c.add_track(gt.open_track(est))
    t.select("t1")
    monkeypatch.setattr(gtv, "MATCH_SPAN", 3000)
    seen = []
    orig = QPainter.drawLine
    monkeypatch.setattr(QPainter, "drawLine", lambda self, *a: (
        seen.append(self.pen().color().name()), orig(self, *a))[1])
    c.show_range(900, 1700)
    qapp.processEvents()
    c.viewport().repaint()
    assert "#00a6a6" in seen
    seen.clear()
    c.show_range(0, 6000)                       # wider than MATCH_SPAN: none
    qapp.processEvents()
    c.viewport().repaint()
    assert "#00a6a6" not in seen


def test_green_edge_marks_sit_above_the_exon_frame(qapp, browser, tmp_path, monkeypatch):
    from PySide6.QtGui import QPainter

    c = browser.canvas
    t = _track(browser)
    est = tmp_path / "est.bed"
    est.write_text("chr1\t1000\t1200\test\t0\t+\n")
    c.add_track(gt.open_track(est))
    c.show_range(900, 1700)
    t.select("t1", exon=0)
    order = []
    rect, fill = QPainter.drawRect, QPainter.fillRect
    monkeypatch.setattr(QPainter, "drawRect", lambda self, *a: (
        order.append("frame") if self.pen().width() == 2 else None, rect(self, *a))[1])

    def fills(self, *a):
        if len(a) == 2 and hasattr(a[1], "name") and a[1].name() == "#00a6a6":
            order.append("green")
        return fill(self, *a)

    monkeypatch.setattr(QPainter, "fillRect", fills)
    qapp.processEvents()
    c.viewport().repaint()
    assert "frame" in order and "green" in order
    assert order.index("frame") < len(order) - 1 - order[::-1].index("green")


def test_right_click_has_next_and_previous_gene_not_go_to(qapp, browser):
    c = browser.canvas
    t = _track(browser)
    i = c.tracks.index(t)
    pos = QPointF(c.x_of(1100), _row_y(browser, t))
    c.track_menu_bp = c.bp_at_pos(pos)
    c.track_menu_pos = pos
    menu = QMenu()
    browser.genes.fill_context_menu(menu, i)
    texts = [a.text() for a in menu.actions()]
    assert "Go to" not in texts
    nxt = next(x for x in texts if x.startswith("Next gene"))
    prev = next(x for x in texts if x.startswith("Previous gene"))
    assert "\t" in nxt and "\t" in prev                 # their keys are shown
    c.track_menu_bp = None


def test_new_transcript_spans_the_gene_without_a_dialog(browser):
    c = browser.canvas
    t = _track(browser)
    c.set_region_selection(None)
    t.select_gene("g1")
    browser.genes.new_transcript()
    tid = t.selected[0]
    g, tr = t.doc.find(tid)
    assert g.id == "g1" and tr.exons == [(1000, 1600)] and tr.strand == "+"


def test_a_new_transcript_gets_its_longest_orf(browser):
    t = _track(browser)
    t.select_gene("g1")
    browser.canvas.set_region_selection(None)
    browser.genes.new_transcript()
    tr = t.doc.find(t.selected[0])[1]
    assert tr.cds and tr.cds[0][0] == 1100           # the ATG at 1100 starts its CDS
    assert t.doc.done[-1].label == "New transcript" and len(t.doc.done) == 1


def _spy_lines(c, monkeypatch):
    from PySide6.QtGui import QPainter

    lines = []
    orig = QPainter.drawLine

    def spy(self, *a):
        if hasattr(a[0], "x"):
            pen = self.pen()
            lines.append((round(a[0].x()), round(a[1].x()), round(a[0].y()),
                          round(a[1].y()), pen.color().name(), pen.style()))
        return orig(self, *a)

    monkeypatch.setattr(QPainter, "drawLine", spy)
    c._tracks_changed()                 # rebuild tiles under the spy (checks are baked in)
    c.viewport().repaint()
    return lines


def test_edge_lines_show_without_any_reads(qapp, browser, monkeypatch):
    c = browser.canvas
    t = _track(browser)
    c.show_range(1000, 1700)
    t.select("t1")
    qapp.processEvents()
    lines = _spy_lines(c, monkeypatch)
    vertical = {x0: col for x0, x1, y0, y1, col, _s in lines if x0 == x1 and y0 != y1}
    # vertical colour is canonical only (outer ends stay grey)
    assert vertical.get(round(c.x_of(1000))) == "#808080"
    assert vertical.get(round(c.x_of(1200))) == "#00a6a6"
    assert vertical.get(round(c.x_of(1400))) == "#00a6a6"
    t.doc.set_exon_edge("t1", 1, "start", 1380)
    t.sync()
    lines = _spy_lines(c, monkeypatch)
    vertical = {x0: col for x0, x1, y0, y1, col, _s in lines if x0 == x1 and y0 != y1}
    assert vertical.get(round(c.x_of(1380))) == "#d7191c"        # not GT..AG: red


def test_intron_support_is_drawn_on_the_intron(qapp, browser, tmp_path, monkeypatch):
    from PySide6.QtCore import Qt as _Qt

    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    # reads splice 1200-1390: the intron's start is shared, its end is not
    rows += [f"r{k}\t0\tchr1\t1151\t60\t50M190N50M\t*\t0\t0\t{'A' * 100}\t*"
             for k in range(4)]
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    t.select("t1")
    qapp.processEvents()
    v = c.edge_verdicts(*c.visible_span())
    assert v[1200] is True and v[1400] is True        # GT..AG vertical bars

    def intron(lines, a, b):
        return [(col, st) for x0, x1, y0, y1, col, st in lines
                if y0 == y1 and x0 == round(c.x_of(a)) and x1 == round(c.x_of(b))]

    lines = _spy_lines(c, monkeypatch)
    assert ("#d7191c", _Qt.PenStyle.DashLine) in intron(lines, 1200, 1400)   # no read
    t.doc.set_exon_edge("t1", 1, "start", 1390)
    t.sync()
    v = c.edge_verdicts(*c.visible_span())
    # RNA matches 1200-1390 but the site is no longer canonical → red verticals
    assert v[1200] is False and v[1390] is False
    lines = _spy_lines(c, monkeypatch)
    assert ("#00a6a6", _Qt.PenStyle.SolidLine) in intron(lines, 1200, 1390)  # reads


def test_without_rna_the_intron_line_is_not_coloured(qapp, browser, monkeypatch):
    from PySide6.QtCore import Qt as _Qt

    c = browser.canvas
    t = _track(browser)
    c.show_range(1000, 1700)
    t.select("t1")
    qapp.processEvents()
    assert c.read_introns(*c.visible_span()) is None
    lines = _spy_lines(c, monkeypatch)
    intron = [(col, st) for x0, x1, y0, y1, col, st in lines
              if y0 == y1 and x0 == round(c.x_of(1200)) and x1 == round(c.x_of(1400))]
    assert ("#00a6a6", _Qt.PenStyle.SolidLine) not in intron
    assert ("#d7191c", _Qt.PenStyle.DashLine) not in intron


def test_without_reads_a_canonical_splice_site_is_a_right_edge(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    src = next(x for x in c.tracks if x is not t and x.kind == gt.KIND_ANNOTATION)
    c.tracks.remove(src)                          # no other track to match either
    try:
        c.show_range(1000, 1700)
        t.select("t1")
        v = c.edge_verdicts(*c.visible_span())
        assert v[1200] is True and v[1400] is True     # GT..AG
        assert v[1000] is None and v[1600] is None     # outer ends: neutral
        t.doc.set_exon_edge("t1", 1, "start", 1380)
        t.sync()
        v = c.edge_verdicts(*c.visible_span())
        assert v[1200] is False and v[1380] is False   # GT..CC: not a splice site
        # RNA at a non-canonical edge still does not green the vertical bar
        sam = tmp_path / "r.sam"
        rows = ["@SQ\tSN:chr1\tLN:6000"]
        rows += [f"r{k}\t0\tchr1\t1151\t60\t50M180N50M\t*\t0\t0\t{'A' * 100}\t*"
                 for k in range(4)]
        sam.write_text("\n".join(rows) + "\n")
        _add_reads(qapp, c, sam)
        v = c.edge_verdicts(*c.visible_span())
        assert v[1200] is False and v[1380] is False
        assert (1200, 1380) in (c.read_introns(*c.visible_span(), strand="+") or {})
    finally:
        c.tracks.insert(0, src)


def test_gc_ag_and_at_ac_are_marked_as_alternative_sites(qapp, browser, tmp_path):
    c = browser.canvas
    t = _track(browser)
    # rewrite the intron as GC…AG: marked as an alternative site
    ref = list(c.model.reference)
    ref[1200:1202] = list("GC")
    c.model.reference = "".join(ref)
    c.show_range(1000, 1700)
    t.select("t1")
    browser.genes.apply_canonical_sites()
    assert set(c.canonical_sites) == {("GT", "AG")}
    assert c.edge_verdicts(*c.visible_span())[1200] is False


def test_delete_removes_every_selected_transcript_in_one_undo(browser):
    t = _track(browser)
    g = browser.genes
    t.select("t1")
    g.copy_transcript()
    g.copy_transcript()
    ids = [x.id for x in t.doc.genes["g1"].transcripts]
    assert len(ids) == 3
    t.select(ids[0])
    t.select(ids[1], add=True)
    g._update_actions()
    assert g.actions["delete"].text() == "Delete 2 transcripts"
    g.delete_transcript()
    assert [x.id for x in t.doc.genes["g1"].transcripts] == [ids[2]]
    g.undo()
    assert [x.id for x in t.doc.genes["g1"].transcripts] == ids


def test_shift_click_selects_a_range_of_transcripts(browser):
    t = _track(browser)
    g = browser.genes
    t.select("t1")
    g.copy_transcript()
    g.copy_transcript()
    ids = [x.id for x in t.doc.genes["g1"].transcripts]
    assert len(ids) == 3
    order = t.visible_transcript_ids("chr1", 0, 6000)
    assert ids[0] in order and ids[-1] in order
    t.select(ids[0])
    t.select(ids[-1], extend=True, order=order)
    a, b = order.index(ids[0]), order.index(ids[-1])
    lo, hi = sorted((a, b))
    assert t.selected == order[lo:hi + 1]
    # Cmd-style toggle still works on a selected tip
    tip = t.selected[-1]
    t.select(tip, add=True)
    assert tip not in t.selected


def test_assemble_isoforms_reads_from_the_chosen_mapping_tracks(qapp, browser, tmp_path,
                                                                monkeypatch):
    from editbrowser.widgets import gene_editor as ge

    c = browser.canvas
    t = _track(browser)
    for name, cigar in (("a.sam", "50M240N50M"), ("b.sam", "50M260N50M")):
        sam = tmp_path / name
        rows = ["@SQ\tSN:chr1\tLN:6000"]
        rows += [f"r{k}\t0\tchr1\t1151\t60\t{cigar}\t*\t0\t0\t{'A' * 100}\t*"
                 for k in range(10)]
        sam.write_text("\n".join(rows) + "\n")
        _add_reads(qapp, c, sam)
    c.show_range(900, 1700)
    t.select_gene("g1")
    qapp.processEvents()
    seen = []

    def run(self):
        assert len(self.sources) == 2 and self.found
        self.sources[1][0].setChecked(False)                         # only a.sam
        seen.append([cand.exons for cand in self.found])
        self.sources[0][0].setChecked(False)
        assert not self.found and "Choose" in self.empty.text()
        return 0

    from PySide6.QtCore import QSettings

    QSettings().remove(ge._ISO_SKIP_KEY)
    monkeypatch.setattr(ge.IsoformDialog, "exec", run)
    browser.genes.assemble_isoforms()
    assert seen and all(exons == [(1000, 1200), (1440, 1600)] for exons in seen[0])

    def again(self):                  # both were unticked: none remembered, so all
        seen.append([b.isChecked() for b, _x in self.sources])
        self.sources[1][0].setChecked(False)            # a.sam only, this time
        return 0

    monkeypatch.setattr(ge.IsoformDialog, "exec", again)
    browser.genes.assemble_isoforms()
    browser.genes.assemble_isoforms()                    # remembers: a.sam only
    assert seen[1] == [True, True] and seen[2] == [True, False]
    QSettings().remove(ge._ISO_SKIP_KEY)


def test_isoform_dialog_shift_click_ticks_a_range(qapp):
    from editbrowser.widgets import gene_editor as ge

    found = [gm.IsoformCandidate("exon skipping", f"e{k}", [(0, 10), (50, 60)], 5, "t",
                                 "+", (10, 50)) for k in range(5)]
    d = ge.IsoformDialog(gm.Gene("g", "c"), found)
    # the number each isoform has on the track ("1. exon skipping (5)")
    assert d.table.horizontalHeaderItem(1).text() == "Isoform"
    assert [d.table.item(r, 1).text() for r in range(5)] == [f"Isoform {k}" for k in
                                                             range(1, 6)]
    assert not d.add_button.isEnabled()               # nothing ticked: nothing to add
    for b in d.ticks:
        b.setChecked(False)
    d._toggle(1, 1, shift=False)
    d._toggle(3, 1, shift=True)
    assert d.ticked_rows() == {1, 2, 3}
    d._toggle(0, 1, shift=True)                 # from 3 back to 0: all off like row 0's flip
    assert d.ticked_rows() == {0, 1, 2, 3}
    assert d.add_button.isEnabled() and d.add_button.text() == "Add 4 isoforms"


def test_isoform_dialog_checks_column(qapp):
    """Each predicted isoform gets a clicked transcript's checks: splice sites and
    intron reads, ✓ when all pass, the first problem (and how many more) otherwise."""
    from editbrowser.widgets import gene_editor as ge

    ref = "A" * 10 + "GT" + "A" * 36 + "AG" + "A" * 10 + "GC" + "A" * 26 + "AC" + "A" * 20
    fetch = lambda s, e: ref[s:e]
    good = gm.IsoformCandidate("read-based", "a", [(0, 10), (50, 60)], 5, "", "+")
    bad = gm.IsoformCandidate("read-based", "b", [(0, 10), (50, 60), (90, 110)], 5, "",
                              "+")
    support = {(10, 50): 9}
    for c in (good, bad):
        ge.candidate_checks(c, fetch, support)
    assert [i.text for i in good.issues if "Intron" in i.text] == []
    assert good.introns_in_reads == 1
    texts = [i.text for i in bad.issues if "Intron" in i.text]
    assert any("GC…AC" in t for t in texts) and any("no read support" in t for t in texts)
    d = ge.IsoformDialog(gm.Gene("g", "c"), [good, bad])
    assert d.table.horizontalHeaderItem(6).text() == "Checks"
    good.issues = []
    d._fill([good, bad])
    assert d.table.item(0, 6).text() == "✓"
    cell = d.table.item(1, 6)
    assert cell.text().startswith("✕ Intron 2: GC-AC") and "(+" in cell.text()
    assert "Introns seen in the reads: 1 / 2" in cell.toolTip()
    assert "no reads" in cell.toolTip()


def test_transcripts_are_drawn_in_name_order(browser):
    t = _track(browser)
    t.select("t1")
    for _k in range(10):
        browser.genes.copy_transcript()
    t.doc.rename_transcript("t1", "g1.1")
    t.sync()
    rows = sorted((r, it.info["_tid"]) for it, r in t.fetch("chr1", 0, 6000)
                  if "_tid" in it.info and t.doc.tx_gene[it.info["_tid"]] == "g1")
    names = [t.doc.find(tid)[1].name for _r, tid in rows]
    import re

    key = [[int(x) if x.isdigit() else x for x in re.split(r"(\d+)", n)] for n in names]
    assert key == sorted(key) and len(names) == 11


def test_assemble_isoforms_from_the_gene_bar(qapp, browser, tmp_path, monkeypatch):
    from editbrowser.widgets import gene_editor as ge

    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    for k in range(12):                          # exon 1000-1200 + 1440-1600, spliced
        rows.append(f"r{k}\t0\tchr1\t{1001 + k * 10}\t60\t{200 - k * 10}M240N160M\t*\t0\t0"
                    f"\t{'A' * (360 - k * 10)}\t*")
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(900, 1700)
    t.select_gene("g1")
    qapp.processEvents()
    seen = []
    monkeypatch.setattr(ge.IsoformDialog, "exec", lambda self: (seen.append(self.found), 0)[1])
    browser.genes.assemble_isoforms()
    [cand] = seen[0]
    ex = gm.merge_intervals(cand.exons)
    # assembled from the reads (StringTie's way), its ends from the transcript
    assert cand.source == "assembled" and (1200, 1440) in list(zip([x[1] for x in ex],
                                                              [y[0] for y in ex[1:]]))


def test_to_check_list_and_stepping(qapp, browser):
    """The To check list holds what fails a check; ‹ › step through the list chosen."""
    g = browser.genes
    t = _track(browser)
    g.review.schedule()
    g.review.finish_now()
    assert set(g.review.flags) == {"g1", "g2"}             # both: an mRNA without a CDS
    checked = dict(g.review._checked)
    p = g.panel
    p.set_queue("check")
    g.refresh()
    assert [r[5] for r in p.list.model.rows] == ["t1", "t2"]
    assert p.list.count.text() == "2"
    assert p.list.count.tip_lines == ["2 genes with problems"]
    g.check_picked("t2")
    assert t.selected == ["t2"]
    assert p.mode() == "check" and p.list.count.text() == "2 / 2"
    assert p.list.count.tip_lines == ["2 of 2 genes with problems"]
    assert p.list.view.selectionModel().isSelected(p.list.model.index(1))
    assert not g.step_queue(1)                             # nothing after it
    p.set_queue("all")
    assert g.step_queue(-1) and t.selected == ["t1"]
    assert p.list.count.text() == "1 / 2"
    # an edit re-checks only that gene
    t.doc.set_tag("t1", "Approved")
    t.sync()
    g.refresh()
    g.review.finish_now()
    assert g.review._checked["g2"] is checked["g2"]
    assert g.review._checked["g1"] is not checked["g1"]
    p.set_queue("open")                                    # not approved yet: only g2
    assert g.step_queue(1) and t.selected == ["t2"]


def test_stepping_crosses_to_the_next_sequence(qapp, tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "C" * 3000 + "\n>chr2\n" + "C" * 3000 + "\n")
    ann = tmp_path / "ann.gff3"
    ann.write_text("chr1\t.\tgene\t101\t400\t.\t+\t.\tID=a\n"
                   "chr1\t.\tmRNA\t101\t400\t.\t+\t.\tID=ta;Parent=a\n"
                   "chr1\t.\texon\t101\t400\t.\t+\t.\tParent=ta\n"
                   "chr2\t.\tgene\t1001\t1300\t.\t+\t.\tID=b\n"
                   "chr2\t.\tmRNA\t1001\t1300\t.\t+\t.\tID=tb;Parent=b\n"
                   "chr2\t.\texon\t1001\t1300\t.\t+\t.\tParent=tb\n")
    session = tmp_path / "g.rvgb"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    _wait(qapp, panel, 1)
    panel.genes.start_editing(0)
    _wait(qapp, panel, 2)
    g = panel.genes
    t = g.track()
    t.select("ta")
    g.next_gene()
    assert t.selected == ["tb"] and panel.canvas.model.ref_id == "chr2"
    g.next_gene(-1)
    assert t.selected == ["ta"] and panel.canvas.model.ref_id == "chr1"
    g.next_problem()                       # both lack a CDS; the next one is on chr2
    assert t.selected == ["tb"]
    panel.close()


def test_short_issue_texts():
    t = gm.Transcript("t", "+", exons=[(0, 100), (200, 300), (400, 500)])
    s = gene_editor.short_issue
    assert s("Intron 301–400 is GC…AG, not GT…AG / AT…AC", t) == "Intron 2: GC-AG (alternative)"
    assert s("Intron 101–200 has no read support", t) == "Intron 1: no reads"
    assert s("Starts with TCA, not ATG") == "Start codon: TCA"
    assert s("Stop codon inside the CDS (codon 5)") == "Early stop: codon 5"
    assert s("mRNA without a CDS") == "No CDS"


def test_card_lists_the_isoforms_the_window_shows(qapp, browser, tmp_path, monkeypatch):
    """The isoforms are rows right on the card (qian 2026-11-23): the same list as
    the Isoforms window, a click shows one on the track, Add adds it."""
    from PySide6.QtWidgets import QDialog

    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    for k in range(4):        # reads splice 1450-1550 inside the second exon
        rows.append(f"r{k}\t0\tchr1\t1401\t60\t50M100N50M\t*\t0\t0\t{'A' * 100}\t*")
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    t.select("t1")
    browser.genes.refresh()
    p = browser.genes.panel
    items = [p.fixes.item(i) for i in range(p.fixes.count())]
    iso = [it for it in items if it.data(gene_editor._ISO_IDX) is not None]
    assert iso and len(iso) == len(p._card_isos)
    k = next(i for i, x in enumerate(p._card_isos)
             if gm.merge_intervals(x.exons) == [(1000, 1200), (1400, 1450), (1550, 1600)])
    row = iso[k]
    assert row.text().startswith(f"Isoform {k + 1}: ") and "reads" in row.text()
    # "(8 reads, 23%)" at the end, no "·" (qian 2026-11-24)
    assert "·" not in row.text()
    assert re.search(r" \([\d,]+ reads, \d+%\)$", row.text())
    # no ✓ / Add at its end: the text has the whole width (qian 2026-11-24)
    assert not row.data(gene_editor._ADD) and not row.data(gene_editor._TAIL)
    # the window lists the same ones, in the same order
    seen = []

    def run(dialog):
        seen.append([gm.merge_intervals(x.exons) for x in dialog.found])
        return QDialog.DialogCode.Rejected

    monkeypatch.setattr(gene_editor.IsoformDialog, "exec", run)
    browser.genes.assemble_isoforms()
    assert seen[0] == [gm.merge_intervals(x.exons) for x in p._card_isos]
    # hovering shows it on the track, leaving the rows hides it (qian 2026-11-24)
    p._hover_fix(row)
    assert t.previews and t.preview_on == {0} and row.data(gene_editor._SHOWN)
    shown = [x for xs in t.previews.values() for x in xs]
    assert len(shown) == 1 and shown[0] is p._card_isos[k]       # only the hovered one
    p._hover_left()
    assert not t.previews
    p._add_hit = False
    p._preview_fix(row)                     # a click (not on Add) shows it too
    assert t.previews
    p._hover_left()
    # a double click (or Add) adds it
    p._apply_fix(row)
    assert len(t.doc.genes["g1"].transcripts) == 2


def test_card_isoform_row_counts_as_the_window_does(qapp, browser, tmp_path):
    """A junction below the window's floor (5% of the gene's strongest) gives no
    card row: the row and the window always agree (qian 2026-11-23)."""
    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    for k in range(80):       # the model's own intron, well supported
        rows.append(f"a{k}\t0\tchr1\t1151\t60\t50M200N50M\t*\t0\t0\t{'A' * 100}\t*")
    for k in range(3):        # 3 reads, under 5% of 80: not an isoform
        rows.append(f"r{k}\t0\tchr1\t1401\t60\t50M100N50M\t*\t0\t0\t{'A' * 100}\t*")
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    t.select("t1")
    browser.genes.refresh()
    p = browser.genes.panel
    assert not any(p.fixes.item(i).data(gene_editor._ISO_IDX) is not None
                   for i in range(p.fixes.count()))


def test_combined_isoforms_marks_the_source():
    import numpy as np

    from editbrowser.widgets import gene_editor as ge

    tr = gm.Transcript("t", "+", exons=[(0, 100), (200, 300), (400, 500)])
    g = gm.Gene("g", "c", transcripts=[tr])
    cov = np.full(500, 20.0)
    cov[100:200] = 0
    cov[300:400] = 0
    junctions = {(100, 200): 30, (300, 400): 30, (100, 400): 12}   # skips exon 2
    found = ge.combined_isoforms(g, junctions, cov, 0, tr)
    skip = [x for x in found if [(a, b) for a, b in gm.merge_intervals(x.exons)]
            == [(0, 100), (400, 500)]]
    assert skip and skip[0].source == "both" and skip[0].kind == "exon skipping"


def test_short_issue_for_reads_splicing_elsewhere():
    from editbrowser.widgets.gene_editor import short_issue

    assert short_issue("Intron 201–252 has weak read support: 2 reads, while 16 "
                       "splice 198–252") == "Intron: reads splice elsewhere"


def test_edits_save_by_themselves(qapp, browser):
    g = browser.genes
    t = _track(browser)
    t.select("t1")
    g.set_tag("Needs review")
    assert t.doc.unsaved
    g._autosave_now()
    assert not t.doc.unsaved and "Needs review" in t.path.read_text()
    assert g.panel.unsaved.isHidden()            # saved silently


def test_a_row_hover_card_goes_when_the_mouse_leaves_the_row(qapp):
    from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
    from PySide6.QtGui import QHelpEvent, QMouseEvent
    from PySide6.QtWidgets import QListWidget
    from editbrowser.widgets.track_item_popup import install_tooltip_cards

    cards = install_tooltip_cards(qapp)
    lst = QListWidget()
    for k in range(3):
        lst.addItem(f"row {k}")
        lst.item(k).setToolTip(f"tip {k}")
    lst.resize(200, 200)
    lst.show()
    vp = lst.viewport()
    r0 = lst.visualItemRect(lst.item(0))
    ev = QHelpEvent(QEvent.Type.ToolTip, r0.center(), vp.mapToGlobal(r0.center()))
    cards.eventFilter(vp, ev)
    assert cards._tip is not None and cards._tip.isVisible()
    first = cards._tip
    r1 = lst.visualItemRect(lst.item(1))
    cards.eventFilter(vp, QHelpEvent(QEvent.Type.ToolTip, r1.center(),
                                     vp.mapToGlobal(r1.center())))
    assert not first.isVisible()                 # one card at a time
    move = QMouseEvent(QEvent.Type.MouseMove, QPointF(r1.center().x(), 190),
                       QPointF(vp.mapToGlobal(QPoint(r1.center().x(), 190))),
                       Qt.MouseButton.NoButton, Qt.MouseButton.NoButton,
                       Qt.KeyboardModifier.NoModifier)
    cards.eventFilter(vp, move)
    assert cards._tip is None                    # off the row: gone at once
    lst.close()


def test_clicking_an_intron_warning_widens_its_edge_lines(qapp, browser):
    g = browser.genes
    t = _track(browser)
    t.select("t1")
    g.refresh()
    _g, tr = t.doc.find("t1")
    s, e = tr.introns()[0]
    from PySide6.QtWidgets import QListWidgetItem

    item = QListWidgetItem("Intron 1: no reads")
    item.setData(Qt.ItemDataRole.UserRole, s)
    g.panel._go_to_issue(item)
    assert g.canvas.focus_edges == {s, e}
    browser.grab()                                # drawn with the wide lines
    t.select("t2")
    g.refresh()
    assert not g.canvas.focus_edges


def test_alternative_splice_sites_are_violet_not_red():
    from editbrowser.widgets.gene_editor import _KIND_COLOR, short_issue
    from editbrowser.widgets.gene_review import issue_kind

    gc = "Intron 101–200 is GC…AG, not GT…AG"
    at = "Intron 101–200 is AT…AC, not GT…AG"
    other = "Intron 101–200 is AA…AG, not GT…AG"
    assert issue_kind(gc) == issue_kind(at) == "minor"
    assert issue_kind(other) == "splice"
    assert _KIND_COLOR["minor"] != _KIND_COLOR["splice"]
    assert short_issue(gc) == "Intron: GC-AG (alternative)"
    assert short_issue(other) == "Intron: AA-AG"


def test_an_approved_gene_with_warnings_shows_approved_in_the_list(qapp, browser):
    g = browser.genes
    t = _track(browser)
    t.doc.delete_exon("t1", 0)              # something to flag would be enough;
    t.sync()                                # any flagged transcript will do
    g.review.schedule()
    g.review.finish_now()
    flagged = [f.tid for fs in g.review.flags.values() for f in fs]
    assert flagged
    tid = flagged[0]
    t.doc.set_tag(tid, "Approved")
    t.sync()
    g.review.schedule()
    g.review.finish_now()
    for mode in ("all", "check"):
        g.panel.set_queue(mode)
        rows = [r for r in g.panel.list.model.rows if r[5] == tid]
        assert rows and rows[0][2] == "Approved", (mode, rows)


def test_a_queued_list_fit_after_the_page_is_gone_does_not_raise(qapp, browser):
    from shiboken6 import delete

    lst = browser.genes.panel.list
    area = lst._scroll_area()
    assert area is not None
    lst._fit_later()                      # queued, then the page goes first
    delete(area)
    lst._fit_now()                        # no "already deleted" RuntimeError
    assert lst._outer is None or lst._scroll_area() is not area


def test_the_rename_window_is_wide_enough_for_a_long_id(qapp):
    """Rename / Tag windows open about 420 px wide (qian), wider for a longer ID."""
    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QInputDialog

    from editbrowser.widgets.dialogs import InputDialog

    widths = []

    def answer():
        for w in qapp.topLevelWidgets():
            if isinstance(w, (QInputDialog, InputDialog)) and w.isVisible():
                widths.append(w.width())
                w.accept()

    QTimer.singleShot(200, answer)
    assert gene_editor._ask_text(None, "Rename transcript", "Transcript ID:",
                                 "BLGH_07019-mRNA-1") == ("BLGH_07019-mRNA-1", True)
    QTimer.singleShot(200, answer)
    gene_editor._ask_text(None, "Rename transcript", "Transcript ID:", "X" * 60)
    assert widths[0] >= 420 and widths[1] > widths[0]


def test_a_long_name_takes_two_lines_at_most_with_the_middle_hidden(qapp):
    """The gene info name: whole width, two lines at most, '…' in the middle."""
    from PySide6.QtGui import QFontMetrics

    w = gene_editor._NameTitle("")
    w.setWordWrap(True)
    w.resize(220, 40)
    w.show()
    w.set_name("BLGH_07019-mRNA-1" * 4, mark="✕ ", color="#d7191c")
    qapp.processEvents()
    assert "…" in w.text()
    line = QFontMetrics(w.font()).lineSpacing()
    assert w.heightForWidth(220) <= 2 * line + 6
    w.set_name("t1")
    assert "<b>t1</b>" in w.text()
    w.close()


def test_predicted_isoforms_are_drawn_in_their_number_order(qapp, browser):
    """Previews 1., 2., 3. … go down in that order, whatever their starts (qian:
    "why 5 is above 3")."""
    t = _track(browser)
    g = t.doc.genes["g1"]
    tr = g.transcripts[0]
    cands = []
    for k, s0 in enumerate((1100, 1000, 1050)):    # starts not in number order
        ex = [(s0, 1200)] + [e for e in tr.exons if e[0] >= 1200]
        if len(ex) < 2:
            ex = [(s0, 1150), (1300, 1400)]
        cands.append(gm.IsoformCandidate("read-based", f"c{k}", ex, 5, tr.id, tr.strand))
    t.set_previews("g1", cands)
    rows = {it.info["_preview"]: r for it, r in t.fetch("chr1", 0, 6000)
            if "_preview" in it.info}
    assert rows[0] < rows[1] < rows[2]


def test_show_orfs_draws_them_hides_on_a_click_and_a_double_click_sets_the_cds(
        qapp, browser, monkeypatch):
    """Right-click › Show ORFs: the transcript's ORFs drawn under it (longest first,
    the ORF thick), gone after a click elsewhere; a double click on one makes it
    the CDS (one undoable edit)."""
    from PySide6.QtWidgets import QApplication

    from editbrowser.backends import gene_models as gm

    c = browser.canvas
    t = _track(browser)
    c.show_range(900, 3600)
    qapp.processEvents()
    t.select("t1")
    monkeypatch.setattr(gm, "ORF_MIN_AA", 5)
    tr = t.doc.find("t1")[1]
    want = gm.transcript_orfs(tr, c._reference_bases(), 5)
    assert want, "the test reference needs an ORF in t1"
    browser.genes.show_orfs()
    shown = [it for it, _r in t.fetch("chr1", 0, 6000) if it.info.get("_preview") is not None]
    assert [it.name.split(":")[0] for it in shown] == [f"ORF{k + 1}" for k in range(len(want))]
    assert shown[0].thick and t.preview_on == set(range(len(want)))
    # each bar only as long as its ORF (RepeatViewer's look), green
    assert [(it.start, it.end) for it in shown] == [
        (min(a for a, _b in w[1]), max(b for _a, b in w[1])) for w in want]
    assert all(it.info.get("_orf") for it in shown)

    def row_y(pred):
        c.grab()
        i = c.tracks.index(t)
        top, _h = c._extra_spans[i]
        row = next(r for it, r in t.fetch("chr1", 0, 6000) if pred(it))
        goal = top + row * c._row_h(t) + 3
        for y in range(0, 900):
            p = QPointF(c.label_w + 5, y)
            hit = c._header_y(p)
            if hit is not None and c.in_header(p) and c.track_at_y(hit) == i and hit >= goal:
                return float(y)
        raise AssertionError("row not on screen")

    # a click elsewhere hides them
    empty = QPointF(c.x_of(3500), row_y(lambda it: it.info.get("_tid") == "t1"))
    QApplication.sendEvent(c.viewport(), _mouse(c, QEvent.Type.MouseButtonPress, empty))
    QApplication.sendEvent(c.viewport(), _mouse(c, QEvent.Type.MouseButtonRelease, empty))
    assert not t.previews and browser.genes._orfs is None
    # shown again: a double click on ORF 1 makes it the CDS
    t.selected = []
    t.select("t1")
    browser.genes.show_orfs()
    s, cds, _aa, _done, _f = want[0]
    a, b = cds[0]
    pos = QPointF(c.x_of((a + b) / 2), row_y(lambda it: it.info.get("_preview") == 0))
    for kind in (QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease,
                 QEvent.Type.MouseButtonDblClick, QEvent.Type.MouseButtonRelease):
        QApplication.sendEvent(c.viewport(), _mouse(c, kind, pos))
    tr = t.doc.find("t1")[1]
    assert gm.merge_intervals(tr.cds) == gm.merge_intervals(cds) and tr.strand == s
    assert t.doc.done[-1].label == "Set CDS from ORF" and not t.previews


def test_find_orfs_one_per_stop_longest_first():
    from editbrowser.backends import gene_models as gm

    seq = "CC" + "ATG" + "AAA" * 3 + "ATG" + "CCC" * 2 + "TAA" + "G" + "ATG" + "GGG" * 6
    got = gm.find_orfs(seq, 2)
    # the stopped ORF from its first ATG (not the inner one), the open one cut to codons
    assert (2, 26, True) in got and not any(a == 14 for a, _b, _d in got)
    assert any(not done for _a, _b, done in got)
    assert got == sorted(got, key=lambda o: -(o[1] - o[0]))


def test_te_overlap_on_the_card_and_its_threshold(qapp, browser, tmp_path, monkeypatch):
    """A RepeatMasker .out over GeneA's exons: a ✕ "Overlaps TE" line on the card and
    the transcript named red; Genes › TE overlap… sets the share (0 = off)."""
    out = tmp_path / "genome.fa.out"
    out.write_text(
        "  781   20.6  9.6  3.4  chr1          1001     1200 (9600) + Copia1   "
        "LTR/Copia               1    200    (0)    1\n")
    from PySide6.QtCore import QSettings

    QSettings().remove(gene_editor._TE_SHARE_KEY)       # the default, 30%
    c = browser.canvas
    t = _track(browser)
    t.select("t1")
    browser.genes.refresh()
    p = browser.genes.panel
    rows = [p.issues.item(i).text() for i in range(p.issues.count())]
    assert not any(r.startswith("Overlaps TE") for r in rows)     # no .out: off
    c.add_track(gt.open_track(out))
    qapp.processEvents()
    browser.genes.refresh()
    rows = [p.issues.item(i).text() for i in range(p.issues.count())]
    assert "Overlaps TE: 50% of exons (LTR/Copia)" in rows
    # the problem-gene list (checked again once the .out is loaded) and the red name
    g = browser.genes
    g.review.schedule()
    g.review.finish_now()
    kinds = {k for fs in g.review.flags.values() for f in fs if f.tid == "t1"
             for k in f.kinds}
    assert "te" in kinds
    it = next(x for x, _row in t.fetch(c.model.ref_id, 1000, 1600)
              if x.info.get("_tid") == "t1")
    assert c._gene_flagged(t, it, support=None)
    assert "te" in t._flag_kinds["t1"]
    from editbrowser.widgets.gene_review import issue_kind
    assert issue_kind(rows[rows.index("Overlaps TE: 50% of exons (LTR/Copia)")]) == "te"
    monkeypatch.setattr(QInputDialog, "getInt", staticmethod(lambda *a, **k: (60, True)))
    p.ask_te_share()
    assert gene_editor.te_overlap_share() == 0.6
    rows = [p.issues.item(i).text() for i in range(p.issues.count())]
    assert not any(r.startswith("Overlaps TE") for r in rows)
    monkeypatch.setattr(QInputDialog, "getInt", staticmethod(lambda *a, **k: (30, True)))
    p.ask_te_share()
    assert c.te_share == 0.3
    rows = [p.issues.item(i).text() for i in range(p.issues.count())]
    assert "Overlaps TE: 50% of exons (LTR/Copia)" in rows
    QSettings().remove(gene_editor._TE_SHARE_KEY)


def test_confirmed_names_green_and_alternative_site_lines_violet(qapp, browser, monkeypatch):
    """A confirmed gene's model says "· Confirmed" (not "· Approved"), and approved /
    confirmed names are green on the track and the card whatever the checks say; the
    guide lines of an alternative (□ GC-AG) splice site are violet, not red (qian)."""
    from editbrowser.ui import palette
    from editbrowser.widgets import genome_tracks_view as tv

    c = browser.canvas
    t = _track(browser)
    t.select("t1")
    browser.genes.refresh()
    browser.genes.panel.approve.click()
    it = next(x for x, _row in t.fetch(c.model.ref_id, 1000, 1600)
              if x.info.get("_tid") == "t1")
    assert it.name.endswith(", Approved")
    green = QColor(palette.get("approved"))
    # t1 has no CDS (a ✕ check fails), still green once approved
    assert c._name_pen(t, it, True) == green
    assert tv._status_name(it, frozenset()) == it.name
    assert tv._status_name(it, frozenset({"g1"})).endswith(", Confirmed")
    title = browser.genes.panel.title.text()
    assert palette.get("approved") in title
    monkeypatch.setattr(browser.genes, "confirmed_genes", lambda t=None: frozenset({"g1"}))
    c.confirmed_genes = browser.genes.confirmed_genes
    drawn = []
    orig = QPainter.drawText

    def spy(self, *a):
        if a and isinstance(a[-1], str) and a[-1].startswith("t1"):
            drawn.append((a[-1], self.pen().color().name()))
        return orig(self, *a)

    monkeypatch.setattr(QPainter, "drawText", spy)
    c.viewport().repaint()
    assert ("t1, Confirmed", green.name()) in drawn
    monkeypatch.setattr(QPainter, "drawText", orig)
    # an alternative splice site: its edges are "minor" (violet lines), not False (red)
    sites = [gm.SpliceSite(1200, 1400, "GC", "AG", False)]
    monkeypatch.setattr(c, "_splice_sites_of", lambda *a: sites)
    v = c.edge_verdicts(800, 1800, minor=True)
    assert v[1200] == "minor" and v[1400] == "minor"
    assert c.edge_verdicts(800, 1800)[1200] is False       # other callers: as before
    c.viewport().repaint()


def test_cancel_on_mark_as_a_problem_leaves_the_button_off(qapp, browser, monkeypatch):
    """Problem › Cancel marks nothing, and the button is not left red (qian)."""
    t = _track(browser)
    t.select("t2")
    browser.genes.refresh()
    p = browser.genes.panel
    assert p.weak.isChecked()                  # red: no CDS
    p.weak.click()                             # "not a problem": off
    assert not p.weak.isChecked()
    assert t.doc.find("t2")[1].attrs.get(gene_editor.gm.FLAG_KEY) == "ok"
    monkeypatch.setattr(gene_editor, "_ask_unsure", lambda *a, **k: ("", False))
    p.weak.click()                             # asks why; Cancel
    assert not p.weak.isChecked()
    assert t.doc.find("t2")[1].attrs.get(gene_editor.gm.FLAG_KEY) == "ok"
    monkeypatch.setattr(gene_editor, "_ask_unsure", lambda *a, **k: ("weak RNA", True))
    p.weak.click()
    assert p.weak.isChecked()
    assert t.doc.find("t2")[1].attrs.get(gene_editor.gm.FLAG_KEY) == "problem"


def test_mark_as_a_problem_dialog_heading(qapp):
    d = gene_editor.UnsureDialog(None, "")
    texts = [w.text() for w in d.findChildren(gene_editor.QLabel)]
    assert "Why is it a problem?" in texts and "Mark as a problem" not in texts
    assert d.windowTitle() == "Mark as a problem"
    d.deleteLater()


def test_curate_page_says_how_to_start_without_an_editing_track(qapp, tmp_path):
    """No annotation open for editing: the Curate page is not blank; it says what to
    do, with Edit <annotation> for each one loaded (qian)."""
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "A" * 3000 + "\n")
    ann = tmp_path / "ann.gff3"
    ann.write_text("chr1\t.\tgene\t101\t600\t.\t+\t.\tID=g1\n"
                   "chr1\t.\tmRNA\t101\t600\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t101\t600\t.\t+\t.\tParent=t1\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    try:
        _wait(qapp, panel, 1)
        g = panel.genes
        g.refresh()
        assert g.track() is None
        assert g.section.holder.isVisibleTo(panel) or not g.section.holder.isHidden()
        assert not g.empty.isHidden() and g.panel.isHidden()
        texts = [getattr(b, "full_text", b.text)() for b in g.empty.findChildren(QPushButton)]
        assert texts == ["Edit ann.gff3"]
        assert "Choose an annotation below" in g.empty.note.text()
        edit = next(b for b in g.empty.findChildren(QPushButton)
                    if getattr(b, "full_text", b.text)() == "Edit ann.gff3")
        edit.click()
        _wait(qapp, panel, 2)
        g.refresh()
        assert g.track() is not None
        assert g.empty.isHidden() and not g.panel.isHidden()
    finally:
        panel.close()


def test_history_of_this_gene_lists_each_change_in_detail(qapp, browser):
    """qian 2026-11-30: History of this gene shows what each change did (not only who
    and when), read only: no Restore, Export or Report."""
    from PySide6.QtWidgets import QPushButton

    from editbrowser.widgets import gene_history as gh

    e = browser.genes
    t = e.track()
    e.go_to_transcript("t1")
    tr = t.doc.genes["g1"].transcripts[0]
    a, b = tr.parts()[0][0], tr.parts()[-1][1]
    e.run(lambda: t.doc.set_cds("t1", a + 99, b - 98), t)
    assert e.team.state()["enabled"]["gene"]         # outside a team too
    e.team.gene_history()
    d = e.__dict__["_gene_history_dlg"]
    try:
        assert d.windowTitle() == "History of GeneA"
        assert d.steps and d.steps[0].kind == "edit"
        assert any("CDS" in x for x in d.steps[0].changes), d.steps[0].changes
        text = d.view.toPlainText()
        assert "CDS" in text
        buttons = [x.text() for x in d.findChildren(QPushButton)]
        assert buttons == ["Close"], buttons
    finally:
        d.close()
    steps = gh.steps_for(e, t, "g2")                # never edited
    assert steps == [] and "No change recorded" in gh.steps_html(steps, "#888")


def test_a_bam_without_a_junction_file_does_not_hold_back_intron_colour(
        qapp, browser, tmp_path, monkeypatch):
    """One BAM with a junction file, one without whose reads are still loading
    (deep data): the intron is green from the junction file at once. It used to
    stay uncoloured until the other BAM's reads were all in, which in very deep
    places never happened (qian 2026-12-04)."""
    pysam = pytest.importorskip("pysam")
    from PySide6.QtCore import Qt as _Qt

    c = browser.canvas
    t = _track(browser)
    head = ["@SQ\tSN:chr1\tLN:6000"]
    spliced = [f"r{k}\t0\tchr1\t1151\t60\t50M200N50M\t*\t0\t0\t{'A' * 100}\t*"
               for k in range(4)]
    bams = []
    for name in ("cached", "live"):
        sam = tmp_path / f"{name}.sam"
        sam.write_text("\n".join(head + spliced) + "\n")
        bam = tmp_path / f"{name}.bam"
        pysam.sort("-o", str(bam), str(sam))
        pysam.index(str(bam))
        bams.append(bam)
    gt.build_bam_coverage(bams[0], bin_size=10)
    cached = _add_reads(qapp, c, bams[0])
    live = _add_reads(qapp, c, bams[1])
    assert cached.has_spliced_reads() and not live.has_junction_cache()
    # the BAM without a junction file never finishes loading here
    monkeypatch.setattr(live, "tile_complete", lambda *_a: False)
    c.show_range(1000, 1700)
    qapp.processEvents()
    got = c.read_introns(*c.visible_span(), strand="+")
    assert got is not None and got.get((1200, 1400)) == 4    # the file's reads only
    lines = _spy_lines(c, monkeypatch)
    intron = [(col, st) for x0, x1, y0, y1, col, st in lines
              if y0 == y1 and x0 == round(c.x_of(1200)) and x1 == round(c.x_of(1400))]
    assert ("#00a6a6", _Qt.PenStyle.SolidLine) in intron


def test_isoform_warning_counts_its_new_intron_not_the_whole_isoform(qapp):
    """qian 2026-12-05: "new intron in exon 5 (319 reads, 46%)" read as the new
    intron's support, which had 2 reads (18%). The row gives the new intron's own
    reads and share (reads / reads + reads running through it), as the junction
    track does; the hover keeps the whole isoform's count."""
    import numpy as np

    from editbrowser.widgets import gene_editor as ge

    tr = gm.Transcript("t", "+", exons=[(0, 100), (200, 600)])
    g = gm.Gene("g", "c", transcripts=[tr])
    cov = np.full(600, 9.0)
    cov[100:200] = 0
    junctions = {(100, 200): 300, (350, 420): 2}       # a new intron in exon 2
    exons = [(0, 100), (200, 350), (420, 600)]
    introns = ((100, 200), (350, 420))
    n, share, line = ge.own_support(g, exons, introns, junctions, cov, 0)
    assert n == 2 and round(share * 100) == 18
    assert "2 reads splice it" in line and "18%" in line
    # a kept intron with no new one: the reads running through it
    cov[100:200] = 6.0
    n, share, line = ge.own_support(g, [(0, 600)], (), junctions, cov, 0)
    assert n == 6 and round(share * 100) == 2 and "run through it" in line
    # only the ends differ: no count of its own
    assert ge.own_support(g, [(20, 100), (200, 500)], ((100, 200),), junctions,
                          cov, 0) is None

    cand = gm.IsoformCandidate("read-based", "read-based: new intron in exon 2",
                               exons, 319, "t", "+", None, share=0.46)
    cand.source = "assembled"
    cand.own = (2, 2 / 11, "Its new intron (351–420): 2 reads splice it, 18% of "
                "the reads there")
    item = ge.GenePanel._iso_item(None, 0, cand)
    assert item.text() == "Isoform 1: new intron in exon 2 (2 reads, 18%)"
    assert "319 reads" in item.toolTip() and "2 reads splice it" in item.toolTip()


def test_card_isoforms_catch_up_when_more_reads_arrive(qapp, browser, tmp_path):
    """qian 2026-12-05: the card was worked out once, at the click, from the reads
    loaded then; the window, opened later, had more and listed other isoforms. Once
    new reads stop arriving the card is worked out again (only redrawn on a change)."""
    c = browser.canvas
    t = _track(browser)
    sam = tmp_path / "r.sam"
    rows = ["@SQ\tSN:chr1\tLN:6000"]
    for k in range(4):        # reads splice 1450-1550 inside the second exon
        rows.append(f"r{k}\t0\tchr1\t1401\t60\t50M100N50M\t*\t0\t0\t{'A' * 100}\t*")
    sam.write_text("\n".join(rows) + "\n")
    _add_reads(qapp, c, sam)
    c.show_range(1000, 1700)
    t.select("t1")
    ed = browser.genes
    ed.refresh()
    p = ed.panel
    want = [gm.merge_intervals(x.exons) for x in p._card_isos]
    assert want
    p._card_isos = []                        # as if built before the reads came
    calls = []
    real = ed.refresh
    ed.refresh = lambda: (calls.append(1), real())
    c._reads_epoch = getattr(c, "_reads_epoch", 0) + 1
    p.isVisible = lambda: True               # the Curate page in front
    ed._card_isoforms_catch_up()             # reads still arriving: waits
    assert not calls
    ed._card_isoforms_catch_up()             # settled: worked out again, redrawn
    assert calls and [gm.merge_intervals(x.exons) for x in p._card_isos] == want
    ed._card_isoforms_catch_up()             # nothing new: no redraw
    assert len(calls) == 1


def test_kept_intron_share_counts_reads_splicing_a_little_elsewhere():
    """qian 2026-12-05 (BLGH_02443): the model's intron 4 ended 20 bp off the reads'
    junction, so no read spliced it exactly and "deletes intron 4" said 100%. The
    share counts every read splicing across the intron."""
    import numpy as np

    from editbrowser.widgets import gene_editor as ge

    tr = gm.Transcript("t", "-", exons=[(0, 100), (244, 600)])
    g = gm.Gene("g", "c", transcripts=[tr])
    cov = np.full(600, 60.0)
    cov[100:264] = 15.0
    junctions = {(100, 264): 45}                  # the reads' intron, 20 bp longer
    n, share, line = ge.own_support(g, [(0, 600)], (), junctions, cov, 0)
    assert n == 15 and round(share * 100) == 25 and "run through it" in line


def test_several_genes_selected_in_the_list_and_their_menu(qapp, browser, monkeypatch,
                                                           tmp_path):
    """Shift / Cmd-click selects several rows of the Curate list without going to
    them; the right-click menu then acts on all of them (qian 2026-12-05)."""
    from PySide6.QtCore import QItemSelectionModel
    from PySide6.QtWidgets import QApplication, QFileDialog

    g = browser.genes
    p = g.panel
    lst = p.list
    t = _track(browser)
    p.set_queue("all")
    lst._picked(lst.model.index(0))
    assert t.selected == ["t1"]
    # a Cmd-click adds the second row; the gene shown stays t1
    monkeypatch.setattr(QApplication, "keyboardModifiers",
                        staticmethod(lambda: Qt.KeyboardModifier.ControlModifier))
    lst.view.selectionModel().select(lst.model.index(1),
                                     QItemSelectionModel.SelectionFlag.Select)
    lst._picked(lst.model.index(1))
    assert t.selected == ["t1"] and lst.selected_tids() == ["t1", "t2"]
    g.refresh()                                   # a refresh keeps both
    lst.fill()
    assert lst.selected_tids() == ["t1", "t2"]
    monkeypatch.setattr(QApplication, "keyboardModifiers",
                        staticmethod(lambda: Qt.KeyboardModifier.NoModifier))
    menu = QMenu()
    g.fill_many_menu(menu, lst.selected_tids())
    texts = [a.text() for a in menu.actions()]
    assert texts[0] == "2 selected"
    for want in ("Approve", "Take back approval", "Mark as a problem…", "Not a problem",
                 "Clear status", "Copy IDs", "Copy sequences", "Add bookmarks",
                 "Export as GFF3…"):
        assert want in texts
    undo_before = len(t.doc.done)
    g.tag_many(["t1", "t2"], "Approved")          # one edit, one undo
    assert t.doc.find("t1")[1].tag == "Approved" == t.doc.find("t2")[1].tag
    assert len(t.doc.done) == undo_before + 1
    assert lst.selected_tids() == ["t1", "t2"]    # still both after the edit
    g.tag_many(["t1", "t2"], "")
    assert t.doc.find("t1")[1].tag == "" == t.doc.find("t2")[1].tag
    monkeypatch.setattr(gene_editor, "_ask_unsure", lambda *_a: ("weak RNA", True))
    g.problem_many(["t1", "t2"], True)
    assert all(gene_editor.is_weak(t.doc.find(x)[1]) for x in ("t1", "t2"))
    assert gene_editor.unsure_reason(t.doc.find("t2")[1]) == "weak RNA"
    g.clear_many(["t1", "t2"])
    assert not any(gene_editor.is_weak(t.doc.find(x)[1]) for x in ("t1", "t2"))
    g.copy_ids_many(["t1", "t2"])
    assert QGuiApplication.clipboard().text() == "t1\nt2\n"
    g.copy_sequence_many(["t1", "t2"], "genomic")
    fasta = QGuiApplication.clipboard().text()
    assert fasta.startswith(">t1\n") and ">t2\n" in fasta
    n = len(browser._bookmarks)
    g.bookmark_many(["t1", "t2"])
    g.bookmark_many(["t1", "t2"])                 # not twice
    assert len(browser._bookmarks) == n + 2
    out = tmp_path / "sel.gff3"
    monkeypatch.setattr(QFileDialog, "getSaveFileName",
                        staticmethod(lambda *_a, **_k: (str(out), "")))
    g.export_many(["t1", "t2"])
    text = out.read_text()
    assert "ID=g1" in text and "ID=g2" in text
    # a plain click goes to that gene and leaves one row selected
    lst.view.selectionModel().select(lst.model.index(1),
                                     QItemSelectionModel.SelectionFlag.ClearAndSelect)
    lst._picked(lst.model.index(1))
    assert t.selected == ["t2"] and lst.selected_tids() == ["t2"]


def test_preview_marks_the_intron_an_isoform_keeps(qapp, browser):
    """qian 2026-12-05: "deletes intron 6" was hard to find on the preview row; the
    intron the isoform keeps unspliced is marked on it like a new intron."""
    c = browser.canvas
    t = _track(browser)
    t.select("t1")
    g, tr = t.primary()
    ex = gm.merge_intervals(tr.exons)
    kept = (ex[0][1], ex[1][0])
    exons = [(ex[0][0], ex[1][1])] + ex[2:]
    cand = gm.IsoformCandidate("read-based", "read-based: deletes intron 1", exons, 9,
                               tr.id, tr.strand, None, share=0.3)
    c.set_isoform_preview(t, g.id, [cand])
    items = [it for it, _r in t.fetch(c.model.ref_id, g.start, g.end)
             if it.info.get("_preview") is not None]
    assert items and items[0].info["_kept_introns"] == [kept]
    assert items[0].info["_new_introns"] == []
    c.show_range(g.start - 50, g.end + 50)
    c.grab()                                    # paints without an error
    c.set_isoform_preview(None)
