"""Bookmark groups: BED import makes a group per file, one group shown at a time
(list, overview dots, flags over the tracks), move / rename / delete groups, saved
in the session, export one group."""

from __future__ import annotations

import sys

import pytest

pytest.importorskip("PySide6")

from editbrowser.backends import genome_tracks as gt  # noqa: E402
from editbrowser.widgets import genome_navigator as gn  # noqa: E402
from editbrowser.widgets.genome_navigator import Bookmark  # noqa: E402

from tests.test_genome_tracks_view import _browser, genome  # noqa: E402,F401


def test_group_helpers_and_old_bookmarks():
    assert gn.group_name_from_path("/x/TE_hits.bed.gz") == "TE_hits"
    assert gn.group_name_from_path("peaks.bed6") == "peaks"
    old = Bookmark.from_json({"name": "a", "chrom": "c", "start": 1, "end": 5})
    assert old.group == ""
    assert "group" not in old.to_json()          # old sessions are written as before
    b = Bookmark(name="b", chrom="c", start=1, end=2, group="G")
    assert Bookmark.from_json(b.to_json()).group == "G"
    assert gn.bookmark_group_names([b], ["Empty", "G"]) == ["Empty", "G"]
    assert gn.bookmarks_in_group([old, b], "G") == [b]
    assert gn.bookmarks_in_group([old, b], "") == [old]
    assert gn.bookmarks_in_group([old, b], None) == [old, b]
    bed = gn.bookmarks_to_bed([b], "My group")
    assert bed.startswith('track name="My group"')


def test_rail_shows_one_group_and_picks_several(qapp):
    from PySide6.QtCore import QPoint, Qt
    from PySide6.QtTest import QTest

    r = gn.NavigatorRail()
    r.resize(320, 600)
    r.show()
    r.show_page("bookmarks")
    shown = []
    r.bookmarkGroupShown.connect(shown.append)
    r.set_bookmarks([Bookmark(name="a", chrom="chr1", start=1, end=9, group="TE"),
                     Bookmark(name="b", chrom="chr1", start=20, end=30, group="genes"),
                     Bookmark(name="c", chrom="chr1", start=40, end=50)])
    qapp.processEvents()
    assert r.bm_group.isVisible() and r.bm_group.text() == "Group: All ▾"
    assert r.bm_groups == ["TE", "genes"]
    assert r.bm_count.text() == "3 bookmarks"
    r.show_bookmark_group("TE")
    assert shown == ["TE"] and r.bm_group.text() == "Group: TE ▾"
    assert r.bm_box.count() == 1 and r.bm_count.text() == "1 bookmark"
    assert len(r.map.marks) == 1
    r._fill_bm_group_menu()
    texts = [a.text() for a in r._bm_group_menu.actions()]
    assert "All groups (3)" in texts and "No group (1)" in texts
    assert "TE (1)" in texts
    r.show_bookmark_group(None)
    qapp.processEvents()
    items = [r.bm_box.itemAt(k).widget() for k in range(r.bm_box.count())]
    # all groups shown: a grey heading over each group, those without one last
    assert [w.text() for w in items if w.objectName() == "bmGroupHead"] == [
        "TE (1)", "genes (1)", "No group (1)"]
    rows = [w for w in items if isinstance(w, gn._ListRow)]
    assert len(rows) == 3
    went = []
    r.goRequested.connect(lambda *a: went.append(a))
    QTest.mouseClick(rows[0], Qt.MouseButton.LeftButton, pos=QPoint(20, 8))
    QTest.mouseClick(rows[2], Qt.MouseButton.LeftButton,
                     Qt.KeyboardModifier.ShiftModifier, QPoint(20, 8))
    assert len(went) == 1                         # Shift-click picks, does not go
    assert r.selected_bookmarks() == [0, 1, 2]
    QTest.mouseClick(rows[1], Qt.MouseButton.LeftButton,
                     Qt.KeyboardModifier.ControlModifier, QPoint(20, 8))
    assert r.selected_bookmarks() == [0, 2]
    assert [bool(w.property("current")) for w in rows] == [True, False, True]
    r.close()


@pytest.mark.skipif(sys.platform == "win32",
                    reason="pixel widths: the Windows test machine draws text about twice as wide")
def test_bookmark_count_row_wraps_and_never_widens_the_panel(qapp):
    r = gn.NavigatorRail()
    r.show()
    r.show_page("bookmarks")
    r.set_bookmarks([Bookmark(name="a", chrom="chr1", start=1, end=9,
                              group="a rather long group name from a BED file")])
    qapp.processEvents()
    assert r.bm_count_row.minimumSizeHint().width() < 200


def test_groups_in_the_browser_import_move_save_export(qapp, genome, tmp_path,
                                                      monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from editbrowser.widgets import dialogs

    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: None)
    session, panel = _browser(qapp, genome)
    (tmp_path / "TEs.bed").write_text("chr1\t100\t300\tte1\nchr1\t500\t600\tte2\n")
    (tmp_path / "genes.bed").write_text("chr1\t100\t300\tg1\n")
    panel._import_bookmarks(str(tmp_path / "TEs.bed"))
    panel._import_bookmarks(str(tmp_path / "genes.bed"))
    # the same place in two files: one bookmark in each group
    assert [(b.name, b.group) for b in panel._bookmarks] == [
        ("te1", "TEs"), ("te2", "TEs"), ("g1", "genes")]
    assert panel._bm_groups == ["TEs", "genes"]
    panel.canvas.show_range(0, 2000)
    panel._nav_flags()
    assert len(panel.canvas.bookmark_flags) == 3
    panel.show_bookmark_group("genes")
    assert [f[2] for f in panel.canvas.bookmark_flags] == ["g1"]
    assert panel._rail.bm_box.count() == 1
    # export: the group shown, or all
    out = tmp_path / "out.bed"
    panel._export_bookmarks(str(out))
    text = out.read_text()
    assert 'track name="genes"' in text and "te1" not in text
    panel._export_bookmarks(str(out), everything=True)
    assert "te1" in out.read_text() and "g1" in out.read_text()
    # move, new group, rename
    panel.show_bookmark_group(None)
    panel._move_bookmarks([1], "genes")
    assert panel._bookmarks[1].group == "genes"
    monkeypatch.setattr(dialogs, "ask_text", lambda *a, **k: ("  Picked  ", True))
    panel._new_bookmark_group([0, 2])
    assert [b.group for b in panel._bookmarks] == ["Picked", "genes", "Picked"]
    monkeypatch.setattr(dialogs, "ask_text", lambda *a, **k: ("Mine", True))
    panel._rename_bookmark_group("Picked")
    assert "Mine" in panel._bm_groups and "Picked" not in panel._bm_groups
    panel.show_bookmark_group("Mine")
    # saved with the session, and read back
    data = gt.load_session_data(session)
    assert data["bookmark_shown"] == "Mine"
    assert data["bookmark_groups"] == ["TEs", "genes", "Mine"]
    assert {b.get("group") for b in data["bookmarks"]} == {"Mine", "genes"}
    panel._nav_load_session(data)
    assert panel._bm_shown == "Mine" and panel._rail.bm_group.text() == "Group: Mine ▾"
    # delete a group: keep its bookmarks without a group
    monkeypatch.setattr(QMessageBox, "exec", lambda self: _click(self, "Keep"))
    panel._delete_bookmark_group("Mine")
    assert "Mine" not in panel._bm_groups and panel._bm_shown is None
    assert [b.group for b in panel._bookmarks] == ["", "genes", ""]
    # several deleted at once (asks first)
    monkeypatch.setattr(QMessageBox, "question",
                        lambda *a, **k: QMessageBox.StandardButton.Yes)
    panel._delete_bookmarks([0, 2])
    assert [b.name for b in panel._bookmarks] == ["te2"]


def _click(box, start: str):
    for b in box.buttons():
        if b.text().startswith(start):
            b.click()
            return 0
    return 0


def test_old_session_without_groups_opens(qapp, genome):
    session = gt.session_path_for(genome)
    gt.write_session(session, genome, [{"path": str(genome.parent / "a.gff3")}],
                     extras={"bookmarks": [{"name": "x", "chrom": "chr1", "start": 5,
                                            "end": 9, "note": "", "color": "#d9534f"}]})
    from editbrowser.widgets import contig_view as cv

    panel = cv.ContigViewPanel(session)
    panel.show()
    panel._nav_load_session(gt.load_session_data(session))
    assert [b.name for b in panel._bookmarks] == ["x"]
    assert panel._bm_groups == [] and panel._bm_shown is None
    assert not panel._rail.bm_group.isHidden() or not panel._rail.isVisible()


def test_import_window_chooses_the_group(qapp, genome, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QDialog, QMessageBox

    told = []
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: told.append(a))
    _session, panel = _browser(qapp, genome)
    bed = tmp_path / "TE_hits.bed"
    bed.write_text("chr1\t100\t300\tte1\nchr1\t500\t600\tte2\n")
    picked = {}

    def run(dlg):
        picked["items"] = [dlg.group_box.itemText(i) for i in range(dlg.group_box.count())]
        picked["name"] = dlg.name.text()
        dlg.name.setText("  My TEs ")
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(gn.BookmarkImportDialog, "exec", run)
    panel._import_bookmarks(str(bed), ask=True)
    assert picked == {"items": ["New group", "No group"], "name": "TE_hits"}
    assert [b.group for b in panel._bookmarks] == ["My TEs", "My TEs"]
    assert not told                         # nothing skipped: no second window

    def to_none(dlg):
        dlg.group_box.setCurrentIndex(dlg.group_box.findData(""))
        assert dlg.name.isHidden()
        return QDialog.DialogCode.Accepted

    bed2 = tmp_path / "more.bed"
    bed2.write_text("chr1\t700\t800\tx\n")
    # the window is always tall enough for its rows, with or without Name
    dlg = gn.BookmarkImportDialog(None, "a.bed", 2, ["TE"])
    dlg.show()
    qapp.processEvents()
    box, name = dlg.group_box, dlg.name
    assert name.geometry().top() >= box.geometry().bottom()
    assert dlg.height() >= dlg.layout().totalMinimumSize().height()
    tall = dlg.height()
    box.setCurrentIndex(box.findData(""))
    qapp.processEvents()
    assert dlg.height() < tall
    box.setCurrentIndex(0)
    qapp.processEvents()
    assert dlg.height() == tall and name.geometry().top() >= box.geometry().bottom()
    dlg.close()
    monkeypatch.setattr(gn.BookmarkImportDialog, "exec", to_none)
    panel._import_bookmarks(str(bed2), ask=True)
    assert panel._bookmarks[-1].group == ""
    monkeypatch.setattr(gn.BookmarkImportDialog, "exec",
                        lambda dlg: QDialog.DialogCode.Rejected)
    panel._import_bookmarks(str(tmp_path / "TE_hits.bed"), ask=True)
    assert len(panel._bookmarks) == 3       # cancelled: nothing added


def test_export_window_chooses_the_group(qapp, genome, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QDialog, QFileDialog

    _session, panel = _browser(qapp, genome)
    panel._bookmarks = [Bookmark(name="te1", chrom="chr1", start=1, end=9, group="TE"),
                        Bookmark(name="g1", chrom="chr1", start=20, end=30, group="genes"),
                        Bookmark(name="loose", chrom="chr1", start=40, end=50)]
    panel._bm_groups = ["TE", "genes", "empty"]
    panel.show_bookmark_group("genes")
    seen = {}
    out = tmp_path / "x.bed"

    def run(dlg):
        box = dlg.group_box
        seen["items"] = [box.itemText(i) for i in range(box.count())]
        seen["current"] = box.currentText()
        seen["empty_on"] = dlg._enabled(box.findData("empty"))
        box.setCurrentIndex(box.findData(""))
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(gn.BookmarkExportDialog, "exec", run)
    monkeypatch.setattr(QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a, **k: (str(out), "")))
    panel._export_bookmarks()
    assert seen == {"items": ["All groups (3)", "TE (1)", "genes (1)", "empty (0)",
                              "No group (1)"],
                    "current": "genes (1)", "empty_on": False}
    text = out.read_text()
    assert "loose" in text and "te1" not in text and "g1" not in text

    def all_(dlg):
        dlg.group_box.setCurrentIndex(0)
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(gn.BookmarkExportDialog, "exec", all_)
    panel._export_bookmarks()
    assert all(n in out.read_text() for n in ("te1", "g1", "loose"))
    out.write_text("")
    monkeypatch.setattr(gn.BookmarkExportDialog, "exec",
                        lambda dlg: QDialog.DialogCode.Rejected)
    panel._export_bookmarks()
    assert out.read_text() == ""            # cancelled: nothing saved
    panel._export_bookmarks(str(out), group="TE")     # from code: no window
    assert "te1" in out.read_text() and "g1" not in out.read_text()


def test_manage_bookmarks_window(qapp, genome, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from editbrowser.widgets import bookmark_manager as bmm
    from editbrowser.widgets import dialogs

    _session, panel = _browser(qapp, genome)
    panel._bookmarks = [Bookmark(name="te1", chrom="chr1", start=1, end=9, group="TE"),
                        Bookmark(name="te2", chrom="chr1", start=20, end=30, group="TE"),
                        Bookmark(name="loose", chrom="chr1", start=40, end=50)]
    panel._bm_groups = ["TE"]
    panel._nav_bookmarks_changed()
    w = bmm.BookmarkManager(panel)
    w.show()
    qapp.processEvents()
    texts = [w.groups.item(i).text() for i in range(w.groups.count())]
    assert texts == ["All bookmarks (3)", "TE (2)", "No group (1)"]
    assert w.marks.count() == 3 and not w.rename_btn.isEnabled()
    # a new group, then two bookmarks moved into it
    monkeypatch.setattr(dialogs, "ask_text", lambda *a, **k: ("Genes", True))
    w.new_group()
    assert "Genes" in panel._bm_groups and w.current_group() == "Genes"
    assert w.marks.count() == 0
    w.groups.setCurrentRow(1)                     # TE
    assert w.current_group() == "TE" and w.marks.count() == 2
    w.marks.selectAll()
    w.move_selected("Genes")
    assert [b.group for b in panel._bookmarks] == ["Genes", "Genes", ""]
    assert panel._rail.bm_groups == ["TE", "Genes"]       # the tab follows
    # rename, delete a group, delete bookmarks
    monkeypatch.setattr(dialogs, "ask_text", lambda *a, **k: ("My genes", True))
    w.refresh("Genes")
    w.rename_group()
    assert w.current_group() == "My genes"
    assert {b.group for b in panel._bookmarks} == {"My genes", ""}
    w.refresh("TE")
    w.delete_group()                              # empty: no question
    assert "TE" not in panel._bm_groups and w.current_group() is None
    monkeypatch.setattr(QMessageBox, "question",
                        lambda *a, **k: QMessageBox.StandardButton.Yes)
    w.refresh("My genes")
    w.marks.selectAll()
    w.delete_selected()
    assert [b.name for b in panel._bookmarks] == ["loose"]
    w.close()
    # the menus open the window; New / Rename / Delete group are no longer there
    r = panel._rail
    r._fill_bm_group_menu()
    names = [a.text() for a in r._bm_group_menu.actions()]
    assert "Manage bookmarks…" in names and "New group…" not in names
    # the Manage button does not make the side panel wider than before
    assert r._pages["bookmarks"]["body"].minimumSizeHint().width() <= max(
        pg["body"].minimumSizeHint().width() for k, pg in r._pages.items()
        if k != "bookmarks")
    opened = []
    monkeypatch.setattr(bmm, "manage_bookmarks", lambda p: opened.append(p))
    r.manage_btn.click()
    assert opened == [panel]


def test_same_name_and_place_is_kept_once(qapp, genome, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: None)
    session, panel = _browser(qapp, genome)
    same = dict(name="bgh01384", chrom="chr1", start=3000, end=3001)
    assert gn.dedupe_bookmarks([Bookmark(**same, color="#111111", note="first"),
                                Bookmark(**same, color="#222222"),
                                Bookmark(**same, group="G")]) == [
        Bookmark(**same, color="#111111", note="first"), Bookmark(**same, group="G")]
    # a session with five repeats opens with one (the first, its colour kept)
    data = gt.load_session_data(session)
    data["bookmarks"] = [Bookmark(**same, color=c).to_json() for c in gn.BOOKMARK_COLORS]
    panel._nav_load_session(data)
    assert len(panel._bookmarks) == 1 and panel._bookmarks[0].color == gn.BOOKMARK_COLORS[0]
    # B on the same place: no second one, the one there is gets picked
    monkeypatch.setattr(gn.BookmarkDialog, "exec", lambda self: 1)
    monkeypatch.setattr(gn.BookmarkDialog, "result_bookmark",
                        lambda self: Bookmark(**same, color="#333333"))
    panel.canvas.show_range(2000, 4000)
    panel._add_bookmark()
    assert len(panel._bookmarks) == 1
    assert panel._rail.selected_bookmarks() == [0]
    # a BED file with the line twice adds it once; moving makes no repeat either
    bed = tmp_path / "dups.bed"
    bed.write_text("chr1\t3000\t3001\tbgh01384\nchr1\t3000\t3001\tbgh01384\n")
    panel._import_bookmarks(str(bed))
    assert [b.group for b in panel._bookmarks] == ["", "dups"]
    panel._move_bookmarks([1], "")
    assert len(panel._bookmarks) == 1


def test_import_window_always_offers_a_new_group(qapp):
    assert gn.free_group_name("TE", ["genes"]) == "TE"
    assert gn.free_group_name("TE", ["TE", "TE 2"]) == "TE 3"
    dlg = gn.BookmarkImportDialog(None, "TE.bed", 3, ["TE", "genes"])
    assert dlg.group_box.currentText() == "New group"
    assert not dlg.name.isHidden() or not dlg.isVisible()
    assert dlg.name.text() == "TE 2" and dlg.group() == "TE 2"
    dlg.group_box.setCurrentIndex(dlg.group_box.findData("TE"))
    assert dlg.group() == "TE"                  # an old group can still be picked


def test_bookmark_dialog_has_a_group(qapp):
    bm = Bookmark(name="a", chrom="chr1", start=1, end=9, group="TE")
    dlg = gn.BookmarkDialog(bm, None, "Edit bookmark", groups=["TE", "genes"])
    assert [dlg.group_box.itemText(i) for i in range(dlg.group_box.count())] == [
        "No group", "TE", "genes", "New group…"]
    assert dlg.group_box.currentText() == "TE"
    dlg.group_box.setCurrentIndex(2)
    dlg._parsed = ("chr1", 1, 9)
    assert dlg.result_bookmark().group == "genes"
    dlg.group_box.setCurrentIndex(0)
    assert dlg.result_bookmark().group == ""
    plain = gn.BookmarkDialog(bm, None, "Edit bookmark")
    assert plain.group_box is None and plain.result_bookmark().group == "TE"


def test_manage_window_shows_where_a_drag_drops(qapp, genome):
    from editbrowser.widgets import bookmark_manager as bmm

    _session, panel = _browser(qapp, genome)
    panel._bookmarks = [Bookmark(name="te1", chrom="chr1", start=1, end=9, group="TE"),
                        Bookmark(name="g1", chrom="chr1", start=20, end=30, group="genes")]
    panel._bm_groups = ["TE", "genes"]
    panel._nav_bookmarks_changed()
    w = bmm.BookmarkManager(panel)
    w.show()
    w.groups.setCurrentRow(1)                     # TE
    w.marks.item(0).setSelected(True)
    qapp.processEvents()
    g = w.groups

    def at(row):
        return g.visualItemRect(g.item(row)).center()

    assert g.target_at(at(0)) is None             # All bookmarks: cannot take it
    assert g.target_at(at(1)) is None             # its own group
    assert g.target_at(at(2)) == "genes"
    from PySide6.QtCore import QPoint

    assert g.target_at(QPoint(5, g.viewport().height() - 3)) is None   # empty space
    g._frame(2)
    g.viewport().grab()                           # the blue frame draws
    assert g.drop_row == 2
    g._frame(-1)
    card = bmm.drag_card(w.marks, "2 bookmarks")
    assert not card.isNull() and card.width() > 40
    w.close()
