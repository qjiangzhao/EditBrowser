"""The Team page of the rail (team_panel.py): people and their progress, no ⋯ menu,
no block list; what waits for you as rows that open with a click."""

from pathlib import Path

from genome_vcs import team_files as tf
from tests.test_team_curation_v3 import _two


def test_bar_pieces_and_the_piece_under_the_mouse(qapp):
    from editbrowser.widgets import team_panel as tp

    bar = tp.ProgressBar(10)
    bar.resize(200, 10)
    bar.set_pieces([(0.25, "#3d7be0", False, "a"), (0.0, "#3d7be0", True, "none"),
                    (0.001, "#1e9e5a", True, "b")], "rest")
    assert [(round(x), round(w), tip) for x, w, tip in bar.spans()] == \
        [(0, 50, "a"), (50, 2, "b")]              # nothing for 0; never thinner than 2 px
    assert bar.tip_at(10) == "a" and bar.tip_at(51) == "b" and bar.tip_at(120) == "rest"
    bar.set_pieces([(0.8, "#3d7be0", False, "a"), (0.8, "#1e9e5a", False, "b")])
    assert sum(w for _x, w, _t in bar.spans()) == 200       # never past the end
    assert not bar.grab().isNull()
    assert tp.pct(1, 3) == 33 and tp.pct(5, 0) == 0 and tp.pct(9, 3) == 100


def test_the_team_page_is_about_people(qapp, tmp_path, monkeypatch):
    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_ui

    assert team_ui.TeamPanel is tp.TeamPanel
    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    bt = b.track()
    p = b.team_panel
    b.refresh()
    # no ⋯ menu, no block list or block buttons, no branch / shared lines
    assert p.more.isHidden() and p.more.width() == 0
    for gone in ("blocks_text", "go_block", "next_gene", "branch", "where", "gene_line",
                 "activity", "comments"):
        assert not hasattr(p, gone), gone
    assert p.buttons["take"].isHidden() and not p.buttons["sync"].isHidden()
    assert p.buttons["sync"].objectName() == "railButton"          # grey, not blue
    assert p.me.full_text() == "Bob" and p.role.full_text() == "Manager"
    assert not p.add_name.isHidden() and not p.settings_btn.isHidden()
    a.refresh()
    assert a.team_panel.add_name.isHidden()                # Alice is no manager

    # Alice takes a block and approves a gene; Bob sees her numbers after his Sync
    # (genes and numbers move only with Sync, qian 2026-11-24)
    a.team.take_block()
    a.go_to_transcript("t1")
    a.toggle_approve()
    assert a.team.sync()
    a.team._heartbeat(force=True)
    assert b.team.sync()
    b.team.claims(b.team.repo(bt), fresh=True)
    b.refresh()
    m = p.model
    rows = {r["name"]: r for r in m["people"]}
    assert m["total"] == 3 and m["done"] == 1 and m["confirmed"] == 0
    assert rows["Alice"]["genes"] == 1 and rows["Alice"]["own"] == 1
    assert rows["Alice"]["base"] == 1 and rows["Bob"]["base"] == 3   # no block: of all genes
    assert rows["Bob"]["live"] and rows["Bob"]["line"].endswith("you")
    assert p.percent.text() == "33%"
    assert p.total.full_text() == "1 of 3 genes approved"
    assert p.total2.full_text() == "0 confirmed; 1 waiting"
    # members: photo, name and role; no bars and no numbers (qian 2026-11-23)
    assert not hasattr(p, "person_rows") and not hasattr(tp, "PersonBar")
    assert [(r.name, r.role.text()) for r in p.member_rows] == [("Bob", "Manager"),
                                                               ("Alice", "Curator")]
    assert p.members_head.text() == "Members (2)" and not p.members_head.isHidden()
    assert not p.member_rows[1].findChildren(tp.ProgressBar)
    assert "1 block taken" in p.member_rows[1].tip()[1]
    # where the shared database is: file name and folder; a click shows it
    assert not p.shared_box.isHidden() and p.shared_path() == str(shared)
    assert p.shared_name.full_text() == Path(str(shared)).name
    assert p.shared_dir.full_text() == tp.short_path(str(Path(str(shared)).parent))
    assert tp.short_path(str(Path.home() / "Dropbox" / "team")) == str(Path("~/Dropbox/team"))
    shown = []
    monkeypatch.setattr("editbrowser.ui.platform.reveal_in_file_manager", shown.append)
    p.reveal_shared()
    assert shown == [Path(str(shared))]
    assert any("Alice: 1 gene approved, waiting for a manager" == t
               for _s, _c, _pale, t in p.team_bar.pieces)
    pale = [x for x in p.team_bar.pieces if x[3].startswith("Alice") and x[0] > 0]
    assert len(pale) == 1 and pale[0][2] is True and abs(pale[0][0] - 1 / 3) < 1e-9
    assert not p.grab().isNull()
    # unchanged numbers: nothing is built again
    model, first = p.model, p.member_rows[0]
    b.refresh()
    assert p.model is model and p.member_rows[0] is first

    # Bob gets her work: "1 to confirm" under Alice's name (qian 2026-11-24, no
    # separate row); a click on it opens Approval for her genes
    assert b.team.sync()
    b.refresh()
    assert not any("to confirm" in x for x in p.waiting_lines())
    row = next(r for r in p.member_rows if r.name == "Alice")
    assert row.news_text() == "1 to confirm", row.news_text()
    opened = []
    monkeypatch.setattr(team_ui.TeamMenu, "approval_dialog",
                        lambda self, who="": opened.append(who))
    row.news_clicked(row.mapToGlobal(row.news.geometry().center()))
    assert opened == ["Alice"]
    # he confirms it: full colour for Alice, nothing waits
    b.team.review_genes(["g1"], "confirmed")
    a.team.sync()
    a.team._heartbeat(force=True)
    b.refresh()
    assert p.model["confirmed"] == 1
    assert p.total2.full_text() == "1 confirmed; 0 waiting"
    assert not any("to confirm" in x for x in p.waiting_lines())
    assert next(r for r in p.member_rows if r.name == "Alice").news is None

    # a comment for Bob: no row in the panel and no count on the Team tab (qian
    # 2026-11-24: comments show only on the gene's card)
    tf.TeamFolder(shared).add_comment("Alice", "Is exon 1 real?", to="Bob")
    b.team._threads_key = None
    b.refresh()
    assert not any("comment" in x for x in p.waiting_lines()), p.waiting_lines()
    b.team._update_badge()
    tabs = bob._rail.side_tabs
    assert tabs.names[bob._rail.page_keys().index("team")] == "Team"


def test_team_settings_window_and_menu(qapp, tmp_path, monkeypatch):
    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    d = tp.TeamSettingsDialog(b.team)
    # no "Merging and evidence", no "Earlier work" (qian 2026-11-23); your local
    # annotation and database under the shared one (qian 2026-11-24)
    # the database row only tells (it moves with the annotation): no button
    assert list(d.buttons) == ["relink", "change_local", "curator_names",
                               "set_block_size", "switch_member", "history"]
    assert d.values["change_local"].startswith(b.track().path.name)
    assert d.values["local_db"].startswith(b.track().path.name + "_history_db.sqlite")
    assert d.values["switch_member"] == "Bob, Manager\nBranch curator/Bob"
    assert d.buttons["switch_member"].text() == "Switch…"
    assert all(x.objectName() == "helpButton" for x in d.buttons.values())
    assert d.close_btn.objectName() == "helpButton"
    assert d.values["path"] == str(shared) and d.values["relink"].startswith(shared.name)
    assert d.values["curator_names"].startswith("2 members, 1 manager")
    keys = {k: s for k, _t, s in team_ui.TeamMenu.COMMANDS}
    assert keys["merging"] == "team_settings" and keys["bring"] == "bring_own_dialog"
    assert d.buttons["set_block_size"].isEnabled()                 # Bob is the manager
    assert not tp.TeamSettingsDialog(a.team).buttons["set_block_size"].isEnabled()
    # a button runs its command with the window still open, then shows the new values
    ran = []
    monkeypatch.setattr(team_ui.TeamMenu, "curator_names",
                        lambda self: (ran.append(d.isHidden()),
                                      tf.TeamFolder(shared).add_member("Carol", by="Bob")))
    d.show()
    d.buttons["curator_names"].click()
    assert ran == [False] and not d.isHidden() and d.result() == 0
    assert d.values["curator_names"].startswith("3 members, 1 manager")
    d.close()
    # the Team menu's "Team settings…" is this window
    shown = []
    monkeypatch.setattr(tp.TeamSettingsDialog, "exec", lambda self: shown.append(self))
    slot = {k: s for k, _t, s in team_ui.TeamMenu.COMMANDS}["settings"]
    getattr(b.team, slot)()
    assert len(shown) == 1


def test_add_a_user_with_a_role(qapp, tmp_path, monkeypatch):
    """+ Add a member…: a name and Curator / Manager; a name in the team cannot be added."""
    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b = bob.genes
    b.refresh()
    assert b.team_panel.add_name.text() == "+ Add a member…"
    assert ("add_name", "Add a member…", "add_name") in team_ui.TeamMenu.COMMANDS
    d = tp.AddUserDialog(bob, ["Bob", "Alice"])
    assert [d.role.itemText(i) for i in range(d.role.count())] == ["Curator", "Manager"]
    assert not d.add.isEnabled()                         # no name yet
    d.name.setText("alice")
    assert not d.add.isEnabled() and "in the team already" in d.hint.text()
    assert not any("They pick this name" in x.text() for x in d.findChildren(tp.QLabel))
    d.name.setText("Carol")
    d.role.setCurrentIndex(1)
    assert d.add.isEnabled() and "final confirmation" in d.hint.text()
    assert d.values() == ("Carol", tf.MANAGER)
    assert d.add.objectName() == "helpButton" and d.role.objectName() == "railCombo"
    # the panel's button and the Team menu both add the user with that role
    monkeypatch.setattr(tp, "ask_user", lambda *a, **k: ("Carol", tf.MANAGER))
    assert b.team.add_name() == "Carol"
    folder = tf.TeamFolder(shared)
    assert folder.role("Carol") == tf.MANAGER
    monkeypatch.setattr(tp, "ask_user", lambda *a, **k: ("Dan", tf.CURATOR))
    b.team_panel.add_name.click()
    assert folder.role("Dan") == tf.CURATOR
    assert "Dan" in [r["name"] for r in b.team_panel.model["people"]]
    monkeypatch.setattr(tp, "ask_user", lambda *a, **k: ("", ""))
    assert b.team.add_name() == ""
    assert alice.genes.team.add_name() == ""             # Alice is no manager


def test_approval_window_in_the_comment_window_style(qapp, tmp_path, monkeypatch):
    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    d = team_ui.ReviewDialog(b.team, b.track(), b.team.repo())
    assert d._subtitle() == "Confirm what the curators checked, or return a gene with a note."
    assert d.view.objectName() == "railCombo" and d.who.objectName() == "railCombo"
    for btn in (d.go, d.confirm, d.confirm_all, d.ret, d.back):
        assert btn.objectName() == "helpButton" and not btn.isHidden()
    assert not d.table.showGrid() and not hasattr(d, "note")
    hers = team_ui.ReviewDialog(a.team, a.track(), a.team.repo())
    assert "A manager (Bob) confirms" in hers._subtitle()
    assert not hers.go.isHidden() and hers.confirm.isHidden() and hers.ret.isHidden()


def test_report_and_the_block_size_lock(qapp, tmp_path, monkeypatch):
    """Report: genes, confirmed, transcripts and length per person and for the team,
    each with its share; a new block size leaves the taken blocks as they are."""
    from editbrowser.widgets import team_panel as tp

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    d = tp.TeamSettingsDialog(b.team)
    assert d.buttons["set_block_size"].isEnabled()             # nothing taken yet
    a.team.take_block()
    b.team.claims(b.team.repo(), fresh=True)
    d = tp.TeamSettingsDialog(b.team)
    assert d.buttons["set_block_size"].isEnabled()             # also with a block taken
    assert "1 taken. A new size changes only the free blocks" in d.values["set_block_size"]

    a.go_to_transcript("t1")
    a.toggle_approve()
    assert a.team.sync() and b.team.sync()
    b.team.review_genes(["g1"], "confirmed")
    b.refresh()
    m = tp.report_model(b.team, b.team.repo(), b.track())
    assert (m["genes_all"], m["transcripts_all"]) == (3, 3)
    assert m["bp_all"] == 301 + 401 + 601 and m["genome_bp"] == 4000
    rows = {r["name"]: r for r in m["people"]}
    assert rows["Alice"] == {"name": "Alice", "role": "curator", "genes": 1, "confirmed": 1,
                             "transcripts": 1, "bp": 301}
    assert rows["Bob"]["genes"] == 0 and rows["Bob"]["role"] == tf.MANAGER
    assert m["team"]["genes"] == 1 and m["team"]["bp"] == 301
    dlg = tp.ReportDialog(bob, m)
    # the team and the totals on rows of their own (qian 2026-11-25)
    from editbrowser.widgets import team_live as tl

    assert dlg.rows[-2][0] == "Team" and dlg.rows[-2][1] == "1  (33%)"
    assert dlg.rows[-2][3] == "1  (33%)"                       # Confirmed after transcripts
    assert dlg.rows[-2][5] == "7.5%"                           # 301 of 4,000 bp
    assert dlg.rows[-1][:3] == ["Total", "3", "3"] and dlg.rows[-1][5] == tl.mb(4000)
    days, series = dlg.charts.series()
    assert len(days) == 1 and series["Team"] == [1] and series["Alice"] == [1]
    dlg.resize(1000, 700)
    dlg.charts.grab()                                          # the plots paint
    assert dlg.table.horizontalHeaderItem(1).toolTip().startswith("Genes whose every")
    assert dlg.table_text().splitlines()[0].startswith("Person\tGenes approved")
    assert tp._share(1, 3000) == "<0.1%" and tp._share(0, 5) == "0%" and tp._share(1, 0) == ""
    assert b.team_panel.report_link.text() == "Report"
    # without the team: a plain table; with it, a person's row opens their progress
    assert not hasattr(dlg, "show_person") and dlg.person_at(0) is None


def test_a_block_holds_at_least_200_genes(qapp, tmp_path, monkeypatch):
    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    asked = []
    monkeypatch.setattr(team_ui.QInputDialog, "getInt",
                        lambda *a, **k: (asked.append(a[3:6]), (250, True))[1])
    assert bob.genes.team._ask_block_size(1) == 250
    assert asked == [(200, 200, 100000)]            # starts at and never under 200
    assert team_ui.TeamMenu.MIN_BLOCK_GENES == 200


def test_a_click_on_a_person_shows_their_progress(qapp, tmp_path, monkeypatch):
    """No jump to their region: a window with their numbers, blocks and last actions;
    a double-click on one of their blocks goes to it."""
    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    a.team.take_block()
    arepo = a.team.repo()
    [mine] = a.team.my_blocks(arepo)
    [gid] = a.team.blocks(arepo).get(mine).genes           # blocks of one gene
    a.go_to_transcript("t" + gid[1:])
    a.toggle_approve()
    assert a.team.sync() and b.team.sync()
    a.team._heartbeat(force=True)
    b.team.claims(b.team.repo(), fresh=True)
    b.refresh()
    went, opened = [], []
    monkeypatch.setattr(team_ui.TeamMenu, "go_to_person", lambda self, n: went.append(n))
    monkeypatch.setattr(tp.PersonDialog, "exec", lambda self: opened.append(self))
    # a click on a member of the Team page opens their details
    next(r for r in b.team_panel.member_rows if r.name == "Alice").on_click(None)
    assert went == [] and len(opened) == 1 and opened[0].model["own"] == 1
    opened.clear()
    reports = []
    monkeypatch.setattr(tp.ReportDialog, "exec", lambda self: reports.append(self))
    tp.open_report(b.team)                                  # the panel's Report link
    [rep] = reports
    names = [r["name"] for r in rep.model["people"]]
    # no "Show their progress" button: a double-click on a member (qian 2026-11-25)
    assert not hasattr(rep, "show_person")
    rep.table.cellDoubleClicked.emit(names.index("Alice"), 0)
    assert went == [] and len(opened) == 1
    rep.open_row(rep.table.rowCount() - 1)
    assert len(opened) == 1
    d = opened[0]
    m = d.model
    assert (m["genes"], m["confirmed"], m["waiting"], m["transcripts"]) == (1, 0, 1, 1)
    assert m["own"] == 1 and m["left"] == 0 and m["bp"] > 0
    [blk] = m["blocks"]
    assert (blk["genes"], blk["approved"], blk["confirmed"]) == (1, 1, 0)
    assert d.tiles["approved"] == "1" and d.tiles["waiting"] == "1"
    assert d.table.rowCount() == 1 and d.table.item(0, 2).text() == "1 of 1  (100%)"
    assert any("took block" in text for text, _ago in m["events"]), m["events"]
    # no Go to block button (qian 2026-11-25): a double-click on the block goes
    assert not hasattr(d, "go")
    blocks = []
    monkeypatch.setattr(team_ui.TeamMenu, "_go_to_block", lambda self, x: blocks.append(x))
    d.table.selectRow(0)
    d._go()
    assert [x.number for x in blocks] == [blk["number"]]
    # someone with no block: no table, no Go to
    rep.table.cellDoubleClicked.emit(names.index("Bob"), 0)
    d2 = opened[1]
    assert d2.table.isHidden() and d2.tiles["problem"] == "–"


def test_history_window_in_the_comment_style(qapp, tmp_path, monkeypatch):
    """qian 2026-11-23: title + grey line, table without grid and with dates one can
    read, a light selection, small grey buttons."""
    import datetime as dt

    from editbrowser.widgets import team_ui

    now = dt.datetime.now(dt.timezone.utc)
    assert team_ui._when(now.isoformat()).startswith("Today ")
    y = (dt.datetime.now().astimezone() - dt.timedelta(days=1)).isoformat()
    assert team_ui._when(y).startswith("Yesterday ")
    assert team_ui._when("2020-03-05T10:20:00+00:00").count("2020") == 1
    assert team_ui._when("nonsense") == "nonsense"

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    d = team_ui.HistoryDialog(bob.genes.team, bob.genes.team.repo())
    assert d.rows and d.table.rowCount() == len(d.rows)
    assert d.table.columnCount() == 5 and not d.table.showGrid()    # + Shared, ID
    assert d.table.item(0, 0).text().startswith("Today ")
    assert "rgba(61,123,224,0.18)" in d.table.styleSheet()
    for b in (d.restore, d.export, d.close_btn):
        assert b.objectName() == "helpButton"
    # qian 2026-11-25: no Undo this save point; one clear Restore button
    assert not hasattr(d, "revert")
    assert d.restore.text() == "Restore…"
    assert d.rows[0].short in d.details.toPlainText()
    assert "T" not in d.details.toPlainText().split("\n")[1].split(", ")[1]


def test_a_new_block_size_keeps_the_taken_blocks(tmp_path):
    """qian 2026-11-23: the size can change with blocks taken; those keep their genes
    and number, the free genes between them are cut again and get new numbers."""
    folder = tf.TeamFolder(tmp_path / "ann_team_history_db.sqlite")
    folder.add_member("Bob", tf.MANAGER, by="Bob")
    folder.add_member("Alice", tf.CURATOR, by="Bob")
    places = {f"g{i:03d}": ("c", 100 * i, 100 * i + 50, "+") for i in range(1, 101)}
    folder.set_value("block_genes", 10)
    before = tf.Blocks(places, *folder.block_setup())
    assert len(before) == 10 and not before.layout
    assert folder.take("Alice", 3) and folder.take("Bob", 7)
    kept, free = folder.resize_free_blocks(places, 25)
    after = tf.Blocks(places, *folder.block_setup())
    assert (kept, free) == (2, 3) and after.layout and folder.block_size() == 25
    # in genome order: 20 free genes, block 3, 30 free (25 + 5 joined), block 7, 30 free
    assert [(b.number, len(b.genes)) for b in after.blocks] == [
        (11, 20), (3, 10), (12, 30), (7, 10), (13, 30)]
    for k in (3, 7):
        assert after.get(k).genes == before.get(k).genes
    assert sorted(g for b in after.blocks for g in b.genes) == sorted(places)
    assert after.get(1) is None and after.of("g001") == 11
    assert set(folder.claims()) == {3, 7}
    assert after.next_free("Alice", folder.claims()) in (11, 12, 13)
    assert set(after.order_for("Alice")) == {3, 7, 11, 12, 13}
    # again, later: numbers are never used twice
    assert folder.take("Alice", 12)
    folder.resize_free_blocks(places, 10)
    again = tf.Blocks(places, *folder.block_setup())
    assert [(b.number, len(b.genes)) for b in again.blocks] == [
        (14, 10), (15, 10), (3, 10), (12, 30), (7, 10), (16, 10), (17, 10), (18, 10)]
    # nothing taken: a plain new size, numbered from 1
    for name, k in (("Alice", 3), ("Alice", 12), ("Bob", 7)):
        folder.give_back(name, k)
    assert folder.resize_free_blocks(places, 50) == (0, 2)
    plain = tf.Blocks(places, *folder.block_setup())
    assert [b.number for b in plain.blocks] == [1, 2] and not plain.layout
    # a layout that does not fit the genes is not used
    assert not tf.Blocks(places, 50, [[5, 0, 10]]).layout


def test_remove_a_member_asks_and_can_be_undone(qapp, tmp_path, monkeypatch):
    """qian 2026-11-23: Remove warns first, the removed name stays (grey) and Restore
    brings it back; their work is kept; only a manager touches the members."""
    import pytest

    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    folder = tf.TeamFolder(shared)
    a.team.take_block()
    a.go_to_transcript("t1")
    a.toggle_approve()
    assert a.team.sync() and b.team.sync()
    [held] = [k for k, c in folder.claims().items() if c["name"] == "Alice"]
    log = [(c.author, c.message) for c in b.team.repo().log()]

    # a curator: the list, and nothing to press
    hers = team_ui.MembersDialog(a.team, folder, "Alice")
    for btn in (hers.add, hers.role, hers.remove, hers.restore):
        assert btn.isHidden()
    assert "Only managers (Bob)" in hers.note.text()
    for call in (lambda: folder.remove_member("Bob", by="Alice"),
                 lambda: folder.set_role("Alice", tf.MANAGER, by="Alice"),
                 lambda: folder.restore_member("Bob", by="Alice")):
        with pytest.raises(ValueError, match="Only a manager"):
            call()

    d = team_ui.MembersDialog(b.team, folder, "Bob")
    d.table.selectRow(d.names().index("Alice"))
    asked = []
    monkeypatch.setattr(tp, "confirm", lambda *x: (asked.append(x[1:]), False)[1])
    d._remove()                                              # Cancel: nothing happens
    assert len(asked) == 1 and asked[0][0] == "Remove Alice?"
    assert "kept" in asked[0][1] and "Restore" in asked[0][1]
    assert folder.role("Alice") == tf.CURATOR
    monkeypatch.setattr(tp, "confirm", lambda *x: True)
    d._remove()
    assert folder.role("Alice") == "" and d.names() == ["Bob"]
    assert d.removed_names() == ["Alice"] and d.current() == "Alice"
    assert d.table.item(1, 1).text() == "Removed"
    assert not d.restore.isHidden() and d.remove.isHidden() and d.role.isHidden()
    assert "kept" in d.note.text()
    assert held not in folder.claims()                       # her block is free
    # her work is all still there, under her name
    assert [(c.author, c.message) for c in b.team.repo().log()] == log
    assert any(who == "Alice" for who, _m in log)
    assert b.track().doc.find("t1")[1].tag == "Approved"

    import time

    time.sleep(1.1)                                          # stamps are whole seconds
    d._restore()
    assert folder.role("Alice") == tf.CURATOR and d.names() == ["Bob", "Alice"]
    assert d.removed_names() == [] and d.restore.isHidden() and not d.remove.isHidden()
    assert held not in folder.claims()                       # the block stays free
    time.sleep(1.1)
    assert folder.take("Alice", held) and held in folder.claims()
    # the question itself: Cancel and the action, small grey buttons
    q = tp.ConfirmDialog(bob, "Remove Alice?", "text", "Remove Alice")
    assert q.yes.text() == "Remove Alice" and q.yes.objectName() == "helpButton"


def test_switch_member(qapp, tmp_path, monkeypatch):
    """qian 2026-11-23: Team settings > Switch member… picks a member's name; the
    role and the branch follow, and the edits made before stay under the old name."""
    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b = bob.genes
    folder = tf.TeamFolder(shared)
    folder.add_member("Carol", tf.CURATOR, by="Bob")
    repo = b.team.repo()
    assert repo.user == "Bob" and b.team.is_manager(repo)
    # the picker: every member, yourself marked and not to pick
    asked = []
    monkeypatch.setattr(tp, "ask_member", lambda parent, rows, me: (asked.append(rows), "")[1])
    assert b.team.switch_member() is False                   # cancelled: nothing changes
    assert [(r["name"], r["role"], r["me"]) for r in asked[0]] == [
        ("Bob", tf.MANAGER, True), ("Alice", tf.CURATOR, False),
        ("Carol", tf.CURATOR, False)]
    d = tp.SwitchMemberDialog(bob, asked[0], "Bob")
    assert not d.ok.isEnabled() and d.picked() == ""
    d.table.selectRow(0)                                     # yourself: cannot be picked
    assert d.picked() == "" and not d.ok.isEnabled()
    d.table.selectRow(2)
    assert d.picked() == "Carol" and d.ok.text() == "Work as Carol" and d.ok.isEnabled()
    assert d.ok.objectName() == "helpButton"

    # an edit of Bob's, then work as Carol (a curator who never worked yet)
    from tests import test_team as tt

    b.go_to_transcript("t2")
    b.toggle_approve()
    bob_path = b.track().path
    monkeypatch.setattr(tp, "ask_member", lambda *a: "Carol")
    from PySide6.QtWidgets import QMessageBox

    warned = []
    monkeypatch.setattr(team_ui.QMessageBox, "question", lambda *a_, **k: (
        warned.append(a_[2]), QMessageBox.StandardButton.Yes)[1])
    # each member has a folder of their own (qian 2026-11-24): not Bob's, not Alice's
    # the folder window (qian 2026-11-24): its state line refuses, OK stays off
    picked, states = [], []

    def folder_window(_owner, _name, _start, check):
        p = picked.pop(0) if picked else ""
        ok, text = check(p)
        states.append(text)
        return p if ok else ""
    monkeypatch.setattr(team_ui, "ask_member_folder", folder_window)
    picked[:] = [str(bob_path.parent)]
    assert b.team.switch_member() is False and "belongs to Bob" in states[-1]
    picked[:] = [str(alice.genes.track().path.parent)]
    # her folder is known from her join on this computer (qian 2026-11-30)
    assert b.team.switch_member() is False and "belongs to Alice" in states[-1]
    other = tmp_path / "full"
    other.mkdir()
    (other / "notes.txt").write_text("x")
    picked[:] = [str(other)]
    assert b.team.switch_member() is False and "not empty" in states[-1]
    assert b.team.repo().user == "Bob" and b.track().path == bob_path
    warned.clear()
    carol_dir = tmp_path / "carol"
    picked[:] = [str(carol_dir)]                       # missing: never made for you
    assert b.team.switch_member() is False and "does not exist" in states[-1]
    carol_dir.mkdir()
    warned.clear()
    picked[:] = [str(carol_dir)]
    assert b.team.switch_member() is True
    assert states[-1] == "✓ Empty folder"
    tt._wait(qapp, bob, 2)
    # warned twice (qian 2026-11-24): before the picker, then on the name picked
    assert len(warned) == 2 and "another member's name" in warned[0]
    assert "Work as Carol (curator)" in warned[1]
    t = b.track()
    assert t.path.parent == carol_dir
    repo = b.team.repo()
    assert repo.user == "Carol" and repo.head == "curator/Carol"
    assert not b.team.is_manager(repo) and t.doc.curator == "Carol"
    assert "You now work as Carol (curator)" in b.team.last_result
    # Bob's edit stays in Bob's copy, under his name
    from genome_vcs import Repository

    old = Repository.find(bob_path)
    assert old.user == "Bob" and old.log()[0].author == "Bob"
    old.close()
    b.refresh()
    assert b.team_panel.me.full_text() == "Carol" and b.team_panel.role.text() == "Curator"
    d = tp.TeamSettingsDialog(b.team)
    assert not d.buttons["set_block_size"].isEnabled()
    assert "Bob: " in d.values["member_dirs"] and "Carol: " in d.values["member_dirs"]
    # and back to the manager: his folder is remembered, nothing is asked
    assert b.team.switch_member("Bob") is True
    tt._wait(qapp, bob, 2)
    assert b.track().path == bob_path and not picked
    repo = b.team.repo()
    assert repo.user == "Bob" and repo.head == "curator/Bob" and b.team.is_manager(repo)
    assert b.track().doc.find("t2")[1].tag == "Approved"
    assert b.team.switch_member("Nobody") is False and repo.user == "Bob"
    # Carol again: straight into her folder
    assert b.team.switch_member("Carol") is True
    tt._wait(qapp, bob, 2)
    assert b.track().path.parent == carol_dir


def test_the_local_copy_moves_or_another_copy_is_used(qapp, tmp_path, monkeypatch):
    """qian 2026-11-24: Team settings changes your local annotation and database:
    they move together; another copy is used only when it is of this same team."""
    from tests import test_team as tt

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b = bob.genes
    t = b.track()
    old = t.path
    b.go_to_transcript("t2")
    b.toggle_approve()                                  # an edit not saved yet
    # refused: the shared folder, a folder holding the same file name
    assert not b.team.move_local(shared.parent)
    full = tmp_path / "full"
    full.mkdir()
    (full / old.name).write_text("x")
    assert not b.team.move_local(full) and "already holds" in said[-1]
    assert old.is_file() and Path(str(old) + "_history_db.sqlite").is_file()
    new_dir = tmp_path / "moved"
    new_dir.mkdir()
    assert b.team.move_local(new_dir)
    tt._wait(qapp, bob, 2)
    t2 = b.track()
    assert t2.path == new_dir / old.name and not old.exists()
    assert not Path(str(old) + "_history_db.sqlite").exists()
    repo = b.team.repo(t2)
    assert repo.path == new_dir / (old.name + "_history_db.sqlite") and repo.user == "Bob"
    assert repo.remote and t2.doc.find("t2")[1].tag == "Approved"     # nothing lost
    # another copy (qian 2026-11-24): only one in your own name; Alice's copy and a
    # lone GFF are refused, and nothing is made for them
    import shutil

    apath = alice.genes.track().path
    assert not b.team.use_local(apath) and "Alice's copy, not yours" in said[-1]
    lone = tmp_path / "lone" / "lone.gff3"
    lone.parent.mkdir()
    lone.write_text(tt.GFF)
    assert not b.team.use_local(lone) and "no team database" in said[-1]
    assert not Path(str(lone) + "_history_db.sqlite").exists()
    t2 = b.track()
    mine = tmp_path / "bob2"
    mine.mkdir()
    shutil.copy(t2.path, mine / t2.path.name)
    shutil.copy(str(t2.path) + "_history_db.sqlite", str(mine / t2.path.name) + "_history_db.sqlite")
    assert b.team.use_local(mine / t2.path.name)
    tt._wait(qapp, bob, 2)
    assert b.track().path == mine / t2.path.name
    assert b.team.member_dirs(b.team.repo())["Bob"] == str(mine)


def test_member_folder_window_and_the_start_window_folder(qapp, tmp_path):
    """qian 2026-11-24: a new local folder must be empty (or new)."""
    from editbrowser.widgets import team_ui

    full = tmp_path / "full"
    full.mkdir()
    (full / "a.gff3").write_text("x")
    empty = tmp_path / "empty"
    empty.mkdir()
    (empty / ".DS_Store").write_text("")                # hidden files do not count
    d = team_ui.MemberFolderDialog(None, "Keller", str(full),
                                   lambda x: team_ui._new_folder_state(x))
    assert not d.ok.isEnabled() and "not empty" in d.state.text()
    d.box.setText(str(empty))
    assert d.ok.isEnabled() and d.state.text() == "✓ Empty folder"
    assert d.ok.text() == "Work as Keller"
    d.box.setText(str(tmp_path / "new"))
    assert not d.ok.isEnabled() and "does not exist" in d.state.text()
    # the Start window: your own empty folder too
    n = team_ui.NameDialog(None, "Start a team project", "", last="Bob", blocks=True,
                           shared_stem="ann", own_dir=str(full),
                           own_folder=str(full))
    busy = tmp_path / "busy"
    busy.mkdir()
    (busy / "other.txt").write_text("x")
    n.where.setText(str(busy))                         # the shared folder: empty too
    assert "not empty" in n.where_state.text()
    n.where.setText(str(tmp_path / "shared"))
    assert "does not exist" in n.where_state.text()
    (tmp_path / "shared").mkdir()
    n.where.setText("")
    n.where.setText(str(tmp_path / "shared"))
    assert not n.ok.isEnabled() and "not empty" in n.own_state.text()
    n.own_box.setText(str(tmp_path / "shared"))
    assert not n.ok.isEnabled() and "shared folder" in n.own_state.text()
    n.own_box.setText(str(tmp_path / "mine"))
    assert not n.ok.isEnabled() and "does not exist" in n.own_state.text()
    (tmp_path / "mine").mkdir()
    n.own_box.setText("")
    n.own_box.setText(str(tmp_path / "mine"))
    assert n.ok.isEnabled()


def test_start_a_team_in_your_own_empty_folder(qapp, tmp_path, monkeypatch):
    """qian 2026-11-24: starting a team asks for your own empty folder; your copy is
    made there and the file you opened stays as it was."""
    from genome_vcs import Repository
    from editbrowser.widgets import team_ui
    from tests import test_team as tt

    p = tt._panel(qapp, tmp_path / "p", tt.GFF)
    tt._wait(qapp, p, 1)
    p.genes.start_editing(0)
    tt._wait(qapp, p, 2)
    t = p.genes.track()
    first = t.path
    before = first.read_text()
    shared_dir, own = tmp_path / "shared", tmp_path / "mine"
    shared_dir.mkdir()
    monkeypatch.setattr(team_ui, "ask_team_setup",
                        lambda *a, **k: ("Bob", 300, str(shared_dir), str(own)))
    monkeypatch.setattr(team_ui.TeamMenu, "ask_yes", lambda self, *a: True)
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: None)
    p.genes.team.setup()
    tt._wait(qapp, p, 2)
    t2 = p.genes.track()
    assert t2.path == own / "ann.Bob.eb_curated.gff3"           # the member's name in it
    assert Path(str(t2.path) + "_history_db.sqlite").is_file()
    assert first.read_text() == before and not Path(str(first) + "_history_db.sqlite").exists()
    repo = Repository.find(t2.path)
    assert repo is not None and repo.user == "Bob" and repo.remote
    repo.close()
    assert p.genes.team.member_dirs(p.genes.team.repo())["Bob"] == str(own)


def test_member_file_names():
    from editbrowser.widgets.team_ui import member_file_name

    assert member_file_name("bgh_dh14_v4.eb_curated.gff3", "Jiangzhao") == \
        "bgh_dh14_v4.Jiangzhao.eb_curated.gff3"
    assert member_file_name("ann.gff3", "Anna") == "ann.Anna.gff3"
    assert member_file_name("ann.Anna.gff3", "Anna") == "ann.Anna.gff3"


def test_another_persons_change_takes_the_approval_away(qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: Alice approved; Bob changes the model: not approved any more,
    "Edited by Bob". Approved again (by anyone): Alice keeps the credit. Alice's own
    changes need a new approval too, without "Edited by"."""
    bob, alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    bt, at = b.track(), a.track()

    def nudge(t, tid):
        def change(tr):
            (s, e), rest = tr.exons[0], tr.exons[1:]
            tr.exons = [(s + 3, e)] + rest
        t.doc._in_transcript("Move start", tid, change)

    a.go_to_transcript("t1")
    a.toggle_approve()
    nudge(at, "t1")              # her own change: approve again, no "Edited by"
    tr = at.doc.find("t1")[1]
    assert tr.tag == "" and "edited_by" not in tr.attrs
    assert tr.attrs.get("approved_by") == "Alice"
    assert a.team.gene_word(at, at.doc.genes["g1"], tr) is None
    a.toggle_approve()
    assert at.doc.find("t1")[1].tag == "Approved"
    assert a.team.sync() and b.team.sync()
    assert bt.doc.find("t1")[1].attrs.get("approved_by") == "Alice"
    assert bt.doc.curator == "Bob"
    nudge(bt, "t1")
    tr = bt.doc.find("t1")[1]
    g = bt.doc.genes["g1"]
    assert tr.tag == "" and tr.attrs.get("edited_by") == "Bob"
    assert b.team.gene_word(bt, g, tr)[0] == "Edited by Bob"
    b.go_to_transcript("t1")
    b.refresh()
    # qian 2026-11-25: Approved by Alice stays on the card, the edit below it
    assert b.panel.state_chip.text() == "Approved  Alice"
    assert b.panel.state_chip2.text() == "Edited by Bob"
    # a tag change is not an edit of the model
    b.toggle_approve()                    # Bob approves it again (and confirms)
    tr = bt.doc.find("t1")[1]
    assert tr.tag == "Approved" and "edited_by" not in tr.attrs
    assert b.team.approved_by(g, tr) == "Alice"
    assert b.panel.state_chip.text() == "Approved  Alice"
    # a click that takes the approval back clears the credit as before
    b.team.set_tag(bt, "t1", "")
    tr = bt.doc.find("t1")[1]
    assert "approved_by" not in tr.attrs and "edited_by" not in tr.attrs


def test_works_from_names_the_computer_account_and_folder(tmp_path):
    from editbrowser.widgets import team_ui

    team = tf.TeamFolder(tmp_path / "ann_team_history_db.sqlite")
    team.add_member("Anna")
    team.seen("Anna", "pc1", "Qian's MacBook Pro", login="qian",
              local=str(tmp_path / "Anna_work"))
    [c] = team.computers("Anna")
    assert c["login"] == "qian" and c["folder"].endswith("Anna_work")
    text = team_ui.works_from(c)
    assert text.startswith("Qian's MacBook Pro, qian, Anna_work, ")
    assert team_ui.works_from({"host": "Mac"}, "") == "Mac"
    assert team_ui.computer_name()


def test_the_new_shared_file_window_says_what_it_is_made_from(qapp):
    from PySide6.QtWidgets import QLabel

    from editbrowser.widgets import team_ui

    d = team_ui.NameDialog(None, "New shared file", "", ask_name=False,
                           shared_stem="bgh", made_from="bgh.Kallex.eb_curated.gff3.gvcs")
    text = " ".join(x.text() for x in d.findChildren(QLabel))
    assert "made from your local database (bgh.Kallex.eb_curated.gff3.gvcs)" in text
    assert "members, roles, blocks, approvals" in text
    d2 = team_ui.NameDialog(None, "Make it a team", "", ask_name=False, shared_stem="bgh")
    assert "local database" not in " ".join(x.text() for x in d2.findChildren(QLabel))


def test_the_curation_menu_lists_curate_and_team_commands(qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMenu

    bob, _alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    m = QMenu()
    bob.genes.team.fill_curation(m)
    top = [a.text() for a in m.actions() if a.text()]
    for want in ("Approve", "Confirm", "Comment on this gene…", "History of this gene…",
                 "Next gene", "History…",
                 "Manager confirm…", "Progress…",
                 "Team settings…"):
        assert want in top, (want, top)
    for gone in ("Bob", "Sync with team", "Preview Sync…", "Undo last Sync",
                 "Two versions…", "What did I change?", "Make a save point…",
                 "Restore points…", "Name this version…", "Progress report…",
                 "Contributions…", "Next unchecked gene in my region"):
        assert gone not in top, (gone, top)
    subs = {a.text(): [x.text() for x in a.menu().actions() if x.text()]
            for a in m.actions() if a.menu() is not None}
    # no submenus: Switch member, Export and Join a team in the menu itself
    assert subs == {}
    for want in ("Switch member…", "Export curated annotation…", "Join a team…"):
        assert want in top, (want, top)
    for gone in ("Take next block", "Switch branch…", "Share my work only",
                 "Get one teammate's work…", "Bring in my earlier work…",
                 "Merging and evidence…", "Make it a team…", "Change shared database…"):
        assert gone not in top, (gone, top)


def test_the_team_menu_is_the_twin_of_the_team_tab(qapp, tmp_path, monkeypatch):
    """qian 2026-12-13 (plan "Menus and side panel"): Team is a menu of its own, Sync
    first, then the team's windows, you and your files, settings and the export."""
    from PySide6.QtWidgets import QMenu

    bob, _alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    m = QMenu()
    bob.genes.team.fill_team_menu(m)
    top = [a.text() for a in m.actions() if a.text()]
    assert top[:2] == ["Sync with team", "Undo last Sync"]
    for want in ("History…", "Curation report…", "Progress…", "Manager confirm…",
                 "Members…", "Switch member…", "My photo…", "Team settings…",
                 "Export curated annotation…", "Join a team…"):
        assert want in top, (want, top)
    assert any(x.startswith("Show my local folder in ") for x in top)
    assert any(x.startswith("Show the shared file in ") for x in top)
    assert m.actions()[0].isEnabled()
    # the gene's own commands stay in Curate
    assert not {"Approve", "Comment on this gene…", "Next gene"} & set(top)


def test_a_long_name_on_the_card_is_shortened_in_the_middle(qapp):
    """qian 2026-11-25: one line; a long name loses its middle, never wraps."""
    from PySide6.QtWidgets import QWidget

    from editbrowser.widgets import rail_style as rs
    from editbrowser.widgets.team_more import _named_chip

    card = QWidget()
    card.resize(220, 60)
    chip = rs.chip(card)
    assert _named_chip(chip, "Approved", "Anna", "  ") == "Approved  Anna"
    long = "Jiangzhao Qian-Panstruga-Longname"
    text = _named_chip(chip, "Approved", long, "  ")
    assert text.startswith("Approved  Jia") and "…" in text and text.endswith("me")
    assert "\n" not in text and chip.toolTip() == f"Approved {long}"


def test_team_settings_has_history_and_team_restore_points(qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: history and going back to a point from Team settings."""
    from editbrowser.widgets import team_panel as tp

    bob, _alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    assert bob.genes.team.sync(quiet=True)
    d = tp.TeamSettingsDialog(bob.genes.team)
    assert "history" in d.buttons and "restore_points_dialog" not in d.buttons
    assert "team restore point" in d.values["history"]
    assert d.buttons["history"].text() == "Open…" and d.buttons["history"].isEnabled()
    assert "save point" in d.values["history"]
    opened = []
    monkeypatch.setattr(type(bob.genes.team), "history", lambda self: opened.append(1))
    d._pick("history")
    assert opened == [1]


def test_history_shows_team_points_and_syncs_that_brought_work(qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: one History window with the team's restore points, and the
    Syncs that brought in others' changes highlighted."""
    from editbrowser.widgets import team_ui

    bob, alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    a.go_to_transcript("t2")
    a.toggle_approve()
    assert a.team.sync(quiet=True) and b.team.sync(quiet=True)
    d = team_ui.HistoryDialog(b.team, b.team.repo())
    assert "team restore point" in " ".join(x.text() for x in d.findChildren(team_ui.QLabel))
    texts = [d.table.item(r, 2).text() for r in range(d.table.rowCount())]
    # qian 2026-11-25: highlighted = a Sync that brought new work to the team (Alice
    # shared one gene); Bob's Sync only took from the team: not highlighted
    synced = [r for r in range(d.table.rowCount())
              if texts[r] == "⬆ Alice's Sync shared 1 gene (1 modification) with the team"]
    assert synced, texts
    assert d.table.item(synced[0], 2).background().color().alpha() > 0
    assert not any(t.startswith("⬆ Bob") for t in texts), texts
    # every push is a team restore point, on the same row (qian 2026-11-25)
    assert d.rows[synced[0]].id in d.point_of
    assert d.table.item(synced[0], 2).font().bold()
    assert len(texts) == len(set(id(x) for x in d.rows))
    # Bob's Sync took only: no point of his
    assert not [p for p in b.team.restore_points(b.team.repo()) if p["by"] == "Bob"]
    # qian 2026-11-25: two kinds of going back. Synced points: the whole team, for
    # a manager; save points not synced yet: your copy alone
    d.table.selectRow(synced[0])
    assert d.table.item(synced[0], 3).text() == "Synced"
    d.table.selectRow(synced[0])
    assert d.restore.isEnabled() and "whole team" in d.restore.toolTip()
    # a save point made after the Sync: your copy only
    bt = b.track()
    b.go_to_transcript("t3")
    b.toggle_approve()
    b.save_all()
    repo = b.team.repo()
    assert repo.commit("local work", "Bob")
    d = team_ui.HistoryDialog(b.team, repo)
    assert d.table.item(0, 3).text() == "Not synced"
    d.table.selectRow(0)
    # one button (qian 2026-11-25): the selected row decides what it restores
    assert d.restore.text() == "Restore…" and d.restore.isEnabled()
    assert "your copy only" in d.restore.toolTip()
    asked = []
    monkeypatch.setattr(type(b.team), "ask_yes", lambda self, t, x: asked.append(x))
    d._restore_any()
    assert "Only your copy changes" in asked[0]
    # a curator cannot restore a synced point: the click says why (qian 2026-11-26)
    da = team_ui.HistoryDialog(a.team, a.team.repo())
    row = next(r for r, x in enumerate(da.rows) if da.is_synced(x))
    da.table.selectRow(row)
    assert da.restore.isEnabled() and "only a manager" in da.restore.toolTip()
    told = []
    monkeypatch.setattr(a.team, "_say", lambda text, warn=False: told.append(text))
    monkeypatch.setattr(a.team, "restore_point", lambda *x: told.append("restored"))
    da._restore_any()
    assert len(told) == 1 and "only a manager can restore it" in told[0], told
    assert bt is not None


def test_every_sync_that_shares_work_is_a_team_restore_point(qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: each push of every member is a team restore point (no 30
    minute wait); a Sync that only takes from the team makes none after the first of
    the day."""
    bob, alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    for tid in ("t2", "t3"):
        a.go_to_transcript(tid)
        a.toggle_approve()
        assert a.team.sync(quiet=True)
    mine = [p for p in a.team.restore_points(a.team.repo()) if p["by"] == "Alice"]
    assert len(mine) == 2, mine
    assert b.team.sync(quiet=True) and b.team.sync(quiet=True)
    folder = b.team.folder(b.team.repo())
    bobs = [p for p in folder.points() if p["by"] == "Bob"]
    assert len(bobs) <= 1 and all(p["kind"] == "daily" for p in bobs)


def test_a_manager_restores_the_team_to_a_synced_save_point(qapp, tmp_path, monkeypatch):
    """A synced save point (not a team restore point) restores the whole team, after
    the strong warning."""
    from PySide6.QtWidgets import QDialog

    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_safety as ts
    from editbrowser.widgets import team_ui

    bob, alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    assert b.team.sync(quiet=True)
    repo = b.team.repo()
    first = repo.head_commit()
    a.go_to_transcript("t2")
    a.toggle_approve()
    assert a.team.sync(quiet=True) and b.team.sync(quiet=True)
    assert b.track().doc.find("t2")[1].tag == "Approved"
    d = team_ui.HistoryDialog(b.team, repo)
    row = next(r for r, x in enumerate(d.rows)
               if not isinstance(x, dict) and x.id == first)
    d.table.selectRow(row)
    # the big warning: Restore stays grey until the box is ticked
    w = tp.DangerDialog(None, "Restore the whole team", "Every member", "text",
                        "I understand", "Restore the whole team")
    assert not w.yes.isEnabled()
    long = tp.DangerDialog(None, "Restore the whole team", "Every member", "word " * 150,
                           "I understand", "Restore the whole team")
    long.show()
    qapp.processEvents()
    assert long.text.height() >= long.text.heightForWidth(long.text.width())
    long.close()
    w.tick.setChecked(True)
    assert w.yes.isEnabled()
    warned = []
    monkeypatch.setattr(tp, "danger", lambda _p, title, head, text, tick, yes:
                        warned.append((title, head, text)) or True)
    monkeypatch.setattr(ts.RestorePreviewDialog, "exec",
                        lambda self: QDialog.DialogCode.Accepted)
    d._restore_any()
    assert warned and warned[0][1] == "This changes the work of every member"
    assert "serious mistake" in warned[0][2]
    assert b.track().doc.find("t2")[1].tag == ""
    assert a.team.sync(quiet=True)
    assert a.track().doc.find("t2")[1].tag == ""


def test_the_progress_window_shows_every_block(qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: the blocks are in the Progress window (no Blocks window): one
    rectangle per block, filled in its curator's colour as it is done, the name
    under it; a click goes to the block. No grey line under the title."""
    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_ui

    bob, alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    a.team.take_block()
    arepo = a.team.repo()
    [mine] = a.team.my_blocks(arepo)
    [gid] = a.team.blocks(arepo).get(mine).genes
    a.go_to_transcript("t" + gid[1:])
    a.toggle_approve()
    assert a.team.sync() and b.team.sync()
    b.refresh()
    assert "blocks_window" not in tp.TeamSettingsDialog(b.team).buttons
    m = tp.blocks_model(b.team, b.team.repo(), b.track())
    rows = {r["number"]: r for r in m["rows"]}
    assert len(rows) == 3 and rows[mine]["curator"] == "Alice"
    assert rows[mine]["approved"] == 1 and rows[mine]["genes"] == 1
    reports = []
    monkeypatch.setattr(tp.ReportDialog, "exec", lambda self: reports.append(self))
    tp.open_report(b.team)
    [rep] = reports
    assert rep.blocks is not None and len(rep.blocks.rows) == 3
    went = []
    monkeypatch.setattr(team_ui.TeamMenu, "_go_to_block", lambda self, blk: went.append(blk))
    rep.go_to_block(rows[mine])
    assert [x.number for x in went] == [mine]
    assert "1 of 1 genes approved" in tp.block_tip(rows[mine])
    rep.resize(980, 760)
    rep.grab()                                       # the blocks paint


def test_export_gff3_writes_the_current_annotation(qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: Curation > Export GFF3 writes your annotation as it is now,
    with no version to choose."""
    from editbrowser.widgets import team_ui

    bob, _alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    b = bob.genes
    b.go_to_transcript("t1")
    b.toggle_approve()                              # an edit not saved yet
    out = tmp_path / "out.gff3"
    asked = []
    monkeypatch.setattr(team_ui.QFileDialog, "getSaveFileName",
                        lambda *a, **k: (asked.append(a), (str(out), ""))[1])
    monkeypatch.setattr(team_ui.QInputDialog, "getItem",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("asked")))
    assert b.team.export_current()
    text = out.read_text()
    assert len(asked) == 1 and "g1" in text and "Approved" in text


def test_a_click_on_the_team_progress_opens_the_progress_window(qapp, tmp_path,
                                                                monkeypatch):
    """qian 2026-11-25: the bar, the percentage and its line open Progress."""
    from PySide6.QtCore import QPoint, QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    from editbrowser.widgets import team_panel as tp

    bob, _alice, _said, _shared = _two(qapp, tmp_path, monkeypatch)
    opened = []
    monkeypatch.setattr(tp, "open_report", lambda team: opened.append(team))
    p = bob.genes.team_panel
    for w in (p.team_bar, p.percent, p.total):
        ev = QMouseEvent(QMouseEvent.Type.MouseButtonPress, QPointF(QPoint(2, 2)),
                         QPointF(QPoint(2, 2)), Qt.MouseButton.LeftButton,
                         Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier)
        w.mousePressEvent(ev)
        assert w.cursor().shape() == Qt.CursorShape.PointingHandCursor
    assert len(opened) == 3


def test_member_row_role_beside_the_name_and_news_on_three_lines(qapp):
    """qian 2026-11-25: the role sits right after the name; the line under them wraps
    to at most three lines and is never cut in the middle with "…"."""
    from editbrowser.widgets import team_panel as tp

    row = {"name": "Anna", "role": tf.CURATOR, "me": False, "joined": True, "live": True,
           "color": "#3d7be0", "blocks": [2], "line": "", "person": {},
           "incoming": {"genes": 2, "when": "just now"}, "to_confirm": 3}
    r = tp.MemberRow(row)
    text = "2 new genes, 3 to confirm"        # no "synced just now" (qian 2026-11-26)
    assert r.news_text() == text and isinstance(r.news, tp.WrapLines)
    r.resize(380, r.sizeHint().height())     # room to spare with wider fonts (Windows)
    r.show()
    qapp.processEvents()
    # the role is on the name's line, right after the name (not at the far right)
    assert r.role.text() == "Curator" and not r.role.isHidden()
    gap = r.role.geometry().left() - r.who.geometry().right()
    assert 0 < gap <= 12, gap
    assert abs(r.role.geometry().center().y() - r.who.geometry().center().y()) <= 4
    assert r.role.geometry().right() < r.width() - 60
    assert r.news.geometry().top() >= r.who.geometry().bottom() - 1
    # wide enough: one line, whole
    assert r.news.lines() == [text]
    one = r.news.height()
    # narrow: it wraps at words, the whole text is there and nothing is cut
    r.resize(150, 200)
    qapp.processEvents()
    lines = r.news.lines()
    assert 2 <= len(lines) <= 3 and "…" not in "".join(lines)
    assert " ".join(lines) == text
    assert r.news.height() > one and r.news.width() >= r.who.width()
    assert r.role.geometry().width() >= r.role.sizeHint().width()     # the role is whole
    # never more than three lines; only then the last one ends with "…"
    long = tp.WrapLines("one two three four five six seven eight nine ten " * 6, None, 3)
    long.resize(120, 10)
    got = long.lines()
    assert len(got) == 3 and got[2].endswith("…") and "…" not in got[0] + got[1]
    assert long.height() == 3 * long.fontMetrics().lineSpacing() + 2
    # nothing synced: no line at all, and the row is one line high
    plain = tp.MemberRow(dict(row, incoming={}, to_confirm=0))
    assert plain.news is None and plain.sizeHint().height() < r.sizeHint().height()
    r.close()


def test_team_tab_counts_unread_new_work_and_clears_when_read(qapp, tmp_path, monkeypatch):
    """qian 2026-11-25: the number on the Team tab is the members whose new genes you
    have not opened yet; it goes when you open their line (or Sync), and a later
    save point of theirs counts again."""
    import time

    from PySide6.QtWidgets import QMessageBox

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    tabs = bob._rail.side_tabs
    i = bob._rail.page_keys().index("team")
    b.team._update_badge()
    assert tabs.names[i] == "Team" and b.team.unread_news() == []
    # a line of the activity list alone (she took a block) is not counted: nothing
    # in the panel shows it, so nothing could clear it
    a.team.take_block()
    b.team._seen_at = "2000"
    b.team._arrived_now([str(shared)])
    assert tabs.names[i] == "Team", tabs.names[i]
    # she shares a gene: one member with new work
    a.go_to_transcript("t1")
    a.toggle_approve()
    assert a.team.sync()
    b.team._arrived_now([str(shared)])
    assert [m["name"] for m in b.team.unread_news()] == ["Alice"]
    assert tabs.names[i] == "Team (1)"
    # Bob opens her line: read, the number goes; her line stays until he Syncs
    monkeypatch.setattr(QMessageBox, "exec", lambda self: 0)
    b.team_panel._forget()
    b.team_panel.refresh()
    row = next(r for r in b.team_panel.member_rows if r.name == "Alice")
    assert row.news_text().startswith("1 new gene"), row.news_text()
    row.on_news()
    assert tabs.names[i] == "Team" and b.team.unread_news() == []
    b.team._arrived_now([str(shared)])           # nothing newer: stays read
    assert tabs.names[i] == "Team"
    row = next(r for r in b.team_panel.member_rows if r.name == "Alice")
    assert row.news_text().startswith("1 new gene")
    # she shares again: new again
    time.sleep(1.1)
    a.go_to_transcript("t2")
    a.toggle_approve()
    assert a.team.sync()
    b.team._arrived_now([str(shared)])
    assert tabs.names[i] == "Team (1)"
    # a Sync takes her genes: nothing left to read
    assert b.team.sync()
    b.team_panel._forget()
    b.team_panel.refresh()
    assert tabs.names[i] == "Team"


def test_right_click_on_a_block_in_progress_takes_it(qapp, tmp_path, monkeypatch):
    """qian 2026-11-27: a right-click on a block of the Progress window opens the
    block's menu: go to it, show its genes, take it; yours: finished / give back;
    a manager gives it to a member or clears it."""
    from PySide6.QtCore import QPoint

    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    went = []
    monkeypatch.setattr(team_ui.TeamMenu, "_go_to_block", lambda self, blk: went.append(blk))
    reports = []
    monkeypatch.setattr(tp.ReportDialog, "exec", lambda self: reports.append(self))
    tp.open_report(a.team)
    [rep] = reports
    assert rep.blocks is not None and rep.blocks.on_menu is not None
    rows = {r["number"]: r for r in rep.blocks.rows}
    k = sorted(rows)[0]
    assert rows[k]["curator"] == ""

    def texts(menu):
        return [x.text() for x in menu.actions() if not x.isSeparator()]

    def click(menu, text):
        next(x for x in menu.actions() if x.text() == text).trigger()

    # Alice, a curator, on a free block
    menu = rep.block_menu_for(rows[k])
    assert texts(menu) == [f"Go to block {k}", f"Show the genes of block {k} in Curate",
                           f"Take block {k}"], texts(menu)
    col = [h for h, _t in rep.HEAD].index("Blocks")
    row_a = [r["name"] for r in rep.model["people"]].index("Alice")
    assert rep.table.item(row_a, col).text() == "0 blocks"
    click(menu, f"Take block {k}")
    rep.refresh_blocks()
    rows = {r["number"]: r for r in rep.blocks.rows}
    assert rows[k]["curator"] == "Alice"
    assert a.team.my_blocks(a.team.repo()) == [k]
    assert rep.table.item(row_a, col).text() == "1 block"
    assert rep.rows[row_a][col] == "1 block"
    # her own block: finished / give back, and the Curate list shows its genes
    menu = rep.block_menu_for(rows[k])
    assert texts(menu)[2:] == [f"Mark block {k} finished", f"Give back block {k}"]
    went.clear()
    click(menu, f"Show the genes of block {k} in Curate")
    assert a.panel.list.scope() == f"block:{k}" and [x.number for x in went] == [k]
    a.panel.list.set_scope("")               # the scope is remembered: not for later tests
    click(menu, f"Mark block {k} finished")
    rep.refresh_blocks()
    assert {r["number"]: r for r in rep.blocks.rows}[k]["finished"]
    # the right-click itself picks the block and asks for its menu
    asked = []
    rep.blocks.on_menu = lambda r, pos: asked.append(r["number"])
    rep.resize(980, 760)
    rep.show()
    qapp.processEvents()
    rect = next(rc for rc, r in rep.blocks._cells if r["number"] == k)
    from PySide6.QtGui import QContextMenuEvent

    pos = rect.center().toPoint()
    rep.blocks.contextMenuEvent(QContextMenuEvent(
        QContextMenuEvent.Reason.Mouse, pos, rep.blocks.mapToGlobal(pos)))
    rep.blocks.contextMenuEvent(QContextMenuEvent(
        QContextMenuEvent.Reason.Mouse, QPoint(2, 2), rep.blocks.mapToGlobal(QPoint(2, 2))))
    assert asked == [k] and rep.blocks.selected == k
    rep.close()
    # Bob, a manager, on her block: he can give it to someone or clear it
    reports.clear()
    tp.open_report(b.team)
    [rep_b] = reports
    rows = {r["number"]: r for r in rep_b.blocks.rows}
    assert rows[k]["curator"] == "Alice"
    menu = rep_b.block_menu_for(rows[k])
    got = texts(menu)
    assert f"Block {k} is Alice's" in got and f"Give block {k} to" in got
    click(menu, f"Clear block {k} (Not assigned)")
    rep_b.refresh_blocks()
    assert {r["number"]: r for r in rep_b.blocks.rows}[k]["curator"] == ""


def test_right_click_on_the_team_page_and_the_sync_window_is_always_shown(
        qapp, tmp_path, monkeypatch):
    """qian 2026-11-27: a right-click on empty space of the Team page opens the Team
    menu (never the rail's Expand all / Collapse all, which fold nothing there), and
    the Sync window has no "Show this before every Sync" tick: it always shows."""
    from PySide6.QtCore import QPoint, QSettings
    from PySide6.QtGui import QContextMenuEvent
    from PySide6.QtWidgets import QMenu

    from editbrowser.widgets import team_panel as tp
    from editbrowser.widgets import team_safety

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b = bob.genes
    p = b.team_panel
    shown = []
    monkeypatch.setattr(tp.TeamPanel, "_shared_menu", lambda self, pos: shown.append(pos))
    ev = QContextMenuEvent(QContextMenuEvent.Reason.Mouse, QPoint(5, 5), QPoint(50, 50))
    ev.ignore()
    p.contextMenuEvent(ev)
    assert shown == [QPoint(50, 50)] and ev.isAccepted()
    # the rail itself: no menu on a page with nothing to fold
    rail = bob._rail
    rail.show_page("team")
    assert rail.sections("team") == []
    ev = QContextMenuEvent(QContextMenuEvent.Reason.Mouse, QPoint(5, 5), QPoint(50, 50))
    ev.ignore()
    before = len(rail.findChildren(QMenu))
    rail.contextMenuEvent(ev)                # returns at once: no menu was made
    assert ev.isAccepted() and len(rail.findChildren(QMenu)) == before
    assert rail.sections("browse")           # the Browse page still has what to fold
    # the Sync window: no tick, and an old "do not show" setting no longer hides it
    info = {"out": (["g1"], [], []), "inc": [], "confirm": 0}
    QSettings().setValue(team_safety.PREVIEW_KEY, "false")
    assert team_safety.TeamSafety._preview_wanted(info)
    assert not team_safety.TeamSafety._preview_wanted({"out": ([], [], []), "inc": []})
    QSettings().remove(team_safety.PREVIEW_KEY)
    info = b.team.sync_preview(b.team.repo())
    dlg = team_safety.SyncPreviewDialog(None, info, str)
    assert not hasattr(dlg, "always")
    from PySide6.QtWidgets import QCheckBox

    assert dlg.findChildren(QCheckBox) == []


def test_no_local_database_card_on_the_team_page(qapp, tmp_path, monkeypatch):
    """qian 2026-11-27: the local database is always beside the annotation (its name
    plus ".gvcs"), so the Team page shows only the annotation; its hover names the
    database, and the Team menu still opens the local folder."""
    from genome_vcs.repository import Repository

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b = bob.genes
    p = b.team_panel
    b.refresh()
    repo = b.team.repo()
    assert repo.path == Repository.path_for(b.track().path)      # same folder, + "_history_db.sqlite"
    assert list(p.local_boxes) == ["gff"]
    box, name, _dir = p.local_boxes["gff"]
    assert not box.isHidden() and name.text() == b.track().path.name
    from PySide6.QtWidgets import QLabel

    assert "Your local database" not in [x.text() for x in p.findChildren(QLabel)]
    assert any(x.text().startswith("Show my local folder") for x in p.header_menu().actions())


def test_show_blocks_is_once_in_the_track_right_click_menu(qapp, tmp_path, monkeypatch):
    """qian 2026-11-27: the edited track's right-click menu has Show blocks at the top
    level; its Track submenu does not repeat it. A Track menu on its own (the track's
    name, the Tracks menu) still has it."""
    from PySide6.QtWidgets import QMenu

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b = bob.genes
    t = b.track()
    assert b.team.blocks(b.team.repo()) is not None

    def texts(menu):
        return [a.text() for a in menu.actions() if not a.isSeparator()]

    outer = QMenu()
    b.team.fill_block_menu(outer, t)
    assert texts(outer).count("Show blocks") == 1
    sub = outer.addMenu("Track")
    b.team.fill_track_entries(sub, t)
    assert "Show blocks" not in texts(sub)
    alone = QMenu()
    b.team.fill_track_entries(alone, t)
    assert texts(alone) == ["Show blocks"]


def test_join_a_team_opens_your_existing_copy_again(qapp, tmp_path, monkeypatch):
    """qian 2026-11-29: after the annotation track was removed by accident, Join a
    team with your own folder opens the copy that is there (edits and save points
    kept) instead of refusing the folder as not empty."""
    from editbrowser.widgets import team_ui
    from tests import test_team as tt

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    a = alice.genes
    a.go_to_transcript("t1")
    a.toggle_approve()
    a.save_track(a.track())
    copy = tmp_path / "alice" / "copy"
    path = a.track().path
    assert team_ui._existing_copy(copy, shared) == (path, "Alice")
    assert team_ui._existing_copy(tmp_path / "bob", shared)[1] == "Bob"   # his copy
    (tmp_path / "other").mkdir()
    (tmp_path / "other" / "notes.txt").write_text("x")
    assert team_ui._existing_copy(tmp_path / "other", shared) is None     # not a copy
    assert team_ui._existing_copy(tmp_path / "nowhere", shared) is None
    # a new window (the track is gone): Join with the same folder
    again = tt._panel(qapp, tmp_path / "alice2", "")
    tt._wait(qapp, again, 0)
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a_, **k: (str(shared), ""))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a_, **k: str(copy))
    asked = []
    monkeypatch.setattr(team_ui.TeamMenu, "_pick_name",
                        lambda self, folder: asked.append(1) or "")
    said.clear()
    again.genes.team.join()
    tt._wait(qapp, again, 1)
    t = again.genes.track()
    assert t is not None and t.path == path and asked == []
    repo = again.genes.team.repo(t)
    assert repo.user == "Alice" and str(repo.remote) == str(shared)
    assert t.doc.find("t1")[1].tag == "Approved"             # her work is still there
    assert any("open again, as Alice" in x for x in said), said


def test_join_a_team_remembers_each_members_folder(qapp, tmp_path, monkeypatch):
    """qian 2026-11-30: the local folder a member joined a team from is remembered on
    this computer (per team and member) and offered again in Join a team."""
    from PySide6.QtCore import QSettings

    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    copy = tmp_path / "alice" / "copy"
    # her join was recorded, in the store Switch member reads too
    assert team_ui._remembered_folder(shared) == (str(copy), "Alice")
    assert alice.genes.team.member_dirs(alice.genes.team.repo())["Alice"] == str(copy)
    # Join a team: choosing the shared file fills in her folder, which is her copy
    d = team_ui.JoinDialog(None)
    assert d.rows["folder"][0].text() == ""
    d.rows["shared"][0].setText(str(shared))
    assert d.rows["folder"][0].text() == str(copy)
    assert d.ok.isEnabled() and d.ok.text() == "Open my copy" and d.existing[1] == "Alice"
    # a folder she chose herself is not replaced
    d2 = team_ui.JoinDialog(None)
    d2.rows["folder"][0].setText(str(tmp_path / "elsewhere"))
    d2._touched()
    d2.rows["shared"][0].setText(str(shared))
    assert d2.rows["folder"][0].text() == str(tmp_path / "elsewhere")
    # another member on this computer: their own folder, and the last to join is offered
    (tmp_path / "carol").mkdir()
    team_ui._remember_folder(shared, "Carol", tmp_path / "carol")
    assert team_ui._remembered_folder(shared) == (str(tmp_path / "carol"), "Carol")
    team_ui._remember_folder(shared, "Alice", copy)
    assert team_ui._remembered_folder(shared) == (str(copy), "Alice")
    key, dirs = team_ui._join_store(shared)
    assert dirs == {"Alice": str(copy), "Carol": str(tmp_path / "carol")}
    # joined before folders were remembered: found beside the folder of the last join
    QSettings().remove(key)
    QSettings().setValue(team_ui._JOIN_KEY, str(tmp_path / "alice" / "old"))
    QSettings().setValue(team_ui._NAME_KEY, "Alice")
    assert team_ui._remembered_folder(shared) == (str(copy), "Alice")
    d3 = team_ui.JoinDialog(None)
    d3.rows["shared"][0].setText(str(shared))
    assert d3.rows["folder"][0].text() == str(copy) and d3.ok.text() == "Open my copy"
    QSettings().remove(team_ui._JOIN_KEY)
    assert team_ui._remembered_folder(shared) == ("", "")
    # another team, or a folder that is gone: nothing is offered
    assert team_ui._remembered_folder(tmp_path / "other_team_history_db.sqlite") == ("", "")
    team_ui._remember_folder(tmp_path / "other_team_history_db.sqlite", "Dan", tmp_path / "gone")
    assert team_ui._remembered_folder(tmp_path / "other_team_history_db.sqlite") == ("", "")


def test_view_and_edit_asks_before_opening_a_team_copy(qapp, tmp_path, monkeypatch):
    """qian 2026-11-30: "View and edit" on an annotation whose working copy in the
    folder was left by team work must not put the window into that team unasked: it
    asks, and offers a new copy of your own."""
    from editbrowser.widgets import team_more

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    team = alice.genes.team
    mine = Path(alice.genes.track().path)               # Alice's copy of the team
    assert team._team_copy(mine) == ("Alice", str(shared))
    plain = tmp_path / "plain" / "ann.eb_curated.gff3"
    plain.parent.mkdir()
    plain.write_text(mine.read_text())
    assert team._team_copy(plain) is None
    asked = []
    monkeypatch.setattr(team_more.QMessageBox, "exec", lambda box: asked.append(box) or 0)
    # no team behind the copy: used again, nothing asked
    assert team.edit_copy(plain.with_name("ann.gff3"), plain) == plain and not asked
    # a team copy: asked; closing the question opens nothing
    assert team.edit_copy(mine, mine) is None and len(asked) == 1
    box = asked[0]
    assert "belongs to a team" in box.text() and "Alice" in box.informativeText()
    texts = [b.text() for b in box.buttons()]
    assert "Edit a new copy" in texts and "Open the team copy" in texts
    assert "another name" in box.informativeText() and "solo" not in box.informativeText()
    named = mine.with_name("mine.eb_curated.gff3")
    monkeypatch.setattr(team, "ask_copy_name", lambda target: named)
    for want, out in (("Edit a new copy", named), ("Open the team copy", mine)):
        monkeypatch.setattr(team_more.QMessageBox, "clickedButton", lambda b, w=want: next(
            x for x in b.buttons() if x.text() == w))
        assert team.edit_copy(mine, mine) == out


def test_a_new_copy_asks_for_a_free_name(qapp, tmp_path):
    """qian 2026-12-17: no ".solo" added to the file name. A new copy beside a
    curated copy asks for a name, fills in a free one, keeps the curated ending
    and refuses a name that already exists."""
    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QLabel, QWidget

    from editbrowser.backends import gene_models as gm
    from editbrowser.widgets.team_more import TeamMore

    old = tmp_path / "ann.curated.gff3"                 # a copy made before 5 Dec
    old.write_text("##gff-version 3\n")
    taken = tmp_path / "ann_2.eb_curated.gff3"
    taken.write_text("##gff-version 3\n")
    assert TeamMore.free_copy_name(old) == tmp_path / "ann_3.eb_curated.gff3"
    assert TeamMore.copy_path_for(tmp_path, "mine") == (
        tmp_path / "mine.eb_curated.gff3", "")
    assert TeamMore.copy_path_for(tmp_path, "mine.gff3")[0].name == "mine.eb_curated.gff3"
    assert TeamMore.copy_path_for(tmp_path, "x.curated.gff3")[0].name == "x.curated.gff3"
    for bad in ("", "  ", "a/b", ".hidden", "ann_2", "ann.curated.gff3"):
        path, why = TeamMore.copy_path_for(tmp_path, bad)
        assert path is None and why, bad
    assert "already exists" in TeamMore.copy_path_for(tmp_path, "ann_2")[1]
    assert gm.is_curated_name(TeamMore.free_copy_name(old))
    # an old ".solo" copy is still a working copy
    assert gm.is_working_copy(tmp_path / "ann.solo.gb_curated.gff3")  # old name

    team = TeamMore.__new__(TeamMore)
    team.owner = QWidget()
    seen = []

    def answer(steps):
        d = team._copy_name_dialog
        if d is None:
            QTimer.singleShot(20, lambda: answer(steps))
            return
        warn = d.findChild(QLabel, "copyNameWarning")
        what = steps.pop(0)
        if what is None:
            seen.append((d.field.text(), d.field.selectedText()))
            d.reject()
            return
        d.field.setText(what)
        d.accept()
        seen.append(warn.isVisible() and warn.text())
        if steps:
            QTimer.singleShot(0, lambda: answer(steps))

    QTimer.singleShot(0, lambda: answer([None]))
    assert team.ask_copy_name(old) is None              # Cancel: nothing made
    assert seen.pop(0) == ("ann_3.eb_curated.gff3", "ann_3")
    QTimer.singleShot(0, lambda: answer(["ann_2", "mine"]))
    assert team.ask_copy_name(old) == tmp_path / "mine.eb_curated.gff3"
    assert "already exists" in seen[0] and not seen[1]


def test_the_team_tab_has_no_number_outside_a_team(qapp, tmp_path, monkeypatch):
    """qian 2026-11-30: "Team (2)" stayed on the tab after the team's track was
    replaced by a copy with no team. The number goes when the edited track is not
    in a team."""
    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    tabs = bob._rail.side_tabs
    i = bob._rail.page_keys().index("team")
    a.go_to_transcript("t1")
    a.toggle_approve()
    assert a.team.sync()
    b.team._arrived_now([str(shared)])
    assert tabs.names[i] == "Team (1)"
    b.refresh()
    assert tabs.names[i] == "Team (1)"           # still in the team: the number stays
    canvas = b.canvas
    canvas.remove_tracks([k for k, x in enumerate(canvas.tracks) if x in b.tracks()])
    b.refresh()
    assert b.track() is None and tabs.names[i] == "Team"
