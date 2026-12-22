"""Team curation v3 (plan of 2026-11-22): the same model with UTR ends a little apart is
no conflict, roles, live team files (counts, comments, activity), approval marks."""

from pathlib import Path

import pytest

from genome_vcs import Repository
from genome_vcs import serialization as ser
from genome_vcs import team_files as tf
from genome_vcs.merge import default_prefer, merge_states, near_same

from tests.test_genome_vcs import GFF, edit


@pytest.fixture
def ann(tmp_path):
    p = tmp_path / "a" / "genes.eb_curated.gff3"
    p.parent.mkdir()
    p.write_text(GFF)
    return p


def _g1(**moves) -> str:
    text = ser.split_units(GFF)["g1"]
    for old, new in moves.items():
        text = text.replace(old.replace("_", "\t"), new.replace("_", "\t"))
    return text


def test_same_model_with_utr_ends_apart_is_no_conflict():
    base = _g1()
    # Alice moves t1's 5' end 20 bp out (first), Bob 10 bp in (later): same introns,
    # same CDS
    a = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                     "exon\t980\t1500\t.\t+\t.\tParent=g1.t1") \
            .replace("ID=g1;Name=A", "ID=g1;Name=A;last_curator=Alice;last_edited=2026-11-22T09:00:00")
    b = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                     "exon\t1010\t1500\t.\t+\t.\tParent=g1.t1") \
            .replace("ID=g1;Name=A", "ID=g1;Name=A;last_curator=Bob;last_edited=2026-11-22T10:00:00")
    assert near_same(a, b, 30) == (30, 0)
    assert near_same(a, b, 29) is None                   # beyond the tolerance
    assert near_same(a, b, 0) is None                    # off
    sm = merge_states({"g1": "base"}, {"g1": "b"}, {"g1": "a"},
                      {"base": base, "a": a, "b": b}.get, default_prefer(),
                      ("Bob", "Alice"), tolerance=30)
    assert not sm.conflicts and not sm.two and sm.near == ["g1"]
    assert sm.merged["g1"] == "a"                        # Alice's, curated first, stays
    assert "Alice's version" in sm.auto["g1"]
    # the other way round gives the same
    sm2 = merge_states({"g1": "base"}, {"g1": "a"}, {"g1": "b"},
                       {"base": base, "a": a, "b": b}.get, default_prefer(),
                       ("Alice", "Bob"), tolerance=30)
    assert sm2.merged["g1"] == "a"


def test_an_intron_or_cds_change_is_still_two_versions():
    base = _g1()
    a = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                     "exon\t990\t1500\t.\t+\t.\tParent=g1.t1")
    moved_intron = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                                "exon\t1005\t1490\t.\t+\t.\tParent=g1.t1") \
                       .replace("CDS\t1100\t1500", "CDS\t1100\t1490")
    assert near_same(a, moved_intron, 30) is None
    other_cds = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                             "exon\t995\t1500\t.\t+\t.\tParent=g1.t1") \
                    .replace("CDS\t1100\t1500", "CDS\t1103\t1500")
    assert near_same(a, other_cds, 30) is None
    sm = merge_states({"g1": "base"}, {"g1": "a"}, {"g1": "m"},
                      {"base": base, "a": a, "m": moved_intron}.get, default_prefer(),
                      tolerance=30)
    assert sm.two == ["g1"] and not sm.near


def test_repository_merge_takes_the_tolerance(tmp_path, ann):
    bob = Repository.init(ann, "Bob", branch="curator/Bob")
    shared = bob.make_shared(tmp_path / "s" / "ann_team_history_db.sqlite")
    alice = Repository.clone(shared, tmp_path / "alice", "Alice")
    alice.create_branch("curator/Alice")
    alice.switch("curator/Alice")
    line = "exon\t5000\t6000\t.\t-\t.\tParent=g2.t1"
    edit(alice.working, line, "exon\t5000\t6012\t.\t-\t.\tParent=g2.t1")
    edit(alice.working, "ID=g2\n", "ID=g2;last_curator=Alice;last_edited=2026-11-13T08:00:00\n")
    alice.commit("alice")
    alice.push()
    edit(ann, line, "exon\t5000\t5995\t.\t-\t.\tParent=g2.t1")
    edit(ann, "ID=g2\n", "ID=g2;last_curator=Bob;last_edited=2026-11-13T09:00:00\n")
    bob.commit("bob")
    bob.fetch()
    got = bob.merge("shared/curator/Alice", prefer=default_prefer(), tolerance=30)
    assert got.kind == "merged" and not got.two and got.near == ["g2"]
    assert "6012" in ann.read_text() and bob.two_versions() == []


# ---------------------------------------------------------------- team files


def test_roles_removed_names_numbers_activity_and_comments(tmp_path):
    team = tf.TeamFolder(tmp_path / "s" / "ann_team_history_db.sqlite")
    team.add_member("Anna", tf.MANAGER)
    team.add_member("Ben", by="Anna")
    with pytest.raises(ValueError):
        team.set_role("Anna", tf.CURATOR)            # the last manager stays one
    team.set_role("Ben", tf.MANAGER, by="Anna")
    team.set_role("Anna", tf.CURATOR, by="Ben")      # now there is another
    assert team.managers() == ["Ben"]
    # a removed name's blocks are free again; their file stays
    team.take("Anna", 3)
    assert team.claims()[3]["name"] == "Anna"
    team.remove_member("Anna", by="Ben")
    assert 3 not in team.claims() and "Anna" in team.removed()
    # numbers and activity, each in the person's own file
    team.save_progress("Ben", {"genes": 4, "transcripts": 5})
    assert team.person("Ben")["progress"]["genes"] == 4
    team.add_event("Ben", "took block 2", blocks=[2])
    team.add_event("Anna", "shared 3 genes")
    acts = team.activity()
    assert [a["name"] for a in acts][:2] in (["Anna", "Ben"], ["Ben", "Anna"])
    assert any(a["blocks"] == [2] for a in acts)
    # comments: a thread, a reply, done
    h = team.add_comment("Ben", "Check intron 3", "Anna", {"kind": "gene", "id": "g1"})
    team.add_comment("Anna", "Fixed", "Ben", {"kind": "gene", "id": "g1"}, h["id"])
    [th] = team.threads()
    assert th["text"] == "Check intron 3" and [r["text"] for r in th["replies"]] == ["Fixed"]
    from editbrowser.widgets import team_live as tl

    assert tl.thread_is_for(th, "Anna", False) and tl.thread_is_for(th, "Ben", False)
    assert tl.unread([th], "Anna", False, "") == 1
    team.mark_done("Ben", h["id"])
    assert team.threads()[0]["done"] and tl.unread(team.threads(), "Anna", False, "") == 0
    assert team.utr_tolerance() == 30
    team.set_value("utr_tolerance", 12)
    assert team.utr_tolerance() == 12


def test_progress_counts_who_approved_and_the_genome_share():
    from editbrowser.backends import gene_models as gm
    from editbrowser.widgets import team_live as tl

    def gene(gid, start, tags, by):
        trs = [gm.Transcript(f"{gid}.{k}", "+", exons=[(start, start + 100)],
                             attrs={"status": t, "approved_by": by} if t else {})
               for k, t in enumerate(tags, 1)]
        return gm.Gene(gid, "c", attrs={"last_curator": "Zed"}, transcripts=trs)

    doc = type("D", (), {})()
    doc.genes = {"g1": gene("g1", 0, ["Approved", "Approved"], "Anna"),
                 "g2": gene("g2", 1000, ["Approved", ""], "Anna"),
                 "g3": gene("g3", 2000, ["Approved"], "Ben")}
    blocks = tf.Blocks({g: ("c", doc.genes[g].start + 1, doc.genes[g].end, "+")
                        for g in doc.genes}, 2)
    got = tl.count_progress(doc, "Anna", confirmed={"g1"}, blocks=blocks, mine=[1],
                            genome_bp=10_000)
    # g1 done (2 transcripts), g2 not done (1 of 2): genes 1, transcripts 3
    assert (got["genes"], got["confirmed"], got["transcripts"]) == (1, 1, 3)
    # block 1 = g1 + g2 (1..1100), 1 of 2 genes done: half its length
    assert got["bp"] == 1101 // 2
    assert tl.count_progress(doc, "Ben", blocks=blocks, mine=[2])["genes"] == 1
    assert "1 genes ✓ (1 ✓✓)" in tl.progress_line(got)


def test_the_folder_watcher_sees_a_teammates_file(qapp, tmp_path):
    import time

    from editbrowser.widgets import team_live as tl

    team = tf.TeamFolder(tmp_path / "s" / "ann_team_history_db.sqlite")
    team.add_member("Anna", tf.MANAGER)
    w = tl.FolderWatcher(team)
    got = []
    w.changed.connect(got.append)
    team.add_event("Anna", "my own line")
    w.absorb()                                      # this computer wrote it: not news
    team.add_event("Ben", "took block 1")           # one file: the shared database
    t0 = time.time()
    while not got and time.time() - t0 < 6:
        w.check()
        qapp.processEvents()
        time.sleep(0.05)
    assert got == [[str(team.shared)]]
    assert [p.name for p in team.shared.parent.iterdir()] == ["ann_team_history_db.sqlite"]


# ---------------------------------------------------------------- in the browser

def _two(qapp, tmp_path, monkeypatch, block=1):
    """Bob starts a team (manager, blocks of ``block`` genes), Alice joins."""
    from editbrowser.widgets import team_ui
    from tests import test_team as tt

    said = []
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (block, True))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    texts, folders, files, items = [], [], [], []
    monkeypatch.setattr(team_ui.QInputDialog, "getText",
                        lambda *a, **k: (texts.pop(0) if texts else "", True))
    monkeypatch.setattr(team_ui.QInputDialog, "getItem",
                        lambda _p, _t, _l, opts, *a, **k: (
                            next(x for x in opts if items[0] in x), True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName",
                        lambda *a, **k: (files.pop(0), ""))
    monkeypatch.setattr(team_ui.TeamMenu, "ask_yes", lambda self, *a: True)
    bob = tt._panel(qapp, tmp_path / "bob", tt.GFF)
    tt._wait(qapp, bob, 1)
    bob.genes.start_editing(0)
    tt._wait(qapp, bob, 2)
    shared_dir = tmp_path / "shared"
    shared_dir.mkdir()
    texts += ["Bob"]
    folders += [str(shared_dir)]
    bob.genes.team.setup()
    shared = next(shared_dir.glob("*_team_history_db.sqlite"))
    tf.TeamFolder(shared).add_member("Alice", by="Bob")
    alice = tt._panel(qapp, tmp_path / "alice", "")
    tt._wait(qapp, alice, 0)
    files += [str(shared)]
    folders += [str(tmp_path / "alice" / "copy")]
    items[:] = ["Alice"]
    alice.genes.team.join()
    tt._wait(qapp, alice, 1)
    return bob, alice, said, shared


def test_approve_and_confirm_people_progress_and_comments(qapp, tmp_path, monkeypatch):
    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    bt, at = b.track(), a.track()
    # Alice approves t1 with the Approve button: ✓, credited to her
    a.go_to_transcript("t1")
    a.toggle_approve()
    tr = at.doc.find("t1")[1]
    assert tr.tag == "Approved" and tr.attrs.get("approved_by") == "Alice"
    assert a.team.gene_word(at, at.doc.genes["g1"], tr)[0] == "Approved ✓"
    assert not a.team.approve_click(at, at.doc.genes["g1"], tr)     # not a manager
    assert a.team.sync()
    # her numbers reach Bob with her work, at his Sync (nothing on a timer)
    a.team._heartbeat(force=True)
    people = {p["name"]: p for p in b.team.people(b.team.repo(bt))}
    assert people["Alice"]["progress"]["genes"] == 0
    assert b.team.sync()
    people = {p["name"]: p for p in b.team.people(b.team.repo(bt))}
    assert people["Alice"]["progress"]["genes"] == 1
    assert people["Bob"]["role"] == tf.MANAGER
    # Bob gets her work; his click on her approved gene confirms it: ✓✓
    assert b.team.sync()
    g1 = bt.doc.genes["g1"]
    b.go_to_transcript("t1")
    # a manager on a curator's approved gene: Confirm; Status menu: Confirm and
    # Return… for him, Confirm grey for a curator
    assert b.panel.approve.text() == "Confirm"
    assert "Problem" in b.panel.weak.text()                    # no Later any more
    from PySide6.QtWidgets import QMenu

    menus = []

    def status(ed):
        m = QMenu()
        menus.append(m)
        ed._proxy = True
        ed._status_entries(m)
        ed._proxy = False
        return {x.text().split("\t")[0]: x for x in m.actions() if x.text()}
    bs = status(b)
    assert bs["Confirm"].isVisible() and bs["Confirm"].isEnabled()
    assert bs["Return to the curator…"].isVisible()
    assert "Finished" not in bs and "TBD" not in bs and "Other…" not in bs
    a.go_to_transcript("t1")
    as_ = status(a)
    assert as_["Confirm"].isVisible() and not as_["Confirm"].isEnabled()
    assert not as_["Return to the curator…"].isVisible()
    assert as_["Approve"].isChecked()
    b.toggle_approve()
    assert b.panel.approve.text() == "Confirmed"
    assert b.team.confirmed_now(bt, "g1")
    assert b.team.gene_word(bt, bt.doc.genes["g1"], bt.doc.find("t1")[1])[0] == "Confirmed ✓✓"
    # a manager's own Approve is both at once
    b.go_to_transcript("t3")
    b.toggle_approve()
    assert b.team.confirmed_now(bt, "g3") and bt.doc.find("t3")[1].tag == "Approved"
    assert b.panel.state_chip.text() == "Approved  Bob"           # both on the click
    assert b.panel.state_chip2.text() == "Confirmed  Bob"
    # recorded once the clicks pause (or at Sync): one save point for all
    assert "g3" not in b.team.repo(bt).reviews()
    b.team.flush_confirms()
    assert b.team.repo(bt).reviews()["g3"].state == "confirmed"
    # the gene list shows it
    rows = b.team.list_rows(bt, [("t3", "c:1", "Approved", "", "", "t3", [])], "all")
    assert rows[0][2] == "Confirmed ✓✓\tBob"
    # the card: who approved (✓), and the manager who confirmed (✓✓)
    b.go_to_transcript("t1")
    b.refresh()
    assert b.panel.state_chip.text() == "Approved  Alice"
    assert b.panel.state_chip2.text() == "Confirmed  Bob"
    # qian 2026-11-24: a click on the confirmed gene takes the confirm back only;
    # Alice's approval stays hers
    b.toggle_approve()
    assert not b.team.confirmed_now(bt, "g1")
    assert bt.doc.find("t1")[1].tag == "Approved"
    assert b.team.approved_by(bt.doc.genes["g1"], bt.doc.find("t1")[1]) == "Alice"
    assert b.team.gene_word(bt, bt.doc.genes["g1"], bt.doc.find("t1")[1])[0] == "Approved ✓"
    b.toggle_approve()                                  # confirmed again
    assert b.team.confirmed_now(bt, "g1")
    # his own approval and confirm (recorded): one click takes both back
    b.go_to_transcript("t3")
    b.toggle_approve()
    assert not b.team.confirmed_now(bt, "g3") and not bt.doc.find("t3")[1].tag
    assert "g3" not in b.team.repo(bt).reviews()
    # and before it is recorded too
    b.toggle_approve()
    assert b.team.confirmed_now(bt, "g3") and "g3" in b.team._confirm_due
    b.toggle_approve()
    assert not b.team.confirmed_now(bt, "g3") and not bt.doc.find("t3")[1].tag
    # Bob comments on g2 for Alice; it waits for her
    b.team.comment_on("gene", "g2", "c:1,000", to="Alice", text="Please check the 3' end")
    a.team._threads_key = None
    [h] = a.team.threads_for_me()
    assert h["text"] == "Please check the 3' end" and a.team.unread_count() == 1
    assert "g2" in a.team.mode_genes(at, "comments")
    a.team.reply(h, "Done")
    assert [r["text"] for r in b.team.threads()[0]["replies"]] == ["Done"]
    # the card's 💬 row (qian: easy to find): count and the newest line under it
    a.go_to_transcript("t2")
    a.refresh()
    assert not a.panel.comment_btn.isHidden()
    assert a.panel.comment_btn.text() == "💬 2 comments"      # the comment + reply
    assert a.panel.comment_note.text() == "Alice: Done"
    # one conversation per gene (qian): Comment on a gene with comments opens it;
    # the author edits her line, the reply goes under it
    from PySide6.QtWidgets import QDialog

    from editbrowser.widgets import team_live as tl

    seen = []

    def run(dialog):
        seen.append(dialog)
        mine = next(e for e in [dialog.threads[0]] + dialog.threads[0]["replies"]
                    if e["by"] == "Alice")
        dialog.edits[mine["id"]] = "Done, moved the 3' end"
        dialog.reply.setPlainText("And the 5' end too")
        dialog.choice = "reply"
        return QDialog.DialogCode.Accepted

    monkeypatch.setattr(tl.ThreadDialog, "exec", run)
    assert a.team.comment_on("gene", "g2", "c:1,000") is None
    assert len(seen) == 1 and len(a.team.threads_about("gene", "g2")) == 1
    a.team._threads_key = None
    [h2] = a.team.threads_about("gene", "g2")
    # (written in the same second: compared without their order)
    assert sorted(r["text"] for r in h2["replies"]) == ["And the 5' end too",
                                                        "Done, moved the 3' end"]
    edited = next(r for r in h2["replies"] if r["text"].startswith("Done"))
    assert edited.get("edited")
    # someone else's edit of her line does not count
    tf.TeamFolder(shared).edit_comment("Bob", edited["id"], "nope")
    a.team._threads_key = None
    assert "nope" not in [r["text"] for r in
                          a.team.threads_about("gene", "g2")[0]["replies"]]
    a.go_to_transcript("t1")
    a.refresh()
    assert a.panel.comment_btn.isHidden()        # no comments: no 💬 row (qian)
    assert a.panel.comment_note.isHidden()
    from PySide6.QtWidgets import QMenu

    menu = QMenu()
    a.team.fill_comment_entries(menu, at, "g1")
    assert [x.text() for x in menu.actions()] == ["Add comment…"]
    # the activity list has the lines of both
    texts = [e["text"] for e in tf.TeamFolder(shared).activity()]
    assert any(t.startswith("shared") for t in texts) and any("commented" in t for t in texts)
    g1  # noqa: B018


def test_my_region_and_the_arrival_strip(qapp, tmp_path, monkeypatch):
    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    at = a.track()
    arepo = a.team.repo(at)
    assert a.team._take(2)                                   # g2's block
    assert a.team.next_unchecked_gene()
    assert at.selected[:1] == ["t2"]
    # the card says whose gene it is; a gene of a free block is Not assigned
    a.refresh()
    assert not a.panel.owner_row.isHidden() and a.panel.owner_label.text() == "Alice"
    a.go_to_transcript("t3")
    assert a.panel.owner_label.text() == "Not assigned"
    assert a.team.mode_genes(at, "mine") == {"g2"}
    # Bob sees what she did in the strip, with "in your region" when it is his
    b.team.live_start()
    b.team._seen_at = "2000"
    lines, amber = b.team.arrival_lines(b.team.repo())
    assert any(x.startswith("Alice: took block 2") for x in lines) and not amber
    b.team._arrived_now([str(shared)])
    # nothing new in the shared database yet (she only took a block): no "Get now"
    # the news never floats over the tracks: the Team tab and panel hold it
    assert b.team._strip is None and not b.team._remote_new
    assert any(x.startswith("Alice: took block 2") for x in b.team.news())
    assert not b.team._news_get                       # nothing to get yet
    from PySide6.QtWidgets import QFrame

    assert not [w for w in b.canvas.findChildren(QFrame) if w.objectName() == "arrivalStrip"]
    b.team_panel.refresh()
    # qian 2026-11-24: no separate "new from teammates" row; new work shows under
    # the member's name, and only once there are genes to get
    assert not any("new from teammates" in r for r in b.team_panel.waiting_lines())
    alice_row = next(r for r in b.team_panel.member_rows if r.name == "Alice")
    assert alice_row.news is None
    b.team.ack_arrivals()
    assert b.team.news() == []
    # an approval of hers makes her work go out by itself (no Sync click)
    a.go_to_transcript("t2")
    a.toggle_approve()
    assert a.team._share_due
    assert a.team.quiet_share()
    assert arepo.remote
    # Bob's panel: "1 new gene" under Alice, the same count as the preview
    b.team._arrived_now([str(shared)])
    b.team_panel._forget()
    b.team_panel.refresh()
    alice_row = next(r for r in b.team_panel.member_rows if r.name == "Alice")
    assert alice_row.news is not None
    assert alice_row.news_text() == "1 new gene", alice_row.news_text()
    info = b.team.sync_preview(b.team.repo())
    assert [sum(len(x) for x in i[1:]) for i in info["inc"]] == [1]
    assert b.track().doc.find("t2")[1].tag != "Approved"     # nothing moved yet
    # Bob, idle: merged by itself
    assert b.team.sync(quiet=True)
    assert b.track().doc.find("t2")[1].tag == "Approved"
    # Bob (manager): her checked gene waits for his Confirm, counted under her name
    b.team_panel._forget()
    b.team_panel.refresh()
    alice_row = next(r for r in b.team_panel.member_rows if r.name == "Alice")
    assert alice_row.news_text() == "1 to confirm", alice_row.news_text()
    assert not any("to confirm" in r for r in b.team_panel.waiting_lines())


def test_copy_to_edit_track_and_one_edit_track(qapp, tmp_path, monkeypatch):
    from editbrowser.backends import gene_copy
    from tests import test_team as tt

    other = ("c\t.\tgene\t1000\t1450\t.\t+\t.\tID=h1\n"
             "c\t.\tmRNA\t1000\t1450\t.\t+\t.\tID=h1.t1;Parent=h1\n"
             "c\t.\texon\t1000\t1100\t.\t+\t.\tParent=h1.t1\n"
             "c\t.\texon\t1200\t1450\t.\t+\t.\tParent=h1.t1\n")
    p = tt._panel(qapp, tmp_path / "p", tt.GFF)
    tt._wait(qapp, p, 1)
    p.genes.start_editing(0)
    tt._wait(qapp, p, 2)
    (tmp_path / "p" / "other.gff3").write_text(other)
    p._load_tracks([tmp_path / "p" / "other.gff3"])
    tt._wait(qapp, p, 3)
    t = p.genes.track()
    src = next(x for x in p.canvas.tracks if x.path.name == "other.gff3")
    item = type("I", (), {"info": {"ID": "h1.t1", "Parent": "h1"}, "name": "h1.t1"})()
    gene, tr = gene_copy.source_gene(src, item)
    assert gene.id == "h1" and tr.id == "h1.t1"
    assert [g.id for g in gene_copy.overlapping(t.doc, "c", gene)] == ["g2"]
    got = p.genes.team.copy_gene(src, gene, tr, "isoform", "g2")
    assert got and t.doc.find(got[0])[0].id == "g2"
    assert "other.gff3" in t.doc.find(got[0])[1].attrs["copied_from"]
    got = p.genes.team.copy_gene(src, gene, None, "new")
    g, x = t.doc.find(got[0])
    assert g.id == "h1" and x.exons == [(999, 1100), (1199, 1450)] and not x.tag
    p.genes.team.copy_gene(src, gene, None, "replace", "g3")
    assert [x.exons for x in t.doc.genes["g3"].transcripts] == [[(999, 1100), (1199, 1450)]]
    # a second annotation for editing: asked, and No keeps the one edited
    from editbrowser.widgets import team_ui

    monkeypatch.setattr(team_ui.TeamMenu, "ask_choice", lambda self, *a: False)
    assert not p.genes.team.one_edit_track(src.path)
    assert len(p.genes.tracks()) == 1


def test_solo_work_starts_a_team_and_own_work_comes_along(qapp, tmp_path, monkeypatch):
    from editbrowser.widgets import team_ui
    from tests import test_team as tt

    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (1, True))
    said = []
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    monkeypatch.setattr(team_ui.QInputDialog, "getText", lambda *a, **k: ("Anna", True))
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: str(tmp_path / "shared"))
    monkeypatch.setattr(team_ui.TeamMenu, "ask_yes", lambda self, *a: True)
    (tmp_path / "shared").mkdir()
    p = tt._panel(qapp, tmp_path / "p", tt.GFF)
    tt._wait(qapp, p, 1)
    p.genes.start_editing(0)
    tt._wait(qapp, p, 2)
    t = p.genes.track()
    t.doc.set_tag("t1", "Approved")             # curated alone first
    t.sync()
    p.genes.team.setup()
    repo = p.genes.team.repo(t)
    assert p.genes.team.confirmed_now(t, "g1"), said
    claims = p.genes.team.claims(repo, fresh=True)
    assert claims[1]["name"] == "Anna" and claims[1]["done"]
    # someone's own earlier file: only what differs from the start comes in
    own = tmp_path / "own.gff3"
    own.write_text(repo.working.read_text().replace("c\t.\texon\t2000\t2600", "c\t.\texon\t2000\t2500")
                   .replace("gene\t2000\t2600", "gene\t2000\t2500")
                   .replace("mRNA\t2000\t2600", "mRNA\t2000\t2500"))
    n = p.genes.team.bring_own_work(repo, own)
    assert n == 1 and "2500" in repo.working.read_text()


def test_a_project_without_a_shared_folder_says_so_and_becomes_a_team(qapp, tmp_path,
                                                                     monkeypatch):
    """Start a team project, cancel the shared folder: 'only you', a clear
    Make it a team… button; making it a team makes you its manager with Add a name…"""
    from editbrowser.widgets import team_ui
    from tests import test_team as tt

    said = []
    monkeypatch.setattr(team_ui.QInputDialog, "getInt", lambda *a, **k: (300, True))
    monkeypatch.setattr(team_ui.QMessageBox, "information", lambda *a: said.append(a[2]))
    monkeypatch.setattr(team_ui.QMessageBox, "warning", lambda *a: said.append("!" + a[2]))
    monkeypatch.setattr(team_ui.QInputDialog, "getText", lambda *a, **k: ("Qian", True))
    folders = [""]
    monkeypatch.setattr(team_ui.QFileDialog, "getExistingDirectory",
                        lambda *a, **k: folders.pop(0))
    monkeypatch.setattr(team_ui.TeamMenu, "ask_yes", lambda self, *a: True)
    w = tt._panel(qapp, tmp_path / "q", tt.GFF)
    tt._wait(qapp, w, 1)
    w.genes.start_editing(0)
    tt._wait(qapp, w, 2)
    team = w.genes.team
    team.setup()                                   # folder dialog cancelled
    assert "not a team yet" in said[-1]
    panel = w.genes.team_panel
    panel.refresh()
    assert not panel.solo_box.isHidden() and panel.buttons["sync"].isHidden()
    assert panel.role.full_text().startswith("only you") and panel.add_name.isHidden()
    shared_dir = tmp_path / "shared"
    shared_dir.mkdir()
    folders[:] = [str(shared_dir)]
    team.make_team()
    panel.refresh()
    repo = team.repo()
    assert repo.remote and tf.TeamFolder(repo.remote).is_manager("Qian")
    assert panel.role.full_text() == "Manager" and not panel.add_name.isHidden()
    assert panel.solo_box.isHidden() and not panel.buttons["sync"].isHidden()
    assert "You are the manager" in said[-1]


def test_a_photo_for_each_person(qapp, tmp_path, monkeypatch):
    """Alice sets her photo (cut square, 160 px, in the team folder); Bob sees it in
    People; she cannot set Bob's, Bob (manager) can remove hers."""
    from PySide6.QtGui import QColor, QImage

    from editbrowser.widgets import team_ui

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    pic = tmp_path / "me.jpg"
    img = QImage(400, 300, QImage.Format.Format_RGB32)
    img.fill(QColor("#d04040"))
    img.save(str(pic))
    monkeypatch.setattr(team_ui.QFileDialog, "getOpenFileName", lambda *a, **k: (str(pic), ""))
    assert a.team.my_photo()
    folder = tf.TeamFolder(shared)
    got = QImage(str(folder.photo("Alice")))
    assert (got.width(), got.height()) == (160, 160)
    assert not a.team.my_photo("Bob")                       # not hers to set
    bob.genes.team_panel.refresh()
    assert "alice" in team_ui._PHOTOS
    row = team_ui._avatar("Alice", bob.genes.team_panel, 20)
    assert row.pixmap() is not None and not row.pixmap().isNull() and not row.text()
    b.team.remove_photo("Alice")
    assert folder.photo("Alice") is None


def test_blocks_cover_the_genome_and_a_manager_gives_them(tmp_path):
    """Blocks run over whole sequences (gaps split in the middle); a curator takes a
    free block only; a taken block can't be taken again; a manager gives or clears."""
    from editbrowser.widgets.team_ui import BLOCK_FREE, block_spans, blocks_gff

    places = {"g1": ("c", 100, 400, "+"), "g2": ("c", 1000, 1400, "+"),
              "g3": ("c", 2000, 2600, "+"), "g4": ("d", 50, 90, "+")}
    blocks = tf.Blocks(places, 1)
    spans = block_spans(blocks, {"c": 4000, "d": 500})
    assert spans[1] == [("c", 1, 700)] and spans[2] == [("c", 701, 1700)]
    assert spans[3] == [("c", 1701, 4000)] and spans[4] == [("d", 1, 500)]
    shared = tmp_path / "s_team_history_db.sqlite"
    f = tf.TeamFolder(shared)
    f.add_member("Boss", tf.MANAGER, by="Boss")
    f.add_member("Ann", by="Boss")
    f.add_member("Ben", by="Boss")
    assert f.take("Ann", 2)
    assert not f.take("Ben", 2)                      # Ann's already
    assert BLOCK_FREE in blocks_gff(blocks, f.claims())
    with pytest.raises(ValueError):
        f.assign(2, "Ben", by="Ann")                 # only a manager
    f.assign(2, "Ben", by="Boss")
    assert f.claims()[2]["name"] == "Ben" and f.claims()[2]["by"] == "Boss"
    assert not f.take("Ann", 2)
    f.set_done("Ben", 2)
    assert f.claims()[2]["done"]
    f.assign(2, "", by="Boss")                       # cleared: Not assigned
    assert 2 not in f.claims()
    import time
    time.sleep(1.1)                                  # times are to the second
    assert f.take("Ann", 2) and f.claims()[2]["name"] == "Ann"
    f.give_back("Ann", 2)
    assert 2 not in f.claims()
    f.assign(3, "Ann", by="Boss")
    time.sleep(1.1)
    f.give_back("Ann", 3)
    assert 3 not in f.claims()


def test_the_picked_gene_stays_in_place_in_the_list_after_approve(qapp, tmp_path):
    """A gene picked in the list keeps its place on the screen when it is approved
    (the list is rebuilt; it used to jump to centre the gene)."""
    from tests import test_team as tt

    gff = "##gff-version 3\n" + "".join(
        f"c\t.\tgene\t{a}\t{a + 200}\t.\t+\t.\tID=g{k}\n"
        f"c\t.\tmRNA\t{a}\t{a + 200}\t.\t+\t.\tID=t{k};Parent=g{k}\n"
        f"c\t.\texon\t{a}\t{a + 200}\t.\t+\t.\tParent=t{k}\n"
        for k, a in ((k, k * 300) for k in range(1, 61)))
    w = tt._panel(qapp, tmp_path / "p", gff)
    tt._wait(qapp, w, 1)
    (tmp_path / "p" / "g.fa").write_text(">c\n" + "ACGT" * 5000 + "\n")
    w.genes.start_editing(0)
    tt._wait(qapp, w, 2)
    w.resize(1000, 900)
    w._rail.show_page("curate")
    g = w.genes
    lst = g.panel.list
    lst.set_mode("all")
    for _ in range(20):
        qapp.processEvents()
    bar = lst.view.verticalScrollBar()
    bar.setValue(bar.maximum() // 2)
    for _ in range(5):
        qapp.processEvents()
    # click a row near the bottom of what is shown
    vp = lst.view.viewport()
    idx = lst.view.indexAt(vp.rect().center() + vp.rect().bottomLeft() * 0 +
                           __import__("PySide6.QtCore", fromlist=["QPoint"]).QPoint(
                               10, vp.height() // 3))
    tid = lst.model.rows[idx.row()][5] if hasattr(lst.model, "rows") else None
    lst.view.setCurrentIndex(idx)
    lst.view.clicked.emit(idx)
    for _ in range(10):
        qapp.processEvents()
    y0 = lst._screen_y_of_current()
    g.toggle_approve()
    for _ in range(10):
        qapp.processEvents()
    import time
    t0 = time.time()
    while time.time() - t0 < 0.5:
        qapp.processEvents()
    assert y0 is not None and lst._screen_y_of_current() == y0
    assert tid is None or g.track().primary()[1].id == tid
    # a row partly hidden at the top comes whole to the top of the list; one cut
    # off at the bottom is scrolled up just enough to end at the list's bottom
    view = lst.view
    cur = view.currentIndex()
    rh = view.visualRect(cur).height()
    bar.setValue(bar.value() + view.visualRect(cur).top() + rh // 2)
    assert view.visualRect(cur).top() < 0
    lst._keep_whole(force=True)
    assert view.visualRect(cur).top() == 0
    top, bottom = lst._shown_band()
    bar.setValue(bar.value() - (bottom - view.visualRect(cur).bottom()) - rh // 2)
    assert view.visualRect(cur).bottom() > bottom
    lst._keep_whole(force=True)
    r = view.visualRect(cur)
    assert r.bottom() <= bottom and r.bottom() > bottom - 3


def test_blocks_band_on_the_edited_track_and_show_blocks(qapp, tmp_path, monkeypatch):
    """Blocks are a band inside the edited track (right-click: Show blocks), and
    Show ▾ > Blocks lists every block with its holder's mark; picking one lists
    that block's genes and goes there."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QMenu, QWidgetAction

    from editbrowser.widgets import team_more

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b = bob.genes
    t = b.track()
    b.team._take(2)
    b.team.refresh_claims()
    b.refresh()
    for _ in range(5):
        qapp.processEvents()
    assert not any(getattr(x, "team_blocks", False) for x in bob.canvas.tracks)
    spans = t.overlay_spans["c"]
    assert len(spans) == 3 and spans[1][3] is not None and spans[0][3] is None
    assert spans[1][4] == "Block 2 (Bob)" and spans[0][4] == "Block 1 (Not assigned)"
    # the band is the track's top row: the genes start one row lower
    assert min(r for _it, r in t.fetch("c", 0, 4000)) == t.__dict__.get("overlay_rows", 1)
    b.team.set_blocks_shown(False)
    assert min(r for _it, r in t.fetch("c", 0, 4000)) == 0
    b.team.set_blocks_shown(True)
    # the band comes with the editor itself, also before the Team page was opened
    t.overlay_spans = None
    b.team._blocks_checked = None
    b.team._blocks_sig = None
    b.team_section.body.setVisible(False)
    b.refresh()
    assert len(t.overlay_spans["c"]) == 3
    # right-click on the edited track: the block there and Show blocks
    bob.canvas.track_menu_bp = 1100
    menu = QMenu()
    b.team.fill_block_menu(menu, t)
    texts = [a.text() for a in menu.actions()]
    assert "Block 2 (Bob)" in texts and "Show blocks" in texts
    # Show ▾ > Blocks: one row per block; only the held one has a mark
    lst = b.panel.list
    lst.set_mode("check")                            # (settings may hold an old pick)
    sub = QMenu()
    assert b.team.fill_show_blocks(sub, lst.scope(), lambda k: None)
    rows = [a.defaultWidget() for a in sub.actions() if isinstance(a, QWidgetAction)]
    assert [r._title for r in rows] == ["Block 1", "Block 2", "Block 3"]
    assert [r._mark is not None for r in rows] == [False, True, False]
    assert not any(r._checked for r in rows)         # Whole genome (no "All blocks")
    assert isinstance(rows[0], team_more._BlockRow) and not rows[0].grab().isNull()
    assert rows[1].tip_lines[:3] == ["Block 2", "Bob", "1 gene; In progress"]
    rows[1]._show_tip()
    assert rows[1]._tip is not None and rows[1]._tip.lines[0] == "Block 2"
    rows[1]._hide_tip()
    lst._fill_blocks_menu()
    assert lst._blocks_menu.menuAction().isVisible()
    blocks_rows = [a for a in lst._blocks_menu.actions() if isinstance(a, QWidgetAction)]
    blocks_rows[1].trigger()                         # Block 2
    for _ in range(5):
        qapp.processEvents()
    # the block is WHERE: it combines with the list (To fix in block 2)
    assert lst.mode() == "check" and lst.scope() == "block:2"
    assert lst.show_btn.text() == "Show: With problem (Block 2) ▾"

    def tids():
        return [lst.model.index(i).data(Qt.ItemDataRole.UserRole)
                for i in range(lst.model.rowCount())]
    assert tids() == ["t2"], tids()
    assert lst.count.text() == "1"
    assert "in block 2" in lst.count.tip_lines[0], lst.count.tip_lines
    lst.search.setText("t3")                         # a search looks in all genes
    assert tids() == ["t3"]
    lst.search.setText("")
    assert tids() == ["t2"]
    lst.set_mode("all")                              # another list, same block
    assert lst.scope() == "block:2" and tids() == ["t2"]
    assert lst.show_btn.text() == "Show: All genes (Block 2) ▾"
    lst._scope_actions[""].trigger()                 # Whole genome
    assert lst.scope() == "" and tids() == ["t1", "t2", "t3"]
    lst._scope_actions["mine"].trigger()             # My region: Bob holds block 2
    assert tids() == ["t2"] and lst.show_btn.text() == "Show: All genes (My region) ▾"
    lst.set_scope("")
    lst.set_mode("check")
    assert lst._actions["check"].isChecked()
    bob.close()
    alice.close()


def test_problem_button_marks_by_hand_and_clears_the_checks(qapp, tmp_path,
                                                            monkeypatch):
    """One ✕ Problem button (qian 2026-11-23, Unsure and the checks in one): on when
    the checks find a problem; a click marks a problem by hand (with a reason, in the
    GFF3), and a click when on says it is not a problem, so the ✕ goes although the
    checks still see it; With problem follows the button."""
    from editbrowser.backends import gene_models as gm
    from editbrowser.widgets import gene_editor as ge
    from tests import test_team as tt

    panel = tt._panel(qapp, tmp_path / "w", tt.GFF)
    tt._wait(qapp, panel, 1)
    panel.genes.start_editing(0)
    tt._wait(qapp, panel, 2)
    g = panel.genes
    t = g.track()
    asked = []
    monkeypatch.setattr(ge, "_ask_unsure", lambda _p, warnings="": (
        asked.append(warnings) or ("Intron 1: no reads (only 2 reads)", True)))
    # a check that fails here, whatever the test data: a stop codon short of one
    fails = [gm.Issue("Ends with AAA, not a stop codon", 120)]
    monkeypatch.setattr(ge.GeneEditor, "_raw_checks", lambda self, tr: list(fails))
    g.go_to_transcript("t2")
    g.toggle_approve()
    tr = t.doc.find("t2")[1]
    assert g.is_problem(tr)                          # the checks put it on
    g.toggle_weak()                                  # not a problem
    tr = t.doc.find("t2")[1]
    assert gm.curator_flag(tr) == "ok" and not g.is_problem(tr)
    assert gm.unescape(tr.attrs["curation_accepted"]) == "cds:120"
    assert gm.with_curator_flag(tr, fails) == []
    # a new problem the curator has not seen still shows
    later = [gm.Issue("Intron 5–9 has no read support", 4)]
    assert gm.with_curator_flag(tr, fails + later) == later
    fails.clear()                                    # the checks pass now
    g.toggle_weak()                                  # marked by hand
    tr = t.doc.find("t2")[1]
    assert tr.tag == "Approved" and ge.is_weak(tr) and g.is_problem(tr)
    assert ge.unsure_reason(tr) == "Intron 1: no reads (only 2 reads)"
    t.sync()
    g.save_all()
    text = t.path.read_text()
    assert "curation_flag=problem" in text
    assert "curation_reason=Intron 1: no reads (only 2 reads)" in text
    # the ✕ on the transcript, in the card and the With problem list
    g.refresh()
    assert g.panel.weak.isChecked() and g.panel.weak.text().endswith("Problem")
    assert any(g.panel.issues.item(i).text().startswith("Problem: Intron 1")
               for i in range(g.panel.issues.count()))
    g.review.schedule()
    g.review.finish_now()
    lst = g.panel.list
    lst.set_scope("")
    lst.set_mode("check")
    lst.fill()
    row = next(r for r in lst.model.rows if r[5] == "t2")
    assert row[3] == "mark:approved_problem"         # ⊗: approved, but ✕
    shown = [k for _t, k in ge.SHOW]
    assert "weak" not in shown and "weak_new" not in shown and "evidence" not in shown
    assert ge.SHOW[:2] == (("All genes", "all"), ("With problem", "check"))
    g.toggle_weak()                                  # on again: cleared, nothing kept
    tr = t.doc.find("t2")[1]
    assert gm.curator_flag(tr) == "" and "curation_reason" not in tr.attrs
    assert not g.is_problem(tr)
    # a gene an edit takes out of the list stays where it was, picked, until
    # another gene is picked (qian: the row must not vanish under the click)
    g.toggle_approve()                               # back to not approved
    lst.set_mode("open")
    lst.fill()
    assert any(r[5] == "t2" for r in lst.model.rows)
    g.go_to_transcript("t2")
    lst.fill()
    g.toggle_approve()                               # leaves Not approved
    lst.fill()
    assert any(r[5] == "t2" for r in lst.model.rows)
    assert lst.model.rows[lst.view.currentIndex().row()][5] == "t2"
    assert lst.model.rows[lst.view.currentIndex().row()][2].startswith("Approved")
    g.go_to_transcript("t1")
    lst.fill()
    assert not any(r[5] == "t2" for r in lst.model.rows)
    lst.set_mode("check")
    panel.close()


def test_old_unsure_mark_reads_as_a_problem():
    from editbrowser.backends import gene_models as gm

    tr = gm.Transcript("x", exons=[(0, 10)], attrs={"curation_flag": "unsure",
                                                     "curation_reason": "weak RNA"})
    got = gm.with_curator_flag(tr, [])
    assert [i.text for i in got] == ["Marked as a problem: weak RNA"]


def test_old_needs_review_status_reads_as_not_reviewed(qapp, tmp_path):
    from tests import test_team as tt

    panel = tt._panel(qapp, tmp_path / "n", tt.GFF)
    tt._wait(qapp, panel, 1)
    panel.genes.start_editing(0)
    tt._wait(qapp, panel, 2)
    g = panel.genes
    t = g.track()
    t.doc.set_tag("t1", "Needs review")
    t.sync()
    g.go_to_transcript("t1")
    g.refresh()
    assert not g.panel.state_chip.isVisibleTo(g.panel)
    lst = g.panel.list
    lst.set_scope("")
    lst.set_mode("all")
    row = next(r for r in lst.model.rows if r[5] == "t1")
    assert row[2] == "Not reviewed"
    lst.set_mode("check")
    panel.close()


def test_unsure_dialog_reason_drop_down_and_note(qapp):
    """The Mark as a problem box: one editable drop-down (qian 2026-11-23): the
    transcript's warnings first (else "RNA support is weak"), or one's own text."""
    from editbrowser.widgets import gene_editor as ge

    d = ge.UnsureDialog(None)
    assert d.reason.isEditable() and d.text() == "RNA support is weak"
    assert not hasattr(d, "note")
    d.reason.setCurrentIndex(2)
    assert d.text() == ge.UNSURE_REASONS[2]
    d.reason.setEditText("only 2 reads over intron 3")
    assert d.text() == "only 2 reads over intron 3"
    w = ge.UnsureDialog(None, "Intron 2: no reads")
    assert w.text() == "Intron 2: no reads"


def test_comment_windows_look_like_the_help_windows(qapp):
    """Comment and thread windows: the rail's chevron combo, grey rounded buttons
    (no blue), the lines as cards (qian 2026-11-23)."""
    from PySide6.QtWidgets import QFrame, QPushButton

    from editbrowser.widgets import team_live as tl

    d = tl.CommentDialog(None, "Comment", "On gene g1", ["Alice"], "Alice")
    assert d.to.isHidden()                        # for everyone: no "To"
    names = {b.text(): b.objectName() for b in d.findChildren(QPushButton)}
    assert names == {"Cancel": "helpButton", "Add": "helpButton"}
    d.text.setPlainText(" hi ")
    assert d.values()[1] == "hi"
    h = {"id": "a1", "by": "Bob", "at": "2026-11-23T10:00:00", "text": "check",
         "to": "Alice", "replies": [{"id": "a2", "by": "Alice",
                                     "at": "2026-11-23T11:00:00", "text": "done"}]}
    t = tl.ThreadDialog(None, h, "On gene g1", me="Alice")
    assert len([f for f in t.findChildren(QFrame) if f.objectName() == "threadCard"]) == 2
    # only her own line has "Edit"
    from PySide6.QtWidgets import QToolButton

    assert [b.text() for b in t.findChildren(QToolButton)].count("Edit") == 1
    t.reply.setPlainText("ok")
    t.send.click()
    assert t.choice == "reply" and t.text() == "ok"
    # Close and Mark done end the window (a button named "done" hid QDialog.done)
    t2 = tl.ThreadDialog(None, h, "On gene g1")
    t2.show()
    t2.done_btn.click()
    assert t2.choice == "done" and t2.result() == 1 and not t2.isVisible()
    t3 = tl.ThreadDialog(None, h, "On gene g1")
    t3.show()
    next(b for b in t3.findChildren(QPushButton) if b.text() == "Close").click()
    assert not t3.isVisible()


def test_the_sync_preview_shows_confirms_and_comments(qapp, tmp_path, monkeypatch):
    """qian 2026-11-24: a Sync with only a confirm still shows the preview, with what
    goes out. Comments reach the team at once and only show on the gene's card
    (qian 2026-11-24 later), so they are not in the preview."""
    from editbrowser.widgets import team_safety as ts

    bob, alice, said, shared = _two(qapp, tmp_path, monkeypatch)
    b, a = bob.genes, alice.genes
    a.go_to_transcript("t2")
    a.toggle_approve()
    assert a.team.sync(quiet=True)
    assert b.team.sync(quiet=True)
    repo = b.team.repo()
    info = b.team.sync_preview(repo)
    assert not any(info["out"]) and not info["words_out"]
    assert not b.team._preview_wanted(info)
    assert b.team.review_genes(["g2"], "confirmed")
    b.team.comment_on("gene", "g2", "c:1,000", to="Alice", text="Looks good")
    info = b.team.sync_preview(repo)
    assert info["words_out"] == [("g2", "confirmed")], info["words_out"]
    assert b.team._preview_wanted(info)
    d = ts.SyncPreviewDialog(None, info, lambda u: u)
    assert ("g2", "confirmed", "you") in d.rows
    assert not any(w == "comment" for _u, w, _who in d.rows)
