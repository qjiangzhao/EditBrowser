"""genome_vcs: commits, branches, feature-level diff, semantic merge, resolve, revert,
and two curators working offline through a shared copy."""

from pathlib import Path

import pytest

from genome_vcs import Repository, VCSError
from genome_vcs import serialization as ser
from genome_vcs.merge import merge_transcripts

GFF = """##gff-version 3
##sequence-region chr1 1 100000
chr1\tsrc\tgene\t1000\t3000\t.\t+\t.\tID=g1;Name=A
chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t1;Parent=g1
chr1\tsrc\texon\t1000\t1500\t.\t+\t.\tParent=g1.t1
chr1\tsrc\texon\t2000\t3000\t.\t+\t.\tParent=g1.t1
chr1\tsrc\tCDS\t1100\t1500\t.\t+\t0\tParent=g1.t1
chr1\tsrc\tCDS\t2000\t2800\t.\t+\t2\tParent=g1.t1
chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t2;Parent=g1
chr1\tsrc\texon\t1000\t3000\t.\t+\t.\tParent=g1.t2
chr1\tsrc\tgene\t5000\t6000\t.\t-\t.\tID=g2
chr1\tsrc\tmRNA\t5000\t6000\t.\t-\t.\tID=g2.t1;Parent=g2
chr1\tsrc\texon\t5000\t6000\t.\t-\t.\tParent=g2.t1
chr2\tsrc\trepeat_region\t10\t500\t.\t+\t.\tID=te1
"""


def edit(path: Path, old: str, new: str) -> None:
    s = path.read_text()
    assert old in s, old
    path.write_text(s.replace(old, new, 1))


@pytest.fixture
def ann(tmp_path):
    p = tmp_path / "a" / "genes.eb_curated.gff3"
    p.parent.mkdir()
    p.write_text(GFF)
    return p


def test_units_round_trip():
    units = ser.split_units(GFF)
    assert set(units) == {"g1", "g2", "te1", ser.HEADER}
    assert units["g1"].count("\n") == 8
    again = ser.split_units(ser.join_units(units))
    assert again == units


def test_commit_diff_history(ann):
    repo = Repository.init(ann, "qian")
    assert repo.commit("nothing") is None
    edit(ann, "exon\t2000\t3000\t.\t+\t.\tParent=g1.t1", "exon\t2100\t3000\t.\t+\t.\tParent=g1.t1")
    edit(ann, "ID=g2\n", "ID=g2;last_curator=qian\n")         # a stamp alone is no change
    [ch] = repo.status()
    assert ch.unit == "g1" and ch.kind == "changed"
    assert "g1.t1: exon 2,000-3,000 -> 2,100-3,000" in ch.details
    c2 = repo.commit("move exon 2")
    edit(ann, "chr2\tsrc\trepeat_region\t10\t500\t.\t+\t.\tID=te1\n", "")
    c3 = repo.commit("drop te1")
    kinds = {c.unit: c.kind for c in repo.diff(repo.log()[-1].id, c3)}
    assert kinds == {"g1": "changed", "te1": "removed"}
    assert [c.id for c, _t in repo.history("g1")] == [c2, repo.log()[-1].id]
    assert [c.message for c in repo.log()] == ["drop te1", "move exon 2", "Start curation"]


def test_branch_switch_and_revert(ann):
    repo = Repository.init(ann, "qian")
    repo.create_branch("curator/qian")
    repo.switch("curator/qian")
    edit(ann, "Name=A", "Name=B")
    c = repo.commit("rename")
    repo.switch("main")
    assert "Name=A" in ann.read_text()
    repo.switch("curator/qian")
    assert "Name=B" in ann.read_text()
    new, skipped = repo.revert(c)
    assert new and not skipped and "Name=A" in ann.read_text()
    repo.restore(c, ["g1"])
    assert "Name=B" in ann.read_text()
    edit(ann, "Name=B", "Name=C")
    with pytest.raises(VCSError):
        repo.switch("main")                       # uncommitted work


def test_transcript_level_merge():
    units = ser.split_units(GFF)
    base = units["g1"]
    ours = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                        "exon\t900\t1500\t.\t+\t.\tParent=g1.t1")
    ours = ours.replace("mRNA\t1000\t3000\t.\t+\t.\tID=g1.t1", "mRNA\t900\t3000\t.\t+\t.\tID=g1.t1")
    theirs = base.replace("chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t2;Parent=g1\n"
                          "chr1\tsrc\texon\t1000\t3000\t.\t+\t.\tParent=g1.t2\n", "")
    got = merge_transcripts(base, ours, theirs)
    assert "g1.t2" not in got and "\t900\t" in got
    assert got.splitlines()[0].split("\t")[3] == "900"        # gene span follows
    # the same transcript changed differently: no merge
    other = base.replace("exon\t1000\t1500\t.\t+\t.\tParent=g1.t1",
                         "exon\t950\t1500\t.\t+\t.\tParent=g1.t1")
    assert merge_transcripts(base, ours, other) is None


def test_two_curators_offline(tmp_path, ann):
    """qian sets up, shares to a folder; lee joins from it; both edit; they merge each
    other's work, settle a conflict, and end with the same annotation."""
    qian = Repository.init(ann, "qian")
    shared = qian.make_shared(tmp_path / "shared" / "team.gvcs")
    qian.create_branch("curator/qian")
    qian.switch("curator/qian")

    lee = Repository.clone(shared, tmp_path / "lee", "lee")
    lee_file = lee.working
    assert lee_file.read_text() == ann.read_text()
    lee.create_branch("curator/lee")
    lee.switch("curator/lee")

    # qian: moves an exon of g1.t1 and renames g2; lee: drops g1.t2, renames g2, adds g3
    edit(ann, "exon\t2000\t3000\t.\t+\t.\tParent=g1.t1", "exon\t2050\t3000\t.\t+\t.\tParent=g1.t1")
    edit(ann, "ID=g2\n", "ID=g2;Name=qian_name\n")
    qian.commit("qian's edits")
    qian.push()
    edit(lee_file, "chr1\tsrc\tmRNA\t1000\t3000\t.\t+\t.\tID=g1.t2;Parent=g1\n"
                   "chr1\tsrc\texon\t1000\t3000\t.\t+\t.\tParent=g1.t2\n", "")
    edit(lee_file, "ID=g2\n", "ID=g2;Name=lee_name\n")
    lee_file.write_text(lee_file.read_text() +
                        "chr1\tsrc\tgene\t8000\t9000\t.\t+\t.\tID=g3\n")
    lee.commit("lee's edits")
    lee.push()

    assert "curator/lee" in qian.fetch()
    got = qian.merge("curator/lee")
    assert got.kind == "conflicts" and [c.unit for c in got.conflicts] == ["g2"]
    text = ann.read_text()
    assert "g1.t2" not in text and "2050" in text and "ID=g3" in text   # merged by itself
    assert "qian_name" in text                                       # ours until settled
    with pytest.raises(VCSError):
        qian.finish_merge()
    assert qian.resolve({"g2": "theirs"}) == 0
    qian.finish_merge()
    qian.push()

    lee.fetch()
    done = lee.merge("curator/qian")
    assert done.kind == "fast-forward"
    assert ser.split_units(lee_file.read_text()) == ser.split_units(ann.read_text())
    assert "lee_name" in lee_file.read_text()
    # history knows who did what
    assert {c.author for c in lee.log()} == {"qian", "lee"}


def test_push_refuses_to_overwrite_newer_work(tmp_path, ann):
    qian = Repository.init(ann, "qian")
    shared = qian.make_shared(tmp_path / "team.gvcs")
    lee = Repository.clone(shared, tmp_path / "lee", "lee")
    edit(lee.working, "Name=A", "Name=L")
    lee.commit("lee on main")
    lee.push()
    edit(ann, "Name=A", "Name=Q")
    qian.commit("qian on main")
    with pytest.raises(VCSError):
        qian.push()
    qian.fetch()
    got = qian.merge("shared/main")
    assert got.kind == "conflicts"
    qian.resolve({"g1": "ours"})
    qian.finish_merge()
    qian.push()


def test_overlapping_new_genes_warn(tmp_path, ann):
    qian = Repository.init(ann, "qian")
    shared = qian.make_shared(tmp_path / "team.gvcs")
    lee = Repository.clone(shared, tmp_path / "lee", "lee")
    lee.create_branch("curator/lee")
    lee.switch("curator/lee")
    lee.working.write_text(lee.working.read_text() +
                           "chr1\tsrc\tgene\t8000\t9000\t.\t+\t.\tID=lee1\n")
    lee.commit("new")
    lee.push()
    ann.write_text(ann.read_text() + "chr1\tsrc\tgene\t8500\t9500\t.\t+\t.\tID=qian1\n")
    qian.commit("new")
    qian.fetch()
    got = qian.merge("curator/lee")
    assert got.kind == "merged" and any("overlap" in w for w in got.warnings)


def test_a_gene_is_merged_piece_by_piece():
    """Inside one transcript: one curator moves an exon edge, the other the CDS end and
    the name, a third piece the status: all kept, and the spans follow."""
    from genome_vcs.merge import merge_states

    base = ser.split_units(GFF)["g1"]
    ours = base.replace("exon\t1000\t1500", "exon\t900\t1500") \
               .replace("mRNA\t1000\t3000\t.\t+\t.\tID=g1.t1", "mRNA\t900\t3000\t.\t+\t.\tID=g1.t1") \
               .replace("gene\t1000", "gene\t900")
    theirs = base.replace("CDS\t2000\t2800", "CDS\t2000\t2700") \
                 .replace("ID=g1;Name=A", "ID=g1;Name=B") \
                 .replace("ID=g1.t1;Parent=g1", "ID=g1.t1;Parent=g1;status=Approved")
    got = merge_transcripts(base, ours, theirs)
    assert got is not None
    for piece in ("gene\t900\t3000\t.\t+\t.\tID=g1;Name=B", "exon\t900\t1500",
                  "CDS\t2000\t2700", "mRNA\t900\t3000\t.\t+\t.\tID=g1.t1;Parent=g1;status=Approved"):
        assert piece in got, (piece, got)
    assert got == merge_transcripts(base, theirs, ours)        # the same on both sides
    # the same edge moved differently is a real conflict …
    other = base.replace("exon\t1000\t1500", "exon\t950\t1500")
    assert merge_transcripts(base, ours, other) is None
    # … and so is a result that is not a sound gene: the CDS outside its exon
    short = base.replace("exon\t2000\t3000\t.\t+\t.\tParent=g1.t1",
                         "exon\t2000\t2750\t.\t+\t.\tParent=g1.t1") \
                .replace("CDS\t2000\t2800", "CDS\t2000\t2750")
    longer = base.replace("CDS\t2000\t2800", "CDS\t2000\t2900")
    assert merge_transcripts(base, short, longer) is None
    sm = merge_states({"g1": "b"}, {"g1": "o"}, {"g1": "t"},
                      {"b": base, "o": ours, "t": other}.get)
    assert [c[0] for c in sm.conflicts] == ["g1"]


def test_sync_never_stops_two_versions_are_kept_and_settled(tmp_path, ann):
    from genome_vcs.merge import default_prefer

    bob = Repository.init(ann, "Bob", branch="curator/Bob")
    shared = bob.make_shared(tmp_path / "s" / "ann_team_history_db.sqlite")
    alice = Repository.clone(shared, tmp_path / "alice", "Alice")
    alice.create_branch("curator/Alice")
    alice.switch("curator/Alice")
    line = "exon\t5000\t6000\t.\t-\t.\tParent=g2.t1"
    edit(ann, line, "exon\t5000\t5900\t.\t-\t.\tParent=g2.t1")
    edit(ann, "ID=g2\n", "ID=g2;last_curator=Bob;last_edited=2026-11-13T09:00:00\n")
    bob.commit("bob")
    bob.push()
    edit(alice.working, line, "exon\t5000\t5800\t.\t-\t.\tParent=g2.t1")
    edit(alice.working, "ID=g2\n", "ID=g2;last_curator=Alice;last_edited=2026-11-13T10:00:00\n")
    alice.commit("alice")
    alice.fetch()
    got = alice.merge("shared/curator/Bob", prefer=default_prefer())
    assert got.kind == "merged" and got.two == ["g2"] and not alice.merging()
    [two] = alice.two_versions()
    assert (two.shown_by, two.kept_by, two.ask) == ("Alice", "Bob", "")   # the later one
    assert "5800" in two.shown and "5900" in two.kept and "6000" in two.base
    text = alice.working.read_text()
    assert "5800" in text and "#two" not in text            # the file is plain GFF3
    assert alice.status() == []
    alice.push()
    # bob gets the same picture, and merging the other way round gives the same too
    bob.fetch()
    assert bob.merge("shared/curator/Alice", prefer=default_prefer()).kind == "fast-forward"
    assert [t.unit for t in bob.two_versions()] == ["g2"]
    # the block's owner goes first, whoever was later
    assert default_prefer(lambda unit: "Bob")("g2", two.shown, two.kept) == "theirs"
    # alice asks a manager; bob settles it for his version; nothing is lost
    alice.ask_manager("g2", "Alice")
    assert alice.two_versions()[0].ask == "Alice"
    alice.push()
    bob.fetch()
    bob.merge("shared/curator/Alice", prefer=default_prefer())
    bob.settle("g2", "kept")
    assert bob.two_versions() == [] and "5900" in ann.read_text()
    assert "Bob's version stays" in bob.log()[0].message
    assert any("5800" in (text or "") for _c, text in bob.history("g2"))
    bob.push()
    alice.fetch()
    alice.merge("shared/curator/Bob", prefer=default_prefer())
    assert alice.two_versions() == [] and "5900" in alice.working.read_text()


def test_a_manager_confirms_or_returns_genes(tmp_path, ann):
    """Confirmed is about one version of a gene; the confirmed export has the confirmed
    genes and everything else as at the start."""
    from genome_vcs.merge import default_prefer

    bob = Repository.init(ann, "Bob", branch="curator/Bob")
    shared = bob.make_shared(tmp_path / "s" / "ann_team_history_db.sqlite")
    alice = Repository.clone(shared, tmp_path / "alice", "Alice")
    alice.create_branch("curator/Alice")
    alice.switch("curator/Alice")
    edit(alice.working, "exon\t5000\t6000", "exon\t5000\t5800")
    edit(alice.working, "ID=g1;Name=A", "ID=g1;Name=A2")
    alice.working.write_text(alice.working.read_text() +
                             "chr1\tsrc\tgene\t8000\t9000\t.\t+\t.\tID=g3\n")
    alice.commit("alice")
    alice.push()
    bob.fetch()
    bob.merge("shared/curator/Alice", prefer=default_prefer())
    bob.review(["g2"], ser.CONFIRMED, "Bob")
    bob.review(["g1"], ser.RETURNED, "Bob", "the name is taken")
    got = bob.reviews()
    assert (got["g2"].state, got["g2"].by, got["g2"].current) == ("confirmed", "Bob", True)
    assert got["g1"].note == "the name is taken" and bob.status() == []
    assert "#review" not in ann.read_text()
    assert "Bob confirmed 1 gene (g2)" in [c.message for c in bob.log()]
    state, n = bob.confirmed_state()
    text = ser.join_units({k: bob.blob(h) for k, h in state.items()})
    assert n == 1 and "5800" in text            # g2 as confirmed
    assert "Name=A\n" in text and "ID=g3" not in text     # the rest as at the start
    bob.push()
    # alice gets the manager's word with her next Sync; a later edit needs a new look
    alice.fetch()
    alice.merge("shared/curator/Bob", prefer=default_prefer())
    assert alice.reviews()["g1"].state == "returned"
    edit(alice.working, "exon\t5000\t5800", "exon\t5000\t5700")
    assert alice.reviews()["g2"].current and not alice.reviews(working=True)["g2"].current
    alice.commit("again")
    assert alice.confirmed_state()[1] == 0
    # taken back
    bob.review(["g1"], "", "Bob")
    assert "g1" not in bob.reviews()


def test_a_sync_conflict_shows_both_versions_as_transcripts(tmp_path, ann):
    """qian 2026-11-26: a conflict that cannot be merged puts both versions in the
    gene as separate transcripts, each marked with its curator; deleting one
    version's transcript (anyone may) ends it."""
    from genome_vcs import merge as mg
    from genome_vcs.merge import default_prefer

    bob = Repository.init(ann, "Bob", branch="curator/Bob")
    shared = bob.make_shared(tmp_path / "s" / "ann_team_history_db.sqlite")
    alice = Repository.clone(shared, tmp_path / "alice", "Alice")
    alice.create_branch("curator/Alice")
    alice.switch("curator/Alice")
    line = "exon\t5000\t6000\t.\t-\t.\tParent=g2.t1"
    edit(ann, line, "exon\t5000\t5900\t.\t-\t.\tParent=g2.t1")
    edit(ann, "ID=g2\n", "ID=g2;last_curator=Bob;last_edited=2026-11-13\n")
    bob.commit("bob")
    bob.push()
    edit(alice.working, line, "exon\t5000\t5800\t.\t-\t.\tParent=g2.t1")
    edit(alice.working, "ID=g2\n", "ID=g2;last_curator=Alice;last_edited=2026-11-14\n")
    alice.commit("alice")
    alice.fetch()
    alice.merge("shared/curator/Bob", prefer=default_prefer())
    [two] = alice.two_versions()
    assert two.both
    text = alice.working.read_text()
    assert "ID=g2.t1;Parent=g2" in text and "ID=g2.t1.Bob;Parent=g2" in text, text
    assert "sync_conflict=Alice" in text and "sync_conflict=Bob" in text
    assert "5000\t5800" in text and "5000\t5900" in text
    assert mg.conflict_names(alice.blob(alice.read_working()["g2"])) == {"Alice", "Bob"}
    # keeping one version by the buttons: only its transcript stays, unmarked
    kept = mg.keep_one(alice.blob(alice.read_working()["g2"]), "Bob")
    assert "g2.t1.Bob" not in kept and "ID=g2.t1;" in kept and "5900" in kept
    assert "sync_conflict" not in kept and "5800" not in kept
    # deleting Alice's transcript by hand: the conflict is over at the next save point
    lines = [ln for ln in text.splitlines()
             if "Parent=g2.t1\n" not in ln + "\n" and "ID=g2.t1;" not in ln]
    alice.working.write_text("\n".join(lines) + "\n")
    assert ser.TWO + "g2" not in alice.read_working()
    alice.commit("solved")
    assert alice.two_versions() == []


def test_older_sync_conflicts_are_drawn_as_two_transcripts(tmp_path, ann):
    """qian 2026-11-26: a conflict kept the old way (the other version hidden) is
    turned into two transcripts too."""
    from genome_vcs import merge as mg
    from genome_vcs.merge import default_prefer

    bob = Repository.init(ann, "Bob", branch="curator/Bob")
    shared = bob.make_shared(tmp_path / "s" / "ann_team_history_db.sqlite")
    alice = Repository.clone(shared, tmp_path / "alice", "Alice")
    alice.create_branch("curator/Alice")
    alice.switch("curator/Alice")
    line = "exon\t5000\t6000\t.\t-\t.\tParent=g2.t1"
    edit(ann, line, "exon\t5000\t5900\t.\t-\t.\tParent=g2.t1")
    bob.commit("bob")
    bob.push()
    edit(alice.working, line, "exon\t5000\t5800\t.\t-\t.\tParent=g2.t1")
    alice.commit("alice")
    alice.fetch()
    alice.merge("shared/curator/Bob", prefer=default_prefer())
    # make it as an older app kept it: the shown version only, no "both"
    [two] = alice.two_versions()
    state = alice.read_working()
    info, kept = ser.two_parse(alice.blob(state[ser.TWO + "g2"]))
    state["g2"] = alice.put_blob(mg.keep_one(alice.blob(state["g2"]), info["shown"]))
    state[ser.TWO + "g2"] = alice.put_blob(ser.two_text(info["shown"], info["kept"],
                                                        info.get("base") or None, kept))
    alice.commit("old style", state=state)
    alice.write_working(state)
    assert not alice.two_versions()[0].both
    assert alice.show_old_twos("Alice") == ["g2"]
    [two] = alice.two_versions()
    assert two.both and mg.conflict_names(two.shown) == {"Alice", "Bob"}
    assert alice.show_old_twos("Alice") == []


def test_an_old_team_gvcs_shared_file_is_renamed(tmp_path):
    """qian 2026-12-05: the shared file <team>.team.gvcs becomes
    <team>_team_history_db.sqlite at the next fetch; a teammate whose copy still
    names the old file finds the new one."""
    import shutil

    from genome_vcs.repository import Repository

    (tmp_path / "a").mkdir()
    work = tmp_path / "a" / "ann.gff3"
    work.write_text(GFF)
    qian = Repository.init(work, "qian")
    old = qian.make_shared(tmp_path / "shared" / "ann.team.gvcs")
    (tmp_path / "b").mkdir()
    anna = Repository.clone(old, tmp_path / "b", "anna")
    new = tmp_path / "shared" / "ann_team_history_db.sqlite"
    assert Path(anna.remote) == new and new.is_file() and not old.exists()
    assert qian.remote == str(new)            # the old name is gone: the new is used
    assert qian.fetch() is not None
    # never while a Sync holds the old file's lock
    new.rename(old)
    old.with_name(old.name + ".lock").write_text("x")
    qian.remote = str(old)
    assert qian.move_shared_to_new_name() == str(old) and old.exists()
    old.with_name(old.name + ".lock").unlink()
    # never over a file of the new name: that one is used, the old one left alone
    shutil.copy(old, new)
    assert qian.move_shared_to_new_name() == str(new) and old.exists()
