"""Files on a server over ssh (sftp://). The computer's own ``sftp-server`` program
stands in for the server (EDITBROWSER_SFTP_COMMAND), so no ssh server or network
is needed; tracks read through it must match the same files read locally."""

from __future__ import annotations

import os
import shutil
import sys
import threading
from pathlib import Path

import numpy as np
import pytest

from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import sftp_files as sf
from editbrowser.backends import web_files as wf
from editbrowser.backends import web_tracks as wt

_SERVERS = ("/usr/lib/openssh/sftp-server", "/usr/libexec/openssh/sftp-server",
            "/usr/lib/ssh/sftp-server", "/usr/libexec/sftp-server",
            "/usr/lib/sftp-server")


def _sftp_server() -> str | None:
    if sys.platform == "win32":
        return None                  # Windows' sftp-server takes /C:/ paths; not here
    for p in _SERVERS:
        if os.access(p, os.X_OK):
            return p
    return shutil.which("sftp-server")


needs_server = pytest.mark.skipif(_sftp_server() is None,
                                  reason="no sftp-server program on this computer")


@pytest.fixture()
def server(tmp_path, monkeypatch):
    root = tmp_path / "srv"
    root.mkdir()
    # -d: the folder the server starts in, which ~ means
    monkeypatch.setenv("EDITBROWSER_SFTP_COMMAND", f"{_sftp_server()} -d {root.as_posix()}")
    wf.set_cache_root(tmp_path / "cache")
    sf.close_all()
    yield root, f"sftp://testhost{root.as_posix()}"
    sf.close_all()
    wf.set_cache_root(None)


def test_addresses():
    assert wf.is_url("sftp://claix/~/x.bam")
    assert sf.is_sftp(str(Path("sftp://claix/~/x.bam")))
    assert wf.as_url(str(Path("sftp://claix/home/a/x.bam"))) == "sftp://claix/home/a/x.bam"
    t = sf.split("sftp://ab123@copy23-1.hpc.example.org:2222/~/d%20x/r.bam")
    assert (t.user, t.host, t.port, t.path) == ("ab123", "copy23-1.hpc.example.org",
                                                2222, "/~/d x/r.bam")
    assert sf.make_url(t.user, t.host, t.port, t.path) == \
        "sftp://ab123@copy23-1.hpc.example.org:2222/~/d%20x/r.bam"
    assert wf.url_name("sftp://claix/~/data/r.bam") == "r.bam"
    with pytest.raises(wf.WebError):
        sf.split("sftp://-oProxyCommand=x/a.bam")      # never an ssh option
    from editbrowser.widgets.web_open import addresses_in

    assert addresses_in("sftp://a/x.bam, sftp://a/y.bw") == ["sftp://a/x.bam",
                                                             "sftp://a/y.bw"]


def test_ssh_command_uses_the_persons_ssh(monkeypatch):
    monkeypatch.delenv("EDITBROWSER_SFTP_COMMAND", raising=False)
    monkeypatch.setenv("EDITBROWSER_SSH", "ssh")
    monkeypatch.setattr(sf, "_own_control", lambda ssh, t: True)
    cmd = sf.ssh_command(sf.split("sftp://me@claix:23/~/x"))
    assert cmd[0] == "ssh" and cmd[-4:] == ["-s", "--", "claix", "sftp"]
    assert ["-l", "me"] == cmd[cmd.index("-l"):cmd.index("-l") + 2]
    assert "ControlPath" not in " ".join(cmd)          # their own sharing is used


def test_ssh_hosts(tmp_path, monkeypatch):
    home = tmp_path / "h"
    (home / ".ssh" / "conf.d").mkdir(parents=True)
    (home / ".ssh" / "config").write_text(
        "Host claix\n  HostName copy23-1.hpc.example.org\n  User ab123\n"
        "Host *.example.org !bad\n  ForwardAgent no\n"
        "Include conf.d/*\n")
    (home / ".ssh" / "conf.d" / "lab").write_text("Host lab1 lab2\n")
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    assert sf.ssh_hosts() == ["claix", "lab1", "lab2"]


@needs_server
def test_probe_read_and_list(server):
    root, base = server
    data = os.urandom(3_000_000)
    (root / "d").mkdir()
    (root / "d" / "big.bin").write_bytes(data)
    (root / "d" / "sub").mkdir()
    info = wf.probe(f"{base}/d/big.bin")
    assert info["size"] == len(data) and info["ranges"] and info["modified"]
    assert wf.get_range(f"{base}/d/big.bin", 0, len(data)) == data
    assert wf.get_range(f"{base}/d/big.bin", 1_234_567, 1_300_000) == \
        data[1_234_567:1_300_000]
    # many threads on one connection at once
    out = {}

    def one(k: int) -> None:
        out[k] = wf.get_range(f"{base}/d/big.bin", k * 100_000, k * 100_000 + 70_000)

    th = [threading.Thread(target=one, args=(k,)) for k in range(20)]
    for t in th:
        t.start()
    for t in th:
        t.join()
    assert all(out[k] == data[k * 100_000:k * 100_000 + 70_000] for k in range(20))
    got = {e["name"]: e for e in sf.listdir(f"{base}/d")}
    assert got["sub"]["dir"] and not got["big.bin"]["dir"]
    assert got["big.bin"]["size"] == len(data)
    # ~ is the home folder on the server
    assert wf.probe("sftp://testhost/~/d/big.bin")["size"] == len(data)
    with pytest.raises(wf.WebError) as e:
        wf.probe(f"{base}/d/none.bam")
    assert e.value.kind == "missing"
    with pytest.raises(wf.WebError, match="folder"):
        wf.probe(f"{base}/d/sub")


@needs_server
def test_text_and_download(server, tmp_path):
    root, base = server
    (root / "hub.txt").write_text("hub x\nshortLabel X\n")
    assert wf.fetch_text(f"{base}/hub.txt").startswith("hub x")
    blob = os.urandom(20_000_000)
    (root / "g.bin").write_bytes(blob)
    seen = []
    wf.download(f"{base}/g.bin", tmp_path / "out.bin", progress=lambda d, t: seen.append(t))
    assert (tmp_path / "out.bin").read_bytes() == blob and seen[-1] == len(blob)


@needs_server
def test_whole_track_and_session(server, tmp_path):
    root, base = server
    (root / "genes.gff3").write_text(
        "##gff-version 3\nchr1\tsrc\tgene\t100\t900\t.\t+\t.\tID=g1;Name=G1\n"
        "chr1\tsrc\tmRNA\t100\t900\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tsrc\texon\t100\t900\t.\t+\t.\tParent=t1\n", encoding="utf-8")
    url = f"{base}/genes.gff3"
    t = gt.open_track(Path(url))
    assert t.kind == gt.KIND_ANNOTATION and wf.url_of(t.path) == url
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "A" * 1000 + "\n")
    sess = tmp_path / "s.rvgb"
    gt.write_session(sess, fa, [t])
    assert gt.load_session_data(sess)["tracks"][0]["url"] == url


@needs_server
def test_bigwig_track_reads_pieces(server):
    from editbrowser.backends.bigwig_io import _write_bigwig_builtin

    root, base = server
    n = 2_000_000 // 50
    _write_bigwig_builtin(root / "sig.bw", [("chr1", 2_000_000)],
                          {"chr1": (np.arange(n) % 97).astype(np.float32)}, 50)
    t = gt.open_track(f"{base}/sig.bw")
    assert isinstance(t, wt.WebBigWigTrack)
    local = gt.BigWigTrack(root / "sig.bw")
    for a, b, k in [(0, 2_000_000, 300), (1_000_000, 1_010_000, 200)]:
        assert np.allclose(t.signal("chr1", a, b, k), local.signal("chr1", a, b, k),
                           equal_nan=True)


@needs_server
def test_bam_mirror_region(server):
    pysam = pytest.importorskip("pysam")
    root, base = server
    bam = root / "r.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 3_000_000}]}
    rng = np.random.default_rng(1)
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for k in range(40_000):
            a = pysam.AlignedSegment()
            a.query_name = f"r{k}"
            a.query_sequence = "".join(rng.choice(list("ACGT"), 100))
            a.reference_id = 0
            a.reference_start = k * 60
            a.mapping_quality = 60
            a.cigartuples = [(0, 100)]
            out.write(a)
    pysam.index(str(bam))
    m = wf.open_mirror(f"{base}/r.bam", "bam")
    assert m._names == ["chr1"]
    assert m.ensure_region("chr1", 1_000_000, 1_025_000, wait=True, ahead=0)
    assert m.fetched_bytes() < m.size
    with pysam.AlignmentFile(str(m.path)) as fh, pysam.AlignmentFile(str(bam)) as ref:
        got = [r.query_name for r in fh.fetch("chr1", 1_000_000, 1_025_000)]
        want = [r.query_name for r in ref.fetch("chr1", 1_000_000, 1_025_000)]
    assert got == want and len(got) > 300


@pytest.mark.skipif(sys.platform == "win32" or _sftp_server() is None,
                    reason="needs a POSIX shell and sftp-server")
def test_sign_in_question_goes_to_the_app(tmp_path, monkeypatch):
    """ssh asks for a password through SSH_ASKPASS: the question reaches the app's
    handler, and the answer reaches ssh (a stand-in ssh checks it)."""
    root = tmp_path / "srv"
    root.mkdir()
    (root / "x.txt").write_text("hello")
    fake = tmp_path / "ssh"
    fake.write_text(
        "#!/bin/sh\n"
        'case "$1" in -G) exit 0;; esac\n'
        'answer=$("$SSH_ASKPASS" "(me@box) Password:") || { echo "Permission denied" >&2; '
        "exit 255; }\n"
        'if [ "$answer" != "s3cret" ]; then echo "Permission denied (password)." >&2; '
        "exit 255; fi\n"
        f"exec {_sftp_server()}\n")
    fake.chmod(0o755)
    monkeypatch.delenv("EDITBROWSER_SFTP_COMMAND", raising=False)
    monkeypatch.setenv("EDITBROWSER_SSH", str(fake))
    monkeypatch.setattr(sf, "_control_dir", lambda: None)
    sf.close_all()
    asked = []

    def ask(q):
        asked.append(q)
        return "s3cret"

    try:
        sf.set_prompt_handler(ask, None)        # answered while this thread waits
        assert wf.fetch_text(f"sftp://box{root.as_posix()}/x.txt") == "hello"
        assert len(asked) == 1 and asked[0].secret and asked[0].host == "box"
        sf.close_all()
        sf.set_prompt_handler(lambda q: None, None)         # cancelled
        with pytest.raises(wf.WebError) as e:
            wf.fetch_text(f"sftp://box{root.as_posix()}/x.txt")
        assert e.value.kind == "refused"
    finally:
        sf.set_prompt_handler(None, None)
        sf.close_all()


@needs_server
def test_server_files_window_puts_addresses_in_add_tracks(qapp, server, monkeypatch):
    import time

    from editbrowser.widgets import sftp_login as sl
    from editbrowser.widgets import web_open as wo

    root, base = server
    (root / "data").mkdir()
    for n in ("a.bam", "a.bam.bai", "b.bw"):
        (root / "data" / n).write_bytes(b"x" * 10)
    (root / "data" / "sub").mkdir()
    monkeypatch.setattr(sf, "ssh_hosts", lambda: [])
    web = wo.OpenFromWebDialog(None, "", wo.TRACKS)
    assert web.server_combo.lineEdit().placeholderText() == "name@server address"
    assert any(b.text() == "Browse files…" for b in web.findChildren(type(web.open_btn)))
    d = sl.ServerFilesDialog(web, "tracks")
    d.server.setEditText("testhost")
    d.folder.setText("~/data")
    d._list_typed()
    end = time.monotonic() + 20
    while d.files.topLevelItemCount() == 0 and time.monotonic() < end:
        qapp.processEvents()
        time.sleep(0.02)
    names = [d.files.topLevelItem(i).text(0) for i in range(d.files.topLevelItemCount())]
    assert names == ["sub", "a.bam", "b.bw"]                # folders first, no index
    assert d.folder.text() == root.as_posix() + "/data"     # ~ worked out
    assert d.status.text() == "1 folder, 2 files"
    # a folder: Open folder goes into it (qian 2026-12-17 could not navigate)
    d.files.topLevelItem(0).setSelected(True)
    assert d.use_btn.text() == "Open folder"
    d._use()
    end = time.monotonic() + 20
    while not d.folder.text().endswith("/sub") and time.monotonic() < end:
        qapp.processEvents()
        time.sleep(0.02)
    assert d.folder.text().endswith("/data/sub") and d.status.text() == "This folder is empty."
    d._up()
    end = time.monotonic() + 20
    while d.files.topLevelItemCount() < 3 and time.monotonic() < end:
        qapp.processEvents()
        time.sleep(0.02)
    for i in (1, 2):
        d.files.topLevelItem(i).setSelected(True)
    assert d.use_btn.text() == "Add"
    d._use()
    assert d.picked == [f"{base}/data/a.bam", f"{base}/data/b.bw"]
    assert "testhost" in sl.remembered_servers()
    monkeypatch.setattr(sl, "ServerFilesDialog",
                        lambda parent, mode, server="": type("D", (), {"exec": lambda s: 1,
                                                            "picked": d.picked})())
    sl.pick_into(web)
    assert web.lines() == d.picked
    web.close()


@pytest.mark.skipif(sys.platform == "win32", reason="needs a POSIX shell")
def test_window_says_where_a_short_name_leads(qapp, tmp_path, monkeypatch):
    """qian 2026-12-17: "I don't know which server I am connecting to"."""
    from editbrowser.widgets import sftp_login as sl

    fake = tmp_path / "ssh"
    fake.write_text("#!/bin/sh\n"
                    "printf 'user ubuntu\\nhostname 134.130.0.7\\nport 22\\n"
                    "proxyjump none\\n'\n")
    fake.chmod(0o755)
    monkeypatch.setenv("EDITBROWSER_SSH", str(fake))
    monkeypatch.setattr(sf, "ssh_hosts", lambda: ["icips-cloud"])
    sf._dest_cache.clear()
    assert sf.describe("", "icips-cloud") == "ubuntu@134.130.0.7"
    d = sl.ServerFilesDialog(None, "tracks")
    try:
        # a name only in ~/.ssh/config is not connected to unasked
        assert d.server.currentText() == "" and d._job is None
        assert d.server.itemData(0, sl.Qt.ItemDataRole.ToolTipRole) == \
            "icips-cloud connects to ubuntu@134.130.0.7 (set in your ~/.ssh/config)"
        assert d.where.text() == sl.NEW_HINT                 # how to add a server
        assert any(b.text() == sl.NEW_SERVER for b in d.findChildren(type(d.use_btn)))
        d.server.setEditText("icips-cloud")
        # the real address is on hover, no grey line (qian 2026-12-17)
        assert d.server.toolTip().startswith("icips-cloud connects to ubuntu@134.130.0.7")
        assert d.where.text() == "" and d.where.isHidden()
        d._new_server()
        assert d.server.currentText() == "" and d.where.text() == sl.NEW_HINT
    finally:
        d.close()
        sf._dest_cache.clear()


@needs_server
def test_download_copies_files_with_their_index(qapp, server, tmp_path, monkeypatch):
    """qian 2026-12-17: download a file from the server to this computer."""
    import time

    from editbrowser.widgets import sftp_login as sl
    from editbrowser.widgets import web_open as wo

    root, base = server
    (root / "a.bam").write_bytes(os.urandom(300_000))
    (root / "a.bam.bai").write_bytes(b"i" * 100)
    (root / "b.txt").write_bytes(b"b")
    monkeypatch.setattr(sf, "ssh_hosts", lambda: [])
    out = tmp_path / "down"
    out.mkdir()
    monkeypatch.setattr(wo, "ask_download_place", lambda *a, **k: out / "a.bam")
    said = []
    monkeypatch.setattr(sl.QMessageBox, "information", lambda *a: said.append(a[2]))
    d = sl.ServerFilesDialog(None, "tracks", "testhost")
    d.folder.setText(root.as_posix())
    d._list_typed()
    end = time.monotonic() + 20
    while d.files.topLevelItemCount() < 2 and time.monotonic() < end:
        qapp.processEvents()
        time.sleep(0.02)
    d.files.topLevelItem(0).setSelected(True)               # a.bam
    assert d.down_btn.isEnabled()
    d._download()
    end = time.monotonic() + 20
    while not said and time.monotonic() < end:
        qapp.processEvents()
        time.sleep(0.02)
    assert (out / "a.bam").read_bytes() == (root / "a.bam").read_bytes()
    assert (out / "a.bam.bai").is_file() and not (out / "b.txt").exists()
    assert said and said[0].startswith("Saved 2 files")
    d.close()


@needs_server
def test_folder_list_has_the_folders_above_places_and_recent(qapp, server, monkeypatch):
    """qian 2026-12-17: from home, how to go to work/<user>: the Folder drop-down."""
    import time

    from editbrowser.widgets import sftp_login as sl

    root, base = server
    (root / "a" / "b").mkdir(parents=True)
    monkeypatch.setattr(sf, "ssh_hosts", lambda: [])
    monkeypatch.setattr(sf, "PLACE_GUESSES", (("Work", root.as_posix() + "/a"),))
    sl._places.clear()
    d = sl.ServerFilesDialog(None, "tracks", "testhost")

    def wait(cond):
        end = time.monotonic() + 20
        while not cond() and time.monotonic() < end:
            qapp.processEvents()
            time.sleep(0.02)

    try:
        wait(lambda: d._url and d._job is None)
        d.folder.setText(root.as_posix() + "/a/b")
        d._list_typed()
        wait(lambda: d._url.endswith("/a/b") and d._job is None)
        box = d.folder_box
        items = [(box.itemText(i).strip(), box.itemData(i)) for i in range(box.count())]
        paths = [p for _t, p in items if p]
        assert items[0] == ("This folder and above", None)
        assert paths[0] == "/" and root.as_posix() + "/a" in paths
        assert ("Work  (" + root.as_posix() + "/a)", root.as_posix() + "/a") in items
        assert ("Recent", None) in items
        i = paths.index(root.as_posix() + "/a")
        box.activated.emit([k for k in range(box.count()) if box.itemData(k)][i])
        wait(lambda: d._url.endswith("/a") and d._job is None)
        assert [d.files.topLevelItem(k).text(0)
                for k in range(d.files.topLevelItemCount())] == ["b"]
    finally:
        d.close()
        sl._places.clear()


@needs_server
def test_bookmark_a_server_folder(qapp, server, monkeypatch):
    """qian 2026-12-17: bookmark a folder on a server; bookmarks head the Folder
    list. No List button (picking or Enter lists)."""
    import time

    from PySide6.QtWidgets import QPushButton

    from editbrowser.widgets import sftp_login as sl

    root, base = server
    (root / "deep" / "er").mkdir(parents=True)
    monkeypatch.setattr(sf, "ssh_hosts", lambda: [])
    d = sl.ServerFilesDialog(None, "tracks", "testhost")

    def wait(cond):
        end = time.monotonic() + 20
        while not cond() and time.monotonic() < end:
            qapp.processEvents()
            time.sleep(0.02)

    try:
        assert "List" not in [b.text() for b in d.findChildren(QPushButton)]
        wait(lambda: d._url and d._job is None)
        target = root.as_posix() + "/deep/er"
        d.folder.setText(target)
        d._list_typed()
        wait(lambda: d._url.endswith("/deep/er") and d._job is None)
        assert d.mark_btn.isEnabled() and d.mark_btn.property("bookmarked") is False
        d.mark_btn.click()
        assert d.mark_btn.property("bookmarked") is True
        assert sl.bookmarks("testhost") == [target]
        box = d.folder_box
        assert box.itemText(0) == "Bookmarks" and box.itemData(1) == target
        d._up()
        wait(lambda: d._url.endswith("/deep") and d._job is None)
        assert d.mark_btn.property("bookmarked") is False
        box.activated.emit(1)                # the bookmark row
        wait(lambda: d._url.endswith("/deep/er") and d._job is None)
        assert d.mark_btn.property("bookmarked") is True
        d.mark_btn.click()                   # remove it again
        assert sl.bookmarks("testhost") == []
        assert box.itemText(0) == "This folder and above"
    finally:
        d.close()


def test_globe_opens_the_tab_it_was_closed_on(qapp, monkeypatch):
    """qian 2026-12-17: the top bar's globe opens Genome at first, then the tab
    the window was closed on."""
    from editbrowser.widgets import web_open as wo

    seen = []

    class Fake:
        def __init__(self, parent, text, mode, genome_open=False):
            seen.append(mode)
            self.mode = mode

        def exec(self):
            self.mode = wo.TRACKS            # the person switched tab, then closed
            return wo.Dialog.DialogCode.Rejected

    monkeypatch.setattr(wo, "OpenFromWebDialog", Fake)
    monkeypatch.setattr(wo, "_current_genome_name", lambda win: "g.fa")
    wo.QSettings().remove(wo.LAST_TAB_KEY)
    wo.open_from_web(None, "", None)
    wo.open_from_web(None, "", None)
    assert seen == [wo.GENOME, wo.TRACKS]
    wo.open_from_web(None, "", wo.GENOME)    # File › Open genome from the web
    assert seen[-1] == wo.GENOME


def test_address_box_hover_shows_the_address_or_examples(qapp):
    """qian 2026-12-17: hover shows the whole address once one is in, the
    examples while the box is empty."""
    from editbrowser.widgets import web_open as wo

    d = wo.OpenFromWebDialog(None, "", wo.GENOME, genome_open=True)
    try:
        edit = d.pages[wo.GENOME]["edit"]
        assert edit.toolTip() == wo.GENOME_EXAMPLES
        url = "sftp://me@host/a/very/long/path/genome.fasta"
        edit.setText(url)
        assert edit.toolTip() == url
        edit.clear()
        assert edit.toolTip() == wo.GENOME_EXAMPLES
    finally:
        d.close()


def test_common_genome_cards_keep_their_height_after_a_change(qapp):
    """qian 2026-12-17: after adding a card the cards shrank to a sliver (the
    3-line area was measured before the new cards were shown)."""
    import time

    from editbrowser.widgets import web_open as wo

    d = wo.OpenFromWebDialog(None, "", wo.GENOME, genome_open=True)
    d.show()
    try:
        tiles = d.pages[wo.GENOME]["tiles"]
        area = tiles.parentWidget().parentWidget()
        qapp.processEvents()
        before = area.height()
        assert before > 100
        tiles.reload()                       # what Add, Edit list and Remove do
        end = time.monotonic() + 2
        while time.monotonic() < end:
            qapp.processEvents()
        assert area.height() == before
    finally:
        d.close()


def test_tracks_tab_offers_to_link_a_local_genome(qapp, tmp_path, monkeypatch):
    """qian 2026-12-17: on the Tracks tab, a genome file that is not linked to its
    assembly online shows the side panel's link card instead of Browse online
    tracks…; once linked, Browse online tracks… is back."""
    from PySide6.QtWidgets import QWidget

    from editbrowser.backends import genome_links as gl
    from editbrowser.widgets import web_open as wo

    fa = tmp_path / "my_genome.fa"
    fa.write_text(">c1\nACGT\n")

    class Panel:
        _session = {"reference": str(fa)}

    win = QWidget()
    win.panel = Panel()
    win.blank = False
    monkeypatch.setattr(wo, "_window_of", lambda w: win)
    monkeypatch.setattr(wo, "genome_web_url", lambda w: "")
    linked = {}
    monkeypatch.setattr(gl, "key_for", lambda ref: linked.get(ref, ""))
    monkeypatch.setattr(wo, "link_genome", lambda panel: linked.update({str(fa): "hg38"}))
    d = wo.OpenFromWebDialog(win, "", wo.TRACKS, genome_open=True)
    d.show()
    try:
        card = d.pages[wo.TRACKS]["page"].findChild(wo._LinkCard)
        assert card is not None and card.isVisible()
        assert card.name.text() == "my_genome.fa"
        online = [b for b in d.findChildren(type(card.btn))
                  if b.text() == "Browse online tracks…"][0]
        assert online.isHidden()
        card.btn.click()                     # link it
        assert card.isHidden() and not online.isHidden()
    finally:
        d.close()
        win.deleteLater()


@needs_server
def test_reopening_uses_the_cache_without_signing_in(server, monkeypatch):
    """qian 2026-12-17: a sign-in window at app start because a session held a
    server file. Kept files open from the cache with no connection; the server is
    asked only when a piece not kept is read."""
    root, base = server
    blob = os.urandom(wf.HEADER_BYTES + 12 * wf.BLOCK + 123)
    (root / "big.bin").write_bytes(blob)
    url = f"{base}/big.bin"
    m = wf.open_mirror(url, "bigwig")
    assert m.read(0, 100) == blob[:100]
    sf.close_all()                           # the app was quit
    with wf._MIRRORS_LOCK:                   # noqa: SLF001
        wf._MIRRORS.clear()                  # noqa: SLF001
    calls = []
    real_run = sf._run                       # noqa: SLF001

    def counting(u, fn):
        if wf.as_url(u) == url:              # other tests' late read-ahead: not ours
            calls.append(u)
        return real_run(u, fn)

    monkeypatch.setattr(sf, "_run", counting)
    # connections are per server ("testhost"), so a read-ahead left running by an
    # earlier test can open one again under load (CI run #23); this test is about
    # a start with none open
    monkeypatch.setattr(sf, "is_connected", lambda u: False)
    m2 = wf.open_mirror(url, "bigwig")       # reopen: nothing asked
    assert calls == []
    assert m2.read(0, 100) == blob[:100]     # kept: still nothing asked
    assert calls == []
    mid = wf.HEADER_BYTES + 5 * wf.BLOCK
    assert m2.read(mid, 50, wait=True) == blob[mid:mid + 50]   # not kept: now it connects
    assert calls
    # a file changed on the server is noticed at that first read
    sf.close_all()
    with wf._MIRRORS_LOCK:                   # noqa: SLF001
        wf._MIRRORS.clear()                  # noqa: SLF001
    (root / "big.bin").write_bytes(os.urandom(len(blob) + 10))
    m3 = wf.open_mirror(url, "bigwig")
    gap = next(k for k in range(m3.size // wf.BLOCK) if not m3._has(k))  # noqa: SLF001
    with pytest.raises(wf.WebError) as err:
        m3.read(gap * wf.BLOCK + 5, 4, wait=True)
    assert err.value.kind == "changed"


def test_parts_map_saved_by_many_threads_keeps_every_block(tmp_path, monkeypatch):
    """CI run #23/#24: two fetch threads saving the parts map together lost the
    blocks of one of them, so a reopened copy fetched them again (and asked a
    server to sign in). Saves now take turns."""
    wf.set_cache_root(tmp_path / "cache")
    try:
        path = wf.mirror_path("sftp://h/x/f.bin")
        path.parent.mkdir(parents=True, exist_ok=True)
        n = 64
        path.write_bytes(b"\0" * (n * wf.BLOCK))
        m = wf.Mirror(path, {"url": "sftp://h/x/f.bin", "size": n * wf.BLOCK})
        slow = Path.write_bytes

        def slow_write(self, data):          # a busy disk: saves overlap
            import time

            time.sleep(0.01)
            return slow(self, data)

        monkeypatch.setattr(Path, "write_bytes", slow_write)

        def mark(k):
            with m._cond:                    # noqa: SLF001
                m._set(k)                    # noqa: SLF001
                m._dirty = True              # noqa: SLF001
            m._save_parts(force=True)        # noqa: SLF001

        threads = [threading.Thread(target=mark, args=(k,)) for k in range(n)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        m.flush()
        again = wf.Mirror(path, {"url": "sftp://h/x/f.bin", "size": n * wf.BLOCK})
        assert all(again._has(k) for k in range(n))   # noqa: SLF001
    finally:
        wf.set_cache_root(None)
