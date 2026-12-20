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


@pytest.mark.skipif(sys.platform == "win32", reason="needs a POSIX shell")
def test_server_that_never_answers_gives_a_red_message_and_try_again(
        qapp, tmp_path, monkeypatch):
    """qian 2026-12-17: "Connecting to ..." in its own colour, red when it failed,
    and a clear end when the server cannot be reached (no VPN at home)."""
    import time

    from editbrowser.widgets import sftp_login as sl

    wf.set_cache_root(tmp_path / "cache")
    sf.close_all()
    monkeypatch.setenv("EDITBROWSER_SFTP_COMMAND", "sleep 60")   # never answers
    monkeypatch.setattr(sf, "CONNECT_TIMEOUT", -13.0)            # app limit: 2 s
    monkeypatch.setattr(sf, "ssh_hosts", lambda: [])
    monkeypatch.setattr(sf, "describe", lambda *a, **k: "ur1@testhost, port 2222")
    d = sl.ServerFilesDialog(None, "tracks", "testhost")
    d.resize(620, 420)
    d.show()
    qapp.processEvents()
    try:
        d.folder.setText("/data")
        d._list_typed()
        # user, address and port shown in full when there is room (qian)
        assert d.status.text() == "Connecting to ur1@testhost, port 2222…"
        assert sl.CONNECTING in d.status.styleSheet()        # not grey, not red
        q = sf.Question(host=d._connect_label, prompt="Password:", confirm=False)
        sf._pending.add(q)
        d._connect_since -= 5
        d._show_connecting()
        assert d.status.text().endswith("… waiting for your sign-in, 5 s") or \
            d.status.text().endswith("… waiting for your sign-in, 6 s")
        sf._pending.discard(q)
        assert not d.status.wordWrap()                       # one line (qian)
        d.resize(420, d.height())
        d._connect_since -= 25
        d._show_connecting()
        assert d.status.text().endswith(" 30 s") or d.status.text().endswith(" 31 s")
        fm = d.status.fontMetrics()
        assert fm.horizontalAdvance(d.status.text()) <= d.status.width()
        assert d.retry_btn.isHidden()
        end = time.monotonic() + 20
        while d._job is not None and time.monotonic() < end:
            qapp.processEvents()
            time.sleep(0.02)
        assert d._job is None
        assert "did not answer in time" in d.status.text()
        assert "VPN" in d.status.text()
        assert sl.RED in d.status.styleSheet() and d.status.wordWrap()
        assert not d.retry_btn.isHidden() and d.files.isEnabled()
        d.retry_btn.click()                                      # tries again
        assert d.status.text().startswith("Connecting to ur1@testhost")
        assert d.retry_btn.isHidden()
        end = time.monotonic() + 20
        while d._job is not None and time.monotonic() < end:  # let it end
            qapp.processEvents()
            time.sleep(0.02)
    finally:
        d.close()
        sf.close_all()
        wf.set_cache_root(None)


@needs_server
def test_changing_server_drops_the_slow_one_at_once(qapp, server, monkeypatch):
    """qian 2026-12-17: after picking another server the line still said
    "Connecting to" the old one."""
    import time

    from editbrowser.widgets import sftp_login as sl

    root, _base = server
    (root / "a.txt").write_text("a")
    real = sf.ssh_command
    monkeypatch.setattr(sf, "ssh_command", lambda t: ["sleep", "60"]
                        if t.host == "slowhost" else real(t))
    monkeypatch.setattr(sf, "CONNECT_TIMEOUT", -12.0)            # app limit: 3 s
    monkeypatch.setattr(sf, "ssh_hosts", lambda: [])
    monkeypatch.setattr(sf, "describe", lambda *a, **k: "")
    d = sl.ServerFilesDialog(None, "tracks", "slowhost")
    d.resize(620, 420)
    d.show()
    try:
        assert d.status.text().startswith("Connecting to slowhost")
        d.server.setEditText("testhost")
        d.folder.setText(root.as_posix())
        d._list_typed()
        assert d.status.text().startswith("Connecting to testhost")
        end = time.monotonic() + 20
        while d.files.topLevelItemCount() < 1 and time.monotonic() < end:
            qapp.processEvents()
            time.sleep(0.02)
        assert d.files.topLevelItem(0).text(0) == "a.txt"
        # the slow server's failure, later, is not shown against this one
        end = time.monotonic() + 5
        while time.monotonic() < end:
            qapp.processEvents()
            time.sleep(0.05)
        assert "slowhost" not in d.status.text() and sl.RED not in d.status.styleSheet()
        assert d.retry_btn.isHidden()
    finally:
        d.close()
        end = time.monotonic() + 10
        while any(j.isRunning() for j in sl._threads) and time.monotonic() < end:
            qapp.processEvents()
            time.sleep(0.05)


@pytest.mark.skipif(sys.platform == "win32", reason="needs a POSIX shell")
def test_quitting_ends_the_shared_ssh_connections(tmp_path, monkeypatch):
    """qian 2026-12-17: after quitting, the shared ssh connections kept a blank
    EditBrowser icon in the Dock for 10 minutes."""
    log = tmp_path / "calls"
    fake = tmp_path / "ssh"
    fake.write_text(f'#!/bin/sh\necho "$@" >> {log}\n')
    fake.chmod(0o755)
    monkeypatch.delenv("EDITBROWSER_SFTP_COMMAND", raising=False)
    monkeypatch.setattr(sf, "ssh_program", lambda: str(fake))
    monkeypatch.setattr(sf, "_own_control", lambda *a: False)
    monkeypatch.setattr(sf, "_control_dir", lambda: tmp_path)
    sf._SHARED.clear()
    cmd = sf.ssh_command(sf.split("sftp://ur1@claix.example:2222/data"))
    assert "ControlMaster=auto" in cmd
    sf.quit_all()
    calls = log.read_text().splitlines()
    assert len(calls) == 1
    assert f"ControlPath={tmp_path}/%C -O exit -l ur1 -p 2222 -- claix.example" in calls[0]
    assert not sf._SHARED
    sf.quit_all()                                  # nothing left: no second call
    assert len(log.read_text().splitlines()) == 1
    sf._quitting.clear()


class _FakeRing:
    """An in-memory stand-in for the Keychain."""
    priority = 5

    def __init__(self):
        self.items = {}

    def get_password(self, service, account):
        return self.items.get((service, account))

    def set_password(self, service, account, password):
        self.items[(service, account)] = password

    def delete_password(self, service, account):
        self.items.pop((service, account), None)


def test_password_and_code_questions():
    from editbrowser.backends import saved_passwords as sp

    assert sp.is_password_question("Password:")
    assert sp.is_password_question("ur1@claix's password:")
    assert not sp.is_password_question("One-time password (OATH) for `ur1':")
    assert not sp.is_password_question("Verification code:")
    assert not sp.is_password_question("Enter passcode:")


def test_remember_password_in_the_keychain(qapp, monkeypatch):
    """qian 2026-12-17: "possibility to remember password?" Only when ticked, only
    in the system's store, never a code; a refused saved password asks again."""
    from editbrowser.backends import saved_passwords as sp
    from editbrowser.widgets import sftp_login as sl

    ring = _FakeRing()
    monkeypatch.setattr(sp, "_ring", lambda: ring)
    shown = []
    plan = {"text": "pw1", "tick": True}

    def fake_exec(d):
        boxes = d.findChildren(sl.QCheckBox)
        labels = [w.text() for w in d.findChildren(sl.QLabel)]
        shown.append((bool(boxes), boxes[0].isChecked() if boxes else None, labels))
        d.findChildren(sl.QLineEdit)[0].setText(plan["text"])
        if boxes:
            boxes[0].setChecked(plan["tick"])
        return sl.Dialog.DialogCode.Accepted

    monkeypatch.setattr(sl.Dialog, "exec", fake_exec)
    sl._last_prompt.clear()
    sl._used_saved.clear()
    host = "ur1@claix"

    def q(prompt):
        return sf.Question(host=host, prompt=prompt, confirm=False)

    # first time: the box is offered, off, and ticking it saves the password
    assert sl.ask(q("Password:")) == "pw1"
    assert shown[-1][0] and shown[-1][1] is False
    assert ring.items == {(sp.SERVICE, host): "pw1"}
    # a code is never saved and gets no box
    assert sl.ask(q("One-time password (OATH) for `ur1':")) == "pw1"
    assert shown[-1][0] is False
    assert ring.items == {(sp.SERVICE, host): "pw1"}
    # next sign-in: the saved password goes without a window
    sl._last_prompt.clear()
    n = len(shown)
    assert sl.ask(q("Password:")) == "pw1"
    assert len(shown) == n
    # asked again at once: the server refused it, so the window shows (no loop)
    plan["text"] = "pw2"
    assert sl.ask(q("Password:")) == "pw2"
    assert len(shown) == n + 1 and shown[-1][1] is True
    assert any("saved password was not accepted" in t for t in shown[-1][2])
    assert ring.items[(sp.SERVICE, host)] == "pw2"
    # unticking forgets it
    sl._used_saved.clear()
    sl._last_prompt.clear()
    ring.items[(sp.SERVICE, host)] = "pw2"
    sl._used_saved[host] = __import__("time").monotonic()   # as if just refused
    plan["tick"] = False
    assert sl.ask(q("Password:")) == "pw2"
    assert ring.items == {}
    # no store on this computer: no box, nothing kept
    monkeypatch.setattr(sp, "_ring", lambda: None)
    sl._used_saved.clear()
    sl._last_prompt.clear()
    plan["tick"] = True
    sl.ask(q("Password:"))
    assert shown[-1][0] is False
    sl._last_prompt.clear()
    sl._used_saved.clear()


def test_forget_a_saved_password_in_the_server_window(qapp, monkeypatch):
    from editbrowser.backends import saved_passwords as sp
    from editbrowser.widgets import sftp_login as sl

    ring = _FakeRing()
    ring.items[(sp.SERVICE, "ur1@claix")] = "pw"
    monkeypatch.setattr(sp, "_ring", lambda: ring)
    monkeypatch.setattr(sf, "ssh_hosts", lambda: [])
    monkeypatch.setattr(sl.ServerFilesDialog, "_list_typed", lambda self: None)
    d = sl.ServerFilesDialog(None, "tracks")
    try:
        d.server.setEditText("ur1@claix")
        assert not d.saved_note.isHidden()
        assert "Password saved in your" in d.saved_note.text()
        d.saved_note.linkActivated.emit("forget")
        assert ring.items == {} and d.saved_note.isHidden()
        d.server.setEditText("other")
        assert d.saved_note.isHidden()
    finally:
        d.close()


@pytest.mark.skipif(sys.platform == "win32", reason="needs a POSIX shell")
def test_mac_keychain_through_the_security_program(tmp_path, monkeypatch):
    """macOS keeps the password with the system's own security program, so no
    extra package is needed (qian 2026-12-17: the box did not show); the
    password never goes on its command line."""
    from editbrowser.backends import saved_passwords as sp

    store = tmp_path / "store"
    args_log = tmp_path / "args"
    fake = tmp_path / "security"
    fake.write_text(f"""#!{sys.executable}
import sys, json, pathlib
store = pathlib.Path({str(store)!r}); log = pathlib.Path({str(args_log)!r})
items = json.loads(store.read_text()) if store.exists() else {{}}
a = sys.argv[1:]
with log.open("a") as f: f.write(" ".join(a) + "\\n")
def opt(xs, k): return xs[xs.index(k) + 1]
if a == ["-i"]:
    for line in sys.stdin.read().splitlines():
        xs = line.split()
        items[opt(xs, "-s") + "|" + opt(xs, "-a")] = bytes.fromhex(opt(xs, "-X")).decode()
elif a[0] == "find-generic-password":
    k = opt(a, "-s") + "|" + opt(a, "-a")
    if k not in items: sys.exit(44)
    v = items[k]
    plain = v.isascii()                 # as macOS: other passwords come as hex
    if "-g" in a:
        print("password: " + (f'"{{v}}"' if plain else "0x" + v.encode().hex().upper()
                              + ' "..."'), file=sys.stderr)
    else:
        print(v if plain else v.encode().hex())
elif a[0] == "delete-generic-password":
    items.pop(opt(a, "-s") + "|" + opt(a, "-a"), None)
store.write_text(json.dumps(items))
""")
    fake.chmod(0o755)
    monkeypatch.setattr(sp.sys, "platform", "darwin")
    monkeypatch.setattr(sp.shutil, "which", lambda name: str(fake))
    assert sp.available() and sp.store_name() == "Keychain"
    pw = 'p@ss "word" with spaces\\ and ü'
    assert sp.get("ur1@claix") is None
    assert sp.save("ur1@claix", pw)
    assert sp.get("ur1@claix") == pw
    assert "p@ss" not in args_log.read_text()                 # never an argument
    assert sp.save("ur1@claix", "abc123")                     # ASCII, looks like hex
    assert sp.get("ur1@claix") == "abc123"
    sp.forget("ur1@claix")
    assert sp.get("ur1@claix") is None
    assert not sp.save("bad name; rm", "x")                   # odd names refused


@pytest.mark.skipif(sys.platform == "win32", reason="needs a POSIX shell")
def test_quitting_while_still_connecting_ends_everything(qapp, tmp_path, monkeypatch):
    """qian 2026-12-17: quitting while "Connecting to ..." left EditBrowser running
    in the background, or macOS said it quit unexpectedly (a QThread still ran)."""
    import subprocess
    import time

    from editbrowser.widgets import sftp_login as sl

    wf.set_cache_root(tmp_path / "cache")
    sf.close_all()
    marker = f"eb-never-answers-{os.getpid()}"
    monkeypatch.setenv("EDITBROWSER_SFTP_COMMAND",
                       f"{sys.executable} -c 'import time; time.sleep(60)' {marker}")
    monkeypatch.setattr(sf, "ssh_hosts", lambda: [])
    monkeypatch.setattr(sf, "describe", lambda *a, **k: "")
    d = sl.ServerFilesDialog(None, "tracks", "slowhost")
    try:
        end = time.monotonic() + 5
        while not sf._STARTING and time.monotonic() < end:
            qapp.processEvents()
            time.sleep(0.02)
        assert sf._STARTING and sl._threads                     # still connecting
        t0 = time.monotonic()
        sl._on_quit()
        assert time.monotonic() - t0 < 4
        assert not any(j.isRunning() for j in sl._threads)
        assert not sf._STARTING
        left = subprocess.run(["pgrep", "-f", marker], capture_output=True, text=True)
        assert left.stdout.strip() == ""                        # no ssh left
        with pytest.raises(wf.WebError):                        # nothing new starts
            sf.listdir("sftp://slowhost/data")
    finally:
        sf._quitting.clear()
        d.close()
        sf.close_all()
        wf.set_cache_root(None)


@needs_server
def test_online_bam_without_its_server_says_so_and_holds_no_worker(server, monkeypatch):
    """qian 2026-12-20: reopened without the server, new places of an online BAM
    stayed on "Loading reads…" (and local BAMs too: every shared read worker
    waited on the server). Now: no worker waits, the track says the server is not
    connected, places loaded before still show."""
    import time

    pysam = pytest.importorskip("pysam")
    root, base = server
    bam = root / "r.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 3_000_000}]}
    rng = np.random.default_rng(2)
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
    tr = wt.open_web_track(f"{base}/r.bam")
    T = tr.TILE
    assert not tr.web.complete
    assert len(tr._decode_tile(None, "chr1", 2)[0]) > 0     # a place seen before
    sf.close_all()                                          # the app was closed
    monkeypatch.setenv("EDITBROWSER_SFTP_COMMAND", "false")  # no server now
    tr.on_tile_ready = None
    tr._prefetch("chr1", 80)                                # a new place
    end = time.monotonic() + 10
    while sf.server_state(tr.web.url)[0] in ("", "connecting") and time.monotonic() < end:
        time.sleep(0.02)
    assert sf.server_state(tr.web.url)[0] == "down"
    assert ("chr1", 80) not in tr._pending                  # no read worker given it
    note = tr.offline_note()
    assert note.startswith("No reads: online track, the server testhost is not connected")
    tr._prefetch("chr1", 81)                                # no new try while down
    assert ("chr1", 81) not in tr._pending and not sf._BACKGROUND
    assert len(tr._decode_tile(None, "chr1", 2)[0]) > 0     # loaded before: still shown
    # the server back (and its window asked to list it): tiles load again
    monkeypatch.setenv("EDITBROWSER_SFTP_COMMAND", f"{_sftp_server()} -d {root.as_posix()}")
    sf.forget_down(tr.web.url)
    assert tr.offline_note() == ""
    got = None
    end = time.monotonic() + 20
    while got is None and time.monotonic() < end:
        tr._prefetch("chr1", 80)                            # connects, then loads
        fut = tr._pending.get(("chr1", 80))
        got = fut.result(timeout=20) if fut is not None else tr._cache.get(("chr1", 80))
        time.sleep(0.05)
    assert got is not None and len(got[0]) > 0 and T * 80 < 3_000_000
    sf._DOWN.clear()
