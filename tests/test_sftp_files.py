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
    assert any(b.text() == "Server files…" for b in web.findChildren(type(web.open_btn)))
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
    for i in (1, 2):
        d.files.topLevelItem(i).setSelected(True)
    d._use()
    assert d.picked == [f"{base}/data/a.bam", f"{base}/data/b.bw"]
    assert "testhost" in sl.remembered_servers()
    monkeypatch.setattr(sl, "ServerFilesDialog",
                        lambda parent, mode: type("D", (), {"exec": lambda s: 1,
                                                            "picked": d.picked})())
    sl.pick_into(web)
    assert web.lines() == d.picked
    web.close()
