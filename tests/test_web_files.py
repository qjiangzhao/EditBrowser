"""Web files: local mirrors read in pieces, files read whole, hubs, UCSC links,
sessions keeping addresses. A small HTTP server with Range support stands in for
the web (no network needed)."""

from __future__ import annotations

import gzip
import http.server
import json
import os
import re
import threading
import time
from pathlib import Path

import numpy as np
import pytest

from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import track_hubs as th
from editbrowser.backends import web_files as wf
from editbrowser.backends import web_tracks as wt


class _Handler(http.server.SimpleHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    requests: list = []
    delay = 0.0
    no_ranges = False

    def log_message(self, *a):  # quiet
        pass

    def do_GET(self):  # noqa: N802
        path = Path(self.translate_path(self.path.split("?")[0]))
        if path.is_dir() and self.path.split("?")[0].endswith("/"):
            names = sorted(c.name + ("/" if c.is_dir() else "") for c in path.iterdir())
            body = "".join(f'<a href="{n}">{n}</a>\n' for n in names).encode()
            self.send_response(200)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
            return
        if not path.is_file():
            self.send_response(404)
            self.send_header("Content-Length", "0")
            self.end_headers()
            return
        data_len = path.stat().st_size
        rng = self.headers.get("Range")
        type(self).requests.append((self.path, rng))
        if self.delay:
            time.sleep(self.delay)
        m = re.match(r"bytes=(\d+)-(\d*)", rng or "")
        with open(path, "rb") as fh:
            if m and not self.no_ranges:
                a = int(m.group(1))
                b = int(m.group(2)) if m.group(2) else data_len - 1
                b = min(b, data_len - 1)
                fh.seek(a)
                body = fh.read(b - a + 1)
                self.send_response(206)
                self.send_header("Content-Range", f"bytes {a}-{b}/{data_len}")
            else:
                body = fh.read()
                self.send_response(200)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("ETag", f'"{int(path.stat().st_mtime)}"')
            self.end_headers()
            self.wfile.write(body)


@pytest.fixture()
def server(tmp_path):
    root = tmp_path / "www"
    root.mkdir()
    _Handler.requests = []
    _Handler.delay = 0.0
    _Handler.no_ranges = False

    def handler(*a, **k):
        return _Handler(*a, directory=str(root), **k)

    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    t = threading.Thread(target=httpd.serve_forever, daemon=True)
    t.start()
    wf.set_cache_root(tmp_path / "cache")
    os.environ.pop("http_proxy", None)
    os.environ.pop("HTTP_PROXY", None)
    wf._proxies_cache = {}
    yield root, f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()
    wf.set_cache_root(None)


def _bigwig(path: Path, chroms=(("chr1", 2_000_000), ("chr2", 500_000)),
            noisy: bool = False) -> None:
    from editbrowser.backends.bigwig_io import _write_bigwig_builtin

    profiles = {}
    rng = np.random.default_rng(0)
    for name, length in chroms:
        n = -(-length // 50)
        profiles[name] = (rng.random(n, dtype=np.float32) * 50 if noisy
                          else (np.arange(n) % 97).astype(np.float32))
    _write_bigwig_builtin(path, list(chroms), profiles, 50)


def test_addresses():
    assert wf.is_url("https://a.org/x.bam")
    assert wf.as_url(str(Path("https://a.org/x.bam"))) == "https://a.org/x.bam"
    assert wf.url_name("https://a.org/d/x%20y.bw?sig=1") == "x y.bw"
    assert wf.is_web_path(Path("https://a.org/x.bam"))
    assert not wf.is_url("/tmp/x.bam")


def test_index_ranges_bins():
    assert wf.reg2bins(0, 1) == [0, 1, 9, 73, 585, 4681]
    ix = {"refs": [({4681: [(5 << 16, 9 << 16)], 4682: [(20 << 16, 21 << 16)]}, [0])],
          "min_shift": 14, "depth": 5}
    got = wf.index_ranges(ix, 0, 0, 100, 10 ** 9)
    assert got == [(5, 9 + wf.BGZF_MAX)]


def test_bigwig_mirror_reads_pieces(server):
    root, base = server
    _bigwig(root / "sig.bw")
    url = f"{base}/sig.bw"
    t = gt.open_track(Path(url))           # a Path folds the // : still a web address
    assert isinstance(t, wt.WebBigWigTrack)
    assert t.path.is_file() and wf.is_web_path(t.path)
    local = gt.BigWigTrack(root / "sig.bw")
    for a, b, n in [(0, 2_000_000, 300), (1_000_000, 1_010_000, 200), (0, 500_000, 50)]:
        assert np.allclose(t.signal("chr1", a, b, n), local.signal("chr1", a, b, n),
                           equal_nan=True)
    m = t.web
    assert 0 < m.fetched_bytes() <= m.size
    # a second look at the same place: no new requests
    n0 = len(_Handler.requests)
    t._bw._memo = None
    t.signal("chr1", 1_000_000, 1_010_000, 200)
    assert len(_Handler.requests) == n0


def test_bigwig_window_thread_never_waits(server):
    """On the main thread a missing piece is fetched in the background: the call
    answers None at once and listeners hear when it lands."""
    root, base = server
    _bigwig(root / "sig.bw", chroms=(("chr1", 20_000_000),), noisy=True)
    t = gt.open_track(f"{base}/sig.bw")
    assert t.web.size > 3 * wf.HEADER_BYTES
    t.web.drop_data()
    t._bw._blocks.clear()
    t._bw._memo = None
    landed = threading.Event()
    wf.add_listener(landed.set)
    try:
        _Handler.delay = 0.3
        t0 = time.monotonic()
        got = t.signal("chr1", 15_500_000, 15_600_000, 100)
        assert time.monotonic() - t0 < 0.2       # did not wait for the server
        assert got is None
        assert landed.wait(10)
        _Handler.delay = 0.0
        # the background job may need a few rounds (index, then data)
        for _ in range(40):
            got = t.signal("chr1", 15_500_000, 15_600_000, 100)
            if got is not None:
                break
            landed.clear()
            landed.wait(2)
        assert got is not None and np.isfinite(got).any()
    finally:
        wf.remove_listener(landed.set)


def test_whole_file_track_and_session(server, tmp_path):
    root, base = server
    (root / "genes.gff3").write_text(
        "##gff-version 3\nchr1\tsrc\tgene\t100\t900\t.\t+\t.\tID=g1;Name=G1\n"
        "chr1\tsrc\tmRNA\t100\t900\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\tsrc\texon\t100\t900\t.\t+\t.\tParent=t1\n", encoding="utf-8")
    url = f"{base}/genes.gff3"
    t = gt.open_track(Path(url), settings={"label": "Gene models"})
    assert t.kind == gt.KIND_ANNOTATION and t.name == "Gene models"
    assert wf.url_of(t.path) == url
    # a session keeps the address beside the cached path
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "A" * 1000 + "\n")
    sess = tmp_path / "s.rvgb"
    gt.write_session(sess, fa, [t])
    data = gt.load_session_data(sess)      # an IGV session file with our part inside
    assert data["tracks"][0]["url"] == url
    # on another computer (cache gone) the session opens it from the address
    data["tracks"][0]["path"] = str(tmp_path / "elsewhere" / "genes.gff3")
    sess.write_text(json.dumps(data))
    again = gt.read_session(sess)
    assert again["tracks"][0]["path"] == url
    # reopening the cached copy needs no network
    n0 = len(_Handler.requests)
    t2 = gt.open_track(t.path, settings={"label": "Gene models"})
    assert t2.name == "Gene models" and len(_Handler.requests) == n0


def test_vcf_mirror(server):
    pysam = pytest.importorskip("pysam")
    root, base = server
    vcf = root / "v.vcf"
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=5000000>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for k in range(1, 20000):
        lines.append(f"chr1\t{k * 200}\tv{k}\tA\tG\t50\tPASS\t.")
    vcf.write_text("\n".join(lines) + "\n")
    pysam.tabix_index(str(vcf), preset="vcf", force=True)
    t = gt.open_track(f"{base}/v.vcf.gz")
    assert isinstance(t, wt.WebVariantTrack)
    items, _g = t.variants("chr1", 1_000_000, 1_010_000)
    assert len(items) == 50
    assert t.web.fetched_bytes() < t.web.size or t.web.size < wf.FETCH_MIN * 2


def test_no_index_on_server(server):
    root, base = server
    (root / "r.bam").write_bytes(b"\x1f\x8b" + b"\0" * 5000)
    with pytest.raises(gt.TrackError, match="No index"):
        gt.open_track(f"{base}/r.bam")


def test_server_without_ranges_reads_whole_kinds(server):
    root, base = server
    _bigwig(root / "sig.bw")
    _Handler.no_ranges = True
    with pytest.raises(gt.TrackError, match="parts of files"):
        gt.open_track(f"{base}/sig.bw")


def test_bam_mirror_region(server):
    pysam = pytest.importorskip("pysam")
    root, base = server
    bam = root / "r.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 3_000_000}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        rng = np.random.default_rng(1)
        for k in range(60_000):
            a = pysam.AlignedSegment()
            a.query_name = f"r{k}"
            a.query_sequence = "".join(rng.choice(list("ACGT"), 100))
            a.flag = 0
            a.reference_id = 0
            a.reference_start = k * 45
            a.mapping_quality = 60
            a.cigartuples = [(0, 100)]
            a.query_qualities = pysam.qualitystring_to_array(
                "".join(rng.choice(list("#+5?I"), 100)))
            out.write(a)
    pysam.index(str(bam))
    m = wf.open_mirror(f"{base}/r.bam", "bam")
    assert m._names == ["chr1"]
    assert m.ensure_region("chr1", 1_000_000, 1_025_000, wait=True, ahead=0)
    with pysam.AlignmentFile(str(m.path)) as b:
        got = [a.query_name for a in b.fetch("chr1", 1_000_000, 1_025_000)]
    with pysam.AlignmentFile(str(bam)) as b:
        want = [a.query_name for a in b.fetch("chr1", 1_000_000, 1_025_000)]
    assert got == want and got
    assert m.fetched_bytes() < m.size
    assert not wf.mirror_for(m.path).complete
    # the mirror keeps its own time: index and coverage files stay newer
    assert m.path.stat().st_mtime <= Path(m.meta["index"]).stat().st_mtime


def test_cache_limit_drops_least_used(server):
    root, base = server
    for k in range(3):
        _bigwig(root / f"s{k}.bw", chroms=(("chr1", 30_000_000),))
    ms = []
    for k in range(3):
        m = wf.open_mirror(f"{base}/s{k}.bw", "bigwig")
        m.ensure_all()
        ms.append(m)
    with wf._MIRRORS_LOCK:
        wf._MIRRORS.clear()                    # none open in this run
    old = wf.cache_limit()
    try:
        wf._limit = ms[0].size + ms[1].size // 2
        freed = wf.enforce_limit(keep={ms[2].path})
        assert freed > 0
    finally:
        wf._limit = old


def test_hub_parsing(server):
    root, base = server
    (root / "hub").mkdir()
    (root / "hub" / "hub.txt").write_text(
        "hub demo\nshortLabel Demo hub\nlongLabel A demo hub\ngenomesFile genomes.txt\n"
        "email a@b.c\n")
    (root / "hub" / "genomes.txt").write_text(
        "genome hg38\ntrackDb hg38/trackDb.txt\n\n"
        "genome myAsm\ntrackDb myAsm/trackDb.txt\ntwoBitPath myAsm/myAsm.2bit\n"
        "defaultPos chr1:1-1000\ndescription My assembly\n")
    (root / "hub" / "hg38").mkdir()
    (root / "hub" / "hg38" / "trackDb.txt").write_text(
        "track sig\ntype bigWig\nbigDataUrl ../sig.bw\nshortLabel Signal\ncolor 200,0,0\n"
        "windowingFunction Mean\n\n"
        "track comp\ncompositeTrack on\nshortLabel Composite\ntype bigWig\n\n"
        "    track c1\n    parent comp on\n    type bigWig 0 10\n    bigDataUrl c1.bw\n"
        "    shortLabel Child 1\n\n"
        "    track c2\n    parent comp off\n    type bigWig\n    bigDataUrl https://x.org/c2.bw\n"
        "    shortLabel Child 2\n\n"
        "track genes\ntype bigGenePred\nbigDataUrl genes.bb\nshortLabel Genes\n\n"
        "track reads\ntype bam\nbigDataUrl reads.bam\nshortLabel Reads\n\n"
        "track conts\ntype hic\nbigDataUrl x.hic\nshortLabel Contacts\n\n"
        "include more.txt\n")
    (root / "hub" / "hg38" / "more.txt").write_text(
        "track var\ntype vcfTabix\nbigDataUrl v.vcf.gz\nshortLabel Variants\n")
    hub = th.read_hub(f"{base}/hub/hub.txt")
    assert hub.label == "Demo hub" and [g.name for g in hub.genomes] == ["hg38", "myAsm"]
    g = th.load_tracks(hub.genomes[0])
    names = {t.name: t for t in g.all_tracks()}
    assert names["sig"].url == f"{base}/hub/sig.bw" and names["sig"].supported
    assert names["sig"].color_hex() == "#c80000"
    from editbrowser.widgets import web_open as wo
    assert wo._hub_track_settings(names["sig"])["summary"] == "mean"   # windowingFunction
    assert "summary" not in wo._hub_track_settings(names["c1"])
    assert names["comp"].is_container and [c.name for c in names["comp"].children] == ["c1", "c2"]
    assert names["c1"].url == f"{base}/hub/hg38/c1.bw" and names["c1"].visible
    assert not names["c2"].visible
    assert names["reads"].kind == "bam" and names["reads"].supported
    assert names["var"].kind == "vcf"
    assert not names["conts"].supported and "Hi-C" in names["conts"].note
    assert names["genes"].kind == "bigbed"
    asm = hub.genomes[1]
    assert asm.assembly_hub and asm.twobit_url.endswith("/hub/myAsm/myAsm.2bit")


def test_one_file_hub(server):
    root, base = server
    (root / "one.hub.txt").write_text(
        "hub one\nshortLabel One\nlongLabel One file\nuseOneFile on\nemail a@b.c\n\n"
        "genome hg19\n\ntrack t1\ntype bigWig\nbigDataUrl t1.bw\nshortLabel T1\n")
    hub = th.read_hub(f"{base}/one.hub.txt")
    assert hub.genomes[0].name == "hg19"
    assert [t.name for t in hub.genomes[0].tracks] == ["t1"]


def test_links():
    k = th.parse_link("https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr7:"
                      "155592223-155605565&hubUrl=https://x.org/hub.txt")
    assert (k.kind, k.db, k.position, k.hubs) == ("ucsc", "hg38", "chr7:155592223-155605565",
                                                  ["https://x.org/hub.txt"])
    assert th.parse_link("https://genome.ucsc.edu/s/someone/mySession").kind == "session"
    assert th.parse_link("https://genome.ucsc.edu/cgi-bin/hgTracks?hgsid=123_abc").kind == "session"
    assert th.parse_link("https://x.org/a/hub.txt").kind == "hub"
    assert th.parse_link("https://x.org/a/myHub.txt").kind == "hub"
    assert th.parse_link("https://x.org/g/genome.fa.gz").kind == "genome"
    assert th.parse_link("https://x.org/a/reads.bam").kind == "track"
    k = th.parse_link("GCF_000001405.40")
    assert k.kind == "hub" and k.url.endswith("/hubs/GCF/000/001/405/GCF_000001405.40/hub.txt")
    k = th.parse_link("https://genome.ucsc.edu/cgi-bin/hgTracks?genome=GCA_021951015.1")
    assert k.kind == "ucsc" and k.hubs and k.hubs[0].endswith("GCA_021951015.1/hub.txt")


def test_genome_download_unzips(server):
    root, base = server
    seq = ">chr1\n" + "ACGT" * 250 + "\n>chr2\n" + "GG" * 100 + "\n"
    with gzip.open(root / "g.fa.gz", "wt") as fh:
        fh.write(seq)
    p = wf.download_genome(f"{base}/g.fa.gz")
    assert p.name == "g.fa" and p.read_text() == seq
    ix = gt.fasta_index(p)
    assert ix["chr1"].length == 1000
    # second time: from the cache, no request
    n0 = len(_Handler.requests)
    assert wf.download_genome(f"{base}/g.fa.gz") == p
    assert len(_Handler.requests) == n0


# --------------------------------------------------------------------------- windows


@pytest.fixture()
def qapp():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def test_open_dialog_and_hub_picker(server, qapp, tmp_path):
    from editbrowser.widgets import web_open as wo

    root, base = server
    _bigwig(root / "sig.bw")
    (root / "hub.txt").write_text(
        "hub h\nshortLabel H\nlongLabel Hub\nuseOneFile on\nemail a@b.c\n\n"
        "genome asm1\ntwoBitPath asm1.2bit\ndefaultPos chr1:1000-2000\n\n"
        "track sig\ntype bigWig\nbigDataUrl sig.bw\nshortLabel My signal\ncolor 0,0,255\n\n"
        "track hic\ntype hic\nbigDataUrl a.hic\nshortLabel Contacts\n\n"
        "track maf\ntype bigMaf\nbigDataUrl a.maf.bb\nshortLabel Net\n")
    d = wo.OpenFromWebDialog(None, f"{base}/hub.txt\n\n# note\n{base}/sig.bw\n", wo.TRACKS)
    assert d.lines() == [f"{base}/hub.txt", f"{base}/sig.bw"]
    plan = wo.resolve(d.lines(), "asm1", lambda *_: None, lambda: False, wo.TRACKS)
    assert len(plan.hubs) == 1 and plan.tracks == [(f"{base}/sig.bw", {})]
    hub, g = plan.hubs[0]
    h = wo.HubTracksDialog(None, hub, g, genome_open=True, mode=wo.TRACKS)
    assert not h.open_genome.isChecked()             # Add tracks never opens a genome
    # Open genome: one address; an assembly hub opens its genome; a track file is
    # pointed to Add tracks, a genome address in Add tracks to Open genome
    gd = wo.OpenFromWebDialog(None, f"{base}/hub.txt\n{base}/sig.bw", wo.GENOME)
    assert gd.lines() == [f"{base}/hub.txt"]
    gplan = wo.resolve(gd.lines(), "", lambda *_: None, lambda: False, wo.GENOME)
    gh = wo.HubTracksDialog(None, *gplan.hubs[0], genome_open=False, mode=wo.GENOME)
    assert gh.open_genome.isChecked() and not gh.open_genome.isVisible()
    note = wo.resolve([f"{base}/sig.bw"], "", lambda *_: None, lambda: False, wo.GENOME)
    assert not note.tracks and "Add tracks from the web" in note.notes[0]
    note = wo.resolve([f"{base}/g.fa.gz"], "x", lambda *_: None, lambda: False, wo.TRACKS)
    assert not note.genome_url and "Open from the web" in note.notes[0]
    chosen = h.chosen()
    assert [t.name for t in chosen] == ["sig"]       # Hi-C and bigMaf are grey
    assert not [t for t in g.all_tracks() if t.name == "maf"][0].supported
    h._apply_filter("contact")
    assert h.tree.topLevelItem(0).isHidden() and not h.tree.topLevelItem(1).isHidden()
    # genome + tracks become a session beside the genome
    fa = tmp_path / "asm1.fa"
    fa.write_text(">chr1\n" + "A" * 5000 + "\n")
    plan.session_name = "H"
    plan.position = "chr1:1000-2000"
    plan.tracks = [(f"{base}/sig.bw", {"label": "My signal", "color": "#0000ff"})]
    wo._open_genome_with_tracks(None, fa, plan)
    sess = tmp_path / "H_browser.ebsession"      # a working session until saved
    data = gt.read_session(sess)
    assert data["tracks"][0]["path"] == f"{base}/sig.bw" and data["locus"] == "chr1:1000-2000"
    t = gt.open_track(Path(data["tracks"][0]["path"]), settings=data["tracks"][0]["settings"])
    assert t.name == "My signal" and t.settings["color"] == "#0000ff"


def test_addresses_in_pasted_text():
    from editbrowser.widgets import web_open as wo

    text = 'see <https://a.org/x.bam>, and "https://b.org/hub.txt"; GCF_000001405.40 x'
    assert wo.addresses_in(text) == ["https://a.org/x.bam", "https://b.org/hub.txt",
                                     "GCF_000001405.40"]


def test_cache_dialog(server, qapp):
    from editbrowser.widgets import web_open as wo

    d = wo.WebCacheDialog(None)
    d.limit.setValue(5)
    d._save()
    assert wf.cache_limit() == 5 * 1024 ** 3


def _make_bam(path: Path, n: int = 60_000) -> None:
    pysam = pytest.importorskip("pysam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 3_000_000}]}
    rng = np.random.default_rng(1)
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k in range(n):
            a = pysam.AlignedSegment()
            a.query_name = f"r{k}"
            a.query_sequence = "".join(rng.choice(list("ACGT"), 100))
            a.flag = 16 if k % 3 else 0
            a.reference_id = 0
            a.reference_start = k * 45
            a.mapping_quality = 60
            a.cigartuples = [(0, 100)]
            a.query_qualities = pysam.qualitystring_to_array(
                "".join(rng.choice(list("#+5?I"), 100)))
            out.write(a)
    pysam.index(str(path))


def test_web_bam_track_with_the_compiled_reader(server):
    if not gt.rust_active():
        pytest.skip("compiled helpers not built")
    root, base = server
    _make_bam(root / "r.bam")
    t = gt.open_track(Path(f"{base}/r.bam"))
    assert isinstance(t, wt.WebBamTrack) and isinstance(t, gt.IndexedBamTrack)
    local = gt.IndexedBamTrack(root / "r.bam")
    for tile in (40, 41, 80):
        got, _tr = t._tile("chr1", tile)
        want, _tr2 = local._tile("chr1", tile)
        assert [it.start for it in got] == [it.start for it in want] and len(got)
    assert t.web.fetched_bytes() < t.web.size
    assert t._fixed_params("chr1") is None          # not all here: rows as tiles come
    assert gt.load_bam_caches(t.path)[0] is None


def test_web_bam_drawing_never_waits_on_the_network(server):
    if not gt.rust_active():
        pytest.skip("compiled helpers not built")
    root, base = server
    _make_bam(root / "r.bam")
    t = gt.open_track(f"{base}/r.bam")
    t.web.drop_data()
    _Handler.delay = 0.5
    t0 = time.monotonic()
    got = t._tile("chr1", 90, deadline=time.monotonic() + 0.015)
    assert got is None and time.monotonic() - t0 < 0.2
    _Handler.delay = 0.0
    for _ in range(100):
        got = t._tile("chr1", 90, deadline=time.monotonic() + 0.05)
        if got is not None:
            break
        time.sleep(0.05)
    assert got is not None and len(got[0])


# --------------------------------------------------------------------------- web genomes


def _seq(n: int, seed: int) -> str:
    rng = np.random.default_rng(seed)
    return np.frombuffer(b"ACGT", dtype=np.uint8)[rng.integers(0, 4, n)].tobytes().decode()


def _write_2bit_fast(path: Path, recs: dict[str, str]) -> None:
    """A .2bit (N runs recorded, no mask blocks), packed with numpy."""
    import struct

    names = list(recs)
    head = 16 + sum(1 + len(n) + 4 for n in names)
    lut = np.zeros(256, dtype=np.uint8)
    for ch, v in zip(b"TCAGN", (0, 1, 2, 3, 0), strict=True):
        lut[ch] = v
    bodies, offs, pos = [], [], head
    for n in names:
        s = recs[n]
        a = np.frombuffer(s.encode(), dtype=np.uint8)
        isn = a == ord("N")
        edges = np.flatnonzero(np.diff(np.concatenate(([0], isn.astype(np.int8), [0]))))
        starts, ends = edges[0::2], edges[1::2]
        codes = lut[a]
        pad = (-len(codes)) % 4
        codes = np.concatenate([codes, np.zeros(pad, dtype=np.uint8)]).reshape(-1, 4)
        packed = (codes[:, 0] << 6 | codes[:, 1] << 4 | codes[:, 2] << 2 | codes[:, 3])
        body = (struct.pack("<II", len(s), len(starts))
                + starts.astype("<u4").tobytes() + (ends - starts).astype("<u4").tobytes()
                + struct.pack("<II", 0, 0) + packed.astype(np.uint8).tobytes())
        offs.append(pos)
        pos += len(body)
        bodies.append(body)
    with open(path, "wb") as fh:
        fh.write(struct.pack("<IIII", 0x1A412743, 0, len(names), 0))
        for n, o in zip(names, offs, strict=True):
            fh.write(bytes([len(n)]) + n.encode() + struct.pack("<I", o))
        for b in bodies:
            fh.write(b)


def _genome_recs() -> dict[str, str]:
    c1 = _seq(12_000_000, 1)
    c1 = c1[:5_000_000] + "N" * 1000 + c1[5_001_000:]
    return {"chr1": c1, "chr2": _seq(6_000_000, 2), "chrM": _seq(16_569, 3)}


def test_web_2bit_opens_without_downloading_it(server):
    from editbrowser.backends import web_genome as wg

    root, base = server
    recs = _genome_recs()
    _write_2bit_fast(root / "g.2bit", recs)
    size = (root / "g.2bit").stat().st_size
    p = wg.open_genome(f"{base}/g.2bit")
    m = wf.mirror_for(p)
    assert m is not None and not m.complete
    ix = gt.fasta_index(p)
    assert {n: e.length for n, e in ix.items()} == {n: len(s) for n, s in recs.items()}
    opened = m.fetched_bytes()
    assert opened < size / 2, (opened, size)      # header + each record's first bytes
    got = gt.fetch_sequence(p, ix["chr1"], 4_999_990, 5_001_010)
    assert got == recs["chr1"][4_999_990:5_001_010]
    assert got[10:1010] == "N" * 1000
    assert gt.fetch_sequence(p, ix["chr2"], 3_000_000, 3_000_050) == \
        recs["chr2"][3_000_000:3_000_050]
    assert m.fetched_bytes() - opened < 3 * 1024 * 1024
    assert not wg.sequence_is_local(p, ix["chr1"])
    # opened again: reused, nothing fetched but the size checks
    n0 = len(_Handler.requests)
    assert wg.open_genome(f"{base}/g.2bit") == p
    assert len(_Handler.requests) - n0 <= 2         # size checks only


def test_web_2bit_lengths_from_chrom_sizes(server):
    from editbrowser.backends import web_genome as wg

    root, base = server
    recs = _genome_recs()
    _write_2bit_fast(root / "g.2bit", recs)
    (root / "g.chrom.sizes").write_text("".join(f"{n}\t{len(s)}\n" for n, s in recs.items()))
    p = wg.open_genome(f"{base}/g.2bit")
    assert any(r[0].endswith("g.chrom.sizes") for r in _Handler.requests)
    m = wf.mirror_for(p)
    # only the header and the end were fetched: the lengths came from chrom.sizes
    assert m.fetched_bytes() <= wf.HEADER_BYTES + 2 * wf.BLOCK
    assert gt.fasta_index(p)["chr2"].length == 6_000_000


def test_web_fasta_with_fai_and_bgzip(server):
    from editbrowser.backends import seq_files as sf
    from editbrowser.backends import web_genome as wg

    root, base = server
    recs = {"chr1": _seq(3_000_000, 4), "chr2": _seq(2_000_000, 5)}
    fa = root / "g.fa"
    with open(fa, "w") as fh:
        for n, s in recs.items():
            fh.write(f">{n}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    gt.fasta_index(fa)                                 # writes g.fa.fai
    p = wg.open_genome(f"{base}/g.fa")
    m = wf.mirror_for(p)
    assert m is not None and not m.complete
    ix = gt.fasta_index(p)
    assert ix["chr2"].length == 2_000_000
    assert gt.fetch_sequence(p, ix["chr2"], 1_500_000, 1_500_200) == \
        recs["chr2"][1_500_000:1_500_200]
    assert m.fetched_bytes() < fa.stat().st_size / 2
    # bgzip + .fai + .gzi
    bgz = sf.make_bgzip_copy(fa, root / "h.fa.gz")
    gt.fasta_index(bgz)                                # .fai + .gzi
    assert (root / "h.fa.gz.gzi").is_file()
    q = wg.open_genome(f"{base}/h.fa.gz")
    mq = wf.mirror_for(q)
    assert mq is not None and not mq.complete
    ixq = gt.fasta_index(q)
    assert gt.fetch_sequence(q, ixq["chr1"], 2_000_000, 2_000_300) == \
        recs["chr1"][2_000_000:2_000_300]
    assert mq.fetched_bytes() <= wf.HEADER_BYTES + 2 * wf.FETCH_MIN  # header + one piece


def test_web_fasta_without_index_is_downloaded_whole(server):
    from editbrowser.backends import web_genome as wg

    root, base = server
    (root / "x.fa").write_text(">a\n" + "ACGT" * 100 + "\n")
    with gzip.open(root / "y.fa.gz", "wt") as fh:      # plain gzip, not bgzip
        fh.write(">b\n" + "GGCC" * 100 + "\n")
    p = wg.open_genome(f"{base}/x.fa")
    assert wf.mirror_for(p) is None and p == wf.genome_path(f"{base}/x.fa")
    q = wg.open_genome(f"{base}/y.fa.gz")
    assert q.name == "y.fa" and gt.fasta_index(q)["b"].length == 400


def test_browser_gets_web_bases_in_the_background(server, qapp):
    """qian 2026-12-10: a web genome fetches bases only where they are looked at
    (a view of 2 Mb or less, or a stretch something reads), never a whole
    chromosome just because it was opened."""
    from types import SimpleNamespace

    from PySide6.QtCore import QObject, Signal

    from editbrowser.backends import web_genome as wg
    from editbrowser.widgets import web_open as wo

    root, base = server
    recs = _genome_recs()
    _write_2bit_fast(root / "g.2bit", recs)
    p = wg.open_genome(f"{base}/g.2bit")
    e = gt.fasta_index(p)["chr2"]
    model = SimpleNamespace(reference="", ref_id="chr2")
    drawn = []
    span = [(0, 10_000_000)]

    class Canvas(QObject):
        viewChanged = Signal()

        def __init__(self):
            super().__init__()
            self.model = model
            self.tracks = []

        def visible_span(self):
            return span[0]

        def _tracks_changed(self):
            drawn.append("tiles")

        def viewport(self):
            return SimpleNamespace(update=lambda: drawn.append("update"))

    class Panel:
        pass

    panel = Panel()
    panel._contig_models = {"chr2": model}
    panel.canvas = Canvas()
    n = len(recs["chr2"])
    t0 = time.perf_counter()
    ref = wo.web_sequence_later(panel, p, e)
    assert time.perf_counter() - t0 < 0.5                # at once, no waiting
    assert isinstance(ref, wg.PartRef) and len(ref) == n and not ref.known
    assert set(ref) <= {"N"}
    model.reference = ref
    before = len(_Handler.requests)
    for _ in range(20):                                  # a wide view: nothing fetched
        qapp.processEvents()
        time.sleep(0.02)
    assert len(_Handler.requests) == before and model.reference is ref

    def wait(test):
        deadline = time.time() + 30
        while not test() and time.time() < deadline:
            qapp.processEvents()
            time.sleep(0.02)

    a, b = 1000, 1100                                    # zoomed in: the view comes
    span[0] = (a, b)
    panel.canvas.viewChanged.emit()
    wait(lambda: model.reference.is_known(a, b))
    got = model.reference
    assert got[a:b] == recs["chr2"][a:b] and drawn[:2] == ["tiles", "update"]
    if n > 3 * wg.PART_BLOCK:
        assert not got.complete                          # not the whole chromosome
    # reading a stretch that is not here asks for it
    far = n - 50
    if not got.is_known(far, n):
        assert got[far:n] == "N" * 50
        wait(lambda: model.reference.is_known(far, n))
    assert model.reference[far:n] == recs["chr2"][far:n]
    # a local genome is left alone
    assert wo.web_sequence_later(panel, root / "g.2bit", e) is None


def test_whole_genome_work_asks_then_downloads(server, qapp, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from editbrowser.backends import web_genome as wg
    from editbrowser.widgets import web_open as wo

    root, base = server
    _write_2bit_fast(root / "g.2bit", {"c": _seq(16_000_000, 7)})
    p = wg.open_genome(f"{base}/g.2bit")
    asked = []
    monkeypatch.setattr(QMessageBox, "question",
                        lambda *a, **k: asked.append(a[2]) or QMessageBox.StandardButton.No)
    assert wo.whole_genome_ready(None, p) is False
    assert "not on this computer" in asked[0]
    monkeypatch.setattr(QMessageBox, "question",
                        lambda *a, **k: QMessageBox.StandardButton.Yes)
    assert wo.whole_genome_ready(None, p) is True
    assert wf.mirror_for(p).complete and wg.missing_bytes(p) == 0
    assert wo.whole_genome_ready(None, p) is True        # nothing to ask now


def test_ensure_waits_for_pieces_another_fetch_started_first(server):
    """A region whose first blocks a read-ahead was already fetching: ensure must
    wait for those too (gnomAD VCF read holes before this was fixed)."""
    root, base = server
    data = np.random.default_rng(3).integers(0, 255, 6 * 1024 * 1024, dtype=np.uint8)
    (root / "x.bin").write_bytes(data.tobytes())
    info = wf.probe(f"{base}/x.bin")
    path = wf.mirror_path(f"{base}/x.bin")
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as fh:
        fh.truncate(info["size"])
    wf._write_meta(path, {"url": f"{base}/x.bin", "size": info["size"], "made": time.time()})
    m = wf.mirror_for(path)
    _Handler.delay = 1.0
    m.prefetch([(1024 * 1024, 2 * 1024 * 1024)])          # the start of the region, slow
    time.sleep(0.2)
    _Handler.delay = 0.0
    assert m.ensure([(1024 * 1024, 4 * 1024 * 1024)], wait=True)
    assert m.have(1024 * 1024, 4 * 1024 * 1024)
    with open(path, "rb") as fh:
        fh.seek(1024 * 1024)
        assert fh.read(3 * 1024 * 1024) == data[1024 * 1024:4 * 1024 * 1024].tobytes()


def test_common_genomes_open_with_one_click(qapp, monkeypatch):
    from editbrowser.widgets import common_genomes as cg
    from editbrowser.widgets import web_open as wo

    names = [g.name for g in cg.COMMON_GENOMES]
    assert names == ["Human", "Mouse", "Rat", "Zebrafish", "Fruit fly", "Worm", "Yeast",
                     "Arabidopsis", "Rice", "Maize", "Wheat", "Soybean", "Tomato"]
    for g in cg.COMMON_GENOMES:
        assert g.icon and g.tracks and all(wf.is_url(u) for u, _l in g.tracks)
        if g.group == cg.PLANTS:
            assert g.genome_url == (f"{cg.UCSC}/hubs/{g.db[:3]}/{g.db[4:7]}/{g.db[7:10]}/"
                                    f"{g.db[10:13]}/{g.db}/{g.db}.2bit")
        else:
            assert g.genome_url.endswith(f"/{g.db}/bigZips/{g.db}.2bit")
    rice = next(g for g in cg.COMMON_GENOMES if g.name == "Rice")
    assert rice.tracks[0][0].endswith(
        "/hubs/GCF/001/433/935/GCF_001433935.1/bbi/GCF_001433935.1_IRGSP-1.0.ncbiRefSeq.bb")
    got = []
    monkeypatch.setattr(wo, "_after_resolve", lambda win, plan, err: got.append(plan))
    from editbrowser.backends import genome_catalog as gcat

    def no_list(url, cancel=None, progress=None):
        raise wf.WebError("offline")

    monkeypatch.setattr(gcat, "tracks_for", no_list)      # the card's own tracks only
    monkeypatch.setattr(wo, "run_with_progress", lambda parent, title, heading, fn, done:
                        done(fn(lambda *a: None, lambda: False), ""))
    monkeypatch.setattr(wo.OpenFromWebDialog, "exec", lambda self: (
        self.tiles.tiles[0].click(), self.result())[1])
    wo.open_from_web(None, "", wo.GENOME)
    plan = got[0]
    assert plan.mode == wo.GENOME and plan.genome_url.endswith("hg38.2bit")
    assert [st["label"] for _u, st in plan.tracks][0] == "GENCODE genes"
    assert plan.position.startswith("chr17:")
    d = wo.OpenFromWebDialog(None, "", wo.GENOME)
    assert d.tiles.width() <= cg.GenomeTiles.PER_ROW * cg.GenomeTile.W + 7 * 6   # 8 cards
    d.close()


def test_common_genome_icons(qapp):
    """The built-in cards show colour Noto Emoji pictures (qian liked the emoji look,
    2026-12-09), bundled so they look the same everywhere; the grid also offers line
    icons (Lucide / Tabler / own, licences in
    assets/species/LICENSES.txt), drawn in white."""
    from editbrowser.widgets import common_genomes as cg

    assert all(cg.is_colour_icon(g.icon) for g in cg.COMMON_GENOMES)
    assert "Noto Emoji" in (cg.ICON_DIR / "LICENSES.txt").read_text()
    names = cg.icon_names()
    assert names[:3] == ["noto-human", "noto-person", "noto-mouse"] and "human" in names
    for g in cg.COMMON_GENOMES:
        img = cg.icon_image(g.icon, 22, "#ffffff", 2.0)
        assert img is not None and sum(
            img.pixelColor(x, y).alpha() > 0 for x in range(0, 44, 2)
            for y in range(0, 44, 2)) > 40, g.icon
    for n in [n for n in names if not n.startswith("noto-")]:
        img = cg.icon_image(n, 28, "#ffffff", 2.0)
        assert img is not None and not img.isNull() and img.width() == 56
        whites = sum(1 for x in range(0, 56, 2) for y in range(0, 56, 2)
                     if img.pixelColor(x, y).alpha() > 200
                     and img.pixelColor(x, y).name() == "#ffffff")
        assert whites > 10, n
    assert cg.icon_image("no-such-icon", 28) is None and cg.icon_image("🧑", 28) is None


def test_common_genomes_are_the_users_to_change(qapp, tmp_path, monkeypatch):
    """qian 2026-12-09: people add cards (genome, tracks, own picture), edit,
    remove and reorder them; Restore goes back to the original list."""
    from PySide6.QtGui import QColor, QImage

    from editbrowser.widgets import common_genomes as cg
    from editbrowser.widgets import web_open as wo

    assert not cg.is_customised() and len(cg.genome_list()) == len(cg.COMMON_GENOMES)
    pic = tmp_path / "barley.png"
    im = QImage(40, 40, QImage.Format.Format_ARGB32)
    im.fill(QColor("orange"))
    im.save(str(pic))
    d = cg.CommonGenomesDialog(None, new=cg.new_genome("https://ex.org/barley.fa.gz"))
    assert d.name.text() == "barley" and d.genome.text() == "https://ex.org/barley.fa.gz"
    d.name.setText("Barley")
    d.name.textEdited.emit("Barley")
    d.tracks.setPlainText("https://ex.org/genes.bb  Barley genes\nhttps://ex.org/r.bw")
    d._set_icon(str(pic))
    d.list.setCurrentRow(0)
    d._move(1)                                   # Human after Mouse
    d.list.setCurrentRow([g.name for g in d.genomes].index("Worm"))
    d._remove()
    d.accept()
    got = cg.genome_list()
    names = [g.name for g in got]
    assert names[:2] == ["Mouse", "Human"] and "Worm" not in names and names[-1] == "Barley"
    barley = got[-1]
    assert barley.tracks == [("https://ex.org/genes.bb", "Barley genes"),
                             ("https://ex.org/r.bw", "")]
    assert barley.icon == str(pic) and cg.icon_image(barley.icon, 28) is not None
    assert not cg.needs_resolve(barley)
    plan = cg.plan_for(barley)
    assert plan.genome_url == "https://ex.org/barley.fa.gz" and len(plan.tracks) == 2
    # the tiles show the user's list, with an Add tile
    tiles = cg.GenomeTiles(None)
    assert [t.genome.name for t in tiles.tiles] == names and tiles.add_tile is not None
    tiles.grab()                                 # paints the picture tile
    # a GenArk accession is read first, then the user's tracks are added
    acc = cg.CommonGenome("Barley 2", "", "", "#5d8a3a", [("https://ex.org/g.bb", "G")],
                          genome="GCF_904849725.1")
    assert cg.needs_resolve(acc)
    monkeypatch.setattr(wo, "resolve", lambda lines, cur, p, c, mode: (
        setattr(pl := wo.Plan(), "genome_url", "https://ex.org/x.2bit"), pl)[1])
    plan = wo._resolve_common(acc, "", lambda *a: None, lambda: False)
    assert plan.genome_url.endswith("x.2bit") and plan.tracks[0][0] == "https://ex.org/g.bb"
    # Restore this genome: one built-in card back as it came, the rest kept
    d = cg.CommonGenomesDialog(None, select=1)          # Human, now second
    assert d._current().name == "Human" and not d.reset_btn.isEnabled()
    d.genome.setText("https://ex.org/my_hg38.fa.gz")
    d.genome.textEdited.emit("x")
    d.tracks.setPlainText("")
    assert d.reset_btn.isEnabled()
    d._reset_one()
    assert d._current().genome_url.endswith("hg38.2bit") and len(d._current().tracks) == 3
    assert not d.reset_btn.isEnabled()
    d.list.setCurrentRow(len(d.genomes) - 1)            # Barley: the user's own
    assert d._current().name == "Barley" and not d.reset_btn.isEnabled()
    d.accept()
    assert [g.name for g in cg.genome_list()][-1] == "Barley"
    # Opens at: a note says how wide the place is, and a wrong one is not saved
    d = cg.CommonGenomesDialog(None, select=1)
    d.position.setText("chr17:7,661,779-7,687,5385")      # qian's typo: 69 Mb
    assert "69.2 Mb" in d.position_note.text() and "check" in d.position_note.text()
    d.position.setText("chr17:7,661,779-7,687,538")
    assert d.position_note.text() == "Shows 25.8 kb of chr17"
    d.position.setText("chr17: somewhere")
    d.position.textEdited.emit("x")
    assert not d._check_position()
    d.accept()
    assert d.result() != d.DialogCode.Accepted and d._current().name == "Human"
    d.reject()
    # Restore the original list
    d = cg.CommonGenomesDialog(None)
    d._restore()
    d.accept()
    assert not cg.is_customised() and [g.name for g in cg.genome_list()][0] == "Human"


def test_an_error_while_drawing_never_leaves_the_painter_open(qapp, tmp_path, capsys):
    """qian 2026-12-08: the app ended after "endPaint() called with active painter"
    with a big web BAM. A guarded paintEvent logs the error and goes on."""
    from PySide6.QtGui import QPainter
    from PySide6.QtWidgets import QWidget

    from editbrowser.widgets import web_open as wo

    class Boom(BaseException):          # like a Rust panic: not an Exception
        pass

    class W(QWidget):
        calls = 0

        def paintEvent(self, event):  # noqa: N802
            p = QPainter(self)
            W.calls += 1
            p.fillRect(self.rect(), "white")
            if W.calls == 1:
                raise Boom("broken piece")

    wf.set_cache_root(tmp_path / "cache")
    try:
        wo._guard_paint(W, "drawing (test)")
        w = W()
        w.resize(50, 50)
        w.show()
        w.repaint()                       # raises inside: must not escape
        qapp.processEvents()
        time.sleep(0.3)
        qapp.processEvents()
        w.repaint()
        assert W.calls >= 2
        log = (tmp_path / "cache" / wo.ERROR_LOG).read_text()
        assert "broken piece" in log and "drawing (test)" in log
        w.close()
    finally:
        wf.set_cache_root(None)


def _gp_rows(chrom: str, n: int, tag: str) -> list:
    out = []
    rng = np.random.default_rng(len(tag) + ord(tag[0]))
    for i in range(n):
        a = 1000 + i * 200
        junk = rng.integers(97, 123, 40, dtype=np.uint8).tobytes().decode()
        out.append([chrom, str(a), str(a + 150), f"{tag}{i}_{junk}", "0", "+",
                    str(a), str(a + 150), "0", "2", "50,50,", "0,100,", f"{tag}{i}",
                    "cmpl", "cmpl", "0,1,", "coding", f"E{tag}{i}", f"{tag}{i}",
                    "protein_coding"])
    return out


def test_web_bigbed_reads_one_sequence_in_pieces(server, qapp):
    from tests.test_file_formats import GENEPRED_AS, write_bigbed

    root, base = server
    rows = _gp_rows("chr1", 25000, "a") + _gp_rows("chr2", 25000, "b") + \
        _gp_rows("chr3", 25000, "c")
    write_bigbed(root / "genes.bb", [("chr1", 6_000_000), ("chr2", 6_000_000),
                                     ("chr3", 6_000_000)], rows, GENEPRED_AS, 20)
    size = (root / "genes.bb").stat().st_size
    assert size > 3 * wf.HEADER_BYTES
    t = gt.open_track(f"{base}/genes.bb")
    assert type(t).__name__ == "WebBigBedTrack" and t.bed_kind == "genepred"
    assert t.web.fetched_bytes() < size / 2          # header and tree only
    # the window thread: empty at once, read by a worker, then drawn again
    v0 = t.layout_version("chr2", 0, 10)
    t0 = time.perf_counter()
    assert t.fetch("chr2", 0, 6_000_000) == []
    assert time.perf_counter() - t0 < 0.5
    assert not t.tile_complete("chr2", 0, 10)
    for _ in range(200):
        if t.tile_complete("chr2", 0, 10):
            break
        time.sleep(0.02)
    assert t.layout_version("chr2", 0, 10) != v0
    names = {it.name for it, _r in t.fetch("chr2", 0, 6_000_000)}
    assert "b5" in names and "a5" not in names
    assert t.web.fetched_bytes() < size * 0.8        # chr3 never fetched


def test_web_tabix_gff_reads_one_sequence_in_pieces(server):
    pysam = pytest.importorskip("pysam")
    root, base = server
    lines = []
    rng = np.random.default_rng(5)
    for c in ("chr1", "chr2", "chr3"):
        for i in range(22000):
            a = 1000 + i * 300
            gid = f"{c}g{i}"
            note = rng.integers(97, 123, 60, dtype=np.uint8).tobytes().decode()
            lines.append(f"{c}\tt\tgene\t{a}\t{a + 200}\t.\t+\t.\tID={gid};Name={gid};"
                         f"note={note}")
            lines.append(f"{c}\tt\tmRNA\t{a}\t{a + 200}\t.\t+\t.\tID={gid}.t1;Parent={gid}")
            lines.append(f"{c}\tt\texon\t{a}\t{a + 200}\t.\t+\t.\tParent={gid}.t1")
    plain = root / "genes.gff3"
    plain.write_text("##gff-version 3\n" + "\n".join(lines) + "\n")
    out = Path(pysam.tabix_index(str(plain), preset="gff", force=True))
    size = out.stat().st_size
    assert size > 3 * wf.HEADER_BYTES
    got = []

    def run():
        t = gt.open_track(f"{base}/{out.name}")
        got.append(type(t).__name__)
        got.append(t.web.fetched_bytes())
        got.append({it.name for it, _r in t.fetch("chr2", 0, 7_000_000)})
        got.append(t.web.fetched_bytes())

    th = threading.Thread(target=run)
    th.start()
    th.join()
    assert got[0] == "WebTabixTrack"
    assert got[1] < size / 2
    assert "chr2g5" in got[2] and "chr1g5" not in got[2]
    assert got[3] < size * 0.8


def test_web_tabix_without_index_is_read_whole(server):
    root, base = server
    with gzip.open(root / "x.gff3.gz", "wt") as fh:
        fh.write("##gff-version 3\nchr1\tt\tgene\t10\t100\t.\t+\t.\tID=g1\n")
    t = gt.open_track(f"{base}/x.gff3.gz")
    assert type(t).__name__ != "WebTabixTrack"
    assert wf.mirror_for(t.path) is None


def test_several_links_at_once(qapp):
    from editbrowser.widgets import web_open as wo

    a, b, c = ("https://x.org/a.bb", "https://x.org/b.bw",
               "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chr1:1,000-2,000")
    assert wo.addresses_in(f"{a},{b} {c}") == [a, b, c]
    wo.remember_addresses(["https://x.org/r1.bam", "https://x.org/r2.vcf.gz"], wo.TRACKS)
    d = wo.OpenFromWebDialog(None, f"{a}, {b}\n{c}", wo.TRACKS)
    d.recent.item(0).setSelected(True)
    d.recent.item(1).setSelected(True)
    got = d.lines()
    assert got[:3] == [a, b, c]
    assert {"https://x.org/r1.bam", "https://x.org/r2.vcf.gz"} <= set(got)
    d.close()


def test_one_bad_address_does_not_stop_the_others(server, monkeypatch):
    from editbrowser.widgets import web_open as wo

    root, base = server
    monkeypatch.setattr(th, "read_hub", lambda u: (_ for _ in ()).throw(ValueError("bad hub")))
    plan = wo.resolve([f"{base}/hub.txt", f"{base}/a.bw", f"{base}/b.bb"], "hg38",
                      lambda *a: None, lambda: False, wo.TRACKS)
    assert [u for u, _s in plan.tracks] == [f"{base}/a.bw", f"{base}/b.bb"]
    assert any("bad hub" in n for n in plan.notes)


# --------------------------------------------------------------------------- sessions


def _cached_web_genome(url: str) -> Path:
    """A genome 'downloaded' from ``url`` into the web cache (with its .ebweb)."""
    dest = wf.genome_path(url)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(">chr1\n" + "ACGT" * 1000 + "\n")
    wf._write_meta(dest, {"url": url, "size": dest.stat().st_size, "genome": True})
    return dest


def test_online_sessions_live_outside_the_cache(server, qapp, tmp_path):
    """qian 2026-12-09: a session whose genome is a web address is an online session,
    kept in its own folder (never the web cache); the Sessions list shows Local and
    Online groups; one whose genome is gone from the cache opens it again."""
    from editbrowser.backends import web_sessions as wsx
    from editbrowser.widgets import genome_browser_window as gbw
    from editbrowser.widgets import web_open as wo
    from editbrowser.widgets.sessions_panel import SessionsPanel, session_tip_lines

    root, base = server
    wsx.set_online_dir(tmp_path / "online")
    wsx._auto = None                                  # noqa: SLF001 - per-test settings
    # one made by an earlier version on opening a genome: hidden, kept on disk
    (tmp_path / "online").mkdir()
    earlier = tmp_path / "online" / "Mouse mm39.rvgb"
    earlier.write_text("{}")
    try:
        _bigwig(root / "sig.bw")
        url = f"{base}/g/asm1.fa"
        fa = _cached_web_genome(url)
        plan = wo.Plan()
        plan.session_name = "My web genome"
        plan.tracks = [(f"{base}/sig.bw", {"label": "Signal"})]
        got = []

        class _Win:
            class genomeRequested:  # noqa: N801
                @staticmethod
                def emit(p):
                    got.append(p)

        wo._open_genome_with_tracks(_Win, fa, plan)
        work = got[0]
        # opening is not saving (qian 2026-12-09): a working session, not listed
        assert work == tmp_path / "online" / "My web genome_browser.ebsession"
        assert gbw.is_working_session(work) and wsx.is_online_session(work)
        wsx.hide_earlier_auto_sessions()
        assert gbw.is_working_session(earlier) and earlier.is_file()
        sess = tmp_path / "online" / "My web genome.rvgb"      # saved by the user
        sess.write_text(work.read_text())
        wsx.forget_auto(sess)
        assert not gbw.is_working_session(sess)
        assert wsx.is_online_session(sess) and wsx.genome_url_of(sess) == url
        assert any(url in line for line in session_tip_lines(sess))
        # a local session beside a local genome
        local_fa = tmp_path / "local.fa"
        local_fa.write_text(">c\nACGT\n")
        local = tmp_path / "mine.rvgb"
        gt.write_session(local, local_fa, [{"path": f"{base}/sig.bw"}])
        assert not wsx.is_online_session(local)
        # an online session an older version saved in the cache moves out
        old = fa.with_name("Old one.rvgb")
        gt.write_session(old, fa, [])
        for p in (sess, local, old, work, earlier):
            gbw.remember_session(p)
        panel = SessionsPanel()
        panel.refresh(None)
        moved = tmp_path / "online" / "Old one.rvgb"
        assert moved in panel._paths and not old.exists()
        assert work not in panel._paths and earlier not in panel._paths
        assert moved in gbw.recent_sessions() and old not in gbw.recent_sessions()
        shown = panel._shown_paths()
        assert shown[0] == local and set(shown[1:]) == {sess, moved}
        heads = [w.text() for w in panel.scroll.widget().findChildren(QLabel_)
                 if w.objectName() == "sessGroup"]
        assert heads == ["Local, genome on this computer", "Online, genome from the web"]
        # the cache was cleared: opening the session opens the genome from the web
        fa.unlink()
        assert gbw.session_reference(sess) is None
        calls = []
        orig = wo.reopen_session_genome

        def reopen(path, parent=None):     # as the real one, without its window
            calls.append(path)
            new = _cached_web_genome(wsx.genome_url_of(path))
            wsx.set_reference(path, new)
            return new

        wo.reopen_session_genome = reopen
        try:
            s2, ref = gbw.session_for(sess, None)
        finally:
            wo.reopen_session_genome = orig
        assert calls == [sess] and s2 == sess and ref == wf.genome_path(url)
    finally:
        wsx.set_online_dir(None)


from PySide6.QtWidgets import QLabel as QLabel_  # noqa: E402


SETTINGS = """db hub_7_asm1
position chr1:100-200
hub_7_sig full
hub_7_hic dense
hub_7_off hide
knownGene pack
gold dense
hgt.labelWidth 17
ctfile_hub_7_asm1 {base}/trash/ct/ct_x.bed
assumesHub 7={base}/hub.txt
"""


def test_ucsc_session_brings_genome_place_and_track_files(server, qapp, tmp_path,
                                                         monkeypatch):
    """qian 2026-12-09: a UCSC session link opens here: its genome, place, hub tracks
    that are on, custom tracks with bigDataUrl and UCSC tracks that UCSC offers as
    files; the rest is named."""
    from editbrowser.backends import ucsc_session as us
    from editbrowser.widgets import web_open as wo

    root, base = server
    (root / "hub.txt").write_text(
        "hub h\nshortLabel H\nlongLabel Hub\nuseOneFile on\nemail a@b.c\n\n"
        "genome asm1\ntwoBitPath asm1.2bit\ndefaultPos chr1:1-50\n\n"
        "track sig\ntype bigWig\nbigDataUrl sig.bw\nshortLabel My signal\n\n"
        "track hic\ntype hic\nbigDataUrl a.hic\nshortLabel Contacts\n\n"
        "track off\ntype bigWig\nbigDataUrl off.bw\nshortLabel Off\n")
    (root / "trash" / "ct").mkdir(parents=True)
    (root / "trash" / "ct" / "ct_x.bed").write_text(
        'track type=bigWig name="My peaks" bigDataUrl=https://ex.org/p.bw\n'
        "track name=pasted description=x\nchr1 1 10\n")
    text = SETTINGS.format(base=base)
    parts = us.parse_settings(text)
    assert parts.db == "hub_7_asm1" and parts.position == "chr1:100-200"
    assert parts.hubs == {"7": f"{base}/hub.txt"}
    assert parts.hub_tracks == {"7": ["sig", "hic"]} and parts.native == ["knownGene", "gold"]
    monkeypatch.setattr(wf, "probe", lambda u: {"size": 10 if u.endswith(
        "/gbdb/asm1/knownGene.bb") else None})
    # a link: the session is read in two steps (as UCSC's My Sessions page does)
    asked = []

    def fake_get(url, cookie=""):
        asked.append((url, cookie))
        if "doOtherUser" in url:
            return '<a href="hgTracks?hgsid=123_AbC">x</a>', "hguid=9"
        return text, cookie

    monkeypatch.setattr(us, "_get", fake_get)
    link = "https://genome.ucsc.edu/s/someone/My%20Session"
    assert us.session_ref(link).name == "My Session"
    plan = wo.resolve([link], "", lambda *_: None, lambda: False, wo.GENOME)
    assert "hgS_otherUserName=someone" in asked[0][0]
    assert "hgsid=123_AbC" in asked[1][0] and "hgS_doSaveLocal" in asked[1][0]
    assert asked[1][1] == "hguid=9"
    assert plan.genome_url == f"{base}/asm1.2bit" and plan.position == "chr1:100-200"
    urls = [u for u, _st in plan.tracks]
    assert urls == [f"{base}/sig.bw", f"{th.UCSC_DOWNLOAD}/gbdb/asm1/knownGene.bb",
                    "https://ex.org/p.bw"]
    assert plan.tracks[2][1]["label"] == "My peaks"
    assert plan.session_name == "UCSC My Session" and not plan.hubs
    note = plan.notes[0]
    assert "Contacts" in note and "gold" in note and "pasted" in note
    # the same settings saved from the UCSC browser as a file open too
    f = tmp_path / "ucsc settings.txt"
    f.write_text(text)
    plan2 = wo.resolve([str(f)], "", lambda *_: None, lambda: False, wo.GENOME)
    assert plan2.genome_url == plan.genome_url and plan2.session_name == "ucsc settings"
    # Add tracks points a session to Open genome; hgsid links stay refused
    p3 = wo.resolve([link], "x", lambda *_: None, lambda: False, wo.TRACKS)
    assert not p3.tracks and "Open from the web" in p3.notes[0]
    p4 = wo.resolve(["https://genome.ucsc.edu/cgi-bin/hgTracks?hgsid=1_x"], "",
                    lambda *_: None, lambda: False, wo.GENOME)
    assert "hgsid" in p4.notes[0]


def test_ucsc_session_says_when_ucsc_asks_for_a_person(monkeypatch):
    from editbrowser.backends import ucsc_session as us

    monkeypatch.setattr(us, "_get", lambda url, cookie="": (
        "<html>Please complete the captcha</html>", ""))
    with pytest.raises(us.SessionError, match="Save settings to a local file"):
        us.fetch_settings(us.SessionRef("genome.ucsc.edu", "a", "b"))


def test_ucsc_files_come_from_the_faster_copy(monkeypatch):
    """UCSC download addresses are asked at UCSC's S3 copy first; a file S3 does
    not have comes from UCSC; other servers are untouched."""
    from editbrowser.backends import web_files as wf

    u = "https://hgdownload.soe.ucsc.edu/gbdb/hg38/knownGene.bb"
    assert wf.fast_copy(u) == "https://s3.amazonaws.com/genome-browser/gbdb/hg38/knownGene.bb"
    assert wf.fast_copy("https://hgdownload.soe.ucsc.edu/cgi-bin/hgTables?x=1") is None
    assert wf.fast_copy("https://example.org/goldenPath/a.bb") is None

    class R:
        def __init__(self, status):
            self.status = status

        def read(self):
            return b""

    asked = []

    def direct(url, headers=None, method="GET"):
        asked.append(url)
        return R(404 if "s3.amazonaws" in url and "missing" in url else 206), url

    monkeypatch.setattr(wf, "_request_direct", direct)
    monkeypatch.setattr(wf, "_fast_missing", set())
    monkeypatch.setattr(wf, "_fast_down", [None])
    _r, final = wf._request(u)                       # noqa: SLF001
    assert final.startswith(wf.UCSC_FAST)
    miss = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/missing.bw"
    asked.clear()
    _r, final = wf._request(miss)                    # noqa: SLF001
    assert final == miss and len(asked) == 2
    asked.clear()
    wf._request(miss)                                # noqa: SLF001 - remembered: UCSC only
    assert asked == [miss]
    monkeypatch.setenv("EDITBROWSER_NO_FAST_COPY", "1")
    assert wf.fast_copy(u) is None


def test_same_file_across_ucsc_and_its_copy():
    from editbrowser.backends import web_files as wf

    old = {"size": 10, "etag": "a", "modified": "x", "via": ""}
    assert wf._same_file(old, {"size": 10, "etag": "b-100", "modified": "y", "via": "s3"})  # noqa: SLF001
    assert not wf._same_file(old, {"size": 11, "etag": "a", "modified": "x", "via": "s3"})  # noqa: SLF001
    assert not wf._same_file(old, {"size": 10, "etag": "b", "modified": "x", "via": ""})  # noqa: SLF001


def test_old_group_name_becomes_animals_and_fungi():
    import json

    from PySide6.QtCore import QSettings

    from editbrowser.widgets import common_genomes as cg

    assert cg.COMMON_GENOMES[0].group == "Animals"
    yeast = next(g for g in cg.COMMON_GENOMES if g.db == "sacCer3")
    assert yeast.group == "Fungi"
    assert "Bacteria" in cg.GROUPS and "Viruses" in cg.GROUPS
    d = cg.COMMON_GENOMES[0].to_dict()
    d["group"] = "Animals and yeast"
    y = yeast.to_dict()
    y["group"] = "Animals and fungi"
    QSettings().setValue(cg.SETTINGS_KEY, json.dumps([d, y]))
    try:
        assert [g.group for g in cg.genome_list()] == ["Animals", "Fungi"]
    finally:
        cg.restore_genome_list()


def test_dragged_order_is_saved(qapp):
    """qian 2026-12-11: Edit list shows the groups; a drag (Qt moves rows as
    remove + insert) moves a genome within its group, or, dropped among another
    group, the whole group; ↑ ↓ do the same; the cards follow. Two genomes of one
    name show which."""
    import copy

    from PySide6.QtWidgets import QListWidget

    from editbrowser.widgets import common_genomes as cg

    gs = cg.genome_list()
    extra = copy.deepcopy(gs[1])                      # a second Mouse
    extra.db, extra.label = "mm8", "mm8"
    cg.save_genome_list(gs + [extra])
    try:
        d = cg.CommonGenomesDialog(None)
        rows = [QListWidget.item(d.list, k) for k in range(QListWidget.count(d.list))]
        heads = [it.text() for it in rows if it.data(cg._HEADER)]
        assert heads == ["Animals", "Fungi", "Plants"]
        texts = [it.text() for it in rows]
        assert "Mouse (mm39)" in texts and "Mouse (mm8)" in texts

        def drag(name, to_row):
            r = next(k for k in range(QListWidget.count(d.list))
                     if QListWidget.item(d.list, k).text() == name)
            it = d.list.takeItem(r)
            d.list.insertItem(to_row, it)
            qapp.processEvents()

        def names():
            return [g.name for g in d.genomes]

        # within Animals: Rat to the top of its group
        drag("Rat", 1)
        assert names()[:3] == ["Rat", "Human", "Mouse"]
        # a plant dropped among the animals: the Plants group goes before Animals
        drag("Maize", 3)
        assert names()[0] == "Arabidopsis" and [g.group for g in d.genomes][:6] == \
            ["Plants"] * 6
        heads = [QListWidget.item(d.list, k).text() for k in range(QListWidget.count(d.list))
                 if QListWidget.item(d.list, k).data(cg._HEADER)]
        assert heads == ["Plants", "Animals", "Fungi"]
        # ↓ on the last plant: Plants and Animals change places again
        d.list.setCurrentRow(5)
        assert d._current().name == "Tomato"              # noqa: SLF001
        d._move(1)                                         # noqa: SLF001
        assert d.genomes[0].group == "Animals" and d._current().name == "Tomato"
        d.accept()
        saved = cg.genome_list()
        assert [g.name for g in saved][:2] == ["Rat", "Human"]
        t = cg.GenomeTiles()
        assert [g.name for g in t.genomes][:2] == ["Rat", "Human"]
    finally:
        cg.restore_genome_list()


def test_small_groups_share_a_line(qapp):
    from editbrowser.widgets import common_genomes as cg

    def g(name, group):
        return cg.CommonGenome(name, "", name, "#555555", group=group)

    cg.save_genome_list([g(f"A{i}", "Animals") for i in range(6)] + [g("Y", "Fungi")]
                        + [g(f"P{i}", "Plants") for i in range(6)] + [g("E", "Bacteria")])
    try:
        t = cg.GenomeTiles()
        lines = [t._outer.itemAt(i).layout() for i in range(t._outer.count())]
        # 8 cards a line, cards flow on (qian 2026-12-11): Animals + Fungi + one
        # plant; the other plants + Bacteria + Add
        assert len(lines) == 2

        def groups(line):
            return sum(line.itemAt(k).layout() is not None for k in range(line.count()))

        assert groups(lines[0]) == 3 and groups(lines[1]) == 2
        assert [lines[0].itemAt(k).layout() is not None for k in range(2)] == [True, True]
        assert len(t.tiles) == 14 and t.add_tile is not None
    finally:
        cg.restore_genome_list()


_GI = """# accession\tassembly\tscientific name\tcommon name\ttaxonId\tGenArk clade
GCF_000001735.4\tTAIR10.1\tArabidopsis thaliana\tthale cress (tair10.1 Columbia 2018)\t3702\tplants
GCA_000001735.1\tTAIR9\tArabidopsis thaliana\tthale cress (2001)\t3702\tplants(L)
GCF_034140825.1\tASM3414082v1\tOryza sativa Japonica Group\tJapanese rice (2023)\t39947\tplants
GCA_040436485.1\tASM4043648v1\tCorcyra cephalonica\trice moth (NJ 2024)\t271623\tinvertebrate
"""
_UCSC = {"ucscGenomes": {
    "hg38": {"organism": "Human", "scientificName": "Homo sapiens", "active": 1,
             "description": "Dec. 2013 (GRCh38/hg38)", "orderKey": 1, "taxId": 9606,
             "defaultPos": "chr7:155,592,223-155,605,565"},
    "hg19": {"organism": "Human", "scientificName": "Homo sapiens", "active": 1,
             "description": "Feb. 2009 (GRCh37/hg19)", "orderKey": 2, "taxId": 9606},
    "old1": {"organism": "Gone", "active": 0}}}


def test_genome_catalog_lists_and_searches_every_genome(tmp_path, monkeypatch):
    """All genomes: UCSC's own (API) and GenArk's (assembly list), searched by
    name, species, assembly or accession; best matches first."""
    from editbrowser.backends import genome_catalog as gc

    monkeypatch.setattr(wf, "cache_root", lambda: tmp_path)
    got = []

    def fake_download(url, dest, **_kw):
        got.append(url)
        Path(dest).write_text(json.dumps(_UCSC) if "api.genome" in url else
                              "genome GCA_040436485.1\n" if "/VGP/" in url else
                              "" if "genomes.txt" in url else
                              '{"species": {}}' if "species.json" in url else _GI)
        return Path(dest)

    monkeypatch.setattr(wf, "download", fake_download)
    entries, notes = gc.load()
    assert not notes and len(entries) == 6 and [e.key for e in entries[:2]] == ["hg38", "hg19"]
    assert [e.key for e in entries if e.vgp] == ["GCA_040436485.1"]
    gc.load()
    assert len(got) == 8       # UCSC, GenArk, 5 collections, Ensembl; kept for a week
    assert gc.search(entries, "human")[0].key == "hg38"
    assert gc.search(entries, "hg19")[0].key == "hg19"
    rice = gc.search(entries, "rice")
    assert rice[0].key == "GCF_034140825.1"      # RefSeq (GCF) before GenBank
    assert gc.search(entries, "arabidopsis")[-1].legacy      # older assembly last
    assert gc.search(entries, "GCA_000001735.1")[0].key == "GCA_000001735.1"
    assert gc.search(entries, "thale tair10")[0].key == "GCF_000001735.4"
    assert gc.search(entries, "nothing like this") == []
    e = gc.search(entries, "hg38")[0]
    assert e.default_pos.startswith("chr7") and "UCSC browser genome" in e.detail()

    # offline: the old copy
    def offline(url, dest, **_kw):
        raise wf.WebError("Cannot reach the server")

    monkeypatch.setattr(wf, "download", offline)
    monkeypatch.setattr(gc, "MAX_AGE", -1)
    assert len(gc.load()[0]) == 6


def test_ucsc_genome_tracks_from_the_api(tmp_path, monkeypatch):
    """A UCSC genome's tracks: files are offered, database-only tracks are grey with
    a note, built-in genes found as files are offered too."""
    from editbrowser.backends import genome_catalog as gc

    monkeypatch.setattr(wf, "cache_root", lambda: tmp_path)
    data = {"downloadTime": "x", "sacCer3": {
        "ncbiRefSeqGenomicDiff": {"shortLabel": "RefSeq Diffs", "type": "bigBed 9",
                                  "group": "genes", "visibility": "hide",
                                  "bigDataUrl": "/gbdb/sacCer3/ncbiRefSeq/d.bb"},
        "sgdGene": {"shortLabel": "SGD Genes", "type": "genePred", "group": "genes",
                    "visibility": "pack"},
        "ncbiRefSeq": {"shortLabel": "NCBI RefSeq", "type": "genePred",
                       "group": "genes", "visibility": "dense"},
        "phastCons7way": {"shortLabel": "Cons", "type": "wig 0 1", "group": "compGeno",
                          "visibility": "full"},
        "gencBasic46": {"shortLabel": "Basic", "longLabel": "Basic genes V46",
                        "type": "genePred", "group": "genes"},
        "gencBasic47": {"shortLabel": "Basic", "longLabel": "Basic genes V47",
                        "type": "genePred", "group": "genes"},
        "gc5Base": {"shortLabel": "GC Percent", "type": "wig 0 100", "group": "map"},
        "fosEndPairs": {"shortLabel": "Fosmid End Pairs", "type": "lfs", "group": "map"},
        # qian 2026-12-11: a bigWig named only in UCSC's database (mm39 GC Percent)
        "gc5BaseBw": {"shortLabel": "GC Percent", "type": "bigWig 0 100", "group": "map"},
        "grcIncidentDb": {"shortLabel": "GRC Incident", "type": "bigBed 4 +",
                          "group": "map"}}}
    monkeypatch.setattr(wf, "download",
                        lambda url, dest, **_k: Path(dest).write_text(json.dumps(data)))
    listings = []

    def listing(url, limit=0):
        listings.append(url)
        assert "prefix=gbdb/sacCer3/bbi/" in url      # one listing for the genome
        return ("<Key>gbdb/sacCer3/bbi/gc5BaseBw/notes.pdf</Key>"
                "<Key>gbdb/sacCer3/bbi/gc5BaseBw/gc5Base.bw</Key>"
                "<Key>gbdb/sacCer3/bbi/other.bw</Key>")

    monkeypatch.setattr(wf, "fetch_text", listing)
    ok = {"https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/bigZips/genes/"
          "sacCer3.ncbiRefSeq.gtf.gz",
          "https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/phastCons7way/"
          "sacCer3.phastCons7way.bw"}

    def probe(url):
        if url in ok:
            return {"size": 10}
        raise wf.WebError("Not found on the server")

    monkeypatch.setattr(wf, "probe", probe)
    g = gc.ucsc_tracks("sacCer3")
    assert [t.label for t in g.tracks] == ["Mapping and sequencing",
                                           "Genes and gene predictions",
                                           "Comparative genomics"]
    by = {t.name: t for t in g.all_tracks()}
    assert by["ncbiRefSeqGenomicDiff"].url == \
        "https://hgdownload.soe.ucsc.edu/gbdb/sacCer3/ncbiRefSeq/d.bb"
    assert by["ncbiRefSeq"].url.endswith("sacCer3.ncbiRefSeq.gtf.gz") \
        and by["ncbiRefSeq"].supported
    assert by["phastCons7way"].url.endswith(".bw") and by["phastCons7way"].supported
    # database tables: read through UCSC's data service when it serves the kind
    assert by["sgdGene"].url == ("https://api.genome.ucsc.edu/getData/track?"
                                 "genome=sacCer3&track=sgdGene") and by["sgdGene"].supported
    assert not by["gc5Base"].url and "too much" in by["gc5Base"].note
    assert not by["fosEndPairs"].url and "(lfs)" in by["fosEndPairs"].note
    assert by["gc5BaseBw"].url == ("https://hgdownload.soe.ucsc.edu/gbdb/sacCer3/bbi/"
                                   "gc5BaseBw/gc5Base.bw") and by["gc5BaseBw"].supported
    assert not by["grcIncidentDb"].url and not gc.showable(by["grcIncidentDb"])
    assert len(listings) == 1
    gc.ucsc_tracks("sacCer3")                          # the listing is kept
    assert len(listings) == 1
    # shown ones first within a group
    assert [t.name for t in g.tracks[1].children][0] == "ncbiRefSeq"
    # same short names told apart; the ones with no file in one closed row at the end
    assert by["gencBasic46"].label == "Basic genes V46"
    assert gc.showable(by["gencBasic46"]) and not gc.showable(by["fosEndPairs"])


def test_find_a_genome_in_the_open_window(qapp, monkeypatch):
    """Typing lists matching genomes; Return opens the one selected; a UCSC genome
    brings its tracks to tick."""
    from editbrowser.backends import genome_catalog as gc
    from editbrowser.widgets import genome_finder as gf
    from editbrowser.widgets import web_open as wo

    entries = gc.parse_ucsc(_UCSC) + gc.parse_genark(_GI)
    monkeypatch.setattr(gf, "_entries", entries)
    # qian 2026-12-09: no search box in the open window, only its link
    from PySide6.QtWidgets import QPushButton

    dlg = wo.OpenFromWebDialog(None, "", wo.GENOME)
    assert dlg.finder is None
    assert "Browse all genomes…" in [b.text() for b in dlg.findChildren(QPushButton)]
    dlg.close()
    f = gf.GenomeFinder(None)
    assert "6 genomes" in f.status.text()
    f.box.setText("rice")
    f._search()                                  # noqa: SLF001 - skip the typing delay
    assert not f.results.isHidden() and f.results.topLevelItemCount() == 2
    assert f.current().key == "GCF_034140825.1"
    f.close()

    called = {}
    monkeypatch.setattr(wo, "_genome_for_db", lambda db, p, c: f"https://x/{db}.2bit")
    monkeypatch.setattr(gc, "ucsc_tracks", lambda db, cancel=None, progress=None:
                        th.HubGenome(name=db))
    plan = wo.resolve_found(entries[0], "", lambda *a: None, lambda: False)
    assert plan.genome_url == "https://x/hg38.2bit" and plan.position.startswith("chr7")
    assert plan.hubs and plan.hubs[0][1].name == "hg38" and plan.session_name == "Human (hg38)"
    monkeypatch.setattr(wo, "resolve", lambda lines, *a, **k: called.setdefault("l", lines)
                        and wo.Plan())
    wo.resolve_found(entries[-1], "", lambda *a: None, lambda: False)
    assert called["l"] == [entries[-1].key]


def test_file_menu_names_are_short_and_once(qapp, tmp_path):
    """qian: long genome names are shortened in the middle (full name on hover);
    a genome is listed once; files that are not genomes are left out."""
    from editbrowser.widgets import genome_browser_window as gbw

    long_fa = tmp_path / ("X204SC20113153_18__strand_unique_max_intron_1000_filte_"
                          "mapped10_chromosomes_renamed.fasta")
    short_fa = tmp_path / "hg38.fa"
    npz = tmp_path / "reads.bam.rvcov.npz"
    for f in (long_fa, short_fa, npz):
        f.write_text(">c\nACGT\n")
    for i, ref in enumerate((long_fa, short_fa, short_fa, npz)):
        s = tmp_path / f"s{i}.rvgb"
        gt.write_session(s, ref, [])
        gbw.remember_session(s)
    win = gbw.GenomeBrowserWindow(None, None)
    try:
        win._fill_genome_menu(win.file_menu)                 # noqa: SLF001
        acts = win.file_menu.actions()
        head = [a.text() for a in acts].index("Recent genomes")
        items = []
        for a in acts[head + 1:]:
            if a.isSeparator():
                break
            items.append(a)
        assert [a.toolTip() for a in items] == [str(short_fa), str(long_fa)]
        assert "…" in items[1].text() and items[1].text().endswith("renamed.fasta")
        assert items[0].text() == "hg38.fa"
    finally:
        win.close()


def test_available_genomes_table(qapp, monkeypatch):
    """qian (like JBrowse): every genome as a table by group, stars for favourites,
    a favourite can become a Common genomes card."""
    from editbrowser.backends import genome_catalog as gc
    from editbrowser.widgets import common_genomes as cgm
    from editbrowser.widgets import genome_finder as gf

    entries = gc.parse_ucsc(_UCSC) + gc.parse_genark(_GI)
    monkeypatch.setattr(gf, "_entries", entries)
    assert gc.groups(entries) == ["favourites", "ucsc", "invertebrate", "plants", "legacy",
                                  "all"]
    d = gf.AvailableGenomesDialog(None)
    assert d.group.currentData() == "ucsc"                # no favourites yet
    assert [e.key for e in d.model.rows] == ["hg38", "hg19"]
    d._clicked(d.model.index(1, 0))                       # noqa: SLF001 - star hg19
    assert gf.favourites() == ["hg19"]
    d.group.setCurrentIndex(d.group.findData("plants"))
    assert [e.key for e in d.model.rows][-1] == "GCA_000001735.1"   # older one last
    d.search.setText("rice")
    d._refill()                                           # noqa: SLF001
    assert [e.key for e in d.model.rows] == ["GCF_034140825.1"]
    tiles = cgm.GenomeTiles()                 # the Open genome window behind
    shown = len(tiles.genomes)
    d._add_card()                                         # noqa: SLF001
    card = cgm.genome_list()[-1]
    assert card.genome == "GCF_034140825.1" and card.name == "Japanese rice"
    assert len(tiles.genomes) == shown + 1               # its cards show it at once
    assert d.status.text().startswith("Added ")
    d._add_card()                                         # noqa: SLF001 - again
    assert "already a card" in d.status.text() and len(tiles.genomes) == shown + 1
    d._open()                                             # noqa: SLF001
    assert d.picked.key == "GCF_034140825.1"
    d2 = gf.AvailableGenomesDialog(None)
    # opens on the list used last time (qian 2026-12-17)
    assert d2.group.currentData() == "plants"
    d2.group.setCurrentIndex(d2.group.findData("favourites"))
    assert d2.model.rows[0].key == "hg19"
    n = len(cgm.genome_list())
    assert gf.add_common_card(entries[0]) is None          # hg38 is a card already
    assert len(cgm.genome_list()) == n
    gf.add_common_card(entries[1])
    hg = cgm.genome_list()[-1]
    assert hg.db == "hg19" and hg.genome_url.endswith("hg19.2bit")
    cgm.restore_genome_list()


def test_available_tracks_show_and_hide(qapp, monkeypatch):
    """Tracks › Available tracks: ticked = shown now; tick adds, untick removes."""
    from editbrowser.backends import genome_catalog as gc
    from editbrowser.widgets import web_open as wo

    assert gc.genome_source("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/"
                            "hg38.2bit") == ("ucsc", "hg38")
    assert gc.genome_source("https://s3.amazonaws.com/genome-browser/hubs/GCF/000/001/"
                            "735/GCF_000001735.4/GCF_000001735.4.2bit") == \
        ("genark", "GCF_000001735.4")
    assert gc.genome_source("https://example.org/x.fa") is None
    a = th.HubTrack(name="a", label="A", type="bigWig", url="https://h/a.bw")
    b = th.HubTrack(name="b", label="B", type="bigBed", url="https://h/b.bb")
    for t in (a, b):
        th._classify(t)                                   # noqa: SLF001
    g = th.HubGenome(name="hg38", tracks=[a, b])
    monkeypatch.setattr(gc, "tracks_for", lambda url, cancel=None, progress=None:
                        (th.Hub(url="x"), g))
    monkeypatch.setattr(wo, "run_and_wait", lambda p, t, h, fn: (fn(None, lambda: False), ""))
    monkeypatch.setattr(wo, "genome_web_url",
                        lambda w: "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/x")

    class T:
        def __init__(self, url):
            self.settings = {"url": url}
            self.path = url

    removed, added = [], []

    class Panel:
        canvas = type("C", (), {"tracks": [T("https://h/a.bw")]})()

        def _remove_tracks(self, idx):
            removed.extend(idx)

    class Win:
        panel = Panel()
        genomeRequested = None

    seen = {}

    class D:
        class DialogCode:
            Accepted = 1

        def __init__(self, parent, hub, genome, **kw):
            seen.update(kw)

        def exec(self):
            return 1

        def chosen(self):
            return [b]

    monkeypatch.setattr(wo, "HubTracksDialog", D)
    monkeypatch.setattr(wo, "_window_of", lambda p: p)
    monkeypatch.setattr(wo, "_add_tracks", lambda w, tr, pos="": added.extend(tr))
    wo.available_tracks(Win)
    assert seen["ticked"] == {"https://h/a.bw"} and seen["action"] == "Show"
    assert removed == [0] and [u for u, _s in added] == ["https://h/b.bb"]


def test_online_tab_follows_the_genome(qapp, monkeypatch):
    """qian: the Online tracks section of Browse (an Online tab until 2026-12-13)
    lists the genome's UCSC tracks; tick opens a track, untick removes it."""
    from editbrowser.backends import genome_catalog as gc
    from PySide6.QtCore import Qt

    from editbrowser.widgets import online_tracks as ot
    from editbrowser.widgets.genome_navigator import NavigatorRail
    from editbrowser.widgets.track_tree import ROLE_COUNT

    a = th.HubTrack(name="a", label="Alpha", type="bigWig", url="https://h/a.bw")
    b = th.HubTrack(name="b", label="Beta", type="bigBed", url="https://h/b.bb")
    for t in (a, b):
        th._classify(t)                                   # noqa: SLF001
    grp = th.HubTrack(name="group_genes", label="Genes", children=[a, b])
    g = th.HubGenome(name="hg38", tracks=[grp])
    monkeypatch.setattr(gc, "tracks_for", lambda url, cancel=None, progress=None: (th.Hub(url="x"), g))
    monkeypatch.setattr(ot, "_lists", {})
    monkeypatch.setattr(ot, "_errors", {})

    class T:
        def __init__(self, url):
            self.settings = {"url": url}
            self.path = url

    loaded, removed = [], []

    class Panel:
        def __init__(self):
            self._rail = NavigatorRail()
            self._data = {"contigs": [1]}
            self._session = {"reference": "/x/genome.fa"}
            self._path = None
            self.canvas = type("C", (), {"tracks": [T("https://h/a.bw")]})()

        def _load_tracks(self, paths, settings, remember=True):
            loaded.extend(str(p) for p in paths)

        def _remove_tracks(self, idx):
            removed.extend(idx)

    p = Panel()
    rail = p._rail
    ot.sync(p)
    # a local genome (qian 22:10): the section stays, to link the file to a genome online
    pg = p._online_page
    assert not pg.section.holder.isHidden()
    assert not pg.link_btn.isHidden() and pg.tree.isHidden()
    assert "Link it to the same genome online" in pg.link_text.text()
    p._session = {"reference": "/c/hg38.2bit", "reference_url":
                  "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit"}
    ot.sync(p)
    assert not pg.section.holder.isHidden()
    rail.show_section(pg.section)           # Browse in front, the section opened
    for _ in range(200):                                  # the list is read in a thread
        qapp.processEvents()
        if p._online_page.tree._leaf:
            break
        time.sleep(0.01)
    page = p._online_page
    leaf = page.tree._leaf                                # noqa: SLF001
    assert set(leaf) == {"https://h/a.bw", "https://h/b.bb"}
    assert leaf["https://h/a.bw"].checkState(0) == Qt.CheckState.Checked
    assert page.count.text() == "2 tracks, 1 shown"
    genes = page.tree.topLevelItem(0)                     # no "Shown" group (qian)
    assert page.tree.topLevelItemCount() == 1
    assert genes.text(0) == "Genes" and genes.data(0, ROLE_COUNT) == "2"
    leaf["https://h/b.bb"].setCheckState(0, Qt.CheckState.Checked)
    for _ in range(5):
        qapp.processEvents()                              # ticks are sent together
    assert [wf.as_url(u) for u in loaded] == ["https://h/b.bb"]    # Path(url), as Add tracks
    leaf["https://h/a.bw"].setCheckState(0, Qt.CheckState.Unchecked)
    for _ in range(5):
        qapp.processEvents()
    assert removed == [0] and leaf["https://h/a.bw"].checkState(0) == Qt.CheckState.Unchecked
    page.filter.setText("beta")
    page._apply_filter()                                  # noqa: SLF001
    assert leaf["https://h/a.bw"].isHidden()
    assert not leaf["https://h/b.bb"].isHidden()
    p._session = {"reference": "/x/genome.fa"}            # a local genome again
    ot.sync(p)
    assert not page.link_btn.isHidden() and page.tree.isHidden()
    p._data = {}                                          # no genome: no section
    ot.sync(p)
    assert page.section.holder.isHidden()


def test_vgp_group_in_the_catalogue():
    """qian: the Vertebrate Genomes Project's assemblies as their own group."""
    from editbrowser.backends import genome_catalog as gc

    entries = gc.parse_ucsc(_UCSC) + gc.parse_genark(_GI)
    acc = gc.parse_vgp("genome GCA_040436485.1\ntaxId 1\n\ngenome GCA_999999999.1\n")
    assert acc == {"GCA_040436485.1", "GCA_999999999.1"}
    assert gc.VGP_GROUP not in gc.groups(entries)
    gc.mark_vgp(entries, acc)
    assert gc.groups(entries)[:5] == ["favourites", "ucsc", "invertebrate", "plants", "vgp"]
    assert [e.key for e in gc.in_group(entries, gc.VGP_GROUP)] == ["GCA_040436485.1"]
    assert gc.group_label("vgp") == "UCSC GenArk, VGP (Vertebrate Genomes Project)"
    assert gc.search(entries, "vgp")[0].key == "GCA_040436485.1"


def test_common_genome_card_offers_every_track(monkeypatch):
    """qian: a Common genomes card opens like a genome picked under Available online
    genomes: all its UCSC tracks offered, the card's own ones ticked."""
    from editbrowser.backends import genome_catalog as gc
    from editbrowser.widgets import common_genomes as cgm
    from editbrowser.widgets import web_open as wo

    human = cgm.COMMON_GENOMES[0]
    kg = th.HubTrack(name="knownGene", label="GENCODE", type="bigGenePred",
                     url="https://hgdownload.soe.ucsc.edu/gbdb/hg38/knownGene.bb")
    other = th.HubTrack(name="gc5", label="GC", type="bigWig",
                        url="https://hgdownload.soe.ucsc.edu/gbdb/hg38/bbi/gc5BaseBw/gc5Base.bw")
    for t in (kg, other):
        th._classify(t)                                   # noqa: SLF001
    g = th.HubGenome(name="hg38", tracks=[kg, other])
    monkeypatch.setattr(gc, "tracks_for", lambda url, cancel=None, progress=None:
                        (th.Hub(url="x"), g))
    plan = wo._card_with_tracks(human, lambda *a: None, lambda: False)  # noqa: SLF001
    assert plan.genome_url == human.genome_url and plan.hubs[0][1] is g
    assert plan.hub_ticked == {"/gbdb/hg38/knownGene.bb"}
    assert [u for u, _s in plan.tracks] == [u for u, _l in human.tracks[1:]]
    assert wo._file_key("https://s3.amazonaws.com/genome-browser/gbdb/hg38/knownGene.bb") \
        == "/gbdb/hg38/knownGene.bb"                      # noqa: SLF001

    def fail(url, cancel=None, progress=None):
        raise wf.WebError("offline")

    monkeypatch.setattr(gc, "tracks_for", fail)           # the card's tracks still open
    plan = wo._card_with_tracks(human, lambda *a: None, lambda: False)  # noqa: SLF001
    assert not plan.hubs and len(plan.tracks) == len(human.tracks)


def test_download_an_online_track(qapp, server, tmp_path, monkeypatch):
    """qian: a web track says "online"; right-click downloads it (with its size
    asked first) and the track then reads the copy on this computer."""

    from editbrowser.backends import gff_features as gf
    from editbrowser.widgets import genome_tracks_view as gtv
    from editbrowser.widgets import web_open as wo

    root, base = server
    (root / "sig.bw").write_bytes(b"x" * 5000)
    url = f"{base}/sig.bw"

    class T:
        name = "My signal"
        path = url
        settings = {"url": url, "color": "#0000ff"}

    removed, loaded = [], []

    class Panel:
        canvas = type("C", (), {"tracks": [T()]})()

        def _remove_tracks(self, idx):
            removed.extend(idx)

        def _load_tracks(self, paths, settings, remember=True):
            loaded.append((paths, settings))

    assert gtv._is_online(T()) and wo.track_url(T()) == url        # noqa: SLF001
    out = tmp_path / "mine"
    out.mkdir()
    asked = []
    _accept_place(monkeypatch, out, asked)
    monkeypatch.setattr(wo, "run_and_wait", lambda p, t, h, fn: (fn(lambda *a: None,
                                                                     lambda: False), ""))
    monkeypatch.setattr(wo, "run_with_progress", lambda p, t, h, fn, done:
                        done(fn(lambda *a: None, lambda: False), ""))
    wo.download_track(Panel(), 0)
    assert "(1 MB)" in asked[0] and (out / "sig.bw").read_bytes() == b"x" * 5000
    assert removed == [0]
    paths, settings = loaded[0]
    assert paths == [out / "sig.bw"] and "url" not in settings[0]
    assert settings[0]["label"] == "My signal" and settings[0]["color"] == "#0000ff"
    # a GTF line with no Name or ID is called by its gene, else its transcript
    f = gf.GffFeature("chr1", "knownGene", "transcript", 1, 10, "+", ".", ".",
                      {"gene_id": "ENSMUST1", "transcript_id": "ENSMUST1"})
    assert f.label() == "ENSMUST1"
    f.attributes["gene_name"] = "Trp53"
    assert f.label() == "Trp53"


def test_ucsc_database_table_read_through_the_data_service(tmp_path, monkeypatch):
    """qian 2026-12-09: hg19's Gap, Chromosome Band … were "Can't be shown here".
    A table is read one sequence at a time from UCSC's data service (rows as JSON),
    kept in the cache, and drawn like a BED file (genePred / psl with exons)."""
    from editbrowser.backends import genome_tracks as gt
    from editbrowser.backends import ucsc_api_tracks as ua

    monkeypatch.setattr(wf, "cache_root", lambda: tmp_path)
    monkeypatch.setattr(ua, "GAP_S", 0.0)
    monkeypatch.setattr(gt, "_ALIASES", {})
    asked = []
    answers = {
        "gap": [{"bin": 585, "chrom": "chr1", "chromStart": 0, "chromEnd": 10000,
                 "ix": 1, "n": "N", "size": 10000, "type": "telomere", "bridge": "no"}],
        "refGene": [{"bin": 1, "name": "NM_1", "chrom": "chr1", "strand": "-",
                     "txStart": 100, "txEnd": 900, "cdsStart": 150, "cdsEnd": 850,
                     "exonCount": 2, "exonStarts": "100,700,", "exonEnds": "300,900,",
                     "name2": "GENE1"}],
        "intronEst": [{"matches": 300, "strand": "+", "qName": "EST1", "tName": "chr1",
                       "tSize": 5000, "tStart": 1000, "tEnd": 1600, "blockCount": 2,
                       "blockSizes": "100,200,", "qStarts": "0,100,",
                       "tStarts": "1000,1400,"}],
    }

    def fetch_text(url, limit=0):
        asked.append(url)
        q = dict(x.split("=", 1) for x in url.split("?", 1)[1].split("&"))
        return json.dumps({"genome": q["genome"], "track": q["track"],
                           "chrom": q.get("chrom"), q["track"]: answers[q["track"]]})

    monkeypatch.setattr(wf, "fetch_text", fetch_text)
    url = ua.api_url("hg19", "gap")
    assert ua.is_api_url(url) and ua.parts(url) == ("hg19", "gap")
    t = gt.open_track(url, reference_names=["chr1", "chr2"], settings={"label": "Gap"})
    assert t.name == "Gap" and t.settings["url"] == url
    feats = t._features("chr1")  # noqa: SLF001
    assert [(f.start, f.end, f.attributes.get("type")) for f in feats] == \
        [(1, 10000, "telomere")]
    n = len(asked)
    t._features("chr1")  # noqa: SLF001 - the second time from the cache
    assert len(asked) == n and t._local_ready("chr1")  # noqa: SLF001
    # reopened from the cache path (a saved session keeps the path)
    t2 = gt.open_track(t.path, reference_names=["chr1"])
    assert t2.settings["url"] == url
    from editbrowser.widgets.web_open import track_url
    assert track_url(t2) == url

    g = gt.open_track(ua.api_url("hg19", "refGene"), reference_names=["chr1"])
    feats = g._features("chr1")  # noqa: SLF001
    kinds = sorted({f.feature_type for f in feats})
    assert "exon" in kinds and "CDS" in kinds
    gene = [f for f in feats if f.feature_type == "gene"][0]
    assert gene.label() == "GENE1" and gene.strand == "-"
    assert len([f for f in feats if f.feature_type == "exon"]) == 2

    e = gt.open_track(ua.api_url("hg19", "intronEst"), reference_names=["chr1"])
    ex = [(f.start, f.end) for f in e._features("chr1")  # noqa: SLF001
          if f.feature_type == "exon"]
    assert ex == [(1001, 1100), (1401, 1600)]

    assert ua.readable("bed 3 +") and ua.readable("genePred refPep")
    assert not ua.readable("wig 0 100") and not ua.readable("lfs")


def test_plain_words_when_the_web_cannot_be_reached(monkeypatch):
    """qian 2026-12-09: "[Errno 8] nodename nor servname provided" became plain
    words: no internet, server not found, too slow, file missing."""
    import socket

    def gai():
        return socket.gaierror(8, "nodename nor servname provided, or not known")

    monkeypatch.setattr(wf, "internet_up", lambda: False)
    e = wf.connection_error("hgdownload.soe.ucsc.edu", gai())
    assert e.offline and str(e).startswith("No internet connection.")
    assert "kept on this computer" in str(e) and "Errno" not in str(e)
    assert "Errno 8" in e.detail
    monkeypatch.setattr(wf, "internet_up", lambda: True)
    e = wf.connection_error("hgdownload.soe.ucsc.edu", gai())
    assert e.kind == "no_server" and "could not be found" in str(e)
    e = wf.connection_error("h.org", TimeoutError("timed out"))
    assert e.kind == "slow" and "did not answer in time" in str(e)
    e = wf.connection_error("h.org", OSError(51, "Network is unreachable"))
    assert e.offline

    class R:
        status, reason = 404, "Not Found"

        def read(self):
            return b""

    e = wf._status_error(R(), "https://h.org/a/genes.bb")  # noqa: SLF001
    assert e.kind == "missing" and str(e).startswith("genes.bb is not on the server")
    assert "HTTP 404" in e.detail
    # the same words through a real request (nothing listens on this port)
    monkeypatch.setattr(wf, "internet_up", lambda: False)
    try:
        wf.fetch_text("http://no-such-host.invalid/x.txt")
    except wf.WebError as exc:
        assert exc.kind in wf.CONNECTION_KINDS and "Errno" not in str(exc)
    else:
        raise AssertionError("expected a WebError")


def test_a_downloaded_genome_keeps_its_online_tracks(qapp, tmp_path, monkeypatch):
    """qian 2026-12-09: a genome file on this computer is linked to its assembly
    (from its name, or Tracks › Link to an online genome…); the assembly's other
    sequence names (chromAlias) put UCSC's chr1 tracks on NC_ sequences."""
    from editbrowser.backends import genome_links as gl
    from editbrowser.widgets import online_tracks as ot

    monkeypatch.setattr(wf, "cache_root", lambda: tmp_path)
    monkeypatch.setattr(gt, "_ALIASES", {})
    assert gl.guess_key("GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_genomic.fna") == \
        "GCF_902167145.1"
    assert gl.guess_key("rn7.fa.gz") == "rn7" and gl.guess_key("my_rat.fa") == ""
    assert gl.key_url("rn7").endswith("/goldenPath/rn7/bigZips/rn7.2bit")
    assert gl.key_url("GCF_902167145.1").endswith(
        "/hubs/GCF/902/167/145/GCF_902167145.1/GCF_902167145.1.2bit")
    alias = ("# ucsc\tassembly\tgenbank\trefseq\n"
             "chr1\t1\tCM026974.1\tNC_051336.1\nchrZ9\t9\tCM0\tNC_ZZZ.1\n")
    asked = []

    def download(url, dest, **_k):
        asked.append(url)
        Path(dest).parent.mkdir(parents=True, exist_ok=True)
        Path(dest).write_text(alias)
        return Path(dest)

    monkeypatch.setattr(wf, "download", download)
    assert gl.load_aliases("rn7") == 2 and asked[0].endswith("rn7.chromAlias.txt")
    assert gt.match_chrom(["chr1", "chr2"], "NC_051336.1") == "chr1"
    assert gt.match_chrom(["NC_051336.1"], "chr1") == "NC_051336.1"
    assert gl.names_match(["NC_051336.1", "NC_ZZZ.1", "other"], gl.cached_aliases("rn7")) \
        == (2, 3)
    assert gl.load_aliases("rn7") == 2 and len(asked) == 1        # kept on this computer
    # checking a link: names (any of them) and lengths against the assembly
    sizes = "chr1\t260522016\nchrZ9\t100\n"

    def download2(url, dest, **_k):
        Path(dest).write_text(sizes if "chrom.sizes" in url else alias)
        return Path(dest)

    monkeypatch.setattr(wf, "download", download2)
    res = gl.check("rn7", {"NC_051336.1": 260522016, "NC_ZZZ.1": 99, "other": 5})
    assert res["same"] == 1 and res["other_length"] == ["NC_ZZZ.1"] \
        and res["unknown"] == ["other"]
    text, right = gl.check_text(res, "Rat (rn7)")
    assert not right and "1 of 3 sequences match Rat (rn7)" in text
    text, right = gl.check_text(gl.check("rn7", {"chr1": 260522016}), "Rat (rn7)")
    assert right and text.startswith("All 1 sequences match")

    fa = tmp_path / "rn7.fa"
    fa.write_text(">NC_051336.1\nACGT\n")
    mine = tmp_path / "rat_assembly.fa"
    mine.write_text(">NC_051336.1\nACGT\n")

    class C:
        def viewport(self):
            return type("V", (), {"update": lambda self: None})()

    class P:
        _data = {"contigs": [1]}
        _path = None
        canvas = C()

    p = P()
    p._session = {"reference": str(fa)}
    assert ot.web_genome_url(p) == "" and ot.panel_genome_url(p).endswith("rn7.2bit")
    p._session = {"reference": str(mine)}
    assert ot.panel_genome_url(p) == ""                        # its name says nothing
    gl.set_link(mine, "rn7")
    assert gl.key_for(mine) == "rn7" and ot.panel_genome_url(p).endswith("rn7.2bit")
    gl.set_link(fa, "-")                                       # unlinked by the user
    p._session = {"reference": str(fa)}
    assert ot.panel_genome_url(p) == ""
    p._session = {"reference": "https://hgdownload.soe.ucsc.edu/goldenPath/rn7/bigZips/"
                               "rn7.2bit"}
    assert ot.web_genome_url(p)


def test_add_a_card_from_the_online_genomes_list(qapp, monkeypatch):
    """qian 2026-12-09: + Add offers the online genomes list or a custom genome; a
    picked genome comes back as a filled-in card (name, address, icon)."""
    from editbrowser.backends import genome_catalog as gc
    from editbrowser.widgets import common_genomes as cg
    from editbrowser.widgets import genome_finder as gf

    entries = gc.parse_ucsc(_UCSC) + gc.parse_genark(_GI)
    rat = gc.Entry(key="rn7", source="ucsc", name="Rat", scientific="Rattus norvegicus",
                   assembly="Nov. 2020 (mRatBN7.2/rn7)", default_pos="chr1:1-1000")
    maize = next(e for e in entries if e.source == "genark")
    g = gf.card_for(rat)
    assert (g.name, g.db, g.genome, g.label, g.position) == \
        ("Rat", "rn7", "", "rn7", "chr1:1-1000")
    assert g.icon == "noto-rat" and g.origin == "user"
    assert g.genome_url.endswith("/goldenPath/rn7/bigZips/rn7.2bit")
    m = gf.card_for(maize)
    assert m.genome == maize.key and not m.db
    assert cg.icon_guess("Zea mays (maize)") == "noto-corn"
    assert cg.icon_guess("Something unknown") == ""

    picked = []

    class D:
        DialogCode = gf.AvailableGenomesDialog.DialogCode

        def __init__(self, parent, pick=""):
            picked.append(pick)
            self.picked = rat

        def exec(self):
            return self.DialogCode.Accepted

    monkeypatch.setattr(gf, "AvailableGenomesDialog", D)
    d = cg.CommonGenomesDialog(None)
    n = len(d.genomes)
    d._add_from_list()                                    # noqa: SLF001
    assert picked == ["Use this genome"] and len(d.genomes) == n + 1
    cur = d._current()                                    # noqa: SLF001
    assert cur.name == "Rat" and d.genome.text().endswith("rn7.2bit")
    assert d.reset_btn.isHidden()                         # a card of the user's own
    d._add()                                    # noqa: SLF001 - + : a new empty card
    assert d._current().name == "" and d.name.placeholderText() == "The name on the card"
    assert d.choose_btn.text() == "Fill in from online genomes…"
    d._choose_genome()                          # noqa: SLF001 - fills the whole card
    assert d._current().name == "Rat" and d._current().db == "rn7"
    # a second Rat in the list: the row says which one
    assert d.list.currentItem().text() == "Rat (rn7)" and d.name.text() == "Rat"
    d.reject()
    # + Add under the cards: no menu, straight to the window with a new empty card
    opened = []
    monkeypatch.setattr(cg.GenomeTiles, "edit",
                        lambda self, index=None, new=None: opened.append(new))
    tiles = cg.GenomeTiles()
    tiles.add()
    assert len(opened) == 1 and opened[0].name == "" and not opened[0].genome


def test_not_supported_only_once(qapp):
    """qian 2026-12-09: one "Not supported" group on top, none nested inside it."""
    from editbrowser.widgets.track_tree import CANNOT, TrackTree

    def T(n, ty="bigBed 12", url=True):
        t = th.HubTrack(name=n, label=n, type=ty, url=f"https://h/{n}.bb" if url else "")
        th._classify(t)  # noqa: SLF001
        return t

    comp = th.HubTrack(name="group_compGeno", label="Comparative genomics",
                       children=[T("chainA", "chain", False), T("chainB", "chain", False)])
    genes = th.HubTrack(name="group_genes", label="Genes", children=[T("g1")])
    tree = TrackTree(None)
    tree.fill(th.HubGenome(name="x", tracks=[genes, comp]), set())
    tops = [tree.topLevelItem(k).text(0) for k in range(tree.topLevelItemCount())]
    assert tops == ["Genes", CANNOT]
    box = tree.topLevelItem(1)
    assert box.child(0).text(0) == "Comparative genomics"
    assert [box.child(0).child(k).text(0) for k in range(box.child(0).childCount())] == \
        ["chainA", "chainB"]


def test_edit_an_online_gene_track(qapp, server, tmp_path, monkeypatch):
    """qian 2026-12-10: Edit on an online track did nothing. It is downloaded, the
    track reads the download, and a working copy opens to edit; repeats and other
    kinds of data offer no Edit."""

    from editbrowser.backends import genome_tracks as gt
    from editbrowser.widgets import contig_view as cv
    from editbrowser.widgets import gene_editor as ge
    from editbrowser.widgets import web_open as wo
    from tests.test_file_formats import GENEPRED_AS, GP_ROWS, write_bigbed

    root, base = server
    write_bigbed(root / "genes.bb", [("chr1", 10000), ("chr2", 40000)], GP_ROWS,
                 GENEPRED_AS, 20)
    write_bigbed(root / "plain.bb", [("chr1", 10000)],
                 [("chr1", 100, 200, "r1", "0", "+")], "", 6)
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "A" * 10000 + "\n>chr2\n" + "C" * 40000 + "\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [])
    panel = cv.ContigViewPanel(session)
    panel.show()
    for _ in range(50):
        qapp.processEvents()
    panel._load_tracks([Path(f"{base}/genes.bb"), Path(f"{base}/plain.bb")],
                       [{}, {}])
    t0 = time.time()
    while len(panel.canvas.tracks) < 2 and time.time() - t0 < 10:
        qapp.processEvents()
    genes, plain = panel.canvas.tracks[:2]
    assert wo.web_gene_models(genes) is True and wo.web_gene_models(plain) is False
    assert ge._web_ok(genes) and not ge._web_ok(plain)
    dl = tmp_path / "dl"
    dl.mkdir()
    asked = []
    _accept_place(monkeypatch, dl, asked)
    panel.genes.start_editing(0)
    t0 = time.time()
    while time.time() - t0 < 15 and not any(
            getattr(t, "path", None) and str(t.path).endswith("eb_curated.gff3")
            for t in panel.canvas.tracks):
        qapp.processEvents()
    assert asked and "is online. To edit its gene models" in asked[0]
    assert "genes.eb_curated.gff3" in asked[0]
    assert (dl / "genes.bb").is_file()
    paths = [Path(str(t.path)).name for t in panel.canvas.tracks]
    assert "genes.bb" in paths and "genes.eb_curated.gff3" in paths
    assert not wo.track_url(next(t for t in panel.canvas.tracks
                                 if Path(str(t.path)).name == "genes.bb"))
    assert any(ge._is_editable(t) for t in panel.canvas.tracks)
    panel.close()


def _accept_place(monkeypatch, folder, asked):
    """The download place window: its texts noted, the folder given, Download."""
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QLabel

    from editbrowser.widgets import web_open as wo

    QSettings().setValue("web/download_dir", str(folder))

    def run(self):
        asked.append(" ".join(lab.text() for lab in self.findChildren(QLabel)))
        return wo.Dialog.DialogCode.Accepted

    monkeypatch.setattr(wo.DownloadPlaceDialog, "exec", run)


def test_download_place_window(qapp, tmp_path):
    from PySide6.QtCore import QSettings

    from editbrowser.widgets import web_open as wo

    QSettings().setValue("web/download_dir", str(tmp_path))
    (tmp_path / "a.bb").write_text("x")
    d = wo.DownloadPlaceDialog(None, "Download to edit", "a.bb", 2_000_000,
                               intro="Augustus is online.", action="Download and edit")
    assert d.folder.text() == str(tmp_path) and d.ok.text() == "Download and edit"
    assert "will be replaced" in d.state.text() and "2 MB" in d.file_line.text()
    d.folder.setText(str(tmp_path / "new"))
    assert d.state.text() == "" and d.ok.isEnabled()
    assert d.dest() == tmp_path / "new" / "a.bb"
    d.folder.setText("")
    assert not d.ok.isEnabled()


def _ensembl_site(root, monkeypatch, base):
    """A tiny copy of the new Ensembl FTP: one yeast-like genome and gene set."""
    import pysam

    from editbrowser.backends import genome_catalog as gc

    d = root / "GCA/000/146/045/2/community/2018_10"
    (d / "genome").mkdir(parents=True)
    (d / "geneset").mkdir(parents=True)
    plain = root / "g.fa"
    plain.write_text(">I\n" + "ACGT" * 5000 + "\n>II\n" + "GGCC" * 3000 + "\n")
    pysam.tabix_compress(str(plain), str(d / "genome/unmasked.fa.bgz"))
    pysam.faidx(str(d / "genome/unmasked.fa.bgz"))
    gff = root / "genes.gff3"
    gff.write_text("##gff-version 3\n"
                   "I\tsgd\tgene\t101\t900\t.\t+\t.\tID=YAL001C;Name=TFC3\n"
                   "I\tsgd\tmRNA\t101\t900\t.\t+\t.\tID=t1;Parent=YAL001C\n"
                   "I\tsgd\texon\t101\t900\t.\t+\t.\tParent=t1\n"
                   "II\tsgd\tgene\t201\t600\t.\t-\t.\tID=YBL001C;Name=ECM15\n")
    pysam.tabix_compress(str(gff), str(d / "geneset/genes.gff3.bgz"))
    pysam.tabix_index(str(d / "geneset/genes.gff3.bgz"), preset="gff", csi=True,
                      force=True)
    old = root / "GCA/000/146/045/2/community/2018_04/geneset"
    old.mkdir(parents=True)
    (old / "genes.gff3.bgz").write_bytes((d / "geneset/genes.gff3.bgz").read_bytes())
    var = d / "variation/2026_06_25"
    var.mkdir(parents=True)
    vcf = root / "v.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=I>\n#CHROM\tPOS\tID\tREF\tALT\t"
                   "QUAL\tFILTER\tINFO\nI\t5\t.\tA\tG\t.\t.\t.\n")
    pysam.tabix_compress(str(vcf), str(var / "short_variant-eva.vcf.gz"))
    pysam.tabix_index(str(var / "short_variant-eva.vcf.gz"), preset="vcf", csi=True,
                      force=True)
    data = {"last_updated": "2026-11-18", "species": {"Saccharomyces_cerevisiae_S288C": {
        "taxid": 559292, "scientific_name": "Saccharomyces cerevisiae",
        "common_name": "baker's yeast", "strain": "S288C",
        "assemblies": {"GCA_000146045.2": {"name": "R64-1-1", "genebuild_providers": {
            "community": {"2018_04": {}, "2018_10": {}}}}}}}}
    (root / "species.json").write_text(json.dumps(data))
    monkeypatch.setattr(gc, "ENSEMBL_FTP", base)
    monkeypatch.setattr(gc, "ENSEMBL_LIST", f"{base}/species.json")


def test_ensembl_genomes(qapp, server, monkeypatch):
    """qian 2026-12-10: the new Ensembl's genomes in Browse online genomes; the
    genome and gene set are read in pieces (.bgz with .fai/.gzi and .csi)."""
    from editbrowser.backends import genome_catalog as gc
    from editbrowser.backends import gff_features as gf
    from editbrowser.backends import web_genome as wg
    from editbrowser.backends import web_tracks as wt
    from editbrowser.widgets import web_open as wo

    root, base = server
    _ensembl_site(root, monkeypatch, base)
    got = gc.load_ensembl()
    assert len(got) == 1
    e = got[0]
    assert e.key == "GCA_000146045.2 community 2018_10"      # the newest gene set
    assert e.name == "baker's yeast (S288C)" and e.assembly == "R64-1-1"
    assert e.genome_url.endswith("/2018_10/genome/unmasked.fa.bgz")
    assert gc.ENSEMBL_GROUP in gc.groups(got) and gc.in_group(got, gc.ENSEMBL_GROUP) == [e]
    assert "Ensembl" in e.source_label() and "2018-10" in e.detail()
    assert gc.search(got, "yeast") == [e]
    plan = wo.resolve_found(e, "", lambda *a: None, lambda: False)
    assert plan.genome_url == e.genome_url
    assert plan.tracks[0][0].endswith("geneset/genes.gff3.bgz")
    assert plan.tracks[0][1]["label"] == "Genes (community, 2018-10)"
    path = wg.open_genome(e.genome_url)
    assert wf.is_web_path(path)
    t = wt.open_web_track(plan.tracks[0][0], reference_names=["I", "II"])
    assert t is not None and wf.local_name(plan.tracks[0][0]) == "genes.gff3.gz"
    names = {f.info.get("Name") for f, _r in t.fetch("I", 0, 20000)}
    assert "TFC3" in names
    # read again after a week: the cut-down list is kept, species.json is not
    assert (gc._dir() / "ensembl_genomes.json").is_file()
    assert not (gc._dir() / "ensembl_species.json").exists()
    # the Online tab lists what Ensembl keeps for the assembly (qian: not UCSC)
    assert gc.list_source(e.genome_url) == "Ensembl" and gc.genome_source(e.genome_url) is None
    hub, g = gc.tracks_for(e.genome_url)
    boxes = {t.label: t for t in g.tracks}
    assert [c.label for c in boxes["Gene sets"].children] == ["Genes (community, 2018-10)",
                                                             "Genes (community, 2018-04)"]
    assert boxes["Gene sets"].children[0].visible and gc.showable(boxes["Gene sets"])
    assert [c.label for c in boxes["Variation"].children] == ["Variants, eva (2026-06-25)"]
    assert g.name == "GCA_000146045.2"
    # Ensembl's IDs carry their type: shown without it
    f = gf.GffFeature("I", "e", "gene", 1, 10, "+", ".", ".", {"ID": "gene:YAL001C"})
    assert f.label() == "YAL001C"
    # the genome's tab says what it is, not "unmasked.fa.gz"
    wf.set_label(path, "baker's yeast (S288C) R64-1-1")
    assert wf.shown_name(path) == "baker's yeast (S288C) R64-1-1"


def test_genark_collections():
    from editbrowser.backends import genome_catalog as gc

    entries = [gc.Entry("GCA_018471515.1", "genark", "human", "Homo sapiens", "x",
                        "primates", "9606"),
               gc.Entry("GCA_000001405.1", "genark", "human old", "Homo sapiens", "y",
                        "primates", "9606", legacy=True)]
    text = ("genome GCA_018471515.1\ntaxId 9606\ndescription human (HG00438.mat 2021)\n\n"
            "genome GCA_044165215.1\ntaxId 9606\ndescription human (HG00097 hap1 2024)\n"
            "organism HG00097 hap1\n")
    gc.mark_collection(entries, "hprc", gc.parse_collection(text))
    assert [e.key for e in gc.in_group(entries, "hprc")] == ["GCA_018471515.1",
                                                             "GCA_044165215.1"]
    assert entries[2].name == "human (HG00097 hap1 2024)"
    gs = gc.groups(entries)
    assert gs.index("primates") < gs.index("hprc") < gs.index(gc.LEGACY_GROUP) < gs.index(gc.ALL)
    assert gc.group_label("hprc").startswith("UCSC GenArk, HPRC")
    assert [e.key for e in gc.in_group(entries, gc.LEGACY_GROUP)] == ["GCA_000001405.1"]
    assert "HPRC" in entries[0].source_label()
    # a genome kept in the collection's own hub opens from that hub
    gc.mark_collection(entries, "global", gc.parse_collection(
        "genome GCA_003601015.1_HG03807_prelim_1.0\ndescription Bengali, Bangladesh\n"
        "scientificName Homo sapiens\n"), hub_url="https://h/hubs/globalReference/hub.txt")
    e = gc.in_group(entries, "global")[0]
    assert e.source == "hub" and e.path.endswith("globalReference/hub.txt")
    assert e.source_label() == "UCSC hub, Global human reference genomes"


def test_a_file_changed_online_is_said_once(server):
    """qian 2026-12-10: online files change; the new version is read and the track
    says so once."""
    root, base = server
    (root / "a.gff3").write_text("chr1\t.\tgene\t1\t10\t.\t+\t.\tID=a\n")
    url = f"{base}/a.gff3"
    p = wf.open_whole(url)
    assert wf.take_change_note(p) == ""
    time.sleep(1.1)
    (root / "a.gff3").write_text("chr1\t.\tgene\t1\t20\t.\t+\t.\tID=a\nchr1\t.\tgene\t30"
                                 "\t40\t.\t+\t.\tID=b\n")
    p = wf.open_whole(url)
    assert "ID=b" in p.read_text()
    note = wf.take_change_note(p)
    assert note.startswith("This file changed online since you last opened it")
    assert wf.take_change_note(p) == ""                   # said once
    assert wf.local_name(f"{base}/x/genes.gff3.bgz") == "genes.gff3.gz"


def test_busy_server_is_asked_again(monkeypatch):
    """EBI's FTP refuses about 1 connection in 5: asked again after a wait."""
    import http.client

    calls, waits = [], []
    monkeypatch.setattr(wf, "BUSY_WAITS", (0.5, 1.0, 2.0))
    monkeypatch.setattr(wf.time, "sleep", lambda s: waits.append(s))

    class Conn:
        def request(self, *a, **k):
            calls.append(1)
            if len(calls) < 3:
                raise ConnectionRefusedError(61, "Connection refused")

        def getresponse(self):
            r = type("R", (), {"status": 200, "getheader": lambda s, k, d=None: d,
                               "read": lambda s: b""})()
            return r

    monkeypatch.setattr(wf, "_connection", lambda *a: Conn())
    monkeypatch.setattr(wf, "_drop_connection", lambda c: None)
    resp, _u = wf._request_direct("https://ftp.example.org/a.txt")
    assert resp.status == 200 and len(calls) == 3 and waits == [0.5]
    calls.clear()
    waits.clear()

    class Down(Conn):
        def request(self, *a, **k):
            calls.append(1)
            raise ConnectionRefusedError(61, "Connection refused")

    monkeypatch.setattr(wf, "_connection", lambda *a: Down())
    with pytest.raises(wf.WebError):
        wf._request_direct("https://ftp.example.org/a.txt")
    assert len(calls) == 5 and waits == [0.5, 1.0, 2.0]


def test_a_local_path_in_open_genome_from_the_web(qapp, tmp_path):
    """A path on this computer opens as File › Open genome… does (qian 2026-12-11)."""
    from editbrowser.widgets import web_open as wo

    fa = tmp_path / "g x.fa"
    fa.write_text(">c\nACGT\n")
    assert wo._local_path(str(fa)) == fa
    assert wo._local_path(f'"{fa}"') == fa
    assert wo._local_path("file://" + str(fa).replace(" ", "%20")) == fa
    for web in ("https://a/b.fa", "GCF_000001405.40", "hg38", ""):
        assert wo._local_path(web) is None


def test_a_copied_track_address_can_be_added_again(qapp):
    """Copy web address gives text that Add tracks and a card's Tracks box take
    back, with a name (qian 2026-12-11)."""
    from editbrowser.backends import ucsc_api_tracks as ua
    from editbrowser.widgets import web_open as wo

    api = ua.api_url("danRer11", "est")
    plan = wo.resolve([api], "danRer11", lambda *a: None, lambda: False)
    assert plan.tracks == [(api, {"label": "est"})]
    bb = "https://hgdownload.soe.ucsc.edu/gbdb/danRer11/ncbiRefSeq/ncbiRefSeq.bb"
    plan = wo.resolve([f"{bb}  NCBI RefSeq"], "danRer11", lambda *a: None, lambda: False)
    assert plan.tracks == [(bb, {"label": "NCBI RefSeq"})]


def test_file_menu_genome_lists_are_short(qapp, tmp_path):
    """qian 2026-12-11: the File menu ran off the screen with many genomes; each list
    shows a few lines and the rest sit in a "More … (N)" submenu. A genome with one
    name in two folders gets a note in brackets."""
    from editbrowser.widgets import genome_browser_window as gbw

    refs = []
    for i in range(gbw.MENU_LIST_MAX + 3):
        f = tmp_path / f"g{i}.fa"
        f.write_text(">c\nACGT\n")
        refs.append(f)
    other = tmp_path / "other"
    other.mkdir()
    twin = other / "g0.fa"
    twin.write_text(">c\nACGT\n")
    for ref in refs + [twin]:
        s = tmp_path / f"{ref.parent.name}_{ref.stem}.rvgb"
        gt.write_session(s, ref, [])
        gbw.remember_session(s)
    win = gbw.GenomeBrowserWindow(None, None)
    try:
        win._fill_genome_menu(win.file_menu)                 # noqa: SLF001
        acts = win.file_menu.actions()
        head = [a.text() for a in acts].index("Recent genomes")
        items = []
        for a in acts[head + 1:]:
            if a.isSeparator():
                break
            items.append(a)
        assert len(items) == gbw.MENU_LIST_MAX + 1
        more = items[-1].menu()
        assert more is not None
        n = len(refs) + 1 - gbw.MENU_LIST_MAX
        assert items[-1].text() == f"More recent genomes ({n})"
        assert len(more.actions()) == n
        # newest first: the twin in "other" came last, so it is first and has a note
        assert items[0].text() == "g0.fa (other)"
        assert more.actions()[-1].text().startswith("g0.fa (")
        assert more.actions()[-1].toolTip() == str(refs[0])
    finally:
        win.close()


def test_genome_labels_tell_twins_apart(tmp_path):
    from editbrowser.widgets import genome_browser_window as gbw

    a, b = tmp_path / "x" / "d.2bit", tmp_path / "y" / "d.2bit"
    assert gbw._genome_labels([a, b]) == ["d.2bit (x)", "d.2bit (y)"]
    s1, s2 = tmp_path / "d.2bit_browser.ebsession", tmp_path / "zebrafish.rvgb"
    assert gbw._genome_labels([a, a], [s1, s2]) == ["d.2bit", "d.2bit (zebrafish)"]
    assert gbw._genome_labels([a, a], [s1, s1]) == ["d.2bit", "d.2bit (2)"]


def test_downloading_a_genome_fetches_only_the_parts_not_stored_yet(server, tmp_path,
                                                                    monkeypatch):
    """qian 2026-12-13: a web genome read in pieces is copied from what is stored;
    only the parts never looked at are fetched."""
    import types

    from editbrowser.widgets import online_tracks as ot
    from editbrowser.widgets import web_open as wo

    root, base = server
    data = np.random.default_rng(1).integers(0, 256, 60 * wf.BLOCK + 123,
                                             dtype=np.uint8).tobytes()
    (root / "g.2bit").write_bytes(data)
    url = f"{base}/g.2bit"
    m = wf.open_mirror(url, "genome")
    m.ensure([(0, 20 * wf.BLOCK)], wait=True)
    m.flush()
    _Handler.requests = []
    dest = tmp_path / "out" / "g.2bit"
    dest.parent.mkdir()
    monkeypatch.setattr(ot, "web_genome_url", lambda _p: url)
    monkeypatch.setattr(wo, "run_and_wait", lambda *a: ({"size": len(data)}, ""))
    monkeypatch.setattr(wo, "ask_download_place", lambda *a, **k: dest)

    def run_now(_parent, _title, _heading, fn, on_done):
        try:
            got, err = fn(lambda *_a: None, lambda: False), ""
        except Exception as exc:  # noqa: BLE001
            got, err = None, str(exc)
        on_done(got, err)

    monkeypatch.setattr(wo, "run_with_progress", run_now)
    panel = types.SimpleNamespace(canvas=types.SimpleNamespace(tracks=[]),
                                  _current_locus=lambda: "", window=lambda: None)
    wo.download_genome(panel)
    assert dest.read_bytes() == data
    asked = [r for p, r in _Handler.requests if p.endswith("/g.2bit") and r]
    assert asked and all(int(r.split("=")[1].split("-")[0]) >= 20 * wf.BLOCK
                         for r in asked)
    # all of it stored now: a second download fetches nothing
    _Handler.requests = []
    dest.unlink()
    wo.download_genome(panel)
    assert dest.read_bytes() == data
    assert not [p for p, _r in _Handler.requests if p.endswith("/g.2bit")]


def test_old_gbweb_cache_index_is_renamed_to_ebweb(tmp_path):
    """qian 2026-12-21: the web cache index is <name>.ebweb (+ .parts); a cache made
    before (<name>.gbweb) is renamed when met, so nothing is fetched again."""
    folder = tmp_path / "tracks"
    data = folder / "host" / "a.bw"
    data.parent.mkdir(parents=True)
    data.write_bytes(b"x")
    data.with_name("a.bw.gbweb").write_text('{"url": "https://h/a.bw"}', encoding="utf-8")
    data.with_name("a.bw.gbweb.parts").write_bytes(b"\x01")
    assert wf.cached_files(folder) == [data]
    assert data.with_name("a.bw.ebweb").is_file() and not data.with_name("a.bw.gbweb").exists()
    assert wf.parts_path(data) == data.with_name("a.bw.ebweb.parts")
    assert wf.parts_path(data).read_bytes() == b"\x01"
    assert wf.meta_path(data).name == "a.bw.ebweb"
