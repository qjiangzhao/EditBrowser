"""UCSC track hubs, assembly hubs and UCSC browser links.

A *track hub* is a ``hub.txt`` on a web server that lists genomes (``genomes.txt``)
and, for each, a ``trackDb.txt`` of tracks: name, label, type, colour, grouping
(composite tracks, super tracks, multiWig containers) and the data file
(``bigDataUrl``). An *assembly hub* also gives the genome itself (``twoBitPath``).
``useOneFile on`` puts all of it in ``hub.txt``.

``read_hub`` reads a hub into ``Hub`` / ``HubGenome`` / ``HubTrack``; each track says
whether EditBrowser can show it (``supported``) and, if not, why (``note``).

``parse_link`` reads any address the user pastes: a hub, a UCSC Genome Browser view
(``hgTracks?db=…&position=…&hubUrl=…``), a GenArk assembly, or a data file.
UCSC *saved sessions* (``/s/user/name``, ``hgS_otherUserName``) are kind 'session'
and are read by ``ucsc_session.py``; ``hgsid`` links (one browser's own cart) are
refused with a note.
"""

from __future__ import annotations

import re
import urllib.parse
from dataclasses import dataclass, field

from . import web_files as wf

UCSC_DOWNLOAD = "https://hgdownload.soe.ucsc.edu"
UCSC_HOSTS = ("genome.ucsc.edu", "genome-euro.ucsc.edu", "genome-asia.ucsc.edu",
              "genome-preview.ucsc.edu", "hgdownload.soe.ucsc.edu",
              "hgdownload.cse.ucsc.edu", "hgdownload.gi.ucsc.edu")

# track type (first word) -> (kind EditBrowser reads, file name ending to use)
_TYPES = {
    "bigWig": "bigwig",
    "bam": "bam",
    "cram": "cram",
    "vcfTabix": "vcf",
    "vcfPhasedTrio": "vcf",
}
_BIGBED_TYPES = ("bigBed", "bigGenePred", "bigNarrowPeak", "bigPsl", "bigChain",
                 "bigBarChart", "bigLolly", "bigDbSnp", "bigRmsk", "bigInteract",
                 "bigMethyl", "bigQuickLiftChain")
_NEVER = {
    "bigMaf": "multiple alignments (bigMaf) are not shown yet",
    "hic": "Hi-C contact maps are not shown yet",
    "halSnake": "HAL alignments are not shown yet",
    "bigDbSnp": "",
}


@dataclass
class HubTrack:
    name: str
    label: str = ""
    long_label: str = ""
    type: str = ""
    url: str = ""                    # bigDataUrl, made absolute
    index_url: str = ""              # bigDataIndex, when the hub names it
    color: str = ""                  # "r,g,b"
    windowing: str = ""              # windowingFunction (bigWig): mean / maximum / …
    parent: str = ""
    visible: bool = True             # shown by default in the hub (visibility not hide)
    is_container: bool = False       # composite / super track / multiWig: holds others
    kind: str = ""                   # bigwig / bam / vcf / bigbed / …
    supported: bool = False
    note: str = ""                   # why it cannot be shown
    children: list = field(default_factory=list)

    def color_hex(self) -> str:
        m = re.fullmatch(r"\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*", self.color or "")
        if not m:
            return ""
        return "#" + "".join(f"{max(0, min(255, int(x))):02x}" for x in m.groups())


@dataclass
class HubGenome:
    name: str                        # e.g. hg38, or GCA_… for an assembly hub
    label: str = ""
    trackdb_url: str = ""
    twobit_url: str = ""             # assembly hubs only
    default_pos: str = ""
    organism: str = ""
    tracks: list[HubTrack] = field(default_factory=list)       # top level, as a tree

    @property
    def assembly_hub(self) -> bool:
        return bool(self.twobit_url)

    def all_tracks(self) -> list[HubTrack]:
        out: list[HubTrack] = []

        def walk(ts):
            for t in ts:
                out.append(t)
                walk(t.children)

        walk(self.tracks)
        return out

    def data_tracks(self) -> list[HubTrack]:
        return [t for t in self.all_tracks() if t.url]


@dataclass
class Hub:
    url: str
    name: str = ""
    label: str = ""
    long_label: str = ""
    genomes: list[HubGenome] = field(default_factory=list)


# --------------------------------------------------------------------------- text


def parse_stanzas(text: str) -> list[dict]:
    """``key value`` lines in blank-line separated stanzas (``#`` comments, a ``\\``
    at a line end joins the next line)."""
    stanzas: list[dict] = []
    cur: dict = {}
    joined: list[str] = []
    buf = ""
    for raw in text.splitlines():
        line = raw.rstrip("\r")
        if line.rstrip().endswith("\\"):
            buf += line.rstrip()[:-1] + " "
            continue
        joined.append(buf + line)
        buf = ""
    if buf:
        joined.append(buf)
    for line in joined:
        s = line.strip()
        if not s:
            if cur:
                stanzas.append(cur)
                cur = {}
            continue
        if s.startswith("#"):
            continue
        key, _sp, value = s.partition(" ")
        if key in cur and key == "include":
            cur.setdefault("_includes", []).append(value.strip())
            continue
        cur[key] = value.strip()
    if cur:
        stanzas.append(cur)
    return stanzas


def _includes(text: str, base: str, depth: int = 0) -> str:
    """trackDb text with its ``include`` lines replaced by the files they name."""
    if depth > 5:
        return text
    out = []
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("include "):
            rel = s.split(None, 1)[1].split()[0]
            url = wf.join_url(base, rel)
            try:
                out.append(_includes(wf.fetch_text(url), url, depth + 1))
            except wf.WebError:
                pass
            out.append("")
        else:
            out.append(line)
    return "\n".join(out)


# --------------------------------------------------------------------------- hubs


def _bigbed_supported() -> bool:
    """True once EditBrowser opens bigBed files (another part of the app)."""
    from pathlib import Path

    from . import genome_tracks as gt

    try:
        return gt.track_kind_for(Path("x.bb")) is not None
    except Exception:  # noqa: BLE001
        return False


def _classify(t: HubTrack) -> None:
    word = (t.type.split() or [""])[0]
    if t.is_container or not t.url:
        t.kind, t.supported = "", False
        return
    low = t.url.lower().split("?")[0]
    if word in _TYPES:
        t.kind = _TYPES[word]
        if word == "bam" and low.endswith(".cram"):
            t.kind = "cram"
        t.supported = True
        if t.kind == "cram":
            t.note = "CRAM from the web is downloaded whole"
    elif word in _NEVER and _NEVER[word]:
        t.kind, t.note = word.lower(), _NEVER[word]
    elif word in _BIGBED_TYPES or low.endswith((".bb", ".bigbed")):
        t.kind = "bigbed"
        t.supported = _bigbed_supported()
        if not t.supported:
            t.note = f"{word or 'bigBed'} tracks need bigBed support (coming)"
        elif word not in ("bigBed", "bigGenePred", "bigNarrowPeak"):
            t.note = f"{word} drawn as plain features"
    elif word in _NEVER and _NEVER[word]:
        t.kind, t.note = word.lower(), _NEVER[word]
    else:
        t.kind, t.note = word.lower(), f"{word or 'this'} tracks are not shown yet"


def _tracks_from(stanzas: list[dict], base: str) -> list[HubTrack]:
    """trackDb stanzas -> the tree of tracks (containers hold their children)."""
    by_name: dict[str, HubTrack] = {}
    order: list[HubTrack] = []
    for st in stanzas:
        name = st.get("track") or ""
        if not name:
            continue
        t = HubTrack(name=name)
        t.label = st.get("shortLabel", name)
        t.long_label = st.get("longLabel", "")
        t.type = st.get("type", "")
        data = st.get("bigDataUrl", "")
        t.url = wf.join_url(base, data) if data else ""
        idx = st.get("bigDataIndex", "")
        t.index_url = wf.join_url(base, idx) if idx else ""
        t.color = st.get("color", "")
        t.windowing = (st.get("windowingFunction") or "").strip().lower()
        t.parent = (st.get("parent") or st.get("superTrack", "") if "parent" in st
                    else "").split()[0] if (st.get("parent")) else ""
        sup = st.get("superTrack", "")
        if sup and sup.split()[0] not in ("on",):
            t.parent = t.parent or sup.split()[0]
        vis = (st.get("visibility") or "").strip().lower()
        t.visible = vis not in ("hide",)
        par = st.get("parent", "")
        if par.split()[1:2] == ["off"]:
            t.visible = False
        t.is_container = (st.get("compositeTrack", "").startswith("on")
                          or sup.startswith("on") or st.get("container") == "multiWig"
                          or (not data and t.type.split()[:1] != []
                              and any(s.get("parent", "").split()[:1] == [name]
                                      for s in stanzas)))
        _classify(t)
        by_name[name] = t
        order.append(t)
    top: list[HubTrack] = []
    for t in order:
        p = by_name.get(t.parent) if t.parent and t.parent != t.name else None
        if p is not None:
            p.is_container = True
            p.children.append(t)
        else:
            top.append(t)
    for t in order:                  # a container never holds data of its own
        if t.is_container and not t.url:
            t.supported = False
    return top


def read_hub(url: str) -> Hub:
    """A hub: its genomes and each genome's tracks (fetched now, a few small files)."""
    url = wf.as_url(url)
    text = wf.fetch_text(url)
    stanzas = parse_stanzas(text)
    if not stanzas or "hub" not in stanzas[0]:
        raise wf.WebError(f"{wf.url_name(url)} is not a track hub (no 'hub' line).")
    head = stanzas[0]
    hub = Hub(url=url, name=head.get("hub", ""), label=head.get("shortLabel", ""),
              long_label=head.get("longLabel", ""))
    one_file = head.get("useOneFile", "").lower() == "on"
    if one_file:
        rest = stanzas[1:]
        gst = next((s for s in rest if "genome" in s), {})
        g = _genome_from(gst, url)
        g.tracks = _tracks_from([s for s in rest if "track" in s], url)
        hub.genomes.append(g)
        return hub
    gfile = head.get("genomesFile")
    if not gfile:
        raise wf.WebError(f"{wf.url_name(url)} names no genomesFile.")
    gurl = wf.join_url(url, gfile)
    for gst in parse_stanzas(wf.fetch_text(gurl)):
        if "genome" not in gst:
            continue
        hub.genomes.append(_genome_from(gst, gurl))
    if not hub.genomes:
        raise wf.WebError(f"{wf.url_name(gurl)} lists no genomes.")
    return hub


def _genome_from(st: dict, base: str) -> HubGenome:
    g = HubGenome(name=st.get("genome", ""))
    g.label = st.get("description") or st.get("scientificName") or st.get("organism", "")
    g.organism = st.get("organism", "")
    g.default_pos = st.get("defaultPos", "")
    if st.get("trackDb"):
        g.trackdb_url = wf.join_url(base, st["trackDb"])
    if st.get("twoBitPath"):
        g.twobit_url = wf.join_url(base, st["twoBitPath"])
    return g


def load_tracks(genome: HubGenome) -> HubGenome:
    """Fill ``genome.tracks`` from its trackDb (and the files it includes)."""
    if genome.tracks or not genome.trackdb_url:
        return genome
    text = _includes(wf.fetch_text(genome.trackdb_url), genome.trackdb_url)
    genome.tracks = _tracks_from(parse_stanzas(text), genome.trackdb_url)
    return genome


# --------------------------------------------------------------------------- links


@dataclass
class Link:
    """What a pasted address is. ``kind``: 'hub', 'ucsc' (a UCSC view: genome
    ``db`` plus maybe hubs), 'genome' (a FASTA / 2bit file), 'track' (a data file),
    'session' (a UCSC saved session: cannot be read) or 'unknown'."""

    kind: str
    url: str = ""
    db: str = ""
    position: str = ""
    hubs: list[str] = field(default_factory=list)
    note: str = ""


GENOME_ENDINGS = (".fa", ".fasta", ".fna", ".fas", ".fsa", ".fa.gz", ".fasta.gz",
                  ".fna.gz", ".fas.gz", ".2bit", ".fa.bgz", ".fasta.bgz", ".fna.bgz")


def genark_hub(acc: str) -> str:
    """The GenArk assembly hub of an NCBI assembly (GCA_/GCF_ accession)."""
    m = re.fullmatch(r"(GC[AF])_(\d{3})(\d{3})(\d{3})\.(\d+)", acc.strip())
    if not m:
        return ""
    pre, a, b, c, v = m.groups()
    return f"{UCSC_DOWNLOAD}/hubs/{pre}/{a}/{b}/{c}/{pre}_{a}{b}{c}.{v}/hub.txt"


def ucsc_genome_urls(db: str) -> list[str]:
    """Where UCSC keeps the sequence of one of its own assemblies (2bit, FASTA)."""
    base = f"{UCSC_DOWNLOAD}/goldenPath/{db}/bigZips/{db}"
    return [base + ".2bit", base + ".fa.gz"]


def parse_link(text: str) -> Link:
    """Read one pasted address (see ``Link``)."""
    t = text.strip().strip("<>\"'")
    if not t:
        return Link("unknown")
    if not wf.is_url(t):
        if re.fullmatch(r"GC[AF]_\d{9}\.\d+", t):
            return Link("hub", url=genark_hub(t))
        return Link("unknown", note="Not a web address.")
    url = wf.as_url(t)
    u = urllib.parse.urlsplit(url)
    host = (u.hostname or "").lower()
    q = urllib.parse.parse_qs(u.query)
    path = u.path
    if host.endswith("ucsc.edu") and (path.startswith("/s/")
                                       or "hgS_otherUserName" in q or "hgS_doOtherUser" in q):
        return Link("session", url=url, note=(
            "This is a saved UCSC session. Its tracks are kept in UCSC's own database, "
            "which other programs cannot read. In the UCSC browser, open the session, "
            "then use My Data › Track Hubs or the hub's address instead."))
    if host.endswith("ucsc.edu") and "/cgi-bin/" in path:
        db = (q.get("db") or q.get("genome") or q.get("org") or [""])[0]
        hubs = [h for h in (q.get("hubUrl") or []) + (q.get("hubClear") or [])
                + (q.get("genome_hub") or []) if h]
        pos = (q.get("position") or [""])[0]
        if not db and not hubs:
            if "hgsid" in q:
                return Link("session", url=url, note=(
                    "This link points to a browsing session kept on the UCSC server "
                    "(hgsid), which other programs cannot read. Copy a link with "
                    "db= (and hubUrl= for hubs) instead, from View › In Other Genomes "
                    "or the address bar after choosing the genome."))
            return Link("unknown", url=url, note="The link names no genome (db=).")
        if db.startswith(("GCA_", "GCF_")) and not hubs:
            hubs = [genark_hub(db)] if genark_hub(db) else []
        return Link("ucsc", url=url, db=db, position=pos, hubs=hubs)
    low = urllib.parse.unquote(path).lower()
    if low.endswith(".txt") and ("hub" in low.rsplit("/", 1)[-1]):
        return Link("hub", url=url)
    if low.endswith(GENOME_ENDINGS):
        return Link("genome", url=url)
    if low.endswith((".rvgb", ".ebgb", ".ebsession")):
        return Link("unknown", url=url, note="Sessions open from a file on this computer.")
    return Link("track", url=url)
