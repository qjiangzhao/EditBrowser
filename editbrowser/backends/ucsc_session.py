"""UCSC Genome Browser saved sessions (qian 2026-12-09).

A shared UCSC session (``genome.ucsc.edu/s/<user>/<name>`` or a link with
``hgS_otherUserName`` / ``hgS_otherUserSessionName``) is opened the way the UCSC
browser's own "My Sessions" page does it, in two requests:

1. ``hgSession?hgS_doOtherUser=submit&hgS_otherUserName=…&hgS_otherUserSessionName=…``
   loads the session into a new UCSC cart (its ``hgsid`` is in the page);
2. ``hgSession?hgsid=…&hgS_doSaveLocal=submit&hgS_saveLocalFileName=`` returns that
   cart as text, one ``name value`` a line ("Save settings to a local file" in the
   UCSC browser), with an ``assumesHub id=url …`` line for the connected hubs.

The same text saved from the UCSC browser by hand (My Data › My Sessions › Save
settings to a local file) opens too.

From the settings this takes: the genome (``db``; an assembly hub's own genome),
the place in view (``position``), tracks of connected hubs that are switched on
(``hub_<id>_<track> full|pack|squish|dense``), custom tracks that are data files
(``bigDataUrl=`` lines of the custom track file), and built-in UCSC tracks that UCSC
also offers as files (genes, MANE, conservation). Built-in tracks kept only in UCSC's
own database cannot be read from outside; they are listed by name.
"""

from __future__ import annotations

import re
import shlex
import urllib.parse
from dataclasses import dataclass, field

from . import track_hubs as th
from . import web_files as wf

DOWNLOAD = th.UCSC_DOWNLOAD
SHOWN = ("full", "pack", "squish", "dense", "show")


class SessionError(wf.WebError):
    pass


@dataclass
class SessionRef:
    host: str            # genome.ucsc.edu (or a mirror)
    user: str
    name: str

    @property
    def label(self) -> str:
        return f"UCSC {self.name}"


@dataclass
class SessionParts:
    db: str = ""
    position: str = ""
    hubs: dict = field(default_factory=dict)          # id -> hub.txt address
    hub_tracks: dict = field(default_factory=dict)    # hub id -> [track names shown]
    native: list = field(default_factory=list)        # built-in track names shown
    custom_file: str = ""                             # the custom tracks' file address
    host: str = "genome.ucsc.edu"


def session_ref(url: str) -> SessionRef | None:
    """The user and session name of a shared UCSC session link, else None."""
    u = urllib.parse.urlsplit(wf.as_url(url.strip()))
    host = (u.hostname or "").lower()
    if not host.endswith("ucsc.edu"):
        return None
    m = re.match(r"^/s/([^/]+)/(.+?)/?$", u.path or "")
    if m:
        return SessionRef(host, urllib.parse.unquote(m.group(1)),
                          urllib.parse.unquote(m.group(2)))
    q = urllib.parse.parse_qs(u.query)
    user = (q.get("hgS_otherUserName") or [""])[0]
    name = (q.get("hgS_otherUserSessionName") or [""])[0]
    if user and name:
        return SessionRef(host, user, name)
    return None


def _get(url: str, cookie: str = "") -> tuple[str, str]:
    """(text, cookie) of one request; the cookie UCSC sets is sent on."""
    resp, final = wf._request(url, {"Cookie": cookie} if cookie else None)  # noqa: SLF001
    if resp.status != 200:
        raise wf._status_error(resp, final)  # noqa: SLF001
    jar = [cookie] if cookie else []
    for k, v in resp.getheaders():
        if k.lower() == "set-cookie":
            jar.append(v.split(";", 1)[0])
    data = resp.read(16 * 1024 ** 2)
    if data[:2] == b"\x1f\x8b":
        import gzip

        data = gzip.decompress(data)
    return data.decode("utf-8", errors="replace"), "; ".join(c for c in jar if c)


def fetch_settings(ref: SessionRef, progress=None, cancel=None) -> str:
    """The session's settings as text (see the module notes)."""
    base = f"https://{ref.host}/cgi-bin/hgSession"
    q = urllib.parse.urlencode({"hgS_doOtherUser": "submit",
                                "hgS_otherUserName": ref.user,
                                "hgS_otherUserSessionName": ref.name})
    if progress:
        progress(f"Opening the UCSC session {ref.name}", 0.1)
    page, cookie = _get(f"{base}?{q}")
    m = re.search(r"hgsid[\"']?\s*(?:=|value=|:)\s*[\"']?(\d+_[A-Za-z0-9]+)", page)
    if not m:
        if re.search(r"captcha|turnstile|are you a human|robot", page, re.I):
            raise SessionError(
                "UCSC asked to check that a person is using it, so the session could "
                "not be read here. In the UCSC browser, open the session, then use My "
                "Data › My Sessions › Save settings to a local file, and open that file "
                "here (paste its path in File › Open from the web).")
        if re.search(r"not found|does not exist|no session", page, re.I):
            raise SessionError(f"UCSC has no shared session {ref.name} of {ref.user}. "
                               "Is it shared (the Share box on My Sessions)?")
        raise SessionError("UCSC did not open the session (no hgsid in its answer).")
    if cancel and cancel():
        raise wf.WebError("Cancelled.")
    if progress:
        progress("Reading the session's settings", 0.4)
    q2 = urllib.parse.urlencode({"hgsid": m.group(1), "hgS_doSaveLocal": "submit",
                                 "hgS_saveLocalFileName": "",
                                 "hgS_saveLocalFileCompress": "none"})
    text, _c = _get(f"{base}?{q2}", cookie)
    if not looks_like_settings(text):
        raise SessionError("UCSC did not send the session's settings. Save them from "
                           "the UCSC browser instead (My Data › My Sessions › Save "
                           "settings to a local file) and open that file here.")
    return text


def looks_like_settings(text: str) -> bool:
    return bool(re.search(r"^db \S+", text, re.M)) and "<html" not in text[:500].lower()


def parse_settings(text: str, host: str = "genome.ucsc.edu") -> SessionParts:
    parts = SessionParts(host=host)
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("assumesHub"):
            for tok in line.split()[1:]:
                hid, _eq, url = tok.partition("=")
                if hid.isdigit() and url:
                    parts.hubs[hid] = urllib.parse.unquote(url)
            continue
        name, _sp, value = line.partition(" ")
        value = value.strip()
        if "%" in value and " " not in value:
            value = urllib.parse.unquote(value)
        if name == "db":
            parts.db = value
        elif name == "position":
            parts.position = value
        elif name.startswith("ctfile_") and value:
            parts.custom_file = value
        elif value in SHOWN:
            m = re.fullmatch(r"hub_(\d+)_(.+)", name)
            if m:
                parts.hub_tracks.setdefault(m.group(1), []).append(m.group(2))
            elif "." not in name and not name.startswith(("hgt", "hgS", "hgsid")):
                parts.native.append(name)
    if not parts.db:
        raise SessionError("These settings name no genome (no db line).")
    parts.native = list(dict.fromkeys(parts.native))
    return parts


def hub_genome_name(db: str) -> str:
    """``hub_123_GCF_000001735.4`` (an assembly hub's genome in the cart) → its name in
    the hub."""
    m = re.fullmatch(r"hub_\d+_(.+)", db)
    return m.group(1) if m else db


def native_track_files(db: str, name: str) -> list[tuple[str, str]]:
    """Addresses UCSC offers a built-in track at as a file, best first (each is
    checked before use): (address, label)."""
    gl = f"{DOWNLOAD}/goldenPath/{db}"
    genes = f"{gl}/bigZips/genes"
    n = name
    if n == "knownGene":
        return [(f"{DOWNLOAD}/gbdb/{db}/knownGene.bb", "GENCODE genes"),
                (f"{genes}/{db}.knownGene.gtf.gz", "GENCODE genes")]
    if n.startswith("mane"):
        return [(f"{DOWNLOAD}/gbdb/{db}/mane/mane.bb", "MANE Select")]
    if n in ("ncbiRefSeq", "ncbiRefSeqCurated", "ncbiRefSeqSelect", "refSeqComposite"):
        return [(f"{genes}/{db}.ncbiRefSeq.gtf.gz", "NCBI RefSeq genes"),
                (f"{genes}/ncbiRefSeq.gtf.gz", "NCBI RefSeq genes")]
    if n == "refGene":
        return [(f"{genes}/{db}.refGene.gtf.gz", "RefSeq genes (refGene)")]
    if n in ("ensGene", "ensembl"):
        return [(f"{genes}/{db}.ensGene.gtf.gz", "Ensembl genes")]
    m = re.fullmatch(r"(phyloP|phastCons)(\d+)way", n)
    if m:
        return [(f"{gl}/{n}/{db}.{n}.bw", f"Conservation ({m.group(1)}, {m.group(2)} species)")]
    m = re.fullmatch(r"cons(\d+)way", n)
    if m:
        w = m.group(1)
        return [(f"{gl}/phyloP{w}way/{db}.phyloP{w}way.bw",
                 f"Conservation (phyloP, {w} species)")]
    return []


def custom_tracks(parts: SessionParts) -> tuple[list[tuple[str, dict]], list[str]]:
    """Custom tracks that are data files (bigDataUrl), and the names of the others."""
    if not parts.custom_file:
        return [], []
    path = parts.custom_file
    if not wf.is_url(path):
        path = f"https://{parts.host}/" + re.sub(r"^(\.\./)+", "", path).lstrip("/")
    try:
        text = wf.fetch_text(path, limit=8 * 1024 ** 2)
    except wf.WebError:
        return [], ["custom tracks (their file on the UCSC server has expired)"]
    out, skipped = [], []
    for line in text.splitlines():
        if not line.startswith("track"):
            continue
        try:
            words = shlex.split(line)
        except ValueError:
            words = line.split()
        kv = dict(w.split("=", 1) for w in words[1:] if "=" in w)
        label = kv.get("name") or kv.get("description") or "custom track"
        url = kv.get("bigDataUrl") or ""
        if url:
            st = {"label": label}
            if kv.get("bigDataIndex"):
                st["index_url"] = kv["bigDataIndex"]
            out.append((url, st))
        else:
            skipped.append(label)
    return out, skipped
