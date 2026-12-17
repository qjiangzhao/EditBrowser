"""IGV session files (``.xml``): EditBrowser saves its local sessions in IGV's own
session format and opens sessions that IGV saved.

What a saved file holds:

* the parts IGV reads: ``<Session genome=… locus=…>``, ``<Resources>`` (one
  ``<Resource>`` per file IGV can load), ``<Panel>`` with a ``<Track>`` per file
  (name, colour, height, display mode, shown or hidden, data range), and the
  bookmarks as ``<Regions>`` (IGV's regions of interest);
* everything else EditBrowser keeps (bookmarks with notes and colours, recent places,
  EditBrowser-only track settings, the editing track, web addresses, ...) as the
  EditBrowser session itself, JSON in one ``<EditBrowser>`` element.

IGV's session reader (igvteam/igv ``XMLSessionReader``) acts only on the element
names it knows and passes over any other element, attribute, comment and text, so
the ``<EditBrowser>`` element is never seen by IGV. A ``<Resource>`` IGV cannot load
or find makes IGV show an error, so files from the web (in a session whose genome is
a local file), missing files and formats IGV cannot read (RepeatMasker .out, MAF,
PAF, BLAST tables, methylation calls, GenBank, ...) are left out of the IGV part;
they live only in the EditBrowser part.

A session IGV saved (no ``<EditBrowser>`` element) is turned into an EditBrowser
session on reading. The IGV parts EditBrowser does not show (resources of formats it
cannot open, IGV-only track settings, gene lists, ...) are kept and written back, so
saving such a session in EditBrowser does not lose them for IGV.
"""

from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from xml.sax.saxutils import quoteattr

IGV_SESSION_SUFFIX = ".xml"
OWN_ELEMENT = "EditBrowser"          # the element IGV skips: the EditBrowser session
IGV_VERSION = "8"                    # IGV's session version (2.x desktop writes 8)
DATA_PANEL = "DataPanel"
SESSION_FORMAT = "repeatviewer-browser"     # = genome_tracks.SESSION_FORMAT

# kinds (genome_tracks.track_kind_for) that IGV desktop loads from a local file
IGV_KINDS = ("annotation", "vcf", "bam", "bigwig", "bedgraph", "bigbed", "peaks")
_SIGNAL_KINDS = ("bigwig", "bedgraph")
_MODES = {"expanded": "EXPANDED", "squished": "SQUISHED", "collapsed": "COLLAPSED"}


class IgvSessionError(ValueError):
    pass


# --------------------------------------------------------------------- telling

def looks_like_igv_session(path: Path) -> bool:
    """An XML file whose top element is IGV's ``<Session>`` (or the old ``<Global>``)."""
    try:
        with open(path, "rb") as fh:
            head = fh.read(4096)
    except OSError:
        return False
    text = head.decode("utf-8", "replace")
    text = re.sub(r"<\?.*?\?>|<!--.*?-->|<!DOCTYPE[^>]*>", "", text, flags=re.S).lstrip()
    return bool(re.match(r"<(Session|Global)[\s>/]", text))


def is_xml_text(text: str) -> bool:
    return text.lstrip("﻿ \t\r\n").startswith("<")


# --------------------------------------------------------------------- helpers

def _is_url(p: str) -> bool:
    return bool(re.match(r"^(https?|ftp|s3|gs)://", p or "", re.I))


def _hex_to_rgb(color) -> str | None:
    """``#rrggbb`` / ``#rgb`` / ``#aarrggbb`` → IGV's ``r,g,b``."""
    if not isinstance(color, str):
        return None
    c = color.strip()
    if re.fullmatch(r"\d{1,3},\d{1,3},\d{1,3}", c):
        return c
    m = re.fullmatch(r"#?([0-9a-fA-F]{3}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})", c)
    if not m:
        return None
    h = m.group(1)
    if len(h) == 3:
        h = "".join(x * 2 for x in h)
    if len(h) == 8:
        h = h[2:]
    return ",".join(str(int(h[i:i + 2], 16)) for i in (0, 2, 4))


def _rgb_to_hex(text: str | None) -> str | None:
    if not text:
        return None
    t = text.replace('"', "").replace("'", "").strip()
    if t.startswith("rgb(") and t.endswith(")"):
        t = t[4:-1]
    parts = t.split(",")
    if len(parts) >= 3:
        try:
            if any("." in p for p in parts[:3]):
                vals = [int(round(255 * float(p))) for p in parts[:3]]
            else:
                vals = [int(p) for p in parts[:3]]
        except ValueError:
            return None
        return "#" + "".join(f"{max(0, min(255, v)):02x}" for v in vals)
    if re.fullmatch(r"#?[0-9a-fA-F]{6}", t):
        return "#" + t.lstrip("#").lower()
    return None


def _num(v) -> str:
    f = float(v)
    return str(int(f)) if f.is_integer() else repr(f)


def _tag(name: str, attrs: dict, children: list[str] | None = None, indent: str = "") -> str:
    a = "".join(f" {k}={quoteattr(str(v))}" for k, v in attrs.items() if v is not None)
    if not children:
        return f"{indent}<{name}{a}/>"
    inner = "\n".join(children)
    return f"{indent}<{name}{a}>\n{inner}\n{indent}</{name}>"


def _raw(el: ET.Element) -> str:
    el = _copy(el)
    el.tail = None
    return ET.tostring(el, encoding="unicode")


def _copy(el: ET.Element) -> ET.Element:
    return ET.fromstring(ET.tostring(el, encoding="unicode"))


def _cdata(text: str) -> str:
    return "<![CDATA[" + text.replace("]]>", "]]]]><![CDATA[>") + "]]>"


def _index_of(path: Path) -> Path | None:
    """The index IGV needs beside a BAM / CRAM / bgzipped VCF, when there is one."""
    name = path.name
    low = name.lower()
    cands: list[str] = []
    if low.endswith(".bam"):
        cands = [name + ".bai", name[:-4] + ".bai", name + ".csi"]
    elif low.endswith(".cram"):
        cands = [name + ".crai", name[:-5] + ".crai"]
    elif low.endswith((".vcf.gz", ".vcf.bgz", ".bcf")):
        cands = [name + ".tbi", name + ".csi"]
    for c in cands:
        p = path.with_name(c)
        if p.is_file():
            return p
    return None


def igv_kind(path: str, kind_for=None) -> str | None:
    """The EditBrowser kind of a local file IGV can show, else None (web files,
    missing files, files IGV cannot read, BAM / CRAM / bgzipped VCF without index)."""
    if not path or _is_url(path):
        return None
    p = Path(path)
    if not p.is_file():
        return None
    if kind_for is None:
        from .genome_tracks import track_kind_for as kind_for
    try:
        kind = kind_for(p)
    except Exception:  # noqa: BLE001 - an unreadable file is simply not given to IGV
        return None
    if kind not in IGV_KINDS:
        return None
    low = p.name.lower()
    if kind == "bam" and _index_of(p) is None:
        return None
    if kind == "vcf" and low.endswith((".vcf.gz", ".vcf.bgz", ".bcf")) and _index_of(p) is None:
        return None
    return kind


def _web_data(data: dict) -> bool:
    """A session whose genome is from the web (an online session)."""
    if data.get("reference_url"):
        return True
    ref = str(data.get("reference") or "")
    if _is_url(ref):
        return True
    try:
        from .web_files import is_web_path

        return bool(ref) and is_web_path(ref)
    except Exception:  # noqa: BLE001
        return False


# --------------------------------------------------------------------- writing

def to_igv_xml(data: dict, kind_for=None, session_path: Path | None = None) -> str:
    """The session ``data`` (EditBrowser's session dict, absolute paths) as an IGV
    session file, with the whole of ``data`` kept in the ``<EditBrowser>`` element.
    Files in the session's folder (or below it) are written relative to it, as IGV
    does itself, so IGV still finds them after the folder is moved."""
    rel = _relative_to(session_path)
    igv = data.get("igv") if isinstance(data.get("igv"), dict) else {}
    online = _web_data(data)
    genome = str(data.get("reference") or "")
    if online:
        genome = str(data.get("reference_url") or genome)
    if igv.get("genome") and igv.get("genome_for") == genome:
        genome = igv["genome"]            # an IGV genome name (hg38) it was opened from
    if not online:
        genome = rel(genome)
    root = {"genome": genome or None, "locus": data.get("locus") or None,
            "version": IGV_VERSION}
    for k, v in (igv.get("root") or {}).items():
        if k not in root:
            root[k] = v

    resources: list[str] = []
    panels: dict[str, list[str]] = {}

    def panel(name: str) -> list[str]:
        return panels.setdefault(name or DATA_PANEL, [])

    for t in data.get("tracks") or []:
        if not isinstance(t, dict):
            continue
        path = str(t.get("path") or "")
        settings = t.get("settings") if isinstance(t.get("settings"), dict) else {}
        url = str(t.get("url") or "")
        kind = None
        if url.lower().startswith("sftp:"):
            continue                  # a file on the person's server: IGV can't read it
        if online and url:
            where = url               # an online session: IGV opens it from the web
            kind = "web"
        else:
            kind = igv_kind(path, kind_for)
            where = path
        if kind is None:
            continue
        if kind != "web":
            where = rel(path)
        res = {"name": t.get("name") or Path(path).name, "path": where}
        if kind != "web":
            idx = _index_of(Path(path))
            if idx is not None:
                res["index"] = rel(str(idx))
            if kind == "bedgraph" and not path.lower().endswith((".bedgraph", ".bedgraph.gz")):
                res["type"] = "bedgraph"
        resources.append(_tag("Resource", res, indent="        "))
        panel(settings.get("igv_panel") or DATA_PANEL).append(
            _track_xml(t, where, kind, settings))

    for raw in igv.get("resources") or []:      # IGV files EditBrowser does not show
        resources.append("        " + raw)
    for name, raws in (igv.get("panel_tracks") or {}).items():
        for raw in raws:
            panel(name).append("        " + raw)

    parts = ['<?xml version="1.0" encoding="UTF-8" standalone="no"?>']
    a = "".join(f" {k}={quoteattr(str(v))}" for k, v in root.items() if v is not None)
    parts.append(f"<Session{a}>")
    if resources:
        parts.append("    <Resources>")
        parts.extend(resources)
        parts.append("    </Resources>")
    order = list(igv.get("panel_order") or [])
    for name in panels:
        if name not in order:
            order.append(name)
    for name in order:
        if panels.get(name):
            attrs = dict((igv.get("panel_attrs") or {}).get(name) or {})
            attrs["name"] = name
            parts.append(_tag("Panel", attrs, panels[name], indent="    "))
    regions = []
    for b in data.get("bookmarks") or []:
        try:
            chrom, start = str(b["chrom"]), int(b["start"])
            end = int(b.get("end", start + 1))
        except (KeyError, TypeError, ValueError):
            continue
        desc = b.get("name") or b.get("note") or None
        regions.append(_tag("Region", {"chromosome": chrom, "description": desc,
                                       "end": end, "start": start}, indent="        "))
    if regions:
        parts.append("    <Regions>")
        parts.extend(regions)
        parts.append("    </Regions>")
    for raw in igv.get("other") or []:
        parts.append("    " + raw)
    own = json.dumps(data, indent=1)
    parts.append(f'    <{OWN_ELEMENT} version="1">{_cdata(own)}</{OWN_ELEMENT}>')
    parts.append("</Session>")
    return "\n".join(parts) + "\n"


def _track_xml(t: dict, where: str, kind: str, settings: dict) -> str:
    saved = settings.get("igv_track") if isinstance(settings.get("igv_track"), dict) else {}
    attrs = dict(saved.get("attrs") or {})
    attrs["id"] = where
    attrs["name"] = t.get("name") or attrs.get("name") or Path(where).name
    attrs["visible"] = "false" if settings.get("hidden") else "true"
    mode = _MODES.get(str(settings.get("mode") or ""))
    if mode:
        attrs["displayMode"] = mode
    children = [c for c in (saved.get("children") or []) if not c.lstrip().startswith("<DataRange")]
    signal = kind in _SIGNAL_KINDS or (kind == "web" and str(where).lower().endswith(
        (".bw", ".bigwig", ".bedgraph")))
    if signal:
        rgb = _hex_to_rgb(settings.get("color"))
        if rgb:
            attrs["color"] = rgb
        h = settings.get("height")
        if isinstance(h, (int, float)) and h > 0:
            attrs["height"] = str(int(h))
        lo, hi = settings.get("range_min"), settings.get("range_max")
        if hi is not None:
            attrs["autoScale"] = "false"
            try:
                children.insert(0, _tag("DataRange", {
                    "baseline": "0.0", "drawBaseline": "true", "flipAxis": "false",
                    "maximum": _num(hi), "minimum": _num(lo if lo is not None else 0),
                    "type": "LINEAR"}))
            except (TypeError, ValueError):
                attrs["autoScale"] = "true"
        else:
            attrs["autoScale"] = "true"
    return _tag("Track", attrs, ["            " + c.strip() for c in children],
                indent="        ")


# --------------------------------------------------------------------- reading

def from_igv_xml(text: str, path: Path) -> dict:
    """An IGV session file as EditBrowser's session dict. A file EditBrowser wrote
    gives back its own session; one IGV wrote is converted (paths made absolute)."""
    try:
        root = ET.fromstring(text.lstrip("﻿"))
    except ET.ParseError as exc:
        raise IgvSessionError(f"not a readable XML file ({exc})") from exc
    if root.tag not in ("Session", "Global"):
        found = root.find(".//Session")
        if found is None:
            raise IgvSessionError("not an IGV session (no <Session> element)")
        root = found
    own = root.find(OWN_ELEMENT)
    if own is not None and (own.text or "").strip():
        try:
            data = json.loads(own.text)
        except ValueError as exc:
            raise IgvSessionError(f"its EditBrowser part is damaged ({exc})") from exc
        if isinstance(data, dict):
            return data
    return _convert(root, Path(path))


def _abs(p: str, base: Path) -> str:
    if not p or _is_url(p) or p.startswith("data:"):
        return p
    if p.startswith("file://"):
        p = p[7:]
    q = Path(p).expanduser()
    return str(q if q.is_absolute() else (base / q).resolve())


_GENOME_SUFFIXES = (".fa", ".fasta", ".fna", ".fas", ".2bit", ".gz", ".json", ".gbk",
                    ".gb", ".genbank", ".genome", ".fa.gz", ".fasta.gz")


def genome_from_igv(genome: str, base: Path) -> tuple[str, str]:
    """IGV's ``genome`` attribute → ``(local path, web address)``, one of them empty.
    IGV genome names (hg38, mm10, ...) are UCSC assembly names, so they open from UCSC;
    GenArk accessions (GCF_/GCA_) from UCSC's GenArk hub."""
    g = (genome or "").strip()
    if not g:
        return "", ""
    if _is_url(g):
        if g.lower().split("?")[0].endswith(".json"):
            return "", _genome_json_url(g, None) or g
        return "", g
    looks_path = ("/" in g or "\\" in g or g.lower().endswith(_GENOME_SUFFIXES)
                  or (base / g).exists())
    if looks_path:
        p = _abs(g, base)
        if p.lower().endswith(".json") and Path(p).is_file():
            got = _genome_json_url(None, Path(p))
            if got:
                return ("", got) if _is_url(got) else (got, "")
        return p, ""
    m = re.fullmatch(r"(GC[AF])_(\d{3})(\d{3})(\d{3})\.(\d+)", g)
    if m:
        pre, a, b, c, _v = m.groups()
        return "", (f"https://hgdownload.soe.ucsc.edu/hubs/{pre}/{a}/{b}/{c}/{g}/{g}.2bit")
    if re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*\d+[A-Za-z0-9_]*", g):
        return "", f"https://hgdownload.soe.ucsc.edu/goldenPath/{g}/bigZips/{g}.2bit"
    return "", ""


def _genome_json_url(url: str | None, path: Path | None) -> str | None:
    """An IGV ``.json`` genome: its sequence file (fastaURL / twoBitURL)."""
    if path is None:
        return None              # a web .json is not fetched here
    try:
        js = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    for key in ("twoBitURL", "fastaURL"):
        v = js.get(key) if isinstance(js, dict) else None
        if isinstance(v, str) and v:
            return v if _is_url(v) else _abs(v, path.parent)
    return None


def _convert(root: ET.Element, path: Path) -> dict:
    base = path.parent
    from .genome_tracks import track_kind_for

    genome_attr = root.get("genome") or ""
    ref, ref_url = genome_from_igv(genome_attr, base)
    data: dict = {"format": SESSION_FORMAT, "version": 1, "reference": ref,
                  "tracks": [], "locus": root.get("locus") or "",
                  "written_in": str(base.resolve())}
    if ref_url:
        data["reference_url"] = ref_url
    igv: dict = {"root": {k: v for k, v in root.attrib.items()
                          if k not in ("genome", "locus", "version")},
                 "resources": [], "panel_tracks": {}, "panel_order": [],
                 "panel_attrs": {}, "other": []}
    if genome_attr and genome_attr != (ref or ref_url):
        igv["genome"] = genome_attr
        igv["genome_for"] = ref_url or ref

    shown: dict[str, dict] = {}          # absolute path / url → track dict
    skipped: set[str] = set()
    order: list[str] = []
    in_panels: list[str] = []            # tracks in the order the panels list them
    bookmarks: list[dict] = []
    for child in root:
        tag = child.tag
        if tag in ("Resources", "Files"):
            for r in child:
                if r.tag not in ("Resource", "DataFile"):
                    continue
                p = r.get("path") or (r.get("name") if r.tag == "DataFile" else "") or ""
                if r.get("serverURL"):
                    skipped.add(p)
                    igv["resources"].append(_raw(r))
                    continue
                where = _abs(p, base)
                name = r.get("name") or r.get("label") or Path(where).name
                if _is_url(where):
                    t = {"path": where, "url": where, "name": name,
                         "settings": {"label": name} if r.get("name") else {}}
                else:
                    try:
                        kind = track_kind_for(Path(where)) if Path(where).is_file() else \
                            _kind_by_name(where)
                    except Exception:  # noqa: BLE001
                        kind = None
                    if kind is None:
                        skipped.add(where)
                        r2 = _copy(r)
                        r2.set("path", where)
                        igv["resources"].append(_raw(r2))
                        continue
                    t = {"path": where, "name": name, "settings": {}}
                if r.get("name") and r.get("name") != Path(where).name:
                    t["settings"]["igv_name"] = r.get("name")
                color = _rgb_to_hex(r.get("color"))
                if color:
                    t["settings"]["color"] = color
                shown[where] = t
                order.append(where)
        elif tag == "Panel" or tag in ("DataTracks", "FeatureTracks"):
            pname = child.get("name") or (DATA_PANEL if tag == "DataTracks" else "FeaturePanel")
            igv["panel_order"].append(pname)
            igv["panel_attrs"][pname] = {k: v for k, v in child.attrib.items() if k != "name"}
            for tr in child:
                if tr.tag not in ("Track", "DataTrack"):
                    continue
                tid = tr.get("id") or ""
                key = _abs(tid, base) if tid else ""
                t = shown.get(key)
                if t is None or t["settings"].get("igv_track") is not None:
                    # the reference sequence, BAM coverage / junction tracks, tracks
                    # of files EditBrowser does not show: kept for IGV as they were
                    tr2 = _copy(tr)
                    if key in skipped and tid:
                        tr2.set("id", key)
                    igv["panel_tracks"].setdefault(pname, []).append(_raw(tr2))
                    continue
                _apply_track(t, tr, pname)
                in_panels.append(key)
        elif tag == "Regions":
            for reg in child:
                if reg.tag != "Region":
                    continue
                try:
                    bookmarks.append({"name": reg.get("description") or "",
                                      "chrom": reg.get("chromosome") or "",
                                      "start": int(float(reg.get("start") or 0)),
                                      "end": int(float(reg.get("end") or 0)), "note": ""})
                except ValueError:
                    continue
        elif tag == OWN_ELEMENT:
            continue
        else:
            igv["other"].append(_raw(child))
    data["tracks"] = [shown[k] for k in in_panels] + \
        [shown[k] for k in order if k not in in_panels]
    if bookmarks:
        data["bookmarks"] = bookmarks
    data["igv"] = igv
    return data


def _kind_by_name(path: str) -> str | None:
    """Kind of a file that is not on this computer, by its name only (the session
    still lists it; EditBrowser says it is missing when it opens)."""
    low = path.lower()
    from . import genome_tracks as gt

    for kind, suffixes in (("vcf", gt.VCF_SUFFIXES), ("bigwig", gt.BIGWIG_SUFFIXES),
                           ("bedgraph", gt.BEDGRAPH_SUFFIXES),
                           ("annotation", gt.ANNOTATION_SUFFIXES),
                           ("bam", gt.BAM_SUFFIXES), ("bigbed", (".bb", ".bigbed")),
                           ("peaks", (".narrowpeak", ".broadpeak", ".gappedpeak"))):
        if low.endswith(tuple(s.lower() for s in suffixes)):
            return kind
    return None


def _apply_track(t: dict, tr: ET.Element, pname: str) -> None:
    s = t["settings"]
    attrs = dict(tr.attrib)
    children = [_raw(c) for c in tr]
    s["igv_track"] = {"attrs": {k: v for k, v in attrs.items()
                                if k not in ("id", "name", "visible", "displayMode",
                                             "color", "height", "autoScale")},
                      "children": children}
    for k in ("color", "height", "autoScale"):
        if k in attrs:
            s["igv_track"]["attrs"][k] = attrs[k]      # kept for IGV when not set here
    if pname and pname != DATA_PANEL:
        s["igv_panel"] = pname
    if attrs.get("name"):
        t["name"] = attrs["name"]
        if attrs["name"] != Path(str(t.get("path") or "")).name:
            s["igv_name"] = attrs["name"]      # the name given in IGV, shown here too
    if (attrs.get("visible") or "").lower() == "false":
        s["hidden"] = True
    mode = (attrs.get("displayMode") or "").lower()
    if mode in _MODES:
        s["mode"] = mode
    low = str(t.get("path") or "").lower()
    if low.endswith((".bw", ".bigwig", ".bedgraph", ".bdg", ".bedgraph.gz", ".bdg.gz")):
        color = _rgb_to_hex(attrs.get("color"))
        if color:
            s["color"] = color
        try:
            if attrs.get("height"):
                s["height"] = int(float(attrs["height"]))
        except ValueError:
            pass
        rng = tr.find("DataRange")
        if (attrs.get("autoScale") or "").lower() == "false" and rng is not None:
            try:
                s["range_min"] = float(rng.get("minimum") or 0)
                s["range_max"] = float(rng.get("maximum"))
            except (TypeError, ValueError):
                pass


def _relative_to(session_path: Path | None):
    """``path → text`` for the IGV part: relative (with /) when under the session's
    folder, else as it is."""
    base = None
    if session_path is not None:
        try:
            base = Path(session_path).resolve().parent
        except OSError:
            base = None

    def rel(p: str) -> str:
        if base is None or not p or _is_url(p):
            return p
        try:
            return Path(p).resolve().relative_to(base).as_posix()
        except (ValueError, OSError):
            return p
    return rel
