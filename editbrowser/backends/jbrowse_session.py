"""JBrowse 2 session files: EditBrowser saves a session as a JBrowse Desktop session
(``.jbrowse``) and opens JBrowse 2 configs and session exports.

What a saved file holds (JBrowse's config shape, which JBrowse Desktop opens with
File › Open, and which also serves as a JBrowse Web ``config.json``):

* ``assemblies``: the genome (indexed FASTA, bgzip FASTA or 2bit);
* ``tracks``: one track per file JBrowse can read (GFF3, GTF, BED, VCF, BAM, CRAM,
  bigWig, bedGraph, bigBed), with its name, and colour / data range for signal
  tracks;
* ``defaultSession``: a linear genome view at the place in view with those tracks
  open (``init``);
* ``editbrowser``: the whole EditBrowser session (bookmarks, recent places, track
  settings, ...). JBrowse loads a config with an unknown top-level key and only
  notes it on its console (core/configuration/snapshotPreprocess.ts), so EditBrowser
  keeps all it needs in the same file.

Files on this computer under the session's folder are written as relative ``uri``,
which JBrowse Desktop turns into local paths (relativeUrisToLocalPaths.ts); others
as ``localPath``; web files keep their address. Files JBrowse cannot read
(RepeatMasker .out, MAF, PAF, BLAST tables, methylation calls, GenBank, BAMs without
index, missing files) are left out of the JBrowse part.

Reading takes a JBrowse config / .jbrowse file (``assemblies``, ``tracks``,
``defaultSession``) or a session export (``{"session": {...}}`` with
``sessionAssemblies`` and ``sessionTracks``): the genome, the tracks open in the
first linear genome view, and its place.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

JBROWSE_SESSION_SUFFIX = ".jbrowse"
OWN_KEY = "editbrowser"
SESSION_FORMAT = "repeatviewer-browser"      # = genome_tracks.SESSION_FORMAT
_SIGNAL_COLOR_KINDS = ("bigwig", "bedgraph")


def _is_url(p: str) -> bool:
    return bool(re.match(r"^(https?|ftp|s3|gs)://", p or "", re.I))


def looks_like_jbrowse(data) -> bool:
    """A JBrowse 2 config, .jbrowse file or session export."""
    if not isinstance(data, dict):
        return False
    if isinstance(data.get("session"), dict):
        return True
    return isinstance(data.get("assemblies"), list) or isinstance(data.get("assembly"), dict) \
        or (isinstance(data.get("defaultSession"), dict) and "tracks" in data)


def looks_like_jbrowse_file(path: Path) -> bool:
    try:
        with open(path, "rb") as fh:
            head = fh.read(64 * 1024 ** 2 + 1)
    except OSError:
        return False
    if len(head) > 64 * 1024 ** 2 or not head.lstrip()[:1] == b"{":
        return False
    try:
        return looks_like_jbrowse(json.loads(head.decode("utf-8", "replace")))
    except ValueError:
        return False


# --------------------------------------------------------------------- writing

def _locator(session_path: Path | None):
    base = None
    if session_path is not None:
        try:
            base = Path(session_path).resolve().parent
        except OSError:
            base = None

    def loc(p: str) -> dict:
        if _is_url(p):
            return {"uri": p, "locationType": "UriLocation"}
        if base is not None:
            try:
                rel = Path(p).resolve().relative_to(base).as_posix()
                return {"uri": rel, "locationType": "UriLocation"}
            except (ValueError, OSError):
                pass
        return {"localPath": str(p), "locationType": "LocalPathLocation"}
    return loc


def _first(path: Path, names: list[str]) -> Path | None:
    for n in names:
        q = path.with_name(n)
        if q.is_file():
            return q
    return None


def _assembly(ref: str, url: str, loc) -> dict | None:
    """The assembly config of the genome, or None when JBrowse cannot read it."""
    where = url or ref
    if not where:
        return None
    name = Path(where.split("?")[0]).name
    low = name.lower()
    for suf in (".fa.gz", ".fasta.gz", ".fna.gz", ".fa", ".fasta", ".fna", ".fas",
                ".2bit"):
        if low.endswith(suf):
            asm = name[: -len(suf)]
            break
    else:
        asm = Path(name).stem
    asm = asm or "genome"
    seq = {"type": "ReferenceSequenceTrack", "trackId": f"{asm}-ReferenceSequenceTrack"}
    if low.endswith(".2bit"):
        seq["adapter"] = {"type": "TwoBitAdapter", "twoBitLocation": loc(where)}
    elif low.endswith(".gz"):
        if url:
            gzi, fai = where + ".gzi", where + ".fai"
        else:
            p = Path(ref)
            g, f = _first(p, [p.name + ".gzi"]), _first(p, [p.name + ".fai"])
            if g is None or f is None:
                return None
            gzi, fai = str(g), str(f)
        seq["adapter"] = {"type": "BgzipFastaAdapter", "fastaLocation": loc(where),
                          "faiLocation": loc(fai), "gziLocation": loc(gzi)}
    else:
        if url:
            fai = where + ".fai"
        else:
            p = Path(ref)
            f = _first(p, [p.name + ".fai"])
            if f is None:
                return None
            fai = str(f)
        seq["adapter"] = {"type": "IndexedFastaAdapter", "fastaLocation": loc(where),
                          "faiLocation": loc(fai)}
    return {"name": asm, "sequence": seq}


def _index_of(path: Path, kind: str) -> tuple[Path | None, str]:
    n = path.name
    if kind == "bam":
        if n.lower().endswith(".cram"):
            return _first(path, [n + ".crai", n[:-5] + ".crai"]), "CRAI"
        got = _first(path, [n + ".bai", n[:-4] + ".bai"])
        if got is not None:
            return got, "BAI"
        return _first(path, [n + ".csi"]), "CSI"
    got = _first(path, [n + ".tbi"])
    if got is not None:
        return got, "TBI"
    return _first(path, [n + ".csi"]), "CSI"


def _kind_of(path: str, kind_for) -> str | None:
    if _is_url(path):
        low = path.lower().split("?")[0]
        for kind, sufs in (("bam", (".bam", ".cram")), ("vcf", (".vcf.gz",)),
                           ("bigwig", (".bw", ".bigwig")), ("bigbed", (".bb", ".bigbed")),
                           ("annotation", (".gff3", ".gff", ".gtf", ".bed", ".gff3.gz",
                                           ".gff.gz", ".bed.gz", ".gtf.gz")),
                           ("bedgraph", (".bedgraph", ".bdg"))):
            if low.endswith(sufs):
                return kind
        return None
    p = Path(path)
    if not p.is_file():
        return None
    try:
        return kind_for(p)
    except Exception:  # noqa: BLE001
        return None


def _track(t: dict, i: int, asm: str, loc, kind_for) -> dict | None:
    """One JBrowse track config, or None for a file JBrowse cannot read."""
    path = str(t.get("path") or "")
    url = str(t.get("url") or "")
    if url.lower().startswith("sftp:") or path.lower().startswith("sftp:"):
        return None                    # a file on the person's server: JBrowse can't
    where = url if (url and not Path(path).is_file()) else path
    kind = _kind_of(where, kind_for)
    if kind is None:
        return None
    low = where.lower().split("?")[0]
    name = str(t.get("name") or Path(low).name)
    settings = t.get("settings") if isinstance(t.get("settings"), dict) else {}
    tid = f"eb_{i}_" + re.sub(r"[^A-Za-z0-9_]+", "_", Path(low).name)[:60]

    def index(kind_: str, default_suffix: str, default_type: str):
        if _is_url(where):
            return loc(where + default_suffix), default_type
        got, typ = _index_of(Path(where), kind_)
        return (loc(str(got)), typ) if got is not None else (None, "")

    if kind == "bam":
        loc_i, typ = index("bam", ".crai" if low.endswith(".cram") else ".bai",
                           "CRAI" if low.endswith(".cram") else "BAI")
        if loc_i is None:
            return None
        if low.endswith(".cram"):
            adapter = {"type": "CramAdapter", "cramLocation": loc(where), "craiLocation": loc_i}
        else:
            adapter = {"type": "BamAdapter", "bamLocation": loc(where),
                       "index": {"location": loc_i, "indexType": typ}}
        ttype = "AlignmentsTrack"
    elif kind == "vcf":
        if low.endswith((".vcf.gz", ".vcf.bgz")):
            loc_i, typ = index("vcf", ".tbi", "TBI")
            if loc_i is None:
                return None
            adapter = {"type": "VcfTabixAdapter", "vcfGzLocation": loc(where),
                       "index": {"location": loc_i, "indexType": typ}}
        elif low.endswith(".vcf"):
            adapter = {"type": "VcfAdapter", "vcfLocation": loc(where)}
        else:
            return None                    # BCF: not read by JBrowse
        ttype = "VariantTrack"
    elif kind == "bigwig":
        adapter = {"type": "BigWigAdapter", "bigWigLocation": loc(where)}
        ttype = "QuantitativeTrack"
    elif kind == "bedgraph":
        if low.endswith(".gz"):
            return None
        adapter = {"type": "BedGraphAdapter", "bedGraphLocation": loc(where)}
        ttype = "QuantitativeTrack"
    elif kind in ("bigbed", "peaks") and low.endswith((".bb", ".bigbed")):
        adapter = {"type": "BigBedAdapter", "bigBedLocation": loc(where)}
        ttype = "FeatureTrack"
    elif kind in ("annotation", "peaks"):
        gz = low.endswith(".gz")
        loc_i, typ = (index("annotation", ".tbi", "TBI") if gz else (None, ""))
        if low.endswith((".gff3", ".gff")):
            adapter = {"type": "Gff3Adapter", "gffLocation": loc(where)}
        elif low.endswith((".gff3.gz", ".gff.gz")) and loc_i is not None:
            adapter = {"type": "Gff3TabixAdapter", "gffGzLocation": loc(where),
                       "index": {"location": loc_i, "indexType": typ}}
        elif low.endswith(".gtf"):
            adapter = {"type": "GtfAdapter", "gtfLocation": loc(where)}
        elif low.endswith(".bed.gz") and loc_i is not None:
            adapter = {"type": "BedTabixAdapter", "bedGzLocation": loc(where),
                       "index": {"location": loc_i, "indexType": typ}}
        elif low.endswith((".bed", ".narrowpeak", ".broadpeak")):
            adapter = {"type": "BedAdapter", "bedLocation": loc(where)}
        else:
            return None
        ttype = "FeatureTrack"
    else:
        return None
    conf = {"type": ttype, "trackId": tid, "name": name, "assemblyNames": [asm],
            "adapter": adapter}
    if ttype == "QuantitativeTrack":
        disp = {"type": "LinearWiggleDisplay", "displayId": f"{tid}-LinearWiggleDisplay"}
        color = settings.get("color")
        if isinstance(color, str) and re.fullmatch(r"#[0-9a-fA-F]{6}", color):
            disp["color"] = color
        if settings.get("range_max") is not None:
            try:
                disp["maxScore"] = float(settings["range_max"])
                disp["minScore"] = float(settings.get("range_min") or 0)
            except (TypeError, ValueError):
                pass
        if len(disp) > 2:
            conf["displays"] = [disp]
    return conf


def to_jbrowse(data: dict, kind_for=None, session_path: Path | None = None) -> str:
    """The session ``data`` (absolute paths) as a JBrowse Desktop session file, with
    the whole of ``data`` kept under ``editbrowser``."""
    if kind_for is None:
        from .genome_tracks import track_kind_for as kind_for
    loc = _locator(session_path)
    ref = str(data.get("reference") or "")
    ref_url = str(data.get("reference_url") or "")
    if _is_url(ref):
        ref_url = ref
    jb = data.get("jbrowse") if isinstance(data.get("jbrowse"), dict) else {}
    # a web genome (read here through the local cache) is read by JBrowse from the web
    asm = _assembly("", ref_url, loc) if ref_url else _assembly(ref, "", loc)
    tracks: list[dict] = []
    open_ids: list[str] = []
    if asm is not None:
        for i, t in enumerate(data.get("tracks") or []):
            if not isinstance(t, dict):
                continue
            conf = _track(t, i, asm["name"], loc, kind_for)
            if conf is None:
                continue
            tracks.append(conf)
            if not (t.get("settings") or {}).get("hidden"):
                open_ids.append(conf["trackId"])
        tracks.extend(c for c in jb.get("other_tracks") or [] if isinstance(c, dict))
    out: dict = {}
    if asm is not None:
        out["assemblies"] = [asm]
        out["tracks"] = tracks
        view = {"id": "editbrowser_view", "type": "LinearGenomeView",
                "init": {"assembly": asm["name"], "tracks": open_ids}}
        if data.get("locus"):
            view["init"]["loc"] = str(data["locus"])
        session = {"name": jb.get("name") or (session_path.stem if session_path else
                                               "EditBrowser session"),
                   "views": [view]}
        marks = []
        for b in data.get("bookmarks") or []:
            try:
                start = int(b["start"])
                marks.append(f"{b['chrom']}:{start + 1}-{int(b.get('end', start + 1))}")
            except (KeyError, TypeError, ValueError):
                continue
        if marks:
            view["init"]["highlight"] = marks       # bookmarks as highlighted places
        out["defaultSession"] = session
    out[OWN_KEY] = data
    return json.dumps(out, indent=1)


# --------------------------------------------------------------------- reading

def _path_of(location, base: Path) -> str:
    if not isinstance(location, dict):
        return ""
    if location.get("localPath"):
        return str(location["localPath"])
    uri = str(location.get("uri") or "")
    if not uri:
        return ""
    if _is_url(uri):
        return uri
    if uri.startswith("file://"):
        from urllib.parse import unquote, urlsplit

        return unquote(urlsplit(uri).path)
    base_uri = location.get("baseUri")
    if isinstance(base_uri, str) and _is_url(base_uri):
        from urllib.parse import urljoin

        return urljoin(base_uri, uri)
    q = Path(uri).expanduser()
    return str(q if q.is_absolute() else (base / q).resolve())


_LOCATION_KEYS = ("bamLocation", "cramLocation", "vcfGzLocation", "vcfLocation",
                  "gffLocation", "gffGzLocation", "gtfLocation", "bedLocation",
                  "bedGzLocation", "bigWigLocation", "bigBedLocation",
                  "bedGraphLocation", "bedGraphGzLocation")


def _track_file(conf: dict, base: Path) -> str:
    a = conf.get("adapter") if isinstance(conf.get("adapter"), dict) else {}
    for k in _LOCATION_KEYS:
        if k in a:
            return _path_of(a[k], base)
    if conf.get("uri"):                       # the loose { trackId, uri } form
        return _path_of({"uri": conf["uri"]}, base)
    return ""


def _genome_file(asm: dict, base: Path) -> str:
    seq = asm.get("sequence") if isinstance(asm.get("sequence"), dict) else {}
    a = seq.get("adapter") if isinstance(seq.get("adapter"), dict) else {}
    for k in ("fastaLocation", "twoBitLocation"):
        if k in a:
            return _path_of(a[k], base)
    if seq.get("uri"):
        return _path_of({"uri": seq["uri"]}, base)
    return ""


def from_jbrowse(text: str, path: Path) -> dict:
    """A JBrowse config, .jbrowse file or session export as EditBrowser's session
    dict. A file EditBrowser wrote gives back its own session."""
    raw = json.loads(text)
    if not isinstance(raw, dict):
        raise ValueError("not a JBrowse file")
    own = raw.get(OWN_KEY)
    if isinstance(own, dict) and own.get("format") == SESSION_FORMAT:
        return own
    base = Path(path).resolve().parent
    session = raw.get("session") if isinstance(raw.get("session"), dict) else \
        raw.get("defaultSession") if isinstance(raw.get("defaultSession"), dict) else {}
    assemblies = list(raw.get("assemblies") or [])
    if isinstance(raw.get("assembly"), dict):
        assemblies.append(raw["assembly"])
    assemblies += list(session.get("sessionAssemblies") or [])
    assemblies += list(session.get("temporaryAssemblies") or [])
    confs = [c for c in list(raw.get("tracks") or []) + list(session.get("sessionTracks") or [])
             if isinstance(c, dict)]
    by_id = {str(c.get("trackId")): c for c in confs if c.get("trackId")}

    view = next((v for v in session.get("views") or []
                 if isinstance(v, dict) and v.get("type") == "LinearGenomeView"), None)
    if view is None and isinstance(session.get("view"), dict):
        view = session["view"]
    view = view or {}
    init = view.get("init") if isinstance(view.get("init"), dict) else {}
    asm_name = init.get("assembly") or next(
        (r.get("assemblyName") for r in view.get("displayedRegions") or []
         if isinstance(r, dict)), None)
    asm = next((a for a in assemblies if isinstance(a, dict) and
                (asm_name is None or a.get("name") == asm_name)), None)
    if asm is None:
        raise ValueError("the JBrowse file names no genome (assembly) EditBrowser can open")
    genome = _genome_file(asm, base)
    data: dict = {"format": SESSION_FORMAT, "version": 1, "reference": "",
                  "tracks": [], "locus": "", "written_in": str(base)}
    if _is_url(genome):
        data["reference_url"] = genome
    else:
        data["reference"] = genome

    # tracks: those open in the view, in its order; else (a bare config) all of them
    open_ids: list[str] = []
    for t in view.get("tracks") or []:
        if isinstance(t, dict):
            c = t.get("configuration")
            tid = c.get("trackId") if isinstance(c, dict) else c
            if tid:
                open_ids.append(str(tid))
    for t in init.get("tracks") or []:
        tid = t.get("trackId") if isinstance(t, dict) else t
        if tid:
            open_ids.append(str(tid))
    if not open_ids and not view:
        open_ids = list(by_id)
    from .genome_tracks import track_kind_for

    seen = set()
    for tid in open_ids:
        conf = by_id.get(tid)
        if conf is None or tid in seen:
            continue
        seen.add(tid)
        where = _track_file(conf, base)
        if not where:
            continue
        name = str(conf.get("name") or Path(where.split("?")[0]).name)
        t = {"path": where, "name": name, "settings": {}}
        if _is_url(where):
            t["url"] = where
            t["settings"]["label"] = name
        elif name != Path(where).name:
            t["settings"]["igv_name"] = name     # shown under the JBrowse name
        for d in conf.get("displays") or []:
            if isinstance(d, dict) and isinstance(d.get("color"), str) and \
                    re.fullmatch(r"#[0-9a-fA-F]{6}", d["color"]):
                t["settings"]["color"] = d["color"]
        if not _is_url(where):
            try:
                if Path(where).is_file() and track_kind_for(Path(where)) is None:
                    continue
            except Exception:  # noqa: BLE001
                pass
        data["tracks"].append(t)

    if init.get("loc"):
        data["locus"] = str(init["loc"]).split()[0].replace("[rev]", "")
    else:
        regs = [r for r in view.get("displayedRegions") or [] if isinstance(r, dict)]
        try:
            bp = float(view.get("bpPerPx") or 0)
            off = float(view.get("offsetPx") or 0)
            if regs and bp > 0:
                r = regs[0]
                start = int(r.get("start", 0)) + max(0, int(off * bp))
                end = min(int(r.get("end", start + 1)), start + int(1000 * bp))
                data["locus"] = f"{r.get('refName')}:{start + 1}-{max(start + 1, end)}"
        except (TypeError, ValueError):
            pass
    bms = []
    from .genome_tracks import parse_locus

    for h in list(session.get("highlight") or []) + list(view.get("highlight") or []) + \
            list(init.get("highlight") or []):
        if isinstance(h, str):
            got = parse_locus(h)
            if got:
                bms.append({"name": "", "chrom": got[0], "start": got[1] - 1, "end": got[2],
                            "note": ""})
        elif isinstance(h, dict) and h.get("refName") is not None:
            try:
                bms.append({"name": "", "chrom": str(h["refName"]), "start": int(h["start"]),
                            "end": int(h["end"]), "note": ""})
            except (KeyError, TypeError, ValueError):
                continue
    if bms:
        data["bookmarks"] = bms
    data["jbrowse"] = {"name": session.get("name") or "",
                       "other_tracks": [c for c in confs
                                        if str(c.get("trackId")) not in seen]}
    return data
