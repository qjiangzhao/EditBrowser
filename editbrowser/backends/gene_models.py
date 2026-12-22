"""Gene models that can be edited: read a GFF3 / GTF, change exons, CDS and transcripts,
undo, and write a GFF3 again.

The file being curated is a working copy (``<name>.eb_curated.gff3``; older copies
are ``<name>.gb_curated.gff3`` or ``<name>.curated.gff3``); the annotation it
came from is never touched. A gene nobody edited is written back line for line, and
everything that is not a gene model (repeats, regions, comments) stays where it was.

Every edit is also added to the edit history, a table in
``<working copy>_history_db.sqlite`` (SQLite, called ``<working copy>.gvcs`` before
2026-12-05 and renamed when met: the same file a team uses for its save points; qian 2026-11-30), one JSON
row each, with the genes before and after it. That is the record of what was changed
(Undo, History of this gene); when the app stops before a save, the edits in it are
put back on the next open. An old ``<working copy>.journal`` is read into it once.

Coordinates are 0-based, end exclusive, as in ``TrackItem``. Nothing here uses Qt.
"""

from __future__ import annotations

import copy
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import tempfile
import time
import weakref
from bisect import bisect_right
from dataclasses import asdict, dataclass, field
from pathlib import Path

from editbrowser.backends import genome_tracks as gt

SOURCE = "EditBrowser"
TAG_KEY = "status"               # the transcript attribute holding its curation status
TAGS = ("Needs review", "Approved", "Finished", "TBD")
# the Information editor's fields: (attribute, label); lists are comma-separated in GFF3
INFO_FIELDS = (("Name", "Name"), ("symbol", "Symbol"), ("description", "Description"))
LIST_FIELDS = (("Note", "Comments"), ("Dbxref", "DB cross-references"),
               ("Ontology_term", "GO terms"))
CANNED_COMMENTS = (
    "Non-canonical splice site checked: kept",
    "Start codon not found: 5' end incomplete",
    "Stop codon not found: 3' end incomplete",
    "RESULT OF: merging two or more gene models. Gene models involved in merge:",
    "RESULT OF: splitting a gene model. Original model:",
    "Supported by RNA-seq",
    "Supported by protein homology",
)
# Type ▸ choices: (label, gene type, transcript type, coding)
ANNOTATION_TYPES = (
    ("Protein-coding gene", "gene", "mRNA", True),
    ("Pseudogene", "pseudogene", "pseudogenic_transcript", False),
    ("ncRNA", "ncRNA_gene", "ncRNA", False),
    ("lncRNA", "ncRNA_gene", "lnc_RNA", False),
    ("tRNA", "gene", "tRNA", False),
    ("rRNA", "gene", "rRNA", False),
    ("snRNA", "gene", "snRNA", False),
    ("snoRNA", "gene", "snoRNA", False),
    ("miRNA", "gene", "miRNA", False),
    ("Transposable element gene", "transposable_element_gene", "mRNA", True),
)
MIN_INTRON = 10            # Make intron: the shortest intron it makes
CURATED_SUFFIX = ".eb_curated.gff3"  # the working copy (qian 2026-12-21)
OLD_CURATED_SUFFIXES = (".gb_curated.gff3", ".curated.gff3")  # copies made before 2026-12-21 / 2026-12-05
CURATED_MARKS = (".eb_curated.", ".gb_curated.", ".curated.")  # where a member's name goes (team)
TRACK_SUFFIX = "(editing)"
JOURNAL_SUFFIX = "_history_db.sqlite"  # the edit history lives here (SQLite)
OLD_GVCS_SUFFIX = ".gvcs"            # its name before 2026-12-05 (renamed when met)
OLD_JOURNAL_SUFFIX = ".journal"      # one JSON line per edit, before 2026-11-30
GENE_TYPES = {"gene", "pseudogene", "ncrna_gene", "transposable_element_gene"}
TRANSCRIPT_TYPES = {"mrna", "transcript", "ncrna", "lnc_rna", "lncrna", "mirna", "snrna",
                    "snorna", "trna", "rrna", "primary_transcript", "pseudogenic_transcript"}
EXON_TYPES = {"exon", "pseudogenic_exon"}
UTR_TYPES = {"five_prime_utr", "three_prime_utr", "utr", "5utr", "3utr",
             "five_prime_utr_region", "three_prime_utr_region"}
# worked out from the exons and CDS, so left out when a gene is written anew
DERIVED_TYPES = {"start_codon", "stop_codon", "intron"}
STRUCTURE_TYPES = EXON_TYPES | UTR_TYPES | DERIVED_TYPES | {"cds"}

STOPS = {"TAA", "TAG", "TGA"}
# GT–AG is always accepted; GC–AG and AT–AC are optional (Gene editor toggles).
DEFAULT_CANONICAL_SITES = frozenset({("GT", "AG")})
OPTIONAL_CANONICAL_SITES = (("GC", "AG"), ("AT", "AC"))
CANONICAL_SITES = set(DEFAULT_CANONICAL_SITES)  # default: GT–AG only
_SITE_ORDER = (("GT", "AG"), ("GC", "AG"), ("AT", "AC"))
_CODONS = {a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[
    16 * i + 4 * j + k]
    for i, a in enumerate("TCAG") for j, b in enumerate("TCAG")
    for k, c in enumerate("TCAG")}
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def resolve_canonical_sites(*, accept_gc_ag: bool = False,
                            accept_at_ac: bool = False) -> frozenset:
    """Allowed splice dinucleotide pairs: GT–AG plus any optional ones ticked."""
    sites = set(DEFAULT_CANONICAL_SITES)
    if accept_gc_ag:
        sites.add(("GC", "AG"))
    if accept_at_ac:
        sites.add(("AT", "AC"))
    return frozenset(sites)


def format_splice_pairs(sites) -> str:
    """``GT…AG`` / ``GC…AG`` … for messages and the legend."""
    return " / ".join(f"{d}…{a}" for d, a in _SITE_ORDER if (d, a) in sites)


class EditError(ValueError):
    """An edit that cannot be done; the message is shown to the user."""


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def translate(seq: str) -> str:
    """Protein of a coding sequence (standard code; X for a codon with an N)."""
    seq = seq.upper()
    return "".join(_CODONS.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def merge_intervals(parts) -> list[tuple[int, int]]:
    """Sorted intervals with the overlapping and touching ones joined."""
    out: list[list[int]] = []
    for s, e in sorted((int(a), int(b)) for a, b in parts):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def clip_to(parts, lo: int, hi: int) -> list[tuple[int, int]]:
    """``parts`` cut down to [lo, hi)."""
    return [(max(s, lo), min(e, hi)) for s, e in parts if s < hi and e > lo]


# --------------------------------------------------------------------------
# Models
# --------------------------------------------------------------------------


@dataclass
class Transcript:
    id: str
    strand: str = "+"
    kind: str = "mRNA"
    exons: list[tuple[int, int]] = field(default_factory=list)
    cds: list[tuple[int, int]] = field(default_factory=list)
    cds_phase: int = 0                 # bases to skip in the first CDS part (partial genes)
    attrs: dict[str, str] = field(default_factory=dict)   # as in the file (still escaped)
    source: str = SOURCE
    score: str = "."
    extras: list[str] = field(default_factory=list)       # other children, as written

    @property
    def start(self) -> int:
        return self.exons[0][0]

    @property
    def end(self) -> int:
        return self.exons[-1][1]

    @property
    def name(self) -> str:
        return unescape(self.attrs.get("Name", "")) or self.id

    @property
    def tag(self) -> str:
        return unescape(self.attrs.get(TAG_KEY, ""))

    def introns(self) -> list[tuple[int, int]]:
        return [(a[1], b[0]) for a, b in zip(self.exons, self.exons[1:])]

    def parts(self, kind: str = "exon") -> list[tuple[int, int]]:
        """Exons or CDS parts in transcript order (5'→3')."""
        got = self.cds if kind == "cds" else self.exons
        return list(reversed(got)) if self.strand == "-" else list(got)

    def sequence(self, fetch, kind: str = "exon") -> str:
        """Spliced bases 5'→3' on the strand."""
        seq = "".join(fetch(s, e) for s, e in sorted(self.cds if kind == "cds" else self.exons))
        return reverse_complement(seq) if self.strand == "-" else seq

    def protein(self, fetch) -> str:
        return translate(self.sequence(fetch, "cds")[self.cds_phase:])


@dataclass
class Gene:
    id: str
    seqid: str
    kind: str = "gene"
    attrs: dict[str, str] = field(default_factory=dict)
    source: str = SOURCE
    score: str = "."
    transcripts: list[Transcript] = field(default_factory=list)
    extras: list[str] = field(default_factory=list)
    raw: list[str] | None = None       # the lines of the file while the gene is unchanged

    @property
    def start(self) -> int:
        return min(t.start for t in self.transcripts)

    @property
    def end(self) -> int:
        return max(t.end for t in self.transcripts)

    @property
    def strand(self) -> str:
        return self.transcripts[0].strand if self.transcripts else "."

    @property
    def name(self) -> str:
        return unescape(self.attrs.get("Name", "")) or self.id


def _gene_to_json(g: Gene | None) -> dict | None:
    if g is None:
        return None
    d = asdict(g)
    d.pop("raw")
    return d


def _gene_from_json(d: dict | None) -> Gene | None:
    if d is None:
        return None
    d = dict(d)
    d["transcripts"] = [
        Transcript(**{**t, "exons": [tuple(x) for x in t["exons"]],
                      "cds": [tuple(x) for x in t["cds"]]})
        for t in d.get("transcripts", [])]
    return Gene(**d)


# --------------------------------------------------------------------------
# GFF3 text
# --------------------------------------------------------------------------


def unescape(value: str) -> str:
    return re.sub(r"%([0-9A-Fa-f]{2})", lambda m: chr(int(m.group(1), 16)), value)


def escape(value: str) -> str:
    """A value typed by the user, as it goes into column 9."""
    return "".join(f"%{ord(c):02X}" if c in "%;=&,\t\n\r" else c for c in str(value))


def _gff_attrs(raw: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for part in raw.strip().split(";"):
        key, sep, value = part.strip().partition("=")
        if sep and key:
            out[key.strip()] = value.strip()
    return out


def _gtf_attrs(raw: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for m in re.finditer(r'(\S+)\s+(?:"([^"]*)"|([^;\s]+))\s*(?:;|$)', raw):
        out.setdefault(m.group(1), m.group(2) if m.group(2) is not None else m.group(3))
    return out


def _attr_text(first: list[tuple[str, str]], attrs: dict[str, str]) -> str:
    skip = {k for k, _v in first} | {"ID", "Parent"}
    pairs = first + [(k, v) for k, v in attrs.items() if k not in skip]
    return ";".join(f"{k}={v}" for k, v in pairs) or "."


def _line(seqid: str, source: str, kind: str, start: int, end: int, score: str, strand: str,
          phase: str, attrs: str) -> str:
    return "\t".join((seqid, source or ".", kind, str(start + 1), str(end), score or ".",
                      strand or ".", phase, attrs))


def utrs(t: Transcript) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """(5' UTR parts, 3' UTR parts): the exons outside the CDS."""
    if not t.cds:
        return [], []
    lo, hi = t.cds[0][0], t.cds[-1][1]
    left, right = clip_to(t.exons, t.exons[0][0], lo), clip_to(t.exons, hi, t.exons[-1][1])
    return (right, left) if t.strand == "-" else (left, right)


def gene_lines(g: Gene) -> list[str]:
    """The GFF3 lines of a gene, worked out from its model."""
    lines = [_line(g.seqid, g.source, g.kind, g.start, g.end, g.score, g.strand, ".",
                   _attr_text([("ID", g.id)], g.attrs))]
    lines += g.extras
    for t in g.transcripts:
        lines.append(_line(g.seqid, t.source, t.kind, t.start, t.end, t.score, t.strand, ".",
                           _attr_text([("ID", t.id), ("Parent", g.id)], t.attrs)))

        def child(kind: str, s: int, e: int, ident: str, phase: str = ".") -> str:
            return _line(g.seqid, t.source, kind, s, e, ".", t.strand, phase,
                         f"ID={ident};Parent={t.id}")

        for n, (s, e) in enumerate(t.parts(), 1):
            lines.append(child("exon", s, e, f"{t.id}.exon{n}"))
        five, three = utrs(t)
        ordered = (lambda xs: list(reversed(xs))) if t.strand == "-" else list
        for n, (s, e) in enumerate(ordered(five), 1):
            lines.append(child("five_prime_UTR", s, e, f"{t.id}.utr5p{n}"))
        done = -t.cds_phase
        for s, e in t.parts("cds"):
            lines.append(child("CDS", s, e, f"{t.id}.cds", str((-done) % 3)))
            done += e - s
        for n, (s, e) in enumerate(ordered(three), 1):
            lines.append(child("three_prime_UTR", s, e, f"{t.id}.utr3p{n}"))
        lines += t.extras
    return lines


# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------


class _Rec:
    """One GFF line. Type, span and parents are worked out once: a genome GFF has
    about a million lines, and each is looked at many times while genes are built."""

    __slots__ = ("line", "cols", "attrs", "kind", "span", "parents")

    def __init__(self, line: int, cols: list[str], attrs: dict[str, str],
                 span: tuple[int, int] | None = None) -> None:
        self.line = line
        self.cols = cols
        self.attrs = attrs
        self.kind = cols[2].lower()
        self.span = span if span is not None else (int(cols[3]) - 1, int(cols[4]))
        p = attrs.get("Parent")
        self.parents = [x for x in p.split(",") if x] if p else []


def _records(text: str):
    """(lines of the annotation, records, lines of a ##FASTA section)."""
    lines = text.splitlines()
    tail: list[str] = []
    for i, ln in enumerate(lines):
        if ln.startswith("##FASTA"):
            lines, tail = lines[:i], lines[i:]
            break
    return lines, tail


def _is_gtf(path: Path, lines: list[str]) -> bool:
    name = path.name.lower().removesuffix(".gz")
    if name.endswith(".gtf"):
        return True
    if name.endswith((".gff", ".gff3")):
        return False
    for ln in lines:
        if ln and not ln.startswith("#"):
            cols = ln.split("\t")
            return len(cols) >= 9 and "=" not in cols[8]
    return False


def _parse_columns(ln: str, attrs_of) -> _Rec | None:
    cols = ln.rstrip("\r\n").split("\t")
    if len(cols) < 9:
        return None
    try:
        span = int(cols[3]) - 1, int(cols[4])
    except ValueError:
        return None
    return _Rec(-1, cols, attrs_of(cols[8]), span)


def _fill_transcript(t: Transcript, children: list[_Rec]) -> None:
    """Exons and CDS of a transcript from its child records."""
    exons = [c.span for c in children if c.kind in EXON_TYPES]
    cds = [c for c in children if c.kind == "cds"]
    utr = [c.span for c in children if c.kind in UTR_TYPES]
    t.cds = merge_intervals(c.span for c in cds)
    if not exons:
        exons = [s for s in utr] + t.cds
    t.exons = merge_intervals(exons)
    if cds:
        first = max(cds, key=lambda c: c.span[1]) if t.strand == "-" \
            else min(cds, key=lambda c: c.span[0])
        t.cds_phase = int(first.cols[7]) if first.cols[7] in ("1", "2") else 0


def _strand(value: str) -> str:
    return value if value in ("+", "-") else "."


def _read_gff3(lines: list[str], doc: "GeneDocument", progress=None,
               index: dict | None = None) -> None:
    """``progress(status, frac)`` (0..1, in about 1% steps): the lines are read, then
    the genes are put together. ``index`` gets each gene's raw lines and the slots as
    line numbers (what ``GeneDocument`` caches)."""
    recs: list[_Rec] = []
    every = max(1, len(lines) // 100)
    for i, ln in enumerate(lines):
        if progress is not None and not i % every:
            progress("Reading…", 0.7 * i / len(lines))
        if not ln or ln[0] == "#":
            continue
        r = _parse_columns(ln, _gff_attrs)
        if r is not None:
            r.line = i
            recs.append(r)
    by_id: dict[tuple[str, str], _Rec] = {}
    children: dict[tuple[str, str], list[_Rec]] = {}
    for r in recs:
        ident = r.attrs.get("ID")
        if ident and r.kind not in STRUCTURE_TYPES:
            by_id.setdefault((r.cols[0], ident), r)
        for p in r.parents:
            children.setdefault((r.cols[0], p), []).append(r)

    owner: dict[int, str] = {}     # line -> the gene it belongs to
    shared: set[str] = set()       # genes with a line in common: never kept line for line

    def take(line: int, gid: str) -> None:
        had = owner.setdefault(line, gid)
        if had != gid:
            shared.update((had, gid))

    def structure_of(key) -> list[_Rec]:
        return [c for c in children.get(key, []) if c.kind in STRUCTURE_TYPES]

    def is_transcript(r: _Rec, key) -> bool:
        return bool(structure_of(key)) or (r.kind in TRANSCRIPT_TYPES and bool(r.parents))

    def add_transcript(g: Gene, r: _Rec, key, tid: str) -> None:
        if tid in doc.tx_gene:
            doc.warnings.append(f"Transcript ID {tid} is used twice; the second one "
                                "cannot be edited.")
            return
        t = Transcript(tid, _strand(r.cols[6]), r.cols[2], source=r.cols[1], score=r.cols[5],
                       attrs={k: v for k, v in r.attrs.items() if k not in ("ID", "Parent")})
        kids = children.get(key, [])
        _fill_transcript(t, [c for c in kids if c.kind in STRUCTURE_TYPES])
        if not t.exons:
            t.exons = [r.span]
        for c in kids:
            take(c.line, g.id)
            if c.kind not in STRUCTURE_TYPES:
                t.extras.append(lines[c.line])
        g.transcripts.append(t)
        doc.tx_gene[tid] = g.id

    made: dict[str, int] = {}      # gene -> its first line
    every = max(1, len(by_id) // 50)
    for n, (key, r) in enumerate(by_id.items()):
        if progress is not None and not n % every:
            progress("Building gene models…", 0.7 + 0.3 * n / len(by_id))
        seqid, ident = key
        parent = next((by_id[(seqid, p)] for p in r.parents if (seqid, p) in by_id), None)
        if parent is not None:
            continue                       # reached through its gene below
        kids = children.get(key, [])
        real = [c for c in kids if c.kind not in STRUCTURE_TYPES and c.attrs.get("ID")
                and is_transcript(c, (seqid, c.attrs["ID"]))]
        direct = bool(structure_of(key))
        if not real and not direct:
            continue                       # a repeat, a region, a gene without parts
        if ident in doc.genes:
            doc.warnings.append(f"Gene ID {ident} is used twice; the second one cannot "
                                "be edited.")
            continue
        if r.kind in GENE_TYPES or real:
            g = Gene(ident, seqid, r.cols[2], source=r.cols[1], score=r.cols[5],
                     attrs={k: v for k, v in r.attrs.items() if k not in ("ID", "Parent")})
            take(r.line, ident)
            for c in real:
                add_transcript(g, c, (seqid, c.attrs["ID"]), c.attrs["ID"])
                take(c.line, ident)
            for c in kids:
                if c not in real and c.kind not in STRUCTURE_TYPES:
                    g.extras.append(lines[c.line])
                    take(c.line, ident)
            if direct:
                # exons / CDS right under the gene: its transcript is implied
                implied = _Rec(r.line, r.cols, {})
                add_transcript(g, implied, key, f"{ident}.t1")
                g.transcripts[-1].kind = "mRNA"
        else:
            # a transcript without a gene line: it gets one when it is next written
            gid = f"{ident}.gene"
            g = Gene(gid, seqid, source=r.cols[1])
            take(r.line, gid)
            add_transcript(g, r, key, ident)
        if not g.transcripts:
            continue
        doc.genes[g.id] = g
        made[g.id] = r.line

    keep: dict[str, list[int]] = {}
    for i in sorted(owner):
        keep.setdefault(owner[i], []).append(i)
    first = {line: gid for gid, line in made.items()}
    for gid in doc.genes:
        got = None if gid in shared else keep.get(gid)
        doc.genes[gid].raw = None if got is None else [lines[i] for i in got]
    slots: list = []
    for i, ln in enumerate(lines):
        if i in first:
            slots.append(_Slot(first[i]))
        elif i not in owner or owner[i] not in doc.genes:
            slots.append(i)
    doc.slots.extend(lines[s] if isinstance(s, int) else s for s in slots)
    if index is not None:
        index["raw"] = {gid: keep.get(gid) for gid, g in doc.genes.items()
                        if g.raw is not None}
        index["slots"] = slots


def _read_gtf(lines: list[str], doc: "GeneDocument") -> None:
    """GTF: genes are built from gene_id / transcript_id; every line is written as GFF3."""
    tx: dict[str, tuple[str, _Rec | None, list[_Rec]]] = {}
    gene_recs: dict[str, _Rec] = {}
    order: list[str] = []
    for ln in lines:
        if not ln.strip() or ln.startswith("#"):
            doc.slots.append(ln)
            continue
        r = _parse_columns(ln, _gtf_attrs)
        gid, tid = (r.attrs.get("gene_id"), r.attrs.get("transcript_id")) if r else (None, None)
        if r is None or not gid:
            if r is not None:
                attrs = ";".join(f"{k}={escape(v)}" for k, v in r.attrs.items()) or "."
                doc.slots.append("\t".join(r.cols[:8] + [attrs]))
            continue
        if gid not in gene_recs and gid not in order:
            order.append(gid)
            doc.slots.append(_Slot(gid))
        if r.kind == "gene" or not tid:
            gene_recs[gid] = r
            continue
        _g, rec, kids = tx.setdefault(tid, (gid, None, []))
        if r.kind in TRANSCRIPT_TYPES:
            tx[tid] = (gid, r, kids)
        else:
            kids.append(r)

    def meta(attrs: dict[str, str], name_key: str) -> dict[str, str]:
        drop = ("gene_id", "transcript_id", "exon_number", "exon_id")
        out = {k: escape(v) for k, v in attrs.items() if k not in drop}
        if attrs.get(name_key):
            out = {"Name": escape(attrs[name_key]), **out}
        return out

    genes: dict[str, Gene] = {}
    for tid, (gid, rec, kids) in tx.items():
        if not kids and rec is None:
            continue
        like = rec or kids[0]
        g = genes.get(gid)
        if g is None:
            gr = gene_recs.get(gid)
            g = genes[gid] = Gene(gid, like.cols[0], source=(gr or like).cols[1],
                                  attrs=meta((gr or like).attrs, "gene_name"))
        t = Transcript(tid, _strand(like.cols[6]), "mRNA" if any(
            c.kind == "cds" for c in kids) else "transcript", source=like.cols[1],
            attrs=meta(rec.attrs, "transcript_name") if rec else {})
        _fill_transcript(t, kids)
        # a GTF leaves the stop codon out of the CDS; a GFF3 CDS holds it
        stops = [c.span for c in kids if c.kind == "stop_codon"]
        if stops and t.cds:
            t.cds = merge_intervals(t.cds + stops)
        if not t.exons and rec is not None:
            t.exons = [rec.span]
        if t.exons:
            g.transcripts.append(t)
            doc.tx_gene[tid] = gid
    doc.genes.update({k: v for k, v in genes.items() if v.transcripts})
    doc.slots[:] = [s for s in doc.slots if not isinstance(s, _Slot) or s.gene in doc.genes]


@dataclass
class _Slot:
    gene: str


@dataclass
class Edit:
    label: str
    before: dict[str, Gene | None]
    after: dict[str, Gene | None]
    time: str = ""


# --------------------------------------------------------------------------
# The document
# --------------------------------------------------------------------------


EDITED_BY = "edited_by"            # who changed a transcript someone else had approved
_APPROVED_TAGS = ("Approved", "Finished", "Confirmed")


def _shape(tr: "Transcript") -> tuple:
    return tr.strand, tuple(tr.exons), tuple(tr.cds), tr.cds_phase


def _edited_after_approval(old: "Gene | None", new: "Gene", who: str) -> None:
    """A transcript approved by one person and changed by another is no longer
    approved (qian 2026-11-25): its status goes and ``edited_by`` names who changed
    it. ``approved_by`` stays, so whoever approves it again, the first approver keeps
    the credit. The approver's own change takes the approval away too, without
    "Edited by" (qian 2026-11-25); an approval that names no one is kept."""
    if old is None or not who:
        return
    was = {t.id: t for t in old.transcripts}
    me = who.strip().lower()
    for tr in new.transcripts:
        o = was.get(tr.id)
        if o is None or o.tag not in _APPROVED_TAGS or _shape(o) == _shape(tr):
            continue
        by = unescape(o.attrs.get("approved_by", "")).strip().lower()
        if not by:
            continue                      # an approval that names no one (older files)
        tr.attrs.pop(TAG_KEY, None)       # approve it again, whoever changed it
        if by != me:
            tr.attrs[EDITED_BY] = escape(who)


class GeneDocument:
    """The genes of one annotation file, their edits, and the way back."""

    def __init__(self, path: Path, *, journal: bool = True, progress=None,
                 cache: bool = False) -> None:
        """``progress(status, frac)`` (0..1) while a big file is read; it may raise
        to stop. ``cache``: keep the parsed genes of a big GFF3 for the next time it
        is opened unchanged (``parse_cache``)."""
        self.path = Path(path)
        self.genes: dict[str, Gene] = {}
        self.tx_gene: dict[str, str] = {}
        self.slots: list = []
        self.tail: list[str] = []
        self.warnings: list[str] = []
        self.done: list[Edit] = []
        self.undone: list[Edit] = []
        self.unsaved = 0
        self.changed: set[str] = set()       # sequences touched by the last edit
        self.curator = ""                     # stamped on the genes edited (team work)
        # called after each edit with (label, gene ids it touched); the team asks for a
        # note when a gene in someone else's block changes (qian 2026-11-26)
        self.after_edit = None
        self.on_seq: dict[str, dict[str, None]] = {}       # sequence -> its genes
        self._new_serial = 0
        # every change counts up ``version``; ``_seq_log`` keeps the sequences each
        # one touched, so several views of one document (split sides) each catch up
        self.version = 0
        self._seq_log: list[tuple[int, frozenset]] = []
        self.journal = EditLog(self.path) if journal else None
        say = progress or (lambda status, frac: None)
        say("Reading…", 0.0)
        data = self._read_bytes()
        self.digest = hashlib.sha1(data).hexdigest()
        lines, self.tail = _records(data.decode("utf-8", errors="replace"))
        del data
        if _is_gtf(self.path, lines):
            say("Reading…", 0.05)
            _read_gtf(lines, self)
        elif not (cache and self._from_cache(lines, say)):
            from editbrowser.backends import parse_cache

            file_stamp = parse_cache.stamp(self.path) if cache else None
            index: dict | None = {} if file_stamp is not None else None
            _read_gff3(lines, self, progress=lambda st, f: say(st, 0.05 + 0.75 * f),
                       index=index)
            if index is not None and self.genes:
                self._to_cache(index, file_stamp, len(lines))
        if not self.genes:
            raise gt.TrackError(f"No gene models found in {self.path.name}.")
        for gid, g in self.genes.items():
            self.on_seq.setdefault(g.seqid, {})[gid] = None
        if self.journal is not None:
            say("Restoring edits…", 0.82)
            self._restore()

    _CACHE_KIND = "gene-document"

    def _from_cache(self, lines: list[str], say) -> bool:
        """Genes, slots and warnings of this unchanged file as parsed before."""
        from editbrowser.backends import parse_cache

        say("Reading saved index…", 0.05)
        got = parse_cache.load(self.path, self._CACHE_KIND)
        if not isinstance(got, dict) or got.get("lines") != len(lines):
            return False
        say("Reading saved index…", 0.6)
        raw = got["raw"]
        for g in got["genes"]:
            idx = raw.get(g.id)
            g.raw = None if idx is None else [lines[i] for i in idx]
            self.genes[g.id] = g
            for t in g.transcripts:
                self.tx_gene[t.id] = g.id
        self.slots.extend(lines[s] if isinstance(s, int) else s for s in got["slots"])
        self.warnings.extend(got["warnings"])
        return True

    def _to_cache(self, index: dict, file_stamp, n_lines: int) -> None:
        from editbrowser.backends import parse_cache

        # written on a worker thread while the track is shown. Edits work on deep
        # copies (``_edit``), so these genes and transcripts do not change meanwhile;
        # the raw lines are kept as line numbers (the file has the text).
        genes = [copy.copy(g) for g in self.genes.values()]
        for g in genes:
            g.raw = None
        parse_cache.save_in_background(
            self.path, self._CACHE_KIND,
            {"lines": n_lines, "genes": genes, "raw": index["raw"],
             "slots": index["slots"], "warnings": list(self.warnings)},
            file_stamp)

    def _read_bytes(self) -> bytes:
        if self.path.name.lower().endswith(".gz"):
            with gzip.open(self.path, "rb") as fh:
                return fh.read()
        return self.path.read_bytes()

    # reading ---------------------------------------------------------------

    def find(self, tid: str) -> tuple[Gene, Transcript]:
        g = self.genes.get(self.tx_gene.get(tid, ""))
        t = next((x for x in g.transcripts if x.id == tid), None) if g else None
        if t is None:
            raise EditError(f"There is no transcript {tid}.")
        return g, t

    def genes_on(self, seqid: str) -> list[Gene]:
        return sorted((self.genes[gid] for gid in self.on_seq.get(seqid, ())),
                      key=lambda g: (g.start, g.end))

    def seqids(self) -> list[str]:
        return [s for s, genes in self.on_seq.items() if genes]

    # edits -----------------------------------------------------------------

    def _swap(self, genes: dict[str, Gene | None]) -> None:
        """Put these genes (None: remove) in place of the ones with their IDs."""
        touched: set[str] = set()
        for gid, g in genes.items():
            old = self.genes.pop(gid, None)
            if old is not None:
                self.changed.add(old.seqid)
                touched.add(old.seqid)
                self.on_seq[old.seqid].pop(gid, None)
                for t in old.transcripts:
                    self.tx_gene.pop(t.id, None)
        for gid, g in genes.items():
            if g is not None:
                self.genes[gid] = g
                self.changed.add(g.seqid)
                touched.add(g.seqid)
                self.on_seq.setdefault(g.seqid, {})[gid] = None
                for t in g.transcripts:
                    self.tx_gene[t.id] = gid
        self.version += 1
        self._seq_log.append((self.version, frozenset(touched)))
        if len(self._seq_log) > self.SEQ_LOG_MAX:
            del self._seq_log[:-self.SEQ_LOG_MAX]

    SEQ_LOG_MAX = 500

    def seqids_changed_since(self, version: int) -> set[str] | None:
        """The sequences changed after ``version`` (None: too long ago, all of them)."""
        if version >= self.version:
            return set()
        if not self._seq_log or self._seq_log[0][0] > version + 1:
            return None
        out: set[str] = set()
        for v, seqs in self._seq_log:
            if v > version:
                out |= seqs
        return out

    def _edit(self, label: str, gene_ids, change) -> None:
        """Run ``change(work)`` on copies of the genes (``work``: id -> Gene; it may add or
        drop genes), and make the result the current state. Genes in ``done`` / ``undone``
        are never changed afterwards, so going back is a swap."""
        before: dict[str, Gene | None] = {gid: self.genes[gid] for gid in gene_ids}
        work = {gid: copy.deepcopy(g) for gid, g in before.items()}
        # a transcript ID used by a gene this edit does not touch would make two
        # transcripts share it (a copy, a gene put back by Revert): give it another
        others = {tid for tid, gid in self.tx_gene.items() if gid not in before}
        change(work)
        seen: set[str] = set()
        for g in work.values():
            for t in g.transcripts:
                if t.id in others or t.id in seen:
                    base, k = t.id, 2
                    while f"{base}.{k}" in others or f"{base}.{k}" in seen or \
                            f"{base}.{k}" in self.genes:
                        k += 1
                    t.id = f"{base}.{k}"
                seen.add(t.id)
        after: dict[str, Gene | None] = {}
        # the UTC date, so members in other time zones stamp the same day (qian
        # 2026-11-26): the merge's "edited first" rule compares these
        stamp = time.strftime("%Y-%m-%d", time.gmtime())
        for gid, g in work.items():
            if not g.transcripts:
                continue                   # its last transcript went: so does the gene
            if self.curator:
                g.attrs["last_curator"] = escape(self.curator)
                g.attrs["last_edited"] = stamp
                _edited_after_approval(before.get(gid), g, self.curator)
            g.raw = None
            g.transcripts.sort(key=lambda t: (t.start, t.end))
            after[gid] = g
        for gid in before:
            after.setdefault(gid, None)
        for gid in after:
            before.setdefault(gid, None)
        edit = Edit(label, before, after, time.strftime("%Y-%m-%dT%H:%M:%S"))
        self.changed = set()
        self._swap(after)
        self.done.append(edit)
        self.undone.clear()
        self.unsaved += 1
        self._log({"kind": "edit", "label": label, "time": edit.time,
                   "before": {k: _gene_to_json(v) for k, v in before.items()},
                   "after": {k: _gene_to_json(v) for k, v in after.items()}})
        hook = self.after_edit
        if hook is not None:
            try:
                hook(label, list(after))
            except Exception:  # noqa: BLE001 - an edit never fails because of the team
                pass

    def can_undo(self) -> bool:
        return bool(self.done)

    def can_redo(self) -> bool:
        return bool(self.undone)

    def undo(self) -> str:
        if not self.done:
            return ""
        e = self.done.pop()
        self.undone.append(e)
        self.changed = set()
        self._swap(e.before)
        self.unsaved += 1
        self._log({"kind": "undo", "label": e.label, "time": _now()})
        return e.label

    def redo(self) -> str:
        if not self.undone:
            return ""
        e = self.undone.pop()
        self.done.append(e)
        self.changed = set()
        self._swap(e.after)
        self.unsaved += 1
        self._log({"kind": "redo", "label": e.label, "time": _now()})
        return e.label

    def _in_transcript(self, label: str, tid: str, change) -> None:
        gene, _t = self.find(tid)

        def run(work: dict[str, Gene]) -> None:
            t = next(x for x in work[gene.id].transcripts if x.id == tid)
            change(t)

        self._edit(label, [gene.id], run)

    def _new_id(self, base: str) -> str:
        used = lambda x: x in self.genes or x in self.tx_gene   # noqa: E731
        if not used(base):
            return base
        k = 2
        while used(f"{base}.{k}"):
            k += 1
        return f"{base}.{k}"

    # exons

    def exon_limits(self, tid: str, index: int, side: str) -> tuple[int, int]:
        """The range the start or end of an exon can move in: it stays at least 1 bp
        long and an intron of at least 1 bp stays beside it."""
        _g, t = self.find(tid)
        s, e = t.exons[index]
        if side == "start":
            return (t.exons[index - 1][1] + 1 if index > 0 else 0), e - 1
        return s + 1, (t.exons[index + 1][0] - 1 if index + 1 < len(t.exons) else 1 << 62)

    def set_exon_edge(self, tid: str, index: int, side: str, pos: int,
                      fetch=None) -> None:
        lo, hi = self.exon_limits(tid, index, side)
        if not lo <= pos <= hi:
            raise EditError("The exon would run into its neighbour. Merge the two exons "
                            "instead, or move the other one first.")

        def change(t: Transcript) -> None:
            s, e = t.exons[index]
            t.exons[index] = (pos, e) if side == "start" else (s, pos)
            _after_exons(t, fetch)

        self._in_transcript("Move exon edge", tid, change)

    def add_exon(self, tid: str, start: int, end: int, fetch=None) -> None:
        if end <= start:
            raise EditError("An exon needs a start before its end.")

        def change(t: Transcript) -> None:
            t.exons = merge_intervals([*t.exons, (start, end)])
            _after_exons(t, fetch)

        self._in_transcript("Add exon", tid, change)

    def delete_exon(self, tid: str, index: int, fetch=None) -> None:
        _g, t0 = self.find(tid)
        if len(t0.exons) < 2:
            raise EditError("This is the only exon: delete the transcript instead.")

        def change(t: Transcript) -> None:
            del t.exons[index]
            _after_exons(t, fetch)

        self._in_transcript("Delete exon", tid, change)

    def split_exon(self, tid: str, start: int, end: int, fetch=None) -> None:
        """Cut [start, end) out of an exon: one exon becomes two, with that intron."""
        _g, t0 = self.find(tid)
        if not any(s < start and end < e for s, e in t0.exons):
            raise EditError("The cut has to leave a piece of the exon on both sides.")

        def change(t: Transcript) -> None:
            out: list[tuple[int, int]] = []
            for s, e in t.exons:
                if s < start and end < e:
                    out += [(s, start), (end, e)]
                else:
                    out.append((s, e))
            t.exons = out
            _after_exons(t, fetch)

        self._in_transcript("Split exon", tid, change)

    def merge_exons(self, tid: str, index: int, fetch=None) -> None:
        """Join exon ``index`` to the next one (the intron between them becomes exon)."""
        _g, t0 = self.find(tid)
        if not 0 <= index < len(t0.exons) - 1:
            raise EditError("There is no next exon to merge with.")

        def change(t: Transcript) -> None:
            t.exons[index:index + 2] = [(t.exons[index][0], t.exons[index + 1][1])]
            _after_exons(t, fetch)

        self._in_transcript("Merge exons", tid, change)

    # CDS

    def set_cds(self, tid: str, start: int, end: int) -> None:
        """The coding part runs over [start, end) of the genome, through the exons."""
        _g, t0 = self.find(tid)
        if not clip_to(t0.exons, start, end):
            raise EditError("The CDS has to lie on the exons.")

        def change(t: Transcript) -> None:
            t.cds = clip_to(t.exons, start, end)
            t.cds_phase = 0

        self._in_transcript("Set CDS", tid, change)

    def set_cds_bound(self, tid: str, bp: int, which: str) -> None:
        """Make ``bp`` the first base of the CDS (``which`` = "start") or its last base
        ("stop"), in the direction of the transcript."""
        _g, t = self.find(tid)
        if not any(s <= bp < e for s, e in t.exons):
            raise EditError("That position is not in an exon.")
        lo = t.cds[0][0] if t.cds else t.start
        hi = t.cds[-1][1] if t.cds else t.end
        if (which == "start") == (t.strand != "-"):
            lo = bp
        else:
            hi = bp + 1
        if hi <= lo:
            raise EditError("The start of the CDS would come after its end.")
        self.set_cds(tid, lo, hi)

    def clear_cds(self, tid: str) -> None:
        def change(t: Transcript) -> None:
            t.cds, t.cds_phase = [], 0

        self._in_transcript("Remove CDS", tid, change)

    def predict_cds(self, tid: str, fetch) -> None:
        """The longest ORF of the transcript becomes its CDS. A transcript without a
        strand takes the strand of its longest ORF."""
        _g, t0 = self.find(tid)
        best = best_orf(t0.exons, t0.strand, fetch)
        if best is None:
            raise EditError("No ORF: the transcript has no ATG followed by a full codon.")
        strand, cds = best

        def change(t: Transcript) -> None:
            t.strand = strand
            t.cds = cds
            t.cds_phase = 0
            t.kind = "mRNA"

        self._in_transcript("Predict CDS", tid, change)

    # transcripts and genes

    def new_gene(self, seqid: str, strand: str, exons, *, name: str = "",
                 label: str = "New gene", fetch=None) -> str:
        """A gene with one transcript; returns the transcript's ID. With ``fetch`` (the
        reference) it gets its longest ORF as CDS at once, and the strand of that ORF when
        none is given, so it looks like any other gene model."""
        exons = merge_intervals(exons)
        if not exons:
            raise EditError("A transcript needs at least one exon.")
        # in a team each curator's new genes carry their name, so two never get one ID
        tag = getattr(self, "id_tag", "")
        base = clean_id(name) or f"{SOURCE.lower()}_{tag + '_' if tag else ''}gene" \
            f"{len(self.genes) + 1}"
        gid = self._new_id(base)
        tid = self._new_id(f"{gid}.1")
        cds: list[tuple[int, int]] = []
        if fetch is not None:
            best = best_orf(exons, strand, fetch)
            if best is not None:
                strand, cds = best

        def change(work: dict[str, Gene]) -> None:
            work[gid] = Gene(gid, seqid, attrs={"Name": escape(name)} if name else {},
                             transcripts=[Transcript(tid, strand, exons=exons, cds=cds)])

        self._edit(label, [], change)
        return tid

    def add_transcript(self, gene_id: str, strand: str, exons, *,
                       label: str = "New transcript", fetch=None,
                       attrs: dict | None = None) -> str:
        """A new transcript of the gene; returns its ID. With ``fetch`` (the reference)
        its longest ORF becomes its CDS at once (on the gene's strand when it has one)."""
        exons = merge_intervals(exons)
        if not exons:
            raise EditError("A transcript needs at least one exon.")
        k = len(self.genes[gene_id].transcripts) + 1
        while f"{gene_id}.{k}" in self.tx_gene:
            k += 1
        tid = f"{gene_id}.{k}"
        cds: list[tuple[int, int]] = []
        if fetch is not None:
            best = best_orf(exons, strand, fetch)
            if best is not None:
                strand, cds = best

        def change(work: dict[str, Gene]) -> None:
            work[gene_id].transcripts.append(Transcript(tid, strand, exons=exons, cds=cds,
                                                        attrs=dict(attrs or {})))

        self._edit(label, [gene_id], change)
        return self.genes[gene_id].transcripts[-1].id if gene_id in self.genes else tid

    def copy_transcript(self, tid: str) -> str:
        """Another isoform of the gene, the same as this one."""
        g, t0 = self.find(tid)
        k = len(g.transcripts) + 1
        while f"{g.id}.{k}" in self.tx_gene:
            k += 1
        new = f"{g.id}.{k}"

        def change(work: dict[str, Gene]) -> None:
            t = copy.deepcopy(t0)
            t.id = new
            t.attrs.pop("Name", None)
            t.extras = []
            work[g.id].transcripts.append(t)

        self._edit("Copy transcript", [g.id], change)
        return new

    def duplicate_gene(self, gene_id: str) -> str:
        """A copy of the whole gene, with new IDs, at the same place (it is drawn in a
        row of its own), to edit into another model. Returns its first transcript's ID."""
        g0 = self.genes[gene_id]
        gid = self._new_id(f"{gene_id}_copy")
        tids: list[str] = []

        def change(work: dict[str, Gene]) -> None:
            g = copy.deepcopy(g0)
            g.id, g.raw, g.extras = gid, None, []
            if "Name" in g.attrs:
                g.attrs["Name"] = escape(f"{unescape(g.attrs['Name'])} copy")
            for k, t in enumerate(g.transcripts, 1):
                t.id = f"{gid}.{k}"
                t.extras = []
                t.attrs.pop("Name", None)
                tids.append(t.id)
            work[gid] = g

        self._edit("Duplicate gene", [], change)
        return self.genes[gid].transcripts[0].id       # as it ended up (IDs stay unique)

    def delete_transcript(self, tid: str) -> None:
        g, _t = self.find(tid)

        def change(work: dict[str, Gene]) -> None:
            work[g.id].transcripts = [x for x in work[g.id].transcripts if x.id != tid]

        self._edit("Delete transcript", [g.id], change)

    def delete_transcripts(self, tids) -> None:
        """Delete several transcripts in one edit (one undo)."""
        tids = [x for x in dict.fromkeys(tids) if x in self.tx_gene]
        if not tids:
            return
        if len(tids) == 1:
            return self.delete_transcript(tids[0])
        genes = list(dict.fromkeys(self.tx_gene[x] for x in tids))
        gone = set(tids)

        def change(work: dict[str, Gene]) -> None:
            for gid in genes:
                work[gid].transcripts = [x for x in work[gid].transcripts if x.id not in gone]

        self._edit(f"Delete {len(tids)} transcripts", genes, change)

    def delete_gene(self, gene_id: str) -> None:
        self.delete_genes([gene_id])

    def delete_genes(self, gene_ids) -> None:
        """Delete genes in one edit (one undo)."""
        gene_ids = [g for g in dict.fromkeys(gene_ids) if g in self.genes]
        if not gene_ids:
            return

        def change(work: dict[str, Gene]) -> None:
            for gid in gene_ids:
                work[gid].transcripts = []

        self._edit("Delete gene" if len(gene_ids) == 1 else f"Delete {len(gene_ids)} genes",
                   gene_ids, change)

    def flip_strand(self, tid: str, fetch=None) -> None:
        """The other strand. The old CDS means nothing there; with ``fetch`` a new
        longest ORF is predicted on the new strand."""
        def change(t: Transcript) -> None:
            t.strand = "-" if t.strand == "+" else "+"
            t.cds, t.cds_phase = [], 0
            _after_exons(t, fetch)

        self._in_transcript("Switch strand", tid, change)

    def rename_transcript(self, tid: str, new_id: str) -> None:
        new_id = clean_id(new_id)
        g, _t = self.find(tid)
        if not new_id:
            raise EditError("Give a name.")
        if new_id != tid and (new_id in self.tx_gene or new_id in self.genes):
            raise EditError(f"{new_id} is already in use.")

        def change(t: Transcript) -> None:
            t.id = new_id
            if "Name" in t.attrs:
                t.attrs["Name"] = escape(new_id)
            t.extras = [_reparent(x, tid, new_id) for x in t.extras]

        self._in_transcript("Rename transcript", tid, change)

    def rename_gene(self, gene_id: str, new_id: str) -> None:
        new_id = clean_id(new_id)
        if not new_id:
            raise EditError("Give a name.")
        if new_id != gene_id and (new_id in self.genes or new_id in self.tx_gene):
            raise EditError(f"{new_id} is already in use.")

        def change(work: dict[str, Gene]) -> None:
            g = work.pop(gene_id)
            g.id = new_id
            if "Name" in g.attrs:
                g.attrs["Name"] = escape(new_id)
            g.extras = [_reparent(x, gene_id, new_id) for x in g.extras]
            work[new_id] = g

        self._edit("Rename gene", [gene_id], change)

    def set_attributes(self, tid: str, attrs: dict[str, str]) -> None:
        """Replace the attributes of a transcript (plain text; ID and Parent stay)."""
        def change(t: Transcript) -> None:
            t.attrs = {str(k): escape(v) for k, v in attrs.items()
                       if k not in ("ID", "Parent") and str(k).strip()}

        self._in_transcript("Edit attributes", tid, change)

    def set_tag(self, tid: str, tag: str) -> None:
        def change(t: Transcript) -> None:
            if tag:
                t.attrs[TAG_KEY] = escape(tag)
            else:
                t.attrs.pop(TAG_KEY, None)

        self._in_transcript(f"Tag: {tag}" if tag else "Remove tag", tid, change)

    def set_exon(self, tid: str, index: int, start: int, end: int,
                 label: str = "Set exon edges", fetch=None) -> None:
        """Both edges of an exon at once (say, from an evidence exon)."""
        _g, t0 = self.find(tid)
        lo = t0.exons[index - 1][1] + 1 if index > 0 else 0
        hi = t0.exons[index + 1][0] - 1 if index + 1 < len(t0.exons) else 1 << 62
        if not (lo <= start < end <= hi):
            raise EditError("The exon would run into its neighbour, or have no length.")

        def change(t: Transcript) -> None:
            t.exons[index] = (start, end)
            _after_exons(t, fetch)

        self._in_transcript(label, tid, change)

    def make_intron(self, tid: str, bp: int, fetch, min_intron: int = MIN_INTRON,
                    window: int | None = None, reads: dict | None = None,
                    span: tuple[int, int] | None = None, edge_window: int = 50) -> tuple:
        """An intron in the exon at ``bp``, never beyond that exon.

        Without ``span``: around ``bp``, within ``window`` bp of it when given. With
        ``span`` (a marked region, the intron as the user sees it): its ends searched
        within ``edge_window`` bp of the region's ends.

        An intron the reads show there wins (``reads``: (start, end) -> reads): the one
        holding ``bp`` first, then the one with most reads. Else the best scoring GT…AG
        (CT…AC on the genome for the minus strand), see ``best_intron``. Raises
        EditError when there is neither. Returns the intron [start, end)."""
        _g, t0 = self.find(tid)
        hit = next(((s, e) for s, e in t0.exons if s <= bp < e), None)
        if hit is None:
            raise EditError("Right-click inside an exon.")
        s, e = hit
        if span is not None:
            ew = edge_window
            left = (max(s + 1, span[0] - ew), min(e - 1, span[0] + ew))
            right = (max(s + 1, span[1] - ew), min(e - 1, span[1] + ew))
            lo, hi = left[0], right[1]
        else:
            left = right = None
            lo, hi = (s, e) if window is None else (max(s, bp - window), min(e, bp + window))
        best = None
        if reads:
            seen = []
            for (a, b), n in reads.items():
                if not (s < a and b < e and b - a >= min_intron and n > 0):
                    continue
                if span is not None:
                    if not (left[0] <= a <= left[1] and right[0] <= b <= right[1]):
                        continue
                    near = abs(a - span[0]) + abs(b - span[1])
                    seen.append((n, -near, a, b))
                else:
                    if not (lo <= a and b <= hi):
                        continue
                    holds = a <= bp < b
                    near = 0 if holds else min(abs(a - bp), abs(b - bp))
                    seen.append((holds, -near, n, a, b))
            if seen and span is None:
                # the read intron at the click, else the nearest one; a few stray reads
                # do not count beside a well supported one
                top = max(x[2] for x in seen)
                strong = [x for x in seen if x[2] >= max(2, 0.2 * top)] or seen
                got = max(strong)
                best = got[-2], got[-1]
            elif seen:
                got = max(seen)
                best = got[-2], got[-1]
        if best is None:
            coding = bool(clip_to(t0.cds, s, e))
            mid = (span[0] + span[1]) // 2 if span is not None else bp
            best = best_intron(fetch(s, e).upper(), s, t0.strand, mid, lo, hi, min_intron,
                               keep_frame=coding, left=left, right=right)
        if best is None:
            donor, acceptor = ("CT", "AC") if t0.strand == "-" else ("GT", "AG")
            where = f" within {window:,} bp" if window and span is None else ""
            raise EditError(f"No {donor}…{acceptor} pair{where} around this position leaves "
                            "exon on both sides.")
        self.split_exon(tid, *best, fetch=fetch)
        self.done[-1].label = "Make intron"
        return best

    def set_type(self, gene_id: str, label: str) -> None:
        """Gene, pseudogene, ncRNA, tRNA…: the types of the gene and its transcripts. A
        non-coding type loses its CDS."""
        got = next((x for x in ANNOTATION_TYPES if x[0] == label), None)
        if got is None:
            raise EditError(f"Unknown type {label}.")
        _label, gene_kind, tx_kind, coding = got

        def change(work: dict[str, Gene]) -> None:
            g = work[gene_id]
            g.kind = gene_kind
            for t in g.transcripts:
                t.kind = tx_kind
                if not coding:
                    t.cds, t.cds_phase = [], 0

        self._edit(f"Type: {label}", [gene_id], change)

    def set_info(self, tid: str, gene_attrs: dict | None, tx_attrs: dict | None) -> None:
        """The Information editor: the attributes of the gene and of the transcript, as
        plain text; a list (comments, cross-references, GO terms) is a list of strings."""
        g0, _t = self.find(tid)

        def encode(attrs: dict) -> dict[str, str]:
            out = {}
            for k, v in attrs.items():
                k = str(k).strip()
                if not k or k in ("ID", "Parent"):
                    continue
                if isinstance(v, (list, tuple)):
                    v = ",".join(escape(x) for x in v if str(x).strip())
                else:
                    v = escape(v)
                if v:
                    out[k] = v
            return out

        def change(work: dict[str, Gene]) -> None:
            g = work[g0.id]
            if gene_attrs is not None:
                g.attrs = encode(gene_attrs)
            if tx_attrs is not None:
                t = next(x for x in g.transcripts if x.id == tid)
                t.attrs = encode(tx_attrs)

        self._edit("Edit information", [g0.id], change)

    def set_intron(self, tid: str, k: int, start: int, end: int,
                   label: str = "Move intron", fetch=None) -> None:
        """Intron ``k`` (after exon ``k``) becomes [start, end): the exons on both sides
        follow, in one edit."""
        _g, t0 = self.find(tid)
        if not 0 <= k < len(t0.exons) - 1:
            raise EditError("There is no such intron.")
        left, right = t0.exons[k], t0.exons[k + 1]
        if not (left[0] < start < end < right[1]):
            raise EditError("The new intron has to leave some of both exons.")

        def change(t: Transcript) -> None:
            t.exons[k] = (left[0], start)
            t.exons[k + 1] = (end, right[1])
            _after_exons(t, fetch)

        self._in_transcript(label, tid, change)

    def improve_intron(self, tid: str, k: int, fetch, *,
                       reads: dict | None = None, edge_window: int = 50,
                       min_intron: int = MIN_INTRON) -> tuple[int, int]:
        """Move intron ``k`` to strong nearby evidence — same idea as Split exon
        finding a boundary: a well-supported read junction first (ends within
        ``edge_window`` of the current ones, leaving some of both exons), else the
        best GT…AG (CT…AC on −) near those ends. Returns the new [start, end)."""
        _g, t0 = self.find(tid)
        if not 0 <= k < len(t0.exons) - 1:
            raise EditError("There is no intron to improve (need at least two exons).")
        left, right = t0.exons[k], t0.exons[k + 1]
        cur_a, cur_b = left[1], right[0]
        span = (cur_a, cur_b)
        ew = edge_window
        # search each end near the current splice, but stay inside the two exons
        end_lo = (max(left[0] + 1, cur_a - ew), min(right[1] - 1, cur_a + ew))
        end_hi = (max(left[0] + 1, cur_b - ew), min(right[1] - 1, cur_b + ew))
        lo, hi = end_lo[0], end_hi[1]
        best = None
        if reads:
            seen = []
            for (a, b), n in reads.items():
                if n <= 0 or b - a < min_intron:
                    continue
                if not (left[0] < a and b < right[1]):
                    continue
                if not (end_lo[0] <= a <= end_lo[1] and end_hi[0] <= b <= end_hi[1]):
                    continue
                near = abs(a - cur_a) + abs(b - cur_b)
                seen.append((n, -near, a, b))
            if seen:
                top = max(x[0] for x in seen)
                strong = [x for x in seen if x[0] >= max(2, 0.2 * top)] or seen
                _n, _near, a, b = max(strong)
                best = (a, b)
        if best is None and fetch is not None:
            coding = bool(clip_to(t0.cds, left[0], right[1]))
            mid = (cur_a + cur_b) // 2
            # score over the two exons' span on the genome
            s0, s1 = left[0], right[1]
            best = best_intron(fetch(s0, s1).upper(), s0, t0.strand, mid, lo, hi,
                               min_intron, keep_frame=coding, left=end_lo, right=end_hi)
        if best is None:
            donor, acceptor = ("CT", "AC") if t0.strand == "-" else ("GT", "AG")
            raise EditError(f"No stronger read junction or {donor}…{acceptor} pair "
                            f"within {ew} bp of this intron's ends.")
        if best == (cur_a, cur_b):
            raise EditError("This intron is already on the strongest nearby evidence.")
        self.set_intron(tid, k, best[0], best[1], label="Improve intron", fetch=fetch)
        return best

    def add_isoform_with_intron(self, tid: str, start: int, end: int,
                               fetch=None) -> str:
        """A copy of the transcript with [start, end) spliced out: an alternative isoform
        that reads show. Both ends have to fall in exons. Returns the new ID."""
        g, t0 = self.find(tid)
        if not any(s < start <= e for s, e in t0.exons) or \
                not any(s <= end < e for s, e in t0.exons):
            raise EditError("Both ends of the intron have to lie in exons.")
        k = len(g.transcripts) + 1
        while f"{g.id}.{k}" in self.tx_gene:
            k += 1
        new = f"{g.id}.{k}"

        def change(work: dict[str, Gene]) -> None:
            t = copy.deepcopy(t0)
            t.id, t.extras = new, []
            t.attrs.pop("Name", None)
            t.exons = clip_to(t0.exons, t0.start, start) + clip_to(t0.exons, end, t0.end)
            _after_exons(t, fetch)
            work[g.id].transcripts.append(t)

        self._edit("Isoform from reads", [g.id], change)
        return new

    def gene_history(self, gene_id: str) -> list[tuple[int, Edit]]:
        """The edits in force that changed this gene: (index in ``done``, edit)."""
        return [(k, e) for k, e in enumerate(self.done) if gene_id in e.before]

    def revert_gene(self, gene_id: str, index: int) -> None:
        """The gene as it was before edit ``index`` (the later edits stay in the history,
        and this is one more, so it can be undone too)."""
        old = self.done[index].before.get(gene_id)

        def change(work: dict[str, Gene]) -> None:
            if old is None:
                work[gene_id] = Gene(gene_id, self.genes[gene_id].seqid)
            else:
                work[gene_id] = copy.deepcopy(old)

        self._edit("Revert gene", [gene_id] if gene_id in self.genes else [], change)

    def restore_original(self, gene_id: str) -> None:
        """The gene as the annotation had it before any edit (a gene added since goes);
        one more edit, so Undo brings the changes back."""
        hist = self.gene_history(gene_id)
        if not hist:
            raise EditError("This gene has not been changed.")
        self.revert_gene(gene_id, hist[0][0])
        self.done[-1].label = "Restore to original"

    def split_transcript(self, tid: str, bp: int) -> str:
        """Two genes from one transcript (a wrongly fused locus): what lies left of
        ``bp`` keeps the transcript; the rest becomes a new gene, whose transcript's ID
        is returned. A CDS across the cut is removed, and is to be predicted again."""
        g, t0 = self.find(tid)
        left = clip_to(t0.exons, t0.start, bp)
        right = clip_to(t0.exons, bp, t0.end)
        if not left or not right:
            raise EditError("Choose a position inside the transcript.")
        gid = self._new_id(f"{g.id}_b")
        new = self._new_id(f"{gid}.1")

        def change(work: dict[str, Gene]) -> None:
            gene = work[g.id]
            t = next(x for x in gene.transcripts if x.id == tid)
            other = Transcript(new, t.strand, t.kind, exons=right, source=t.source,
                               cds=clip_to(t.cds, bp, t.end))
            t.exons = left
            t.cds = clip_to(t.cds, t.start, bp)
            if t.cds and other.cds:
                t.cds, other.cds, t.cds_phase = [], [], 0
            work[gid] = Gene(gid, gene.seqid, gene.kind, source=gene.source,
                             transcripts=[other])
            # a gene left with nothing in common with the cut stays as it is

        self._edit("Split transcript", [g.id], change)
        return new

    def merge_transcripts(self, tids: list[str]) -> None:
        """One transcript from several (a fragmented locus): the first keeps its ID and
        gets the exons of all. The CDS spans them, and is checked or predicted next."""
        if len(tids) < 2:
            raise EditError("Select two or more transcripts (Shift+click).")
        pairs = [self.find(t) for t in tids]
        if len({g.seqid for g, _t in pairs}) > 1:
            raise EditError("The transcripts are on different sequences.")
        if len({t.strand for _g, t in pairs}) > 1:
            raise EditError("The transcripts are on different strands. Switch one first.")
        keep = pairs[0][1].id
        gene_ids = list(dict.fromkeys(g.id for g, _t in pairs))

        def change(work: dict[str, Gene]) -> None:
            exons = [x for _g, t in pairs for x in t.exons]
            cds = [x for _g, t in pairs for x in t.cds]
            for g in work.values():
                g.transcripts = [t for t in g.transcripts if t.id == keep or t.id not in tids]
            t = next(x for x in work[pairs[0][0].id].transcripts if x.id == keep)
            t.exons = merge_intervals(exons)
            t.cds = clip_to(t.exons, min(s for s, _e in cds), max(e for _s, e in cds)) \
                if cds else []
            t.cds_phase = 0

        self._edit("Merge transcripts", gene_ids, change)

    def merge_genes(self, gene_ids: list[str]) -> None:
        """All transcripts of these genes become isoforms of the first."""
        gene_ids = list(dict.fromkeys(gene_ids))
        if len(gene_ids) < 2:
            raise EditError("Select transcripts of two or more genes (Shift+click).")
        if len({self.genes[g].seqid for g in gene_ids}) > 1:
            raise EditError("The genes are on different sequences.")

        def change(work: dict[str, Gene]) -> None:
            first = work[gene_ids[0]]
            for gid in gene_ids[1:]:
                first.transcripts += work[gid].transcripts
                work[gid].transcripts = []

        self._edit("Merge genes", gene_ids, change)

    def import_genes(self, text: str, *, prefix: str = "", label: str = "Paste genes") -> list[str]:
        """Add the genes of GFF3 / GTF text; IDs already in use get a number. Returns the
        new transcripts' IDs."""
        with tempfile.TemporaryDirectory() as tmp:
            name = "x.gtf" if _is_gtf(Path("x"), text.splitlines()) else "x.gff3"
            p = Path(tmp) / name
            p.write_text(text, encoding="utf-8")
            try:
                got = GeneDocument(p, journal=False)
            except gt.TrackError as exc:
                raise EditError("No gene models found in that text.") from exc
        new: dict[str, Gene] = {}
        tids: list[str] = []
        taken: set[str] = set()

        def fresh(base: str) -> str:
            ident, k = base, 2
            while ident in self.genes or ident in self.tx_gene or ident in taken:
                ident, k = f"{base}.{k}", k + 1
            taken.add(ident)
            return ident

        for g in got.genes.values():
            g.id = fresh(prefix + g.id)
            g.raw = None
            for t in g.transcripts:
                t.id = fresh(prefix + t.id)
                tids.append(t.id)
            new[g.id] = g
        self._edit(label, [], lambda work: work.update(new))
        return tids

    def region_text(self, seqid: str, start: int, end: int) -> str:
        """The genes overlapping [start, end) as GFF3, to share with someone."""
        out = ["##gff-version 3"]
        for g in self.genes_on(seqid):
            if g.start < end and g.end > start:
                out += g.raw if g.raw is not None else gene_lines(g)
        return "\n".join(out) + "\n"

    # saving ----------------------------------------------------------------

    def text(self) -> str:
        """The annotation as GFF3."""
        entries: list = []
        placed: set[str] = set()
        for s in self.slots:
            if isinstance(s, _Slot):
                if s.gene in self.genes:
                    entries.append(self.genes[s.gene])
                    placed.add(s.gene)
            else:
                entries.append(s)
        where: dict[str, list[tuple[int, int]]] = {}
        for i, e in enumerate(entries):
            if isinstance(e, Gene):
                where.setdefault(e.seqid, []).append((e.start, i))
        later: dict[int, list[Gene]] = {}
        for gid, g in self.genes.items():
            if gid in placed:
                continue
            spots = sorted(where.get(g.seqid, []))
            k = bisect_right(spots, (g.start, 1 << 62))
            at = spots[k][1] if k < len(spots) else (
                max(i for _s, i in spots) + 1 if spots else len(entries))
            later.setdefault(at, []).append(g)
        out: list[str] = []
        if not any(isinstance(s, str) and s.startswith("##gff-version") for s in self.slots):
            out.append("##gff-version 3")
        for i in range(len(entries) + 1):
            for g in sorted(later.get(i, []), key=lambda g: (g.start, g.end)):
                out += gene_lines(g)
            if i < len(entries):
                e = entries[i]
                if isinstance(e, Gene):
                    out += e.raw if e.raw is not None else gene_lines(e)
                else:
                    out.append(e)
        out += self.tail
        return "\n".join(out) + "\n"

    def save(self, path: Path | None = None) -> Path:
        """Write the GFF3 in one step: a stop half way leaves the old file whole."""
        target = Path(path) if path else self.path
        data = self.text().encode("utf-8")
        tmp = target.with_name(target.name + ".tmp")
        tmp.write_bytes(data)
        os.replace(tmp, target)
        if path is None or target == self.path:
            self.digest = hashlib.sha1(data).hexdigest()
            self.unsaved = 0
            self.stamp = _file_stamp(self.path)
            self._log({"kind": "saved", "sha1": self.digest, "time": _now()})
        return target

    # the journal -----------------------------------------------------------

    def _log(self, entry: dict) -> None:
        if self.journal is None:
            return
        try:
            first = [] if self.journal.exists() else \
                [{"kind": "saved", "sha1": self.digest, "time": _now()}]
            self.journal.append(first + [entry])
        except (OSError, sqlite3.Error) as exc:
            self.warnings.append(f"Could not write {self.journal.name}: {exc}")

    def _restore(self) -> None:
        """Back to where the journal stops: the undo history, and edits never saved."""
        try:
            self.journal.take_old_journal()
            if not self.journal.exists():
                return
            entries = self.journal.entries()
        except (OSError, sqlite3.Error):
            return
        if not entries:
            return
        marks = [i for i, e in enumerate(entries) if e.get("kind") == "saved"]
        if not marks or entries[marks[-1]].get("sha1") != self.digest:
            try:
                self.journal.set_aside()
            except (OSError, sqlite3.Error):
                return
            self.warnings.append(f"{self.path.name} was changed outside EditBrowser, so its "
                                 f"edit history was set aside (kept in {self.journal.name}).")
            return
        last = marks[-1]
        for i, e in enumerate(entries):
            kind = e.get("kind")
            if kind == "edit":
                edit = Edit(e.get("label", ""),
                            {k: _gene_from_json(v) for k, v in e["before"].items()},
                            {k: _gene_from_json(v) for k, v in e["after"].items()},
                            e.get("time", ""))
                self.done.append(edit)
                self.undone.clear()
                state = edit.after
            elif kind == "undo" and self.done:
                edit = self.done.pop()
                self.undone.append(edit)
                state = edit.before
            elif kind == "redo" and self.undone:
                edit = self.undone.pop()
                self.done.append(edit)
                state = edit.after
            else:
                continue
            if i > last:
                self._swap(state)
                self.unsaved += 1
        self.changed = set()

    def history(self) -> list[Edit]:
        """The edits in force, oldest first."""
        return list(self.done)


def _now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%S")


def _file_stamp(path: Path):
    try:
        st = os.stat(path)
    except OSError:
        return None
    return st.st_mtime_ns, st.st_size


# The working copies open now, by file: a second view of the same genome (a split
# side) edits the same document, so an edit or an undo on one side shows on every
# side, and the edit journal is written once. A document is shared only while its
# file is as it read or last wrote it (a file changed outside is read again).
_LIVE_DOCS: "weakref.WeakValueDictionary[str, GeneDocument]" = weakref.WeakValueDictionary()


def _doc_key(path: Path) -> str:
    try:
        return str(Path(path).resolve())
    except OSError:
        return str(Path(path).absolute())


def live_document(path: Path):
    """The open working copy of ``path`` if one is open and the file is unchanged."""
    doc = _LIVE_DOCS.get(_doc_key(path))
    if doc is None:
        return None
    stamp = getattr(doc, "stamp", None)
    if stamp is None or stamp != _file_stamp(doc.path):
        return None
    return doc


def _share_document(doc) -> None:
    doc.stamp = _file_stamp(doc.path)
    _LIVE_DOCS[_doc_key(doc.path)] = doc


class EditLog:
    """The edit history of a working copy: rows of table ``edit_log`` in
    ``<working copy>.gvcs`` (SQLite; qian 2026-11-30: the same file the team's
    save points use, so a curator alone and a team keep one history). The file is
    made at the first edit. An old ``<working copy>.journal`` is read in once."""

    TABLE = "edit_log"
    ASIDE = "edit_log_aside"

    def __init__(self, working: Path) -> None:
        self.working = Path(working)
        from genome_vcs.repository import history_path

        self.path = history_path(self.working)     # an old <working>.gvcs is renamed
        self.old = self.working.with_name(self.working.name + OLD_JOURNAL_SUFFIX)
        self.name = self.path.name

    def _db(self):
        con = sqlite3.connect(str(self.path), timeout=30, isolation_level=None)
        con.execute("PRAGMA journal_mode=DELETE")     # as genome_vcs (network drives)
        con.execute(f"CREATE TABLE IF NOT EXISTS {self.TABLE}("
                    "seq INTEGER PRIMARY KEY AUTOINCREMENT, entry TEXT NOT NULL)")
        con.execute(f"CREATE TABLE IF NOT EXISTS {self.ASIDE}("
                    "seq INTEGER PRIMARY KEY AUTOINCREMENT, aside TEXT NOT NULL, "
                    "entry TEXT NOT NULL)")
        return con

    def exists(self) -> bool:
        """Any edit recorded."""
        if not self.path.is_file():
            return False
        con = sqlite3.connect(str(self.path), timeout=30)
        try:
            got = con.execute("SELECT name FROM sqlite_master WHERE type='table' AND "
                              "name=?", (self.TABLE,)).fetchone()
            return bool(got) and bool(con.execute(
                f"SELECT 1 FROM {self.TABLE} LIMIT 1").fetchone())
        finally:
            con.close()

    def append(self, entries: list[dict]) -> None:
        con = self._db()
        try:
            con.execute("BEGIN IMMEDIATE")
            con.executemany(f"INSERT INTO {self.TABLE}(entry) VALUES (?)",
                            [(json.dumps(e),) for e in entries])
            con.execute("COMMIT")
        finally:
            con.close()

    def entries(self) -> list[dict]:
        con = self._db()
        try:
            rows = con.execute(f"SELECT entry FROM {self.TABLE} ORDER BY seq").fetchall()
        finally:
            con.close()
        out = []
        for (text,) in rows:
            try:
                out.append(json.loads(text))
            except ValueError:
                pass
        return out

    def set_aside(self) -> None:
        """The file was changed elsewhere: the history no longer fits it; kept in the
        aside table, the history starts again."""
        con = self._db()
        try:
            con.execute("BEGIN IMMEDIATE")
            con.execute(f"INSERT INTO {self.ASIDE}(aside, entry) SELECT ?, entry FROM "
                        f"{self.TABLE} ORDER BY seq", (_now(),))
            con.execute(f"DELETE FROM {self.TABLE}")
            con.execute("COMMIT")
        finally:
            con.close()

    def take_old_journal(self) -> bool:
        """An old <file>.journal (one JSON line per edit) read in, then removed."""
        if not self.old.is_file() or self.exists():
            return False
        rows = []
        for ln in self.old.read_text(encoding="utf-8").splitlines():
            try:
                rows.append(json.loads(ln))
            except ValueError:
                pass                   # the last line of a run that stopped mid-write
        if rows:
            self.append(rows)
        try:
            self.old.unlink()
        except OSError:
            pass
        return True

    def text(self) -> str:
        """The history as JSON lines (to read or send)."""
        return "".join(json.dumps(e) + "\n" for e in self.entries())


def clean_id(text: str) -> str:
    return re.sub(r"[\s;=,&%]+", "_", str(text).strip())


def _reparent(line: str, old: str, new: str) -> str:
    cols = line.split("\t")
    if len(cols) >= 9:
        cols[8] = re.sub(rf"(Parent=(?:[^;]*,)?){re.escape(old)}(?=[,;]|$)",
                         lambda m: m.group(1) + new, cols[8])
    return "\t".join(cols)


def _recut(t: Transcript) -> None:
    """After the exons changed: the CDS keeps its two ends and follows the exons."""
    if t.cds:
        t.cds = clip_to(t.exons, t.cds[0][0], t.cds[-1][1])
        if not t.cds:
            t.cds_phase = 0


def _after_exons(t: Transcript, fetch=None) -> None:
    """After exons/introns changed: redo longest-ORF CDS when the reference is
    available; otherwise only clip the old CDS to the new exons."""
    if fetch is None:
        _recut(t)
        return
    best = best_orf(t.exons, t.strand, fetch)
    if best is None:
        t.cds, t.cds_phase = [], 0
        return
    strand, cds = best
    t.strand, t.cds, t.cds_phase = strand, cds, 0
    t.kind = "mRNA"


def longest_orf(seq: str) -> tuple[int, int] | None:
    """[a, b) of the longest ATG…stop in ``seq``, the stop included. An ORF running off
    the end (no stop) counts, cut to whole codons; a stopped one wins a tie."""
    seq = seq.upper()
    best: tuple[int, bool, int, int] | None = None
    for frame in range(3):
        start = None
        for i in range(frame, len(seq) - 2, 3):
            codon = seq[i:i + 3]
            if start is None and codon == "ATG":
                start = i
            elif start is not None and codon in STOPS:
                cand = (i + 3 - start, True, -start, i + 3)
                if best is None or cand > best:
                    best = cand
                start = None
        if start is not None:
            end = start + (len(seq) - start) // 3 * 3
            cand = (end - start, False, -start, end)
            if best is None or cand > best:
                best = cand
    return None if best is None else (-best[2], best[3])


ORF_MIN_AA = 50         # an ORF shown needs this many codons (stop not counted)
ORF_MAX = 10            # ORFs shown at most, longest first


def find_orfs(seq: str, min_aa: int = ORF_MIN_AA) -> list[tuple[int, int, bool]]:
    """The ORFs of ``seq`` read 5' to 3': (a, b, complete) for ATG … stop, the stop
    included, longest first. Per stop codon only the longest (from its first ATG),
    as orfipy reports them; one that runs off the 3' end without a stop counts,
    cut to whole codons (complete False). orfipy is used when it is installed (the
    package RepeatViewer uses), else the same search in Python."""
    seq = seq.upper()
    min_nt = max(3, int(min_aa) * 3)
    out: list[tuple[int, int, bool]] = []
    try:
        import orfipy_core

        for a, b, _strand, desc in orfipy_core.orfs(
                seq, minlen=min_nt, maxlen=10 ** 9, strand="f", starts=["ATG"],
                stops=sorted(STOPS), include_stop=True, partial3=True):
            done = "ORF_type=complete" in desc
            b = b if done else a + (b - a) // 3 * 3
            if (b - a) - (3 if done else 0) >= min_nt:
                out.append((int(a), int(b), done))
    except Exception:       # not installed, or another version: the same search here
        out = []
        for frame in range(3):
            start = None
            for i in range(frame, len(seq) - 2, 3):
                codon = seq[i:i + 3]
                if start is None and codon == "ATG":
                    start = i
                elif start is not None and codon in STOPS:
                    if i - start >= min_nt:
                        out.append((start, i + 3, True))
                    start = None
            if start is not None:
                end = start + (len(seq) - start) // 3 * 3
                if end - start >= min_nt:
                    out.append((start, end, False))
    out.sort(key=lambda o: (-(o[1] - o[0]), not o[2], o[0]))
    return out


def transcript_orfs(t, fetch, min_aa: int = ORF_MIN_AA, limit: int = ORF_MAX) -> list:
    """The ORFs of a transcript's spliced sequence on its strand (both strands when
    it has none), longest first: (strand, CDS parts on the genome, codons, complete,
    frame 1-3 counted from the transcript's 5' end)."""
    found = []
    for s in ([t.strand] if t.strand in ("+", "-") else ["+", "-"]):
        probe = Transcript("", s, exons=list(t.exons))
        for a, b, done in find_orfs(probe.sequence(fetch), min_aa):
            aa = (b - a) // 3 - (1 if done else 0)
            found.append((s, spliced_to_genome(probe, a, b), aa, done, a % 3 + 1))
    found.sort(key=lambda o: -o[2])
    return found[:limit]


def best_orf(exons, strand: str, fetch, min_len: int = 0):
    """(strand, CDS parts) of the longest ORF of these exons, trying both strands when
    ``strand`` is not + or -; None when there is none (or none of ``min_len`` bp)."""
    best = None
    for s in ([strand] if strand in ("+", "-") else ["+", "-"]):
        probe = Transcript("", s, exons=list(exons))
        orf = longest_orf(probe.sequence(fetch))
        if orf is not None and orf[1] - orf[0] >= min_len and (
                best is None or orf[1] - orf[0] > best[1][1] - best[1][0]):
            best = (s, orf, probe)
    if best is None:
        return None
    s, (a, b), probe = best
    return s, spliced_to_genome(probe, a, b)


def _donor_score(seq: str, i: int) -> float:
    """How much the bases at an exon/intron border (intron from ``i``) look like the
    consensus MAG|GTRAGT."""
    score = 0.0
    for k, ok in ((2, "AG"), (3, "A"), (4, "G"), (5, "T")):
        score += 1.0 if seq[i + k:i + k + 1] and seq[i + k] in ok else 0.0
    for k, ok in ((-3, "AC"), (-2, "A"), (-1, "G")):
        if i + k >= 0:
            score += 0.5 if seq[i + k] in ok else 0.0
    return score


def _acceptor_score(seq: str, j: int) -> float:
    """How much the end of an intron at ``j`` looks like a pyrimidine tract then YAG."""
    score = 1.0 if j >= 3 and seq[j - 3] in "CT" else 0.0
    tract = seq[max(0, j - 20):max(0, j - 3)]
    if tract:
        score += 3.0 * sum(1 for c in tract if c in "CT") / len(tract)
    return score


def best_intron(seq: str, start: int, strand: str, bp: int, lo: int, hi: int,
                min_intron: int = MIN_INTRON, keep_frame: bool = False,
                left: tuple[int, int] | None = None, right: tuple[int, int] | None = None):
    """The most likely intron in an exon (``seq`` its bases on the genome from
    ``start``) around ``bp``: a GT at one side of ``bp`` and an AG at the other, both in
    [lo, hi), leaving exon on both sides, scored by how well the splice sites match the
    consensus, a length that keeps the reading frame (``keep_frame``) and nearness to
    ``bp``. Read along the transcript (reverse complement on the minus strand).
    Returns [start, end) on the genome, or None."""
    n = len(seq)
    rev = strand == "-"
    s = reverse_complement(seq) if rev else seq
    to_t = (lambda g: n - 1 - (g - start)) if rev else (lambda g: g - start)
    k = to_t(bp)
    a, b = sorted((to_t(lo), to_t(hi - 1)))
    donors = [i for i in range(max(1, a), min(k, n - 2) + 1) if s[i:i + 2] == "GT"]
    acceptors = [j for j in range(max(k + 1, 2), min(n - 1, b + 1) + 1)
                 if s[j - 2:j] == "AG"]
    best = None

    def genome(i: int, j: int) -> tuple[int, int]:
        return (start + n - j, start + n - i) if rev else (start + i, start + j)

    for i in donors:
        d = _donor_score(s, i)
        for j in acceptors:
            length = j - i
            if length < min_intron:
                continue
            if left is not None or right is not None:
                gs, ge = genome(i, j)        # its genomic ends near the marked ends only
                if left is not None and not left[0] <= gs <= left[1]:
                    continue
                if right is not None and not right[0] <= ge <= right[1]:
                    continue
            score = d + _acceptor_score(s, j)
            if keep_frame and length % 3 == 0:
                score += 1.0
            score -= 0.002 * (abs(k - i) + abs(j - k))
            if best is None or score > best[0]:
                best = (score, i, j)
    if best is None:
        return None
    _sc, i, j = best
    if rev:
        return start + n - j, start + n - i
    return start + i, start + j


def spliced_to_genome(t: Transcript, a: int, b: int) -> list[tuple[int, int]]:
    """[a, b) of the spliced transcript (5'→3') as sorted parts on the genome."""
    out: list[tuple[int, int]] = []
    done = 0
    for s, e in t.parts():
        n = e - s
        lo, hi = max(a, done), min(b, done + n)
        if lo < hi:
            if t.strand == "-":
                out.append((e - (hi - done), e - (lo - done)))
            else:
                out.append((s + lo - done, s + hi - done))
        done += n
    return sorted(out)


# --------------------------------------------------------------------------
# Checks
# --------------------------------------------------------------------------


MINOR_SITES = frozenset({("GC", "AG"), ("AT", "AC")})   # U2 GC–AG and U12 AT–AC:
                                                         # rare but real splice sites


def is_minor_site(donor: str, acceptor: str) -> bool:
    """GC–AG or AT–AC: a known minor splice site, a milder warning than any other
    non-canonical pair."""
    return (donor.upper(), acceptor.upper()) in MINOR_SITES


@dataclass
class SpliceSite:
    start: int                # the intron [start, end)
    end: int
    donor: str
    acceptor: str
    canonical: bool


@dataclass
class Issue:
    text: str
    pos: int | None = None    # where to look, when it is one place


def splice_sites(t: Transcript, fetch, *, allowed=None) -> list[SpliceSite]:
    """The two bases at each end of the introns, read along the transcript. Without a
    strand either direction is fine. ``allowed`` is the set of (donor, acceptor) pairs
    treated as right (default: GT–AG only)."""
    want = frozenset(allowed) if allowed is not None else frozenset(CANONICAL_SITES)
    out = []
    for s, e in t.introns():
        left, right = fetch(s, s + 2).upper(), fetch(e - 2, e).upper()
        rc = (reverse_complement(right), reverse_complement(left))
        if t.strand == "-":
            donor, acceptor = rc
            ok = (donor, acceptor) in want
        else:
            donor, acceptor = left, right
            ok = (donor, acceptor) in want
            if t.strand == ".":
                ok = ok or rc in want
        out.append(SpliceSite(s, e, donor, acceptor, ok))
    return out


INTRON_MINOR_SHARE = 0.2     # an intron is supported when its reads are at least
                             # this share of the strongest junction overlapping it


def intron_rival(support: dict, s: int, e: int) -> tuple[tuple[int, int] | None, int]:
    """The strongest read junction other than [s, e) that overlaps it, and its reads
    ((None, 0) when there is none)."""
    best, most = None, 0
    for (a, b), n in support.items():
        if a < e and b > s and (a, b) != (s, e) and n > most:
            best, most = (a, b), n
    return best, most


def intron_supported(support: dict | None, s: int, e: int) -> int:
    """Reads that support the intron [s, e): those splicing exactly there, but 0 when
    most reads over it splice elsewhere (a junction overlapping it has more than
    1 / INTRON_MINOR_SHARE times as many), as when the reads' intron starts a few
    bases away and a handful of reads splice at the model's own ends."""
    if not support:
        return 0
    n = support.get((s, e), 0)
    if not n:
        return 0
    _k, most = intron_rival(support, s, e)
    return n if n >= INTRON_MINOR_SHARE * most else 0


# ---------------------------------------------------------------- TE overlap

TE_OVERLAP_SHARE = 0.30       # ✕ when TEs cover this share of the CDS (exons if none)
TE_OVERLAP_PREFIX = "Overlaps TE"
# not transposons: simple repeats, low complexity, satellites (and rRNA, tRNA… which
# have no TE category) are left out
_NOT_TE = ("simple_repeat",)


def _te_name(family: str) -> str:
    """'LTR · Copia' for a RepeatMasker class/family: its TE category, then the first
    part of the family that says more ('LTR/Copia' → Copia, 'Ty3_gypsy/OTA/Athila' →
    Ty3_gypsy); the category alone when nothing more is known."""
    from editbrowser.backends.te_classes import te_category

    cat = te_category(family) or "Other"
    skip = {"class_i", "class_ii", "subclass_1", "subclass_2", "repeat", cat.lower()}
    name = next((x for x in str(family).split("/") if x and x.lower() not in skip), "")
    return f"{cat}/{name}" if name else cat


_TE_KEEP: dict[str, bool] = {}       # class/family -> counted as a TE (asked once)


def _is_te(family: str) -> bool:
    got = _TE_KEEP.get(family)
    if got is None:
        from editbrowser.backends.te_classes import te_category

        cat = te_category(family)
        got = _TE_KEEP[family] = cat is not None and cat not in _NOT_TE
    return got


def te_hits(tracks, seqid: str | None, start: int, end: int) -> list[tuple]:
    """TE hits ``(start, end, class/family)`` over [start, end) on ``seqid`` in the
    loaded RepeatMasker tracks (indexed when the track loads, so this is a window
    query). Simple repeats, low complexity and non-TE repeats are left out. Feature
    tracks marked as transposable elements count too (their class from the GFF).
    Returns None when no TE track is loaded (the check is off then)."""
    from editbrowser.backends.te_classes import is_te_track, te_kinds

    rm = [x for x in (tracks or ()) if is_te_track(x)]
    if not rm or seqid is None:
        return None
    out = []
    for x in rm:
        chroms = getattr(x, "_chroms", None) or {}
        if getattr(x, "web", None) is not None and hasattr(chroms, "loaded"):
            # an online track: only sequences already read (a check never starts
            # the download of a whole sequence; qian 2026-12-15)
            read = getattr(chroms, "_got", None)
            read = chroms.loaded() if read is None else read
            idx = read.get(seqid)
            if idx is None:
                names = x.__dict__.setdefault("_te_names", {})
                if seqid not in names:
                    names[seqid] = gt.match_chrom(list(chroms), seqid)
                idx = read.get(names[seqid]) if names[seqid] else None
            if idx is None:
                continue
        else:
            idx = chroms.get(seqid)
        if idx is None:            # "chr1" in the GFF, "1" in the .out (asked once)
            names = x.__dict__.setdefault("_te_names", {})
            if seqid not in names:
                names[seqid] = gt.match_chrom(chroms, seqid)
            idx = chroms.get(names[seqid]) if names[seqid] else None
        if idx is None:
            continue
        kinds = te_kinds(idx) if getattr(x, "format", "") != "repeatmasker" else None
        for i in idx.query(start, end):
            it = idx.items[i]
            kind = it.kind if kinds is None else kinds[i]
            if not _is_te(kind):
                continue
            out.append((it.start, it.end, kind))
    return out


def te_overlap(t: Transcript, hits, share: float = TE_OVERLAP_SHARE) -> Issue | None:
    """✕ when TE hits cover at least ``share`` of the transcript's CDS (its exons when
    it has no CDS): "Overlaps TE: 45% of CDS (LTR · Ty3_gypsy)", naming the TE type
    that covers most of it. None when below the share, or ``share`` is 0 (off)."""
    if not hits or share <= 0:
        return None
    what = "CDS" if t.cds else "exons"
    parts = merge_intervals(t.cds or t.exons)
    total = sum(e - s for s, e in parts)
    if total <= 0:
        return None
    covered = merge_intervals((max(a, s), min(b, e)) for a, b, _f in hits
                              for s, e in parts if a < e and b > s)
    n = sum(e - s for s, e in covered)
    if n < share * total:
        return None
    by_type: dict[str, int] = {}
    for a, b, fam in hits:
        k = sum(max(0, min(b, e) - max(a, s)) for s, e in parts)
        if k:
            name = _te_name(fam)
            by_type[name] = by_type.get(name, 0) + k
    main = max(by_type.items(), key=lambda kv: kv[1])[0] if by_type else "TE"
    return Issue(f"{TE_OVERLAP_PREFIX}: {round(100 * n / total)}% of {what} ({main})",
                 covered[0][0] if covered else None)


def check_transcript(t: Transcript, fetch, support: dict | None = None, *,
                     allowed=None, te=None,
                     te_share: float = TE_OVERLAP_SHARE, prot=None,
                     domains=None) -> list[Issue]:
    """What looks wrong with a gene model. ``fetch`` may be None: no sequence checks.
    ``support`` is ``{(intron start, end): read count}`` when RNA is loaded, or None
    when no alignment track is present (then missing read support is not an issue).
    ``allowed`` is passed to ``splice_sites`` (default: GT–AG only). ``te``: TE hits
    over the transcript (``te_hits``; None when no RepeatMasker track is loaded),
    flagged when they cover ``te_share`` of its CDS (see ``te_overlap``). ``prot``:
    proteins aligned over it (``protein_evidence.protein_hits``; None when no protein
    track is loaded), compared with its CDS (``protein_evidence.check``).
    ``domains``: transcript ID -> note from the open BUSCO tracks
    (``protein_domains.notes``), checked by ``busco.check``."""
    out: list[Issue] = []
    if prot and t.cds:
        from editbrowser.backends import protein_evidence

        out.extend(protein_evidence.check(t, prot))
    if domains and fetch is not None and t.cds and t.id in domains:
        from editbrowser.backends import protein_domains

        out.extend(protein_domains.check(t, fetch, domains))
    if te:
        got = te_overlap(t, te, te_share)
        if got is not None:
            out.append(got)
    want = frozenset(allowed) if allowed is not None else frozenset(CANONICAL_SITES)
    label = format_splice_pairs(want) or "GT…AG"
    if t.cds and (t.cds[0][0] < t.start or t.cds[-1][1] > t.end
                  or sum(e - s for s, e in t.cds)
                  != sum(e - s for s, e in clip_to(t.exons, t.cds[0][0], t.cds[-1][1]))):
        out.append(Issue("CDS does not follow the exons", t.cds[0][0]))
    if fetch is not None:
        for site in splice_sites(t, fetch, allowed=want):
            if not site.canonical:
                out.append(Issue(f"Intron {site.start + 1:,}–{site.end:,} is "
                                 f"{site.donor}…{site.acceptor}, not {label}", site.start))
    if support is not None:
        for s, e in t.introns():
            if intron_supported(support, s, e):
                continue
            n = support.get((s, e), 0)
            rival, most = intron_rival(support, s, e) if n else (None, 0)
            if rival is not None:
                a, b = rival
                out.append(Issue(f"Intron {s + 1:,}–{e:,} has weak read support: "
                                 f"{n:,} reads, while {most:,} splice {a + 1:,}–{b:,}", s))
            else:
                out.append(Issue(f"Intron {s + 1:,}–{e:,} has no read support", s))
    if fetch is None:
        return out
    if not t.cds:
        if t.kind.lower() == "mrna":
            out.append(Issue("mRNA without a CDS"))
        return out
    seq = t.sequence(fetch, "cds")
    n = len(seq) - t.cds_phase
    if n % 3:
        out.append(Issue(f"CDS is {n:,} bp, not a whole number of codons"))
    coding = seq[t.cds_phase:]
    five = t.parts("cds")[0]
    three = t.parts("cds")[-1]
    if t.cds_phase == 0 and coding[:3].upper() != "ATG":
        out.append(Issue(f"Starts with {coding[:3].upper()}, not ATG",
                         five[1] - 1 if t.strand == "-" else five[0]))
    whole = len(coding) // 3 * 3
    last = coding[whole - 3:whole].upper() if whole >= 3 else ""
    if last not in STOPS:
        out.append(Issue(f"Ends with {last or 'nothing'}, not a stop codon",
                         three[0] if t.strand == "-" else three[1] - 1))
    for i in range(0, whole - 3, 3):
        if coding[i:i + 3].upper() in STOPS:
            genome = spliced_to_genome(_cds_only(t), i + t.cds_phase, i + t.cds_phase + 3)
            out.append(Issue(f"Stop codon inside the CDS (codon {i // 3 + 1:,})",
                             genome[0][0] if genome else None))
            break
    return out


# The curator's word on the checks (the ✕ Problem button; qian 2026-11-23), kept on
# the transcript in the GFF3:
#   curation_flag=problem; curation_reason=<why>   marked a problem by hand
#   curation_flag=ok; curation_accepted=<keys>     the checks' warnings shown then are
#                                                  not a problem (a new one still is)
# "unsure" (and curation_evidence=weak), written for a day, read as "problem".
FLAG_KEY, FLAG_REASON, FLAG_ACCEPTED = "curation_flag", "curation_reason", "curation_accepted"
MARKED_PROBLEM = "Marked as a problem"


def curator_flag(t: Transcript) -> str:
    """"problem", "ok" or ""."""
    v = unescape(t.attrs.get(FLAG_KEY, "")).strip().lower()
    if v in ("problem", "unsure") or \
            unescape(t.attrs.get("curation_evidence", "")).lower() == "weak":
        return "problem"
    return "ok" if v == "ok" else ""


def issue_key(issue: Issue) -> str:
    """A warning, the same whichever reads counted it: its kind and its place
    ("reads:12344"), or its text with the numbers left out when it has no place."""
    import re

    text = issue.text
    kind = "reads" if "read support" in text else "protein" if "protein" in \
        text.lower() else "splice" if text.startswith("Intron") else "cds"
    if issue.pos is not None:
        return f"{kind}:{issue.pos}"
    return f"{kind}:" + re.sub(r"[\d,]+", "#", text).replace(" ", "_")


def with_curator_flag(t: Transcript, issues: list[Issue]) -> list[Issue]:
    """The checks' warnings after the curator's word: a problem marked by hand comes
    first ("Marked as a problem: why"); warnings the curator took as no problem are
    left out (not one that came later)."""
    flag = curator_flag(t)
    if flag == "problem":
        why = unescape(t.attrs.get(FLAG_REASON, "")).strip()
        return [Issue(MARKED_PROBLEM + (f": {why}" if why else ""),
                      t.start if t.exons else None), *issues]
    if flag == "ok":
        took = set(unescape(t.attrs.get(FLAG_ACCEPTED, "")).split())
        return [i for i in issues if issue_key(i) not in took]
    return list(issues)


@dataclass
class Suggestion:
    """A fix the reads point to: ``kind`` "move" (intron ``k`` to [start, end)) or
    "isoform" (a new transcript splicing out [start, end))."""
    kind: str
    text: str
    start: int
    end: int
    k: int = -1
    reads: int = 0
    share: float = 0.0        # "move": its reads / all reads splicing across the intron


@dataclass
class Evidence:
    """How well a transcript agrees with what is loaded."""
    introns: int
    supported: int            # introns that reads span exactly (None counts: no reads)
    edges: int
    matched: int              # exon edges shared with evidence features or read introns
    reads: bool               # whether read introns were available at all
    suggestions: list[Suggestion]

    def text(self) -> str:
        parts = []
        if self.introns and self.reads:
            parts.append(f"{self.supported}/{self.introns} introns seen in reads")
        if self.edges:
            parts.append(f"{self.matched}/{self.edges} edges match evidence")
        return "; ".join(parts) or "No evidence loaded here"


def _pct(n: int, total: int) -> str:
    """n of total as a whole percent ("92%")."""
    return f"{round(100 * n / total) if total else 0}%"


MIN_SUGGEST_READS = 3          # a read intron needs this many reads to be suggested


def review(t: Transcript, others: list[Transcript], junctions: dict | None,
           edges: set) -> Evidence:
    """Compare a transcript with the evidence: read introns (``junctions``: (start, end)
    -> reads) and the exon edges of other tracks. Introns no read shows get the best
    supported read intron overlapping them as a suggested move; well supported read
    introns inside the transcript that no isoform of the gene uses suggest an isoform."""
    introns = t.introns()
    reads = junctions is not None
    junctions = junctions or {}
    sugg: list[Suggestion] = []
    supported = 0
    for k, (s, e) in enumerate(introns):
        if intron_supported(junctions, s, e):
            supported += 1
            continue
        left, right = t.exons[k], t.exons[k + 1]
        across = [(n, a, b) for (a, b), n in junctions.items()
                  if a < e and b > s and left[0] < a and b < right[1]]
        near = [x for x in across if x[0] >= MIN_SUGGEST_READS]
        if near:
            n, a, b = max(near)
            # its share of every read splicing across this intron (the model's own too)
            total = sum(x[0] for x in across) or n
            # numbered 5' to 3' like the warnings above it ("Intron 2: …")
            no = len(introns) - k if t.strand == "-" else k + 1
            sugg.append(Suggestion("move", f"Improve intron {no}: reads splice "
                                   f"{a + 1:,}–{b:,} "
                                   f"({n:,} reads, {_pct(n, total)})", a, b, k, n,
                                   n / total))
    used = {i for x in [t, *others] for i in x.introns()}
    used |= {(x.start, x.end) for x in sugg}          # already offered as a move
    for (a, b), n in sorted(junctions.items(), key=lambda kv: -kv[1]):
        if (a, b) in used or n < MIN_SUGGEST_READS or not (t.start < a and b < t.end):
            continue
        if any(s < a <= e for s, e in t.exons) and any(s <= b < e for s, e in t.exons):
            sugg.append(Suggestion("isoform", f"Isoform: reads splice {a + 1:,}–{b:,} "
                                   f"({n:,} reads)", a, b, -1, n))
    all_edges = [x for s, e in t.exons for x in (s, e)]
    return Evidence(len(introns), supported, len(all_edges),
                    sum(1 for x in all_edges if x in edges), reads, sugg)


@dataclass
class IsoformCandidate:
    """An alternative isoform the reads point to: one splicing event applied to an
    existing transcript (``based_on``)."""
    kind: str                 # exon skipping, alternative 5'/3' site, intron retention…
    text: str
    exons: list[tuple[int, int]]
    reads: int                # reads behind the event (its junction, or the depth)
    based_on: str
    strand: str
    junction: tuple[int, int] | None = None
    cds: list[tuple[int, int]] = field(default_factory=list)   # its longest ORF, if known
    share: float = 0.0        # its reads among all spliced at its donor / acceptor (PSI-like)


ISOFORM_MIN_READS = 3        # a junction needs this many reads to make an isoform
ISOFORM_MIN_FRACTION = 0.05  # … and this share of the gene's best junction
RETENTION_FRACTION = 0.3     # an intron covered at this share of its junction's reads


def _place_junction(exons: list[tuple[int, int]], a: int, b: int):
    """The exons with the intron [a, b) put in: the exon or intron each end falls in is
    cut or stretched to it. None when an end falls outside the transcript."""
    if not exons or a <= exons[0][0] or b >= exons[-1][1] or b - a < MIN_INTRON:
        return None
    left = [(s, min(e, a)) for s, e in exons if s < a]
    right = [(max(s, b), e) for s, e in exons if e > b]
    if not left or not right:
        return None
    if left[-1][1] < a:                   # a falls in an intron: that exon reaches a
        left[-1] = (left[-1][0], a)
    if right[0][0] > b:
        right[0] = (b, right[0][1])
    return left + right


def predict_isoforms(gene: Gene, junctions: dict, depth=None, *,
                     base: Transcript | None = None,
                     min_reads: int = ISOFORM_MIN_READS,
                     min_fraction: float = ISOFORM_MIN_FRACTION) -> list[IsoformCandidate]:
    """Alternative isoforms of a gene from the reads: for each transcript and each well
    supported read junction it does not use, the transcript with that junction spliced
    in (exon skipping, an alternative 5' or 3' site, both, or a new intron inside an
    exon); with ``depth(a, b)`` (mean read depth), introns the reads also run through
    give an intron-retention isoform. Isoforms the gene has already, or found twice,
    are left out; the best supported come first."""
    if not gene.transcripts:
        return []
    lo, hi = gene.start, gene.end
    inside = {k: n for k, n in (junctions or {}).items() if lo < k[0] and k[1] < hi}
    top = max(inside.values(), default=0)
    floor = max(min_reads, top * min_fraction)
    have = {tuple(t.exons) for t in gene.transcripts}
    found: dict[tuple, IsoformCandidate] = {}
    events: set = set()     # each event once, on the first transcript it fits

    def offer(c: IsoformCandidate, event=None) -> None:
        key = tuple(merge_intervals(c.exons))
        # the same event (a junction, or the intron kept) is offered once
        event = event or (c.kind, c.junction)
        if key in have or event in events:
            return
        events.add(event)
        if key not in found or found[key].reads < c.reads:
            found[key] = c

    # ``base``: every isoform is that transcript with one change (else each transcript)
    for t in ([base] if base is not None else gene.transcripts):
        introns = t.introns()
        starts = {s for s, _e in introns}
        ends = {e for _s, e in introns}
        rev = t.strand == "-"
        for (a, b), n in inside.items():
            if n < floor or (a, b) in introns:
                continue
            exons = _place_junction(t.exons, a, b)
            if exons is None:
                continue
            skipped = [k for k, (s, e) in enumerate(t.exons) if a <= s and e <= b]
            same_a, same_b = a in starts, b in ends
            if skipped and same_a and same_b:
                nums = [(len(t.exons) - k if rev else k + 1) for k in skipped]
                kind = "exon skipping"
                what = f"skips exon{'s' if len(nums) > 1 else ''} " + \
                       ", ".join(str(x) for x in sorted(nums))
            elif not any(s < b and a < e for s, e in introns):
                kind, what = "intron in an exon", "splices out part of an exon"
            elif same_a or same_b:
                donor_moved = (not same_a) != rev       # + strand: the left end is 5'
                kind = "alternative 5' site" if donor_moved else "alternative 3' site"
                # which exon changes, and by how much (in the transcript's numbering)
                if same_a:
                    k = next(i for i, (s0, _e0) in enumerate(introns) if s0 == a) + 1
                    d = b - introns[k - 1][1]              # its start moves: + is shorter
                    change = "shorter" if d > 0 else "longer"
                else:
                    k = next(i for i, (_s0, e0) in enumerate(introns) if e0 == b)
                    d = introns[k][0] - a                   # its end moves: + is shorter
                    change = "shorter" if d > 0 else "longer"
                num = len(t.exons) - k if rev else k + 1
                what = f"exon {num} {abs(d):,} bp {change}"
            else:
                kind, what = "alternative 5' and 3' sites", "both ends move"
            rivals = sum(m for (x, y), m in (junctions or {}).items() if x == a or y == b)
            offer(IsoformCandidate(kind, f"{kind}: {what}", exons, n, t.id, t.strand,
                                   (a, b), share=n / max(1, rivals)))
        if depth is not None:
            for k, (s, e) in enumerate(introns):
                if e - s > 5000:
                    continue
                d = depth(s, e)
                n = (junctions or {}).get((s, e), 0)
                if d >= max(min_reads, RETENTION_FRACTION * n):
                    exons = t.exons[:k] + [(t.exons[k][0], t.exons[k + 1][1])] + \
                        t.exons[k + 2:]
                    num = len(introns) - k if rev else k + 1
                    offer(IsoformCandidate(
                        "intron retention", f"intron retention: deletes intron {num}",
                        exons, int(round(d)), t.id, t.strand, share=d / max(1e-9, d + n)),
                          ("retention", s, e))
    # the relatively strongest first (a share of what is spliced there), then the reads
    return sorted(found.values(), key=lambda c: (-round(c.share, 3), -c.reads, c.text))


ASSEMBLY_MAX = 10            # read-based isoforms offered for a gene, the best first
ASSEMBLY_COVERED = 0.1       # a stretch is expressed at this share of the best junction
# Absolute floor so a stretch next to a strong junction is not dropped just because
# another exon in the gene is much deeper (proportion alone is misleading).
ASSEMBLY_JUNCTION_FLANK = 10


def _against_annotation(gene: Gene, exons, introns) -> tuple[str, str]:
    """How a read-based isoform differs from the gene's closest transcript (the one
    sharing most introns), exons and introns numbered 5' to 3' in that transcript."""
    if not gene.transcripts:
        return f"{len(exons)} exons", ""
    mine = set(introns)
    t = max(gene.transcripts, key=lambda x: (len(mine & set(x.introns())), -abs(
        len(x.exons) - len(exons))))
    rev = t.strand == "-"
    n_ex, its = len(t.exons), t.introns()

    def num(k: int, n: int) -> int:
        return n - k if rev else k + 1

    def nums(word: str, xs) -> str:
        xs = sorted(set(xs))
        return f"{word}{'s' if len(xs) > 1 else ''} " + ", ".join(map(str, xs))

    parts = []
    kept = [num(k, len(its)) for k, (s, e) in enumerate(its)
            if any(a <= s and e <= b for a, b in exons)]
    known = {i for x in gene.transcripts for i in x.introns()}
    new = [k for k in introns if k not in known]
    done: set = set()
    t_ex = sorted(t.exons)

    def in_intron(a: int, b: int):
        """The number of t's intron that holds [a, b) whole, or None."""
        for k, (s, e) in enumerate(its):
            if s <= a and b <= e:
                return num(k, len(its))
        return None

    # a new exon: one that lies inside an intron of the transcript
    new_exon = []
    for k in range(1, len(exons) - 1):
        a, b = exons[k]
        n = in_intron(a, b)
        if n is not None and (introns[k - 1] in new or introns[k] in new):
            new_exon.append(n)
            done.update((introns[k - 1], introns[k]))
    # another first / last exon: the end exon lies outside the transcript's exons
    ends = []
    if len(exons) > 1 and introns[0] in new and \
            not any(a < exons[0][1] and exons[0][0] < b for a, b in t_ex):
        ends.append("other last exon" if rev else "other first exon")
        done.add(introns[0])
    if len(exons) > 1 and introns[-1] in new and \
            not any(a < exons[-1][1] and exons[-1][0] < b for a, b in t_ex):
        ends.append("other first exon" if rev else "other last exon")
        done.add(introns[-1])
    # exons spliced out (not those an other first / last exon stands in for)
    skipped = [num(k, n_ex) for k, (s, e) in enumerate(t.exons)
               if any(a <= s and e <= b for a, b in introns if (a, b) not in done)]
    # one end of a known intron kept, the other elsewhere: another splice site
    alt5, alt3, in_exon, other = [], [], [], []
    for s, e in new:
        if (s, e) in done:
            continue
        k_s = [k for k, (x, _y) in enumerate(its) if x == s]
        k_e = [k for k, (_x, y) in enumerate(its) if y == e]
        if k_s and k_e:
            continue                 # joins two known sites: the exons it skips
        if k_s:      # same start: the other end (3' on +, 5' on -) moved
            (alt5 if rev else alt3).append(num(k_s[0], len(its)))
        elif k_e:
            (alt3 if rev else alt5).append(num(k_e[0], len(its)))
        else:
            k_x = [k for k, (x, y) in enumerate(t_ex) if x < s and e < y]
            if k_x:                  # spliced out of the middle of an exon
                in_exon.append(num(k_x[0], n_ex))
            else:
                other.append((s, e))
    if skipped:
        parts.append(nums("skips exon", skipped))
    if kept:
        # the reads run through it: the intron is gone (qian 2026-11-24: "Delete intron")
        parts.append(nums("deletes intron", kept))
    if alt5 or alt3:
        parts.append("other splice site of " + nums("intron", alt5 + alt3))
    if new_exon:
        parts.append(("new exons in " if len(new_exon) > 1 else "new exon in ")
                     + nums("intron", new_exon))
    if in_exon:
        parts.append(("new introns in " if len(in_exon) > 1 else "new intron in ")
                     + nums("exon", in_exon))
    if ends:
        parts.append("other start or end")
    if other:
        parts.append(f"{len(other)} new splice junction{'s' if len(other) > 1 else ''}")
    if not parts:
        parts.append("other start or end")
    return "; ".join(parts), t.id


def assemble_isoforms(gene: Gene, junctions: dict, cov, cov_start: int, *,
                      min_reads: int = ISOFORM_MIN_READS,
                      min_fraction: float = ISOFORM_MIN_FRACTION,
                      limit: int = ASSEMBLY_MAX) -> list[IsoformCandidate]:
    """Whole isoforms of a gene from the reads alone, no transcript to start from: a
    splice graph of the expressed stretches (``cov``: read depth per base from
    ``cov_start``) joined by the well supported junctions, and its paths from a start
    to an end. Each path is scored by its weakest junction; intron chains the gene
    has already are left out; the ``limit`` best come back."""
    import numpy as np

    lo, hi = gene.start, gene.end
    strand = gene.strand if gene.strand in "+-" else "+"
    inside = {k: n for k, n in (junctions or {}).items()
              if lo <= k[0] and k[1] <= hi and k[1] - k[0] >= MIN_INTRON}
    top = max(inside.values(), default=0)
    floor = max(min_reads, top * min_fraction)
    kept = {k: n for k, n in inside.items() if n >= floor}
    cov = np.asarray(cov, dtype=float)

    def depth(a: int, b: int) -> float:
        seg = cov[max(0, a - cov_start):max(0, b - cov_start)]
        return float(seg.mean()) if len(seg) else 0.0

    thr = max(min_reads, ASSEMBLY_COVERED * top)
    cuts = sorted({lo, hi} | {x for k in kept for x in k})
    segs = [(a, b) for a, b in zip(cuts, cuts[1:]) if b > a]
    on = [depth(a, b) >= thr for a, b in segs]
    at_start = {a: i for i, (a, _b) in enumerate(segs)}
    at_end = {b: i for i, (_a, b) in enumerate(segs)}
    # Strong junctions prove their flanking exons even when depth is far below the
    # gene's deepest pileup (coverage proportion alone truncated isoforms to the
    # hot spot and dropped well-supported exons upstream / downstream).
    flank_thr = max(min_reads, ASSEMBLY_JUNCTION_FLANK)
    for (a, b), _n in kept.items():
        for idx in (at_end.get(a), at_start.get(b)):
            if idx is not None and depth(*segs[idx]) >= flank_thr:
                on[idx] = True
    out: dict[int, list] = {i: [] for i in range(len(segs))}
    into: set[int] = set()
    for i in range(len(segs) - 1):
        if on[i] and on[i + 1]:
            out[i].append((i + 1, None))             # the reads run on
            into.add(i + 1)
    for (a, b), n in sorted(kept.items(), key=lambda kv: -kv[1]):
        i, j = at_end.get(a), at_start.get(b)
        if i is not None and j is not None and on[i] and on[j]:
            out[i].append((j, (a, b)))               # the reads splice
            into.add(j)
    rivals = {k: sum(m for (x, y), m in inside.items() if x == k[0] or y == k[1])
              for k in kept}
    paths: list[list] = []
    budget = [20000]

    def walk(i: int, path: list) -> None:
        budget[0] -= 1
        if budget[0] < 0 or len(paths) >= 2000:
            return
        if not out[i]:
            paths.append(path)
            return
        for j, via in out[i]:
            walk(j, path + [(j, via)])

    for i in range(len(segs)):
        if on[i] and i not in into:
            walk(i, [(i, None)])
    have = {tuple(t.introns()) for t in gene.transcripts}
    found: dict[tuple, IsoformCandidate] = {}
    for path in paths:
        used = [via for _i, via in path if via is not None]
        if not used:
            continue                                  # no splicing at all
        exons: list[list[int]] = []
        for i, via in path:
            a, b = segs[i]
            if exons and via is None and exons[-1][1] == a:
                exons[-1][1] = b
            else:
                exons.append([a, b])
        # the ends where the depth starts and stops, not the gene's
        first, last = exons[0], exons[-1]
        part = cov[max(0, first[0] - cov_start):max(0, first[1] - cov_start)]
        hits = np.nonzero(part >= thr)[0]
        if len(hits):
            first[0] = first[0] + int(hits[0])
        part = cov[max(0, last[0] - cov_start):max(0, last[1] - cov_start)]
        hits = np.nonzero(part >= thr)[0]
        if len(hits):
            last[1] = last[0] + int(hits[-1]) + 1
        exons_t = [(a, b) for a, b in exons if b > a]
        introns = tuple((x[1], y[0]) for x, y in zip(exons_t, exons_t[1:]))
        if introns in have or introns in found:
            continue
        # its weakest part: a junction it uses, or a stretch it keeps that reads
        # splice out elsewhere (a retained intron: its depth against those reads)
        scores = [kept[k] for k in used]
        shares = [kept[k] / max(1, rivals[k]) for k in used]
        for i, _via in path:
            a, b = segs[i]
            over = [n for (x, y), n in kept.items() if x <= a and b <= y]
            if over:
                d = depth(a, b)
                scores.append(int(round(d)))
                shares.append(d / max(1e-9, d + max(over)))
        detail, closest = _against_annotation(gene, exons_t, introns)
        found[introns] = IsoformCandidate("read-based", f"read-based: {detail}", exons_t,
                                          min(scores), closest, strand, None,
                                          share=min(shares))
    best = sorted(found.values(), key=lambda c: (-c.reads, -round(c.share, 3),
                                                 -len(c.exons)))
    return best[:limit]


def _cds_only(t: Transcript) -> Transcript:
    return Transcript(t.id, t.strand, exons=t.cds)


def blocks_of(item, min_intron: int = gt.MIN_INTRON) -> list[tuple[int, int]]:
    """Exons from an alignment or feature: its aligned blocks, with the short gaps (small
    deletions, not introns) closed."""
    blocks = sorted((b[0], b[1]) for b in item.ref_blocks)
    out: list[list[int]] = []
    for s, e in blocks:
        if out and s - out[-1][1] < min_intron:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


# --------------------------------------------------------------------------
# The working copy
# --------------------------------------------------------------------------


def is_curated_name(path) -> bool:
    """A working copy's file name (new <name>.eb_curated.gff3 or old .gb_curated/.curated.gff3)."""
    return Path(path).name.endswith((CURATED_SUFFIX, *OLD_CURATED_SUFFIXES))


def curated_stem(name: str) -> str:
    """``ann`` for ann.eb_curated.gff3 (or old ann.gb_curated / ann.curated.gff3); the name itself otherwise."""
    for end in (CURATED_SUFFIX, *OLD_CURATED_SUFFIXES):
        if name.endswith(end):
            return name[: -len(end)]
    return name


def curated_mark(name: str) -> int:
    """Where ".eb_curated." (or the old ".gb_curated." / ".curated.") starts in ``name``; -1: none."""
    for mark in CURATED_MARKS:
        if mark in name:
            return name.index(mark)
    return -1


def has_history(path) -> bool:
    """A history database sits beside ``path`` (new name or the old .gvcs)."""
    path = Path(path)
    return any(path.with_name(path.name + end).is_file()
               for end in (JOURNAL_SUFFIX, OLD_GVCS_SUFFIX))


def is_working_copy(path) -> bool:
    """``path`` is a copy made for editing: its name says so, or its history
    database is beside it (qian 2026-12-05: such a file opens for editing at once)."""
    return is_curated_name(path) or has_history(path)


def curated_path(source: Path) -> Path:
    source = Path(source)
    if is_curated_name(source):
        return source
    name = source.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    stem = Path(name).stem
    new = source.with_name(stem + CURATED_SUFFIX)
    if not new.exists():
        for end in OLD_CURATED_SUFFIXES:      # keep working in a copy made before
            old = source.with_name(stem + end)
            if old.is_file():
                return old
    return new


def can_edit(path: Path) -> bool:
    name = Path(path).name.lower().removesuffix(".gz")
    if name.endswith((".gff", ".gff3", ".gtf")):
        return True
    from editbrowser.backends import annotation_sources as asrc

    return asrc.is_converted_source(path)       # GenBank, bigBed: curated as GFF3


def has_gene_models(path: Path, lines: int = 20_000) -> bool:
    """A quick look: does this GFF3 / GTF hold exons or CDS?"""
    if not can_edit(path):
        return False
    from editbrowser.backends import annotation_sources as asrc

    if asrc.is_converted_source(path):
        return asrc.has_gene_models(path)
    opener = gzip.open if Path(path).name.lower().endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            for k, ln in enumerate(fh):
                if k >= lines:
                    break
                cols = ln.split("\t", 3)
                if len(cols) > 3 and cols[2].lower() in ("exon", "cds"):
                    return True
    except OSError:
        pass
    return False


def start_curation(source: Path, target: Path | None = None) -> Path:
    """The working copy of an annotation, made when there is none. One that exists is
    used as it is, so curation goes on where it stopped."""
    source = Path(source)
    target = Path(target) if target else curated_path(source)
    if target.exists():
        return target
    plain = source.suffix.lower() in (".gff", ".gff3")
    from editbrowser.backends import annotation_sources as asrc

    if asrc.is_converted_source(source):
        # GenBank / bigBed: their gene models written as GFF3, then checked
        part = target.with_name(target.name + ".new")
        asrc.write_gff3_copy(source, part)
        try:
            GeneDocument(part, journal=False)
        except gt.TrackError:
            part.unlink(missing_ok=True)
            raise
        part.replace(target)
        return target
    try:
        if plain:
            GeneDocument(source, journal=False)     # refuses a file without gene models
            shutil.copyfile(source, target)
        else:
            GeneDocument(source, journal=False).save(target)
    except gt.TrackError as exc:
        # no gene models: a file of plain features (repeats, satellites, TEs). Its
        # working copy holds each feature as a one-part model, so it can be curated
        # and shared like genes (see feature_curation).
        from editbrowser.backends import feature_curation as fc

        if not str(exc).startswith("No gene models") or not fc.wrap_features(source, target):
            raise
    return target


# --------------------------------------------------------------------------
# The track
# --------------------------------------------------------------------------


def _name_order(t: Transcript):
    """A transcript's place among its gene's: by name, numbers counted as numbers."""
    import re

    return [int(x) if x.isdigit() else x.lower() for x in re.split(r"(\d+)", t.name)]


class GeneEditTrack(gt.Track):
    """The transcripts of a working copy, drawn like an annotation track. ``selected``
    holds transcript IDs (the first is the one the commands act on) and ``exon`` the
    exon clicked, as an index of the first one."""

    kind = gt.KIND_ANNOTATION
    format = "annotation"
    editable = True

    def __init__(self, path: Path, name: str | None = None, *,
                 progress=None, cancel=None) -> None:
        """``progress(status, frac)`` reports 0..1; ``cancel()`` returning True stops
        with ``TrackError("Cancelled.")``."""
        stem = curated_stem(Path(path).name)
        super().__init__(path, name or f"{stem} {TRACK_SUFFIX}")

        def say(status: str, frac: float) -> None:
            if cancel is not None and cancel():
                raise gt.TrackError("Cancelled.")
            if progress is not None:
                progress(status, frac)

        doc = live_document(self.path)
        if doc is None:
            doc = GeneDocument(self.path, progress=lambda st, f: say(st, 0.85 * f),
                               cache=True)
            _share_document(doc)
        self.doc = doc
        self._doc_seen = doc.version
        self.warnings = list(self.doc.warnings)
        self.settings["editable"] = True
        self.selected: list[str] = []
        self.genes_sel: list[str] = []          # genes picked by their bar
        self.exon: int | None = None
        self._select_anchor: str | None = None  # Shift-click range starts here
        self._gene_anchor: str | None = None
        self.revision = 0
        # predicted isoforms shown (grey) under their gene's transcripts, not in the file
        self.previews: dict[str, list] = {}
        self.preview_current: int | None = None      # framed (under the mouse)
        self.preview_on: set = set()                  # ticked: normal colours
        seqids = self.doc.seqids()
        every = max(1, len(seqids) // 30)
        for n, seqid in enumerate(seqids):
            if not n % every:
                say("Indexing…", 0.85 + 0.15 * n / len(seqids))
            self._rebuild(seqid)

    def feature_types(self) -> list[str]:
        return list(dict.fromkeys(t.kind for g in self.doc.genes.values()
                                  for t in g.transcripts))

    def _item(self, g: Gene, t: Transcript) -> gt.TrackItem:
        name = f"{t.name}, {t.tag}" if t.tag else t.name
        info = {k: unescape(v) for k, v in t.attrs.items()}
        info.update(ID=t.id, Parent=g.id, _tid=t.id)
        return gt.TrackItem(t.start, t.end, t.strand, name, t.kind, info=info,
                            blocks=[(s, e, 0) for s, e in t.exons], thick=list(t.cds))

    def _gene_item(self, g: Gene) -> gt.TrackItem:
        info = {k: unescape(v) for k, v in g.attrs.items()}
        info.update(ID=g.id, _gid=g.id)
        return gt.TrackItem(g.start, g.end, g.strand, g.name, g.kind, info=info)

    def _rebuild(self, seqid: str) -> None:
        """A bar for each gene, its transcripts in the rows right under it."""
        items = []
        for g in self.doc.genes_on(seqid):
            items.append(self._gene_item(g))
            # the transcripts in rows by name (natural order: .2 before .10)
            items += [self._item(g, t) for t in sorted(g.transcripts, key=_name_order)]
            for k, c in enumerate(self.previews.get(g.id, ())):
                exons = merge_intervals(c.exons)
                # its introns that the transcript it is based on does not have:
                # highlighted on the grey model, so the difference is seen at once
                base = next((x for x in g.transcripts if x.id == c.based_on), None)
                have = set(base.introns()) if base is not None else set()
                new = [(a[1], b[0]) for a, b in zip(exons, exons[1:])
                       if (a[1], b[0]) not in have]
                # and its introns that it keeps unspliced (qian 2026-12-05: "deletes
                # intron 6" was hard to find on the row)
                kept = [(s, e) for s, e in sorted(have)
                        if any(a <= s and e <= b for a, b in exons)]
                # its number in the list it came from (the card shows one of them)
                no = getattr(c, "number", None) or k + 1
                items.append(gt.TrackItem(
                    exons[0][0], exons[-1][1], c.strand,
                    getattr(c, "title", None) or (
                        f"Isoform {no}: {c.label}" if getattr(c, "label", None)
                        else f"{no}. {c.kind} ({c.reads:,})"),
                    "predicted", info={"ID": f"prediction {k + 1}", "Parent": g.id,
                                       "_preview": k, "_new_introns": new,
                                       "_kept_introns": kept,
                                       "_orf": c.kind == "ORF"},
                    blocks=[(s, e, 0) for s, e in exons], thick=list(c.cds)))
            # earlier versions of the gene (Show history models), under all of that
            items += self.__dict__.get("history_models", {}).get(g.id, ())
        self._gene_rows = {}
        if items:
            self._chroms[seqid] = gt.ChromIndex(items)
        else:
            self._chroms.pop(seqid, None)
        self._alias = {}
        self._filtered = {}

    GENE_GAP = 2      # bp kept free between genes that share rows

    def _rows_of(self, ix, ref_id: str):
        """Each gene is a block of rows (the gene, then its transcripts), packed so
        blocks never overlap: one can see which transcripts belong to which gene.
        Genes keep the rows they had: after an edit only a gene that no longer fits
        where it was (it overlaps one that grew) moves, to the nearest free rows."""
        cache = self.__dict__.setdefault("_gene_rows", {})
        # the team's blocks band (``overlay_spans``) takes the top row (two when the
        # rows are too thin for its label, ``overlay_rows``): genes start lower, so every row-based paint and click stays in step
        top = max(1, int(self.__dict__.get("overlay_rows", 1))) \
            if self.__dict__.get("overlay_spans") else 0
        got = cache.get((id(ix), top))
        if got is not None:
            return got
        memory: dict[str, int] = self.__dict__.setdefault("_gene_base", {})
        genes = [it for it in ix.items if "_gid" in it.info]
        sizes: dict[str, int] = {}
        for it in ix.items:
            if "_gid" not in it.info:          # a transcript, or a predicted isoform
                sizes[it.info["Parent"]] = sizes.get(it.info["Parent"], 0) + 1
        from bisect import bisect_left

        # per row: the starts and ends used, sorted by start (the spans of one row
        # never overlap, so only the span starting just before ``b`` can touch)
        taken: list[tuple[list[int], list[int]]] = []

        def free(r: int, h: int, a: int, b: int) -> bool:
            for k in range(r, min(r + h, len(taken))):
                starts, ends = taken[k]
                i = bisect_left(starts, b)
                if i and ends[i - 1] > a:
                    return False
            return True

        def put(r: int, h: int, a: int, b: int) -> None:
            while len(taken) < r + h:
                taken.append(([], []))
            for k in range(r, r + h):
                starts, ends = taken[k]
                i = bisect_left(starts, a)
                starts.insert(i, a)
                ends.insert(i, b)

        base: dict[str, int] = {}
        # genes with a row from before go first, in their old order, then the new ones
        known = sorted((g for g in genes if g.info["_gid"] in memory),
                       key=lambda g: (memory[g.info["_gid"]], g.start))
        fresh = sorted((g for g in genes if g.info["_gid"] not in memory),
                       key=lambda g: (g.start, g.end))
        for g in known + fresh:
            gid = g.info["_gid"]
            h = 1 + sizes.get(gid, 0)
            a, b = g.start, g.end + self.GENE_GAP
            r = memory.get(gid, 0)
            if not free(r, h, a, b):
                r = 0
                while not free(r, h, a, b):
                    r += 1
            put(r, h, a, b)
            base[gid] = r
            memory[gid] = r
        order: dict[str, int] = {}
        rows: list[int] = []
        # earlier versions (history models) go under everything else of their gene,
        # the newest first
        plain: dict[str, int] = {}
        old: dict[str, list] = {}
        for it in ix.items:
            if "_history" in it.info:
                old.setdefault(it.info["Parent"], []).append(it)
            elif "_gid" not in it.info:
                plain[it.info["Parent"]] = plain.get(it.info["Parent"], 0) + 1
        old_row = {id(it): k for its in old.values()
                   for k, it in enumerate(sorted(its, key=lambda x: (x.info["_history"],
                                                                      x.start, x.end)))}
        # within a gene: the transcripts by name (natural: .2 before .10), then the
        # predicted isoforms by their number (1., 2., 3. …). The index keeps its
        # items by start, so that order is not the drawing order (qian 2026-11-23:
        # "5 above 3")
        import re

        def natural(text: str) -> list:
            return [(0, int(x), "") if x.isdigit() else (1, 0, x.lower())
                    for x in re.split(r"(\d+)", text)]

        kids: dict[str, list] = {}
        for it in ix.items:
            if "_gid" not in it.info and "_history" not in it.info:
                kids.setdefault(it.info["Parent"], []).append(it)
        for gid, its in kids.items():
            its.sort(key=lambda x: ((1, x.info["_preview"], []) if "_preview" in x.info
                                    else (0, 0, natural(x.name or ""))))
            for k, it in enumerate(its):
                order[id(it)] = k
        for it in ix.items:
            if "_gid" in it.info:
                rows.append(base[it.info["_gid"]])
            elif "_history" in it.info:
                gid = it.info["Parent"]
                rows.append(base.get(gid, 0) + 1 + plain.get(gid, 0) + old_row[id(it)])
            else:
                gid = it.info["Parent"]
                rows.append(base.get(gid, 0) + 1 + order.get(id(it), 0))
        if top:
            rows = [r + top for r in rows]
        got = cache[(id(ix), top)] = (rows, len(taken) + top)
        return got

    def set_previews(self, gene_id: str | None, cands) -> None:
        """Show predicted isoforms of a gene under its transcripts (None: none)."""
        seqids = {self.doc.genes[g].seqid for g in self.previews if g in self.doc.genes}
        showing = bool(gene_id and cands)
        if showing and not self.previews:
            # the genes' rows before: the previews push genes down, and they go back
            self._rows_before = dict(self.__dict__.get("_gene_base", {}))
        elif not showing and self.previews:
            self._gene_base = dict(self.__dict__.pop("_rows_before", {}))
        self.previews = {gene_id: list(cands)} if showing else {}
        self.preview_current = None
        self.preview_on = set()
        if gene_id in self.doc.genes:
            seqids.add(self.doc.genes[gene_id].seqid)
        for seqid in seqids:
            self._rebuild(seqid)
        self.revision += 1

    def set_history_models(self, gene_id: str | None, items=None) -> None:
        """Show earlier versions of a gene under its transcripts, as grey models (the
        items carry ``_history`` and a ``_preview`` key that is never ticked). None, or
        no items: the gene's are hidden; ``gene_id`` None hides all."""
        shown = self.__dict__.setdefault("history_models", {})
        seqids = {self.doc.genes[g].seqid for g in shown if g in self.doc.genes}
        if gene_id is None:
            shown.clear()
        elif items:
            shown[gene_id] = list(items)
        else:
            shown.pop(gene_id, None)
        if gene_id in self.doc.genes:
            seqids.add(self.doc.genes[gene_id].seqid)
        for seqid in seqids:
            self._rebuild(seqid)
        self.revision += 1

    def layout_version(self, ref_id: str, start: int, end: int):
        """Changes with every edit, so the drawn tiles of this track are redrawn."""
        return self.revision

    def behind(self) -> bool:
        """The document was changed from another view of it (another side)."""
        return getattr(self, "_doc_seen", self.doc.version) != self.doc.version

    def catch_up(self) -> bool:
        """Take in the edits made on another side; True when there were any."""
        if not self.behind():
            return False
        self.sync()
        return True

    def reload(self) -> None:
        """Read the file again (it was changed outside: another git branch, a merge).
        The edit journal no longer fits it and is set aside; git keeps the history."""
        curator, hook = self.doc.curator, self.doc.after_edit
        self.doc = GeneDocument(self.path)
        self.doc.curator, self.doc.after_edit = curator, hook
        _share_document(self.doc)
        self._doc_seen = self.doc.version
        self.warnings = list(self.doc.warnings)
        self._chroms = {}
        self.__dict__.pop("_gene_base", None)
        self.__dict__.pop("history_models", None)
        self.selected, self.genes_sel, self.exon = [], [], None
        for seqid in self.doc.seqids():
            self._rebuild(seqid)
        self.revision += 1

    def sync(self) -> None:
        """Bring the drawn items up to the document after an edit."""
        self.revision += 1
        seen = getattr(self, "_doc_seen", None)
        missed = self.doc.seqids_changed_since(seen) if seen is not None else set()
        if missed is None:
            missed = set(self.doc.seqids())
        for seqid in set(self.doc.changed) | missed:
            self._rebuild(seqid)
        self.doc.changed = set()
        self._doc_seen = self.doc.version
        self.selected = [t for t in self.selected if t in self.doc.tx_gene]
        self.genes_sel = [g for g in self.genes_sel if g in self.doc.genes]
        if not self.selected:
            self.exon = None
        else:
            _g, t = self.doc.find(self.selected[0])
            if self.exon is not None and self.exon >= len(t.exons):
                self.exon = None

    def seqid_for(self, ref_id: str) -> str:
        return self.resolve(ref_id) or ref_id

    def primary(self) -> tuple[Gene, Transcript] | None:
        # a selection may outlive its transcript (deleted elsewhere): drop it then
        self.selected = [x for x in self.selected if x in self.doc.tx_gene]
        return self.doc.find(self.selected[0]) if self.selected else None

    def visible_transcript_ids(self, ref_id: str, start: int, end: int) -> list[str]:
        """Transcript IDs in on-screen row order for Shift-click range selection."""
        return [it.info["_tid"] for it, _row in self.fetch(ref_id, start, end)
                if "_tid" in it.info]

    def visible_gene_ids(self, ref_id: str, start: int, end: int) -> list[str]:
        """Gene-bar IDs in on-screen row order."""
        return [it.info["_gid"] for it, _row in self.fetch(ref_id, start, end)
                if "_gid" in it.info]

    @staticmethod
    def _range_ids(order: list[str], anchor: str, tip: str) -> list[str] | None:
        if anchor not in order or tip not in order:
            return None
        a, b = order.index(anchor), order.index(tip)
        lo, hi = sorted((a, b))
        return order[lo:hi + 1]

    def select_gene(self, gid: str | None, *, add: bool = False,
                    extend: bool = False, order: list[str] | None = None) -> None:
        """Select a gene (its bar), not one of its transcripts."""
        self.selected, self.exon, self._select_anchor = [], None, None
        if gid is None:
            self.genes_sel, self._gene_anchor = [], None
        elif extend and self._gene_anchor and order:
            spanned = self._range_ids(order, self._gene_anchor, gid)
            if spanned is not None:
                self.genes_sel = spanned
                return
            # anchor not in view: fall through to a plain select
            self.genes_sel, self._gene_anchor = [gid], gid
        elif add:
            self.genes_sel = [g for g in self.genes_sel if g != gid] + (
                [] if gid in self.genes_sel else [gid])
            if gid in self.genes_sel:
                self._gene_anchor = gid
        else:
            self.genes_sel, self._gene_anchor = [gid], gid

    def select(self, tid: str | None, *, add: bool = False, extend: bool = False,
               exon: int | None = None, order: list[str] | None = None) -> None:
        self.genes_sel, self._gene_anchor = [], None
        if tid is None:
            self.selected, self.exon, self._select_anchor = [], None, None
        elif extend and self._select_anchor and order:
            spanned = self._range_ids(order, self._select_anchor, tid)
            if spanned is not None:
                self.selected, self.exon = spanned, None
                return
            self.selected, self.exon, self._select_anchor = [tid], exon, tid
        elif add:
            if tid in self.selected:
                self.selected.remove(tid)
            else:
                self.selected.append(tid)
                self._select_anchor = tid
            self.exon = None
        else:
            self.selected, self.exon, self._select_anchor = [tid], exon, tid

    def neighbour_gene(self, ref_id: str, bp: int, step: int) -> Gene | None:
        """The next gene after ``bp`` (or the one before, ``step`` < 0) on the sequence."""
        genes = self.doc.genes_on(self.seqid_for(ref_id))
        if step > 0:
            return next((g for g in genes if g.start > bp), None)
        return next((g for g in reversed(genes) if g.start < bp), None)

    def to_json(self) -> dict:
        return {"path": str(self.path), "name": self.name, "settings": dict(self.settings)}
