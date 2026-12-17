"""Genome browser tracks: annotations and alignments drawn under a reference.

The contig view (``widgets/contig_view.py``) shows a reference with any number
of extra tracks, like a genome browser:

* **Annotation tracks**: GFF3 / GTF / BED / VCF (``gff_features``). Exons, CDS
  and UTRs are folded into their transcript so a gene draws as one model.
* **Alignment tracks**: minimap2 PAF, BLAST tabular (``-outfmt 6/7``), SAM and
  BAM / CRAM.

Performance model
-----------------
Text formats (PAF, BLAST, SAM, GFF…) are read once into per-sequence interval
indexes (sorted numpy arrays), so a window query is two binary searches,
whatever the file size. Annotation tracks (including gene editing) draw the
same exon-level gene models; smooth pan comes from blitting baked tiles, not
from skipping transcripts. Coverage comes from a fixed 64 bp bin profile built
once per sequence with ``np.add.at``.

BAM / CRAM are never read whole when they are indexed: with pysam (macOS /
Linux) only the visible window is fetched, padded and cached, and reads are
only fetched below ``BAM_READ_WINDOW``. Wider views show coverage from a
``<bam>.bw`` bigWig built once in the background (``build_bam_coverage``), or
a hint to zoom in. When the BAM has spliced reads (RNA-seq), the same pass
also writes its splice junctions as a standard BED, ``<bam>.junctions.bed``, for
the junction track and the gene editor's RNA checks. Older ``.rvcov.npz`` caches (coverage and junctions in one file) are
still read. Without pysam (Windows wheels do not exist) a small BAM
(< ``BAM_MEMORY_LIMIT``) is decoded by a pure-Python reader into memory, and a
larger one gets a clear message. ``samtools`` on PATH is used for CRAM.

Pure Python + numpy, no Qt; tested in ``tests/test_genome_tracks.py``.
"""

from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import struct
import zlib
from bisect import bisect_left, bisect_right
from collections import OrderedDict
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

KIND_ANNOTATION = "annotation"
KIND_ALIGNMENT = "alignment"
KIND_SIGNAL = "signal"           # a value along the genome (bigWig, bedGraph)
KIND_VARIANT = "variant"         # VCF: variant sites and each sample's genotype
KIND_JUNCTION = "junction"       # splice junctions of an RNA-seq BAM's reads
KIND_COVERAGE = "coverage"       # depth histogram of a BAM / SAM (own track)

COV_BIN = 64                     # bp per bin of the in-memory coverage profile
BAM_READ_WINDOW = 200_000        # wider than this: coverage only (Display > Reads up to)
BAM_READ_WINDOW_MAX = 2_000_000  # the most that setting allows (a read is < 1 px past it)
VIEW_READ_BUDGET = 1_000_000     # reads in one view at most (Display > Max reads)
#: below BAM_READ_WINDOW reads show wherever there are few enough of them
#: (``IndexedBamTrack.VIEW_READ_BUDGET``); before the depth is known, up to this wide
READS_UNKNOWN_DEPTH_SPAN = 100_000
BAM_MEMORY_LIMIT = 300_000_000   # bytes: pure-Python BAM reader loads files up to this
BAM_FETCH_LIMIT = 50_000         # reads kept per fetched window (downsampled beyond)
SESSION_SUFFIX = ".ebsession"      # an EditBrowser session (qian 2026-12-17; was .rvgb)
OLD_SESSION_SUFFIX = ".rvgb"       # sessions written before; still opened
SESSION_SUFFIXES = (SESSION_SUFFIX, ".ebgb", OLD_SESSION_SUFFIX)   # .ebgb: one day only
SESSION_FORMAT = "repeatviewer-browser"

ANNOTATION_SUFFIXES = (".gff", ".gff3", ".gtf", ".bed", ".gff.gz", ".gff3.gz",
                       ".gtf.gz", ".bed.gz")
VCF_SUFFIXES = (".vcf", ".vcf.gz", ".vcf.bgz", ".bcf")
PAF_SUFFIXES = (".paf", ".paf.gz")
SAM_SUFFIXES = (".sam", ".sam.gz")
BAM_SUFFIXES = (".bam", ".cram")
BIGWIG_SUFFIXES = (".bw", ".bigwig")
BEDGRAPH_SUFFIXES = (".bedgraph", ".bdg", ".bedgraph.gz", ".bdg.gz")
BLAST_SUFFIXES = (".blast", ".blastn", ".outfmt6", ".m8", ".tsv", ".txt", ".tab")
REPEATMASKER_SUFFIXES = (".out", ".out.gz")    # RepeatMasker output (also found by content)



RUST_MISSING = (
    "EditBrowser needs its compiled Rust helpers (module editbrowser_rs), which this "
    "Python does not have. Start EditBrowser with ./EditBrowser.py (it switches to the "
    "project's .venv, which has them), or build them for this Python with "
    "rust/build.sh /path/to/python (needs Rust from https://rustup.rs).")


def _load_rust():
    """The compiled helpers (``rust/`` in the repository, module ``editbrowser_rs``).
    EditBrowser draws reads only through them (no slower Python copy), so a Python
    without them cannot show BAM tracks: ``require_rust`` says how to get them."""
    try:
        import editbrowser_rs as rs
    except Exception:  # noqa: BLE001 - not built, or built for another Python
        return None
    return rs if getattr(rs, "API", 0) >= 1 else None


_RS = _load_rust()


def rust_active() -> bool:
    """True when the compiled helpers are loaded (EditBrowser cannot start without)."""
    return _RS is not None


def set_read_limits(window_bp: int | None = None, max_reads: int | None = None) -> None:
    """Display settings: the widest view that shows reads (and junctions from reads),
    and the most reads one view may hold. Applies to every BAM track at once."""
    global BAM_READ_WINDOW, VIEW_READ_BUDGET
    if window_bp is not None:
        BAM_READ_WINDOW = max(1_000, min(BAM_READ_WINDOW_MAX, int(window_bp)))
        IndexedBamTrack.read_window = BAM_READ_WINDOW
    if max_reads is not None:
        VIEW_READ_BUDGET = max(10_000, int(max_reads))
        IndexedBamTrack.VIEW_READ_BUDGET = VIEW_READ_BUDGET


def require_rust():
    """The compiled helpers, or a TrackError explaining how to get them."""
    if _RS is None:
        raise TrackError(RUST_MISSING)
    return _RS


def _i64(a) -> np.ndarray:
    return np.ascontiguousarray(a, dtype=np.int64)


_CHILD_TYPES = {"exon", "cds", "five_prime_utr", "three_prime_utr", "utr", "start_codon",
                "stop_codon", "5utr", "3utr"}
# NCBI genomic GFFs also carry chromosome "region" / match lines. The gene editor
# never loads them; the plain GFF track used to, and every window hit those
# chromosome-spanning rows — that is why editing scrolled smoothly and GFF did not.
_SKIP_WITH_GENES = {
    "region", "biological_region", "sequence_feature", "chromosome", "contig",
    "supercontig", "match", "cdna_match", "expressed_sequence_match",
    "protein_match", "nucleotide_match", "golden_path", "golden_path_frag",
}


class TrackError(RuntimeError):
    """A track file that cannot be read; the message is shown to the user."""


class IndexCancelled(TrackError):
    """The user cancelled building a FASTA index."""


# --------------------------------------------------------------------------
# Items and interval index
# --------------------------------------------------------------------------


@dataclass
class TrackItem:
    """One drawn interval: a feature or an alignment. Coordinates are 0-based,
    end exclusive, on the reference."""

    start: int
    end: int
    strand: str = "."
    name: str = ""
    kind: str = ""                 # feature type, or "alignment"
    score: float | None = None     # alignment identity 0..1
    mapq: int | None = None
    secondary: bool = False
    info: dict = field(default_factory=dict)
    # aligned blocks / exons: (ref_start, ref_end, query_offset); empty = one block
    blocks: list[tuple[int, int, int]] = field(default_factory=list)
    thick: list[tuple[int, int]] = field(default_factory=list)   # CDS parts
    ins: list[int] = field(default_factory=list)                 # insertion positions
    mism: list[tuple[int, str]] | None = None                    # (pos, base), lazily
    seq: str = ""                                                # query bases (SAM/BAM)
    cs: str = ""                                                 # minimap2 cs tag (PAF)

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def ref_blocks(self):
        """Aligned blocks on the reference, for drawing and depth."""
        return self.blocks or ((self.start, self.end, 0),)


class ChromIndex:
    """Intervals of one sequence, sorted by start, for fast window queries."""

    def __init__(self, items: list[TrackItem]) -> None:
        cols = getattr(items, "cols", None)
        if cols is not None and len(cols[0]) == len(items):
            starts, ends = cols[0], cols[1]   # read with the tile (compiled reader)
        else:
            cols = None
            starts = np.fromiter((it.start for it in items), dtype=np.int64,
                                 count=len(items))
            ends = np.fromiter((it.end for it in items), dtype=np.int64, count=len(items))
        if len(items) > 1:
            # by start, then longer first (matches row packing: long ONT reads on top);
            # reads from a sorted BAM are usually in start order already, so the list
            # is only rebuilt when it is not
            order = np.lexsort((-ends, starts))
            if (order != np.arange(len(order))).any() and isinstance(items, _LazyReads):
                items.reorder(order)
                starts, ends, cols = starts[order], ends[order], None
            elif (order != np.arange(len(order))).any():
                items[:] = [items[i] for i in order.tolist()]
                starts, ends = starts[order], ends[order]
                if cols is not None:
                    items.cols = tuple(c[order] for c in cols)
        self.items = items
        self.starts = starts
        self.ends = ends
        self._max_end = np.maximum.accumulate(self.ends) if len(items) else self.ends
        self._lanes: list[int] | None = None
        self.lane_count = 0
        self._cov: np.ndarray | None = None
        self._blk: tuple[np.ndarray, np.ndarray] | None = None

    def __len__(self) -> int:
        return len(self.items)

    def query_range(self, start: int, end: int) -> tuple[int, int]:
        """Index range [lo, hi) holding every item that may overlap [start, end)."""
        # bisect, not np.searchsorted: searchsorted lets go of the interpreter lock
        # on every call, and on the screen thread each call then waited for a
        # loading thread (about 60 us instead of 1, many times per frame)
        hi = bisect_left(self.starts, end)
        lo = bisect_right(self._max_end, start)
        return lo, max(lo, hi)

    def query(self, start: int, end: int) -> list[int]:
        lo, hi = self.query_range(start, end)
        if hi <= lo:
            return []
        idx = np.nonzero(self.ends[lo:hi] > start)[0] + lo
        return idx.tolist()

    def lanes(self) -> tuple[list[int], int]:
        """Packed rows for every item (computed once, so rows stay put while scrolling)."""
        if self._lanes is None:
            self._lanes, self.lane_count = pack_rows(self.starts, self.ends)
        return self._lanes, self.lane_count

    def block_arrays(self) -> tuple[np.ndarray, np.ndarray]:
        """Starts and ends of every aligned block / exon (introns and deletions
        excluded), built once."""
        if self._blk is None:
            items = self.items
            if isinstance(items, _LazyReads):
                self._blk = items.block_arrays()
                return self._blk
            if (_RS is not None and items
                    and type(getattr(items[0], "seg", None)) is _RS.Record):
                try:
                    self._blk = _RS.block_arrays([it.seg for it in items])
                    return self._blk
                except (AttributeError, TypeError):
                    pass                  # other kinds of reads among them
            bs: list[int] = []
            be: list[int] = []
            for it in self.items:
                for s, e, _q in it.ref_blocks:
                    bs.append(s)
                    be.append(e)
            self._blk = (np.array(bs, dtype=np.int64), np.array(be, dtype=np.int64))
        return self._blk

    def coverage_profile(self) -> np.ndarray:
        """Depth per ``COV_BIN`` bin (mean over the bin), built once."""
        if self._cov is None:
            if not len(self.items):
                self._cov = np.zeros(1, dtype=np.float32)
            else:
                bs, be = self.block_arrays()
                self._cov = coverage_bins(bs, be, COV_BIN)
        return self._cov

    def window_coverage(self, start: int, end: int, n: int) -> np.ndarray:
        """Exact depth (max per output point) across [start, end), vectorised."""
        return _max_per_point(self.window_depth(start, end), n)

    def window_depth(self, start: int, end: int) -> np.ndarray:
        """Depth at every base of [start, end)."""
        span = max(1, end - start)
        bs, be = self.block_arrays()
        sel = (be > start) & (bs < end)
        if not sel.any():
            return np.zeros(span, dtype=np.float32)
        a = np.clip(bs[sel], start, end) - start
        b = np.clip(be[sel], start, end) - start
        # counting is several times faster than np.add.at (a deep tile: 100,000 blocks)
        diff = (np.bincount(a, minlength=span + 1)[:span + 1]
                - np.bincount(b, minlength=span + 1)[:span + 1])
        return np.cumsum(diff[:span]).astype(np.float32)


def _max_per_point(values: np.ndarray, n: int) -> np.ndarray:
    """``n`` maxima over equal slices of ``values`` (each slice at least one value).

    Avoid ``np.maximum.reduceat``: duplicate start indices (common when ``n`` is
    close to ``size``) yield empty segments and dropped / zero bins — coverage
    then vanished on some tiles while neighbours still drew.
    """
    if n <= 0:
        return np.zeros(0, dtype=np.float32)
    size = values.size
    if size == 0:
        return np.zeros(n, dtype=np.float32)
    if n >= size:
        # denser than one sample per base: pick nearest bases
        idx = np.minimum((np.arange(n) * size) // n, size - 1)
        return values[idx].astype(np.float32, copy=False)
    edges = np.linspace(0, size, n + 1).astype(np.int64)
    out = np.empty(n, dtype=np.float32)
    for i in range(n):
        a = int(edges[i])
        b = max(a + 1, int(edges[i + 1]))
        out[i] = float(values[a:b].max())
    return out


def pack_rows(starts: np.ndarray, ends: np.ndarray, gap: int = 2) -> tuple[list[int], int]:
    """IGV-style rows: at each start take the longest read, fill left-to-right."""
    return require_rust().pack_rows(_i64(starts), _i64(ends), gap)


def _pair_span(it, chrom: str | None):
    """(pair key, mate start, approximate mate end) when ``it`` should share a row
    with its mate in "view as pairs", else None."""
    from editbrowser.backends import alignment_style as style

    f = style.flag(it)
    if f is None or not f & style.FLAG_PAIRED or f & (style.FLAG_MATE_UNMAPPED | 0x900):
        return None
    mchrom, mpos, _tlen = style.mate(it)
    if mpos < 0 or (mchrom is not None and chrom is not None and mchrom != chrom):
        return None
    return it.name, mpos, mpos + (it.end - it.start)


def pack_pairs(items, starts: np.ndarray, ends: np.ndarray, chrom: str | None = None,
               gap: int = 2, placed: dict | None = None) -> tuple[list[int], int]:
    """Like ``pack_rows`` (items sorted by start), with the two reads of a pair in one
    row and the row kept free between them. ``placed`` (pair key -> row) is filled
    with the rows kept for mates still to come."""
    import heapq

    rows: list[int] = []
    free: list[tuple[int, int]] = []
    spare: list[int] = []
    if placed is None:
        placed = {}
    count = 0
    for it, s_, e_ in zip(items, starts.tolist(), ends.tolist()):
        span = _pair_span(it, chrom)
        if span is not None and span[0] in placed:
            rows.append(placed.pop(span[0]))
            continue
        while free and free[0][0] <= s_:
            _end, r = heapq.heappop(free)
            heapq.heappush(spare, r)
        if spare:
            r = heapq.heappop(spare)
        else:
            r = count
            count += 1
        rows.append(r)
        end = e_
        if span is not None and span[1] >= s_:
            end = max(e_, span[2])
            placed[span[0]] = r
        heapq.heappush(free, (end + gap, r))
    return rows, count


def coverage_bins(starts: np.ndarray, ends: np.ndarray, bin_size: int,
                  length: int | None = None) -> np.ndarray:
    """Mean depth per bin from intervals (exact base counts, vectorised)."""
    starts = np.asarray(starts, dtype=np.int64)
    ends = np.asarray(ends, dtype=np.int64)
    top = int(length if length is not None else (ends.max() if ends.size else 0))
    n = max(1, -(-top // bin_size))
    diff = np.zeros(n + 1, dtype=np.float64)
    if starts.size:
        # bases each interval contributes to its first and last bin, whole bins between
        sb = starts // bin_size
        eb = (ends - 1) // bin_size
        same = sb == eb
        np.add.at(diff, sb[same], (ends - starts)[same])
        np.add.at(diff, sb[same] + 1, -(ends - starts)[same])
        o = ~same
        if o.any():
            s, e, sbo, ebo = starts[o], ends[o], sb[o], eb[o]
            first = (sbo + 1) * bin_size - s
            last = e - ebo * bin_size
            # partial first bin
            np.add.at(diff, sbo, first)
            np.add.at(diff, sbo + 1, -first)
            # whole bins
            np.add.at(diff, sbo + 1, bin_size)
            np.add.at(diff, ebo, -bin_size)
            # partial last bin
            np.add.at(diff, ebo, last)
            np.add.at(diff, ebo + 1, -last)
    cov = np.cumsum(diff[:n]) / bin_size
    return cov.astype(np.float32)


def window_profile(profile: np.ndarray, bin_size: int, start: int, end: int,
                   n: int) -> np.ndarray:
    """``n`` values (max of the bins under each) for [start, end) from a binned profile."""
    if n <= 0 or end <= start or profile.size == 0:
        return np.zeros(max(0, n), dtype=np.float32)
    lo = max(0, start // bin_size)
    hi = min(profile.size, max(lo + 1, -(-end // bin_size)))
    if lo >= profile.size:
        return np.zeros(n, dtype=np.float32)
    return _max_per_point(profile[lo:hi], n)


def items_coverage(items: Iterable[TrackItem], start: int, end: int, n: int) -> np.ndarray:
    """Depth at ``n`` points across [start, end) from a list of items (blocks honoured)."""
    span = max(1, end - start)
    diff = np.zeros(span + 1, dtype=np.int32)
    for it in items:
        parts = it.blocks or [(it.start, it.end, 0)]
        for s, e, _q in parts:
            s, e = max(s, start), min(e, end)
            if e > s:
                diff[s - start] += 1
                diff[e - start] -= 1
    depth = np.cumsum(diff[:span])
    if n <= 0:
        return np.zeros(0, dtype=np.float32)
    edges = np.linspace(0, span, n + 1).astype(np.int64)
    out = np.zeros(n, dtype=np.float32)
    for i in range(n):
        a, b = edges[i], max(edges[i] + 1, edges[i + 1])
        out[i] = depth[a:min(b, span)].max() if a < span else 0
    return out


# --------------------------------------------------------------------------
# Sequence-name matching
# --------------------------------------------------------------------------


_ALIASES: dict[str, list] = {}      # a sequence name -> the name groups holding it
ALIAS_VERSION = [0]                 # bumped when names are added (tracks look again)


def add_aliases(groups) -> None:
    """Other names of the same sequences (an assembly's chromAlias table: chr1,
    NC_051336.1, CM026974.1, 1), used when a track's names differ from the
    genome's."""
    n = 0
    for g in groups:
        names = tuple(dict.fromkeys(str(x) for x in g if str(x)))
        if len(names) < 2:
            continue
        for name in names:
            have = _ALIASES.setdefault(name, [])
            if names not in have:      # chr1 is a name in many assemblies
                have.append(names)
                n += 1
    if n:
        ALIAS_VERSION[0] += 1


def match_chrom(names: Iterable[str], wanted: str) -> str | None:
    """Track sequence name for reference ``wanted`` (exact, then chr/Chr/version-insensitive,
    then the assembly's other names for it, ``add_aliases``)."""
    names = list(names)
    if wanted in names:
        return wanted
    groups = _ALIASES.get(wanted)
    if groups:
        have = set(names)
        for other in groups:
            for n in other:
                if n in have:
                    return n

    def norm(s: str) -> str:
        s = s.split()[0] if s.split() else s
        s = re.sub(r"^(chr|chromosome|scaffold)[_\-]?", "", s, flags=re.IGNORECASE)
        return re.sub(r"\.\d+$", "", s).lower()

    target = norm(wanted)
    hits = [n for n in names if norm(n) == target]
    return hits[0] if len(hits) == 1 else None


# --------------------------------------------------------------------------
# Tracks
# --------------------------------------------------------------------------


class Track:
    """A file shown as a track. Subclasses fill ``_chroms`` or override fetch."""

    kind = KIND_ALIGNMENT
    format = ""
    read_window: int | None = None     # reads are fetched only below this window

    def __init__(self, path: Path, name: str | None = None) -> None:
        self.path = Path(path)
        self.name = name or self.path.name
        self._chroms: dict[str, ChromIndex] = {}
        self._alias: dict[str, str | None] = {}
        self.warnings: list[str] = []
        self.settings: dict = {}       # display settings saved with a session
        self.read_groups: dict[str, dict[str, str]] = {}   # @RG ID -> {SM, LB, PL…}
        self._insert_ranges: dict[str, tuple[int, int] | None] = {}
        self._group_key = None          # what the rows are grouped by (None: no groups)
        self._group_fn = None
        self._group_lanes: dict = {}
        self._filter_key = None         # which reads are hidden (None: all shown)
        self._filter_fn = None
        self._filtered: dict = {}
        self.pairs = False              # mates in one row ("view as pairs")
        self._pair_lanes: dict = {}

    # names
    def chrom_names(self) -> list[str]:
        return list(self._chroms)

    def resolve(self, ref_id: str) -> str | None:
        if getattr(self, "_alias_ver", 0) != ALIAS_VERSION[0]:
            self._alias_ver = ALIAS_VERSION[0]     # new other names: look again
            self._alias = {k: v for k, v in self._alias.items() if v is not None}
        if ref_id not in self._alias:
            self._alias[ref_id] = match_chrom(self.chrom_names(), ref_id)
        return self._alias[ref_id]

    def index(self, ref_id: str) -> ChromIndex | None:
        key = self.resolve(ref_id)
        ix = self._chroms.get(key) if key is not None else None
        if ix is None or self._filter_fn is None:
            return ix
        got = self._filtered.get(key)
        if got is None:
            keep = self._filter_fn
            got = self._filtered[key] = ChromIndex([it for it in ix.items if keep(it)])
        return got

    def set_filter(self, key, fn) -> None:
        """Hide the reads for which ``fn(item)`` is False (``key`` names the setting)."""
        key = key if fn is not None else None
        if key == self._filter_key:
            return
        self._filter_key, self._filter_fn = key, fn
        self._filtered = {}
        self._group_lanes = {}
        self._pair_lanes = {}
        self._layout_changed()

    def set_pairs(self, on: bool) -> None:
        if bool(on) == self.pairs:
            return
        self.pairs = bool(on)
        self._group_lanes = {}
        self._pair_lanes = {}
        self._layout_changed()

    def _layout_changed(self) -> None:
        self._grouping_changed()

    def _rows_of(self, ix: ChromIndex, ref_id: str) -> tuple[list[int], int]:
        if not self.pairs:
            return ix.lanes()
        got = self._pair_lanes.get(id(ix))
        if got is None:
            got = self._pair_lanes[id(ix)] = pack_pairs(ix.items, ix.starts, ix.ends,
                                                        self.resolve(ref_id))
        return got

    def count(self, ref_id: str) -> int:
        ix = self.index(ref_id)
        return len(ix) if ix is not None else 0

    # groups: reads split by a property (strand, read group, tag…), each group with
    # its own rows

    def set_grouping(self, key, fn) -> None:
        """Group by ``fn(item) -> label`` (``key`` names the setting); None: no groups."""
        key = key if fn is not None else None
        if key == self._group_key:
            return
        self._group_key, self._group_fn = key, fn
        self._group_lanes = {}
        self._grouping_changed()

    def _grouping_changed(self) -> None:
        pass

    @property
    def grouped(self) -> bool:
        return self._group_fn is not None

    def _lanes_for(self, ix: ChromIndex, chrom: str | None = None):
        got = self._group_lanes.get(id(ix))
        if got is None:
            fn = self._group_fn
            labels = [fn(it) for it in ix.items]
            rows = [0] * len(labels)
            by: dict = {}
            for i, g in enumerate(labels):
                by.setdefault(g, []).append(i)
            counts = {}
            for g, idx in by.items():
                arr = np.asarray(idx)
                if self.pairs:
                    lanes, n = pack_pairs([ix.items[i] for i in idx], ix.starts[arr],
                                          ix.ends[arr], chrom)
                else:
                    lanes, n = pack_rows(ix.starts[arr], ix.ends[arr])
                for i, r in zip(idx, lanes):
                    rows[i] = r
                counts[g] = n
            got = self._group_lanes[id(ix)] = (labels, rows, counts)
        return got

    def fetch_groups(self, ref_id: str, start: int, end: int) -> list[tuple]:
        """(item, group label, row within the group) overlapping [start, end)."""
        ix = self.index(ref_id)
        if ix is None or not self.grouped:
            return []
        labels, rows, _n = self._lanes_for(ix, self.resolve(ref_id))
        return [(ix.items[i], labels[i], rows[i]) for i in ix.query(start, end)]

    def group_rows(self, ref_id: str) -> dict:
        """Group label -> rows it uses on this sequence."""
        ix = self.index(ref_id)
        if ix is None or not self.grouped:
            return {}
        return self._lanes_for(ix, self.resolve(ref_id))[2]

    def insert_range(self, ref_id: str) -> tuple[int, int] | None:
        """Expected insert size (0.5–99.5 percentile of proper pairs) on this sequence,
        used to colour pairs that are too far apart or too close."""
        if ref_id not in self._insert_ranges:
            from editbrowser.backends.alignment_style import insert_bounds

            self._insert_ranges[ref_id] = insert_bounds(self._insert_sample(ref_id))
        return self._insert_ranges[ref_id]

    def _insert_sample(self, ref_id: str):
        ix = self.index(ref_id)
        if ix is None:
            return []
        step = max(1, len(ix.items) // 20000)
        return ix.items[::step]

    # queries
    def fetch(self, ref_id: str, start: int, end: int) -> list[tuple[TrackItem, int]]:
        """(item, row) overlapping [start, end); rows are stable for the sequence."""
        ix = self.index(ref_id)
        if ix is None:
            return []
        rows, _n = self._rows_of(ix, ref_id)
        return [(ix.items[i], rows[i]) for i in ix.query(start, end)]

    def row_count(self, ref_id: str) -> int:
        ix = self.index(ref_id)
        if ix is None:
            return 0
        return self._rows_of(ix, ref_id)[1]

    def coverage(self, ref_id: str, start: int, end: int, n: int) -> np.ndarray | None:
        ix = self.index(ref_id)
        if ix is None:
            return None
        if (end - start) / max(1, n) < COV_BIN:
            return ix.window_coverage(start, end, n)
        return window_profile(ix.coverage_profile(), COV_BIN, start, end, n)

    def count_in(self, ref_id: str, start: int, end: int) -> int:
        """How many items overlap [start, end) (no TrackItem is built)."""
        ix = self.index(ref_id)
        if ix is None:
            return 0
        lo, hi = ix.query_range(start, end)
        if hi <= lo:
            return 0
        # query_range is only a bound: long genes earlier on the chromosome keep
        # max_end high, so hi-lo alone looked like thousands in a small window
        return int(np.count_nonzero(ix.ends[lo:hi] > start))

    def layout_version(self, ref_id: str, start: int, end: int):
        """Changes when the rows of the items move (drawn tiles are then redrawn)."""
        return 0

    def tile_complete(self, ref_id: str, start: int, end: int) -> bool:
        """False when [start, end) may still miss items (a drawn tile is then not kept)."""
        return True

    def junctions(self, ref_id: str, start: int, end: int) -> np.ndarray:
        """Splice junctions (introns, N in CIGAR) of the reads that overlap
        [start, end): rows of (start, end, reads on +, reads on -, reads with no
        strand), the strand from the XS / TS tag."""
        ix = self.index(ref_id)
        return _window_junctions([ix] if ix is not None else [], start, end)

    def coverage_peak(self, ref_id: str, start: int, end: int) -> float:
        cov = self.coverage(ref_id, start, end, 256)
        return float(cov.max()) if cov is not None and len(cov) else 0.0

    def reads_visible(self, start: int, end: int) -> bool:
        return self.read_window is None or end - start <= self.read_window

    def find(self, text: str, limit: int = 50) -> list[tuple[str, TrackItem]]:
        """Items whose name contains ``text`` (case-insensitive), for Go to."""
        t = text.lower()
        out = []
        for chrom, ix in self._chroms.items():
            for it in ix.items:
                if t in it.name.lower():
                    out.append((chrom, it))
                    if len(out) >= limit:
                        return out
        return out

    def search(self, text: str, limit: int = 200) -> tuple[list[tuple[str, TrackItem]], int]:
        """Features whose name, type or any attribute (ID, gene_id, product, Note…)
        contains ``text``, case-insensitive: (up to ``limit`` of them, how many in
        all). Names that match come first. Only annotation tracks have features."""
        if self.kind != KIND_ANNOTATION:
            return [], 0
        q = text.strip().lower()
        if not q:
            return [], 0
        by_name: list = []
        other: list = []
        for chrom, ix in getattr(self, "_chroms", {}).items():
            for it in ix.items:
                if q in it.name.lower():
                    by_name.append((chrom, it))
                elif q in it.kind.lower() or any(
                        q in str(v).lower() for k, v in it.info.items()
                        if not str(k).startswith("_")):
                    other.append((chrom, it))
        # exact names first, then names that start with it, then the rest
        by_name.sort(key=lambda ci: (ci[1].name.lower() != q,
                                     not ci[1].name.lower().startswith(q)))
        hits = by_name + other
        return hits[:limit], len(hits)

    def to_json(self) -> dict:
        return {"path": str(self.path), "name": self.name, "settings": dict(self.settings)}


def _open_text(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open(encoding="utf-8", errors="replace")


class AnnotationTrack(Track):
    kind = KIND_ANNOTATION
    format = "annotation"
    GENE_GAP = 2

    def __init__(self, path: Path, name: str | None = None, *,
                 progress=None, cancel=None) -> None:
        super().__init__(path, name)
        from editbrowser.backends import parse_cache

        def _check() -> None:
            if cancel is not None and cancel():
                raise TrackError("Cancelled.")

        def on_read(done: int, total: int) -> None:
            _check()
            if progress is not None and total > 0:
                # leave the last ~15% for folding / indexing
                progress("Reading…", min(0.85, 0.85 * done / total))

        p = self.path
        _check()
        # a big file parsed before (unchanged since): its items, without parsing again
        if progress is not None:
            progress("Reading saved index…", 0.0)
        shown = parse_cache.load(p, "annotation-track")
        if shown is None:
            file_stamp = parse_cache.stamp(p)
            shown = self._parse(p, progress, on_read, cancel, _check)
            # written while the track is already shown; the lists are not changed later
            parse_cache.save_in_background(p, "annotation-track",
                                           {c: list(v) for c, v in shown.items()},
                                           file_stamp)
        _check()
        if progress is not None:
            progress("Indexing…", 0.96)
        self._chroms = {c: ChromIndex(v) for c, v in shown.items()}
        self._gene_rows: dict = {}
        self._gene_base: dict[str, int] = {}
        if progress is not None:
            progress("Done", 1.0)

    @staticmethod
    def _parse(p: Path, progress, on_read, cancel, _check) -> dict[str, list[TrackItem]]:
        """Items to show per sequence, read from the file."""
        from editbrowser.backends.gff_features import parse_annotation

        from editbrowser.backends import genbank

        if genbank.is_genbank(p):
            try:
                feats = genbank.parse_genbank(p, progress=on_read, cancel=cancel)
            except RuntimeError as exc:
                if str(exc) == "Cancelled.":
                    raise TrackError("Cancelled.") from exc
                raise
        elif p.name.lower().endswith(".gz") and not p.name.lower().endswith(".vcf.gz"):
            feats = _parse_gz_annotation(p, progress=on_read, cancel=cancel)
        else:
            try:
                feats = parse_annotation(p, progress=on_read, cancel=cancel)
            except RuntimeError as exc:
                if str(exc) == "Cancelled.":
                    raise TrackError("Cancelled.") from exc
                raise
        _check()
        if not feats:
            if _notes_only(p):
                # results that hold only notes (a BUSCO run where nothing matched
                # a model, domains with no hit): an empty track whose notes the
                # checks read, never an error each time the session opens
                return {}
            raise TrackError(f"No features found in {p.name}.")
        if progress is not None:
            progress("Building gene models…", 0.86)
        by_chrom: dict[str, list[TrackItem]] = {}
        for chrom, item in fold_gene_models(feats):
            by_chrom.setdefault(chrom, []).append(item)
        del feats
        _check()
        # Same idea as the editing track: gene models (+ TEs etc.), not NCBI clutter
        return {c: _annotation_items_for_display(v) for c, v in by_chrom.items()}

    def feature_types(self) -> list[str]:
        seen: dict[str, None] = {}
        for ix in self._chroms.values():
            for it in ix.items:
                seen.setdefault(it.kind, None)
        return list(seen)

    def _rows_of(self, ix: ChromIndex, ref_id: str) -> tuple[list[int], int]:
        """Gene + its transcripts as one block (editing track), else ordinary packing."""
        # whether any item is a gene model part, remembered on the index (every
        # fetch looked at all items of the sequence: 3 ms per draw on a 15k-TE GFF)
        stamp = (id(ix.items), len(ix.items))
        got = getattr(ix, "_gid_seen", None)
        if got is None or got[0] != stamp:
            got = (stamp, any("_gid" in it.info for it in ix.items))
            try:
                ix._gid_seen = got
            except AttributeError:
                pass
        if got[1]:
            return pack_gene_model_rows(ix.items, self._gene_rows, self._gene_base,
                                        gap=self.GENE_GAP)
        return super()._rows_of(ix, ref_id)


def _notes_only(path: Path) -> bool:
    """A GFF3 the app wrote that may have no features: BUSCO results (and the
    BUSCO genes found in the genome) or notes on proteins (##domains lines)."""
    name = path.name.lower()
    if name.endswith((".busco.gff3", ".busco_missing.gff3")):
        return True
    try:
        with open(path, "rb") as fh:
            head = fh.read(1 << 16)
    except OSError:
        return False
    return b"\n##domains" in b"\n" + head


def _parse_gz_annotation(path: Path, progress=None, cancel=None):
    """GFF / GTF / BED compressed with gzip (the plain parsers read text files)."""
    import tempfile

    from editbrowser.backends.gff_features import parse_annotation

    inner = path.name[:-3]
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / inner
        if progress is not None:
            progress(0, 2)   # first half: decompress
        with gzip.open(path, "rb") as src, target.open("wb") as dst:
            while True:
                if cancel is not None and cancel():
                    raise TrackError("Cancelled.")
                chunk = src.read(1 << 20)
                if not chunk:
                    break
                dst.write(chunk)
        if progress is not None:
            progress(1, 2)

        def on_parse(done: int, total: int) -> None:
            if progress is None:
                return
            # second half: parse the decompressed file
            frac = 0.0 if total <= 0 else done / total
            progress(1 + frac, 2)

        return parse_annotation(target, progress=on_parse, cancel=cancel)


def fold_gene_models(feats) -> list[tuple[str, TrackItem]]:
    """GffFeatures → (seqid, item). Exons / CDS / UTRs become blocks of their parent
    transcript (GFF3 ``Parent`` or GTF ``transcript_id``); the rest stay as they are.

    Exons parented straight to a gene (no mRNA line) become one implied transcript —
    same idea as the editing track — so they are not drawn as green exon ticks.
    """
    from editbrowser.backends.gene_models import GENE_TYPES, TRANSCRIPT_TYPES

    parents: dict[tuple[str, str], TrackItem] = {}
    gene_items: dict[tuple[str, str], TrackItem] = {}
    out: list[tuple[str, TrackItem]] = []
    children = []
    for f in feats:
        ftype = str(f.feature_type or "feature")
        attrs = f.attributes or {}
        if ftype.lower() in _CHILD_TYPES:
            children.append(f)
            continue
        item = TrackItem(f.start - 1, f.end, f.strand if f.strand in "+-" else ".",
                         f.label(), ftype, info=dict(attrs))
        low = ftype.lower()
        if low in GENE_TYPES:
            # same tag the editing track uses so gene-block packing applies
            gid = attrs.get("ID") or item.name or f"gene:{f.start}"
            item.info["_gid"] = gid
            gene_items[(f.seqid, gid)] = item
        out.append((f.seqid, item))
        for key in (attrs.get("ID"), attrs.get("transcript_id")):
            if key and low not in GENE_TYPES:
                parents[(f.seqid, key)] = item
    orphans: dict[tuple[str, str], TrackItem] = {}

    def _implied_under_gene(seqid: str, gid: str, f) -> TrackItem | None:
        gitem = gene_items.get((seqid, gid))
        if gitem is None:
            return None
        key = (seqid, f"{gid}.t1")
        t = orphans.get(key)
        if t is None:
            t = TrackItem(f.start - 1, f.end,
                          f.strand if f.strand in "+-" else gitem.strand,
                          f"{gitem.name}.t1" if gitem.name else f"{gid}.t1",
                          "mRNA", info={"ID": f"{gid}.t1", "Parent": gid})
            orphans[key] = t
            out.append((seqid, t))
            parents[key] = t
        t.start, t.end = min(t.start, f.start - 1), max(t.end, f.end)
        if t.strand not in "+-" and f.strand in "+-":
            t.strand = f.strand
        return t

    for f in children:
        attrs = f.attributes or {}
        keys = [k for k in (attrs.get("Parent", "").split(",") + [attrs.get("transcript_id", "")])
                if k]
        targets = [parents[(f.seqid, k)] for k in keys if (f.seqid, k) in parents]
        if not targets and attrs.get("transcript_id"):
            # GTF without transcript lines: build the transcript from its parts
            key = (f.seqid, attrs["transcript_id"])
            t = orphans.get(key)
            if t is None:
                t = TrackItem(f.start - 1, f.end, f.strand if f.strand in "+-" else ".",
                              attrs.get("gene_name") or attrs["transcript_id"], "transcript",
                              info={k: v for k, v in attrs.items() if k != "exon_number"})
                orphans[key] = t
                out.append((f.seqid, t))
            t.start, t.end = min(t.start, f.start - 1), max(t.end, f.end)
            targets = [t]
        if not targets:
            # GFF3 exons / CDS directly under the gene (editing implies one mRNA)
            for k in keys:
                t = _implied_under_gene(f.seqid, k, f)
                if t is not None:
                    targets = [t]
                    break
        if not targets:
            # unmatched child parts are dropped — drawing them as green ticks is what
            # made the normal GFF look broken next to the editing track
            continue
        for t in targets:
            if f.feature_type.lower() == "cds":
                t.thick.append((f.start - 1, f.end))
            else:
                t.blocks.append((f.start - 1, f.end, 0))
    for _c, t in out:
        if t.thick and not t.blocks:
            t.blocks = [(s, e, 0) for s, e in t.thick]
        if t.blocks:
            t.blocks = _merge_blocks(t.blocks)
        t.thick.sort()
        # transcripts under a gene: Parent already set; keep for gene-block packing
        low = (t.kind or "").lower()
        if low in TRANSCRIPT_TYPES or (t.blocks and "Parent" in t.info):
            parent = (t.info.get("Parent") or "").split(",")[0]
            if parent:
                t.info["Parent"] = parent
    return out


def _annotation_items_for_display(items: list[TrackItem]) -> list[TrackItem]:
    """Drop NCBI clutter the gene editor never shows; keep genes, transcripts, TEs."""
    from editbrowser.backends.gene_models import GENE_TYPES, TRANSCRIPT_TYPES

    if not any((it.kind or "").lower() in GENE_TYPES or "_gid" in it.info for it in items):
        return items
    keep: list[TrackItem] = []
    for it in items:
        low = (it.kind or "").lower()
        if low in _SKIP_WITH_GENES or low in _CHILD_TYPES:
            continue
        if low in GENE_TYPES or "_gid" in it.info:
            keep.append(it)
        elif low in TRANSCRIPT_TYPES or it.blocks or it.thick:
            keep.append(it)
        else:
            # TE / repeat / custom types still show beside gene models
            keep.append(it)
    return keep or items


def pack_gene_model_rows(items: list[TrackItem], cache: dict, memory: dict[str, int],
                         gap: int = 2) -> tuple[list[int], int]:
    """Editing-track packing: each gene and its transcripts are one non-overlapping block."""
    got = cache.get(id(items))
    if got is not None:
        return got
    genes = [it for it in items if "_gid" in it.info]
    if not genes:
        rows, n = pack_rows(
            np.fromiter((it.start for it in items), dtype=np.int64, count=len(items)),
            np.fromiter((it.end for it in items), dtype=np.int64, count=len(items)), gap)
        cache[id(items)] = (rows, n)
        return rows, n
    sizes: dict[str, int] = {}
    for it in items:
        if "_gid" not in it.info:
            parent = it.info.get("Parent")
            if parent:
                sizes[parent] = sizes.get(parent, 0) + 1
    # per row: its blocks' starts and ends, sorted. Blocks in one row never overlap,
    # so only the block just before ``b`` can reach ``a`` (a binary search; the
    # linear scan took ~8 s on hg38 chr17's GENCODE genes)
    import bisect

    taken: list[tuple[list[int], list[int]]] = []

    def free(r: int, h: int, a: int, b: int) -> bool:
        for k in range(r, min(r + h, len(taken))):
            starts, ends = taken[k]
            i = bisect.bisect_left(starts, b)
            if i and ends[i - 1] > a:
                return False
        return True

    def put(r: int, h: int, a: int, b: int) -> None:
        while len(taken) < r + h:
            taken.append(([], []))
        for k in range(r, r + h):
            starts, ends = taken[k]
            i = bisect.bisect_left(starts, a)
            starts.insert(i, a)
            ends.insert(i, b)

    base: dict[str, int] = {}
    known = sorted((g for g in genes if g.info["_gid"] in memory),
                   key=lambda g: (memory[g.info["_gid"]], g.start))
    fresh = sorted((g for g in genes if g.info["_gid"] not in memory),
                   key=lambda g: (g.start, g.end))
    for g in known + fresh:
        gid = g.info["_gid"]
        h = 1 + sizes.get(gid, 0)
        a, b = g.start, g.end + gap
        r = memory.get(gid, 0)
        if not free(r, h, a, b):
            r = 0
            while not free(r, h, a, b):
                r += 1
        put(r, h, a, b)
        base[gid] = r
        memory[gid] = r
    # non-gene leftovers (TEs…): pack into free rows below / beside
    other = [it for it in items if "_gid" not in it.info and "Parent" not in it.info]
    other_rows: dict[int, int] = {}
    if other:
        ostarts = np.fromiter((it.start for it in other), dtype=np.int64, count=len(other))
        oends = np.fromiter((it.end for it in other), dtype=np.int64, count=len(other))
        orows, _n = pack_rows(ostarts, oends, gap)
        # shift below the gene blocks so they do not cover gene rows
        shift = len(taken)
        for i, it in enumerate(other):
            other_rows[id(it)] = shift + int(orows[i])
        while len(taken) < shift + max(orows) + 1:
            taken.append(([], []))
    order: dict[str, int] = {}
    rows: list[int] = []
    for it in items:
        if "_gid" in it.info:
            rows.append(base[it.info["_gid"]])
        elif "Parent" in it.info:
            gid = it.info["Parent"]
            k = order.get(gid, 0)
            order[gid] = k + 1
            rows.append(base.get(gid, 0) + 1 + k)
        else:
            rows.append(other_rows.get(id(it), 0))
    n = (max(rows) + 1) if rows else 0
    got = cache[id(items)] = (rows, n)
    return got


def _merge_blocks(blocks: list[tuple[int, int, int]]) -> list[tuple[int, int, int]]:
    blocks = sorted(blocks)
    merged = [list(blocks[0])]
    for s, e, q in blocks[1:]:
        if s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e, q])
    return [tuple(b) for b in merged]



# ---------------------------------------------------------------- RepeatMasker


def _rm_fields(line: str) -> tuple | None:
    """One RepeatMasker hit (.out, or its tab-separated table) as (sequence, start0,
    end, strand, repeat, class/family, info), or None for headers and blank lines.
    The strand column is "+" or "C" in .out; tables often leave it out for "+"."""
    cols = line.split()
    if len(cols) < 13 or not cols[0].replace(".", "", 1).isdigit():
        return None
    try:
        sw = int(float(cols[0]))
        div, dele, ins = float(cols[1]), float(cols[2]), float(cols[3])
        start, end = int(cols[5]), int(cols[6])
    except ValueError:
        return None
    rest = cols[8:]
    strand = "+"
    if rest[0] in ("+", "C"):
        strand = "-" if rest[0] == "C" else "+"
        rest = rest[1:]
    if len(rest) < 4:
        return None
    repeat, family = rest[0], rest[1]
    p1, p2, p3 = (rest[2:5] + ["", "", ""])[:3]
    if strand == "-":      # complement: (left) begin end in the repeat's coordinates
        r_from, r_to, r_left = p3, p2, p1
    else:
        r_from, r_to, r_left = p1, p2, p3
    info = {"Divergence": f"{div:g} %",
            "Deleted": f"{dele:g} %", "Inserted": f"{ins:g} %",
            "In repeat": f"{r_from}–{r_to} {r_left.strip()}".strip(),
            "SW score": str(sw)}
    if len(rest) > 5 and rest[5].isdigit():
        info["RepeatMasker ID"] = rest[5]
    if rest[-1] == "*":
        info["Overlaps a higher-scoring hit"] = "yes"
    return cols[4], start - 1, end, strand, repeat, family, info


def looks_like_repeatmasker(path: Path, lines: int = 20) -> bool:
    """A RepeatMasker .out (or the same table, tab-separated: "SW score  % div. …")."""
    try:
        with _open_text(path) as fh:
            for _ in range(lines):
                line = fh.readline()
                if not line:
                    break
                head = line.strip().lower()
                if not head:
                    continue
                if head.startswith(("sw", "score")) and "div" in head:
                    return True
                return _rm_fields(line) is not None
    except OSError:
        return False
    return False


class RepeatMaskerTrack(AnnotationTrack):
    """RepeatMasker output (.out, or the same table tab-separated): each hit a feature
    named after the repeat, typed by its class/family (coloured by class), with
    divergence, indels, position in the repeat and score on hover."""

    format = "repeatmasker"

    def __init__(self, path: Path, name: str | None = None) -> None:
        Track.__init__(self, path, name)
        by_chrom: dict[str, list[TrackItem]] = {}
        with _open_text(self.path) as fh:
            for line in fh:
                hit = _rm_fields(line)
                if hit is None:
                    continue
                chrom, s, e, strand, repeat, family, info = hit
                if e <= s:
                    continue
                by_chrom.setdefault(chrom, []).append(
                    TrackItem(s, e, strand, repeat, family, info=info))
        if not by_chrom:
            raise TrackError(f"No RepeatMasker hits found in {self.path.name}.")
        counts: dict[str, int] = {}
        for v in by_chrom.values():
            v.sort(key=lambda it: (it.start, it.end))
            for it in v:
                counts[it.kind] = counts.get(it.kind, 0) + 1
        # repeat class/family -> hits in the file (for the track's colour key)
        self.kind_counts = counts
        self._chroms = {c: ChromIndex(v) for c, v in by_chrom.items()}

# ---------------------------------------------------------------- PAF


_CS_TOKEN = re.compile(r"(=[ACGTNacgtn]+|:[0-9]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+|~[a-z]{2}[0-9]+[a-z]{2})")


def parse_paf_record(line: str) -> tuple[str, TrackItem] | None:
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 12:
        return None
    try:
        qlen = int(cols[1])
        qs, qe = int(cols[2]), int(cols[3])
        ts, te = int(cols[7]), int(cols[8])
        nmatch, alen, mapq = int(cols[9]), int(cols[10]), int(cols[11])
    except ValueError:
        return None
    tags = {}
    for t in cols[12:]:
        if len(t) > 5 and t[2] == ":" and t[4] == ":":
            tags[t[:2]] = t[5:]
    item = TrackItem(ts, te, cols[4], cols[0], "alignment",
                     score=nmatch / alen if alen else None, mapq=mapq,
                     secondary=tags.get("tp", "P") not in ("P", "I"),
                     info={"query length": qlen, "query": f"{qs + 1:,}–{qe:,}",
                           "matches": nmatch, "aligned": alen},
                     cs=tags.get("cs", ""))
    if "NM" in tags:
        item.info["edit distance"] = int(tags["NM"])
    head, tail = qs, qlen - qe          # unaligned query ends (minimap2 clips them)
    clip = (head, tail) if cols[4] == "+" else (tail, head)
    if clip != (0, 0):
        item.info["_clip"] = clip
    return cols[5], item


def cs_details(item: TrackItem) -> None:
    """Mismatches, deletions (as blocks) and insertions from a cs tag, once.

    ``~`` introns are recorded on ``_nst`` (same as CIGAR N) so Highlight gap can
    draw them as splices; ``-`` deletions stay deletions. Sets ``_nst`` even when
    empty so a size heuristic does not re-label large cs deletions as splices.
    """
    if item.mism is not None:
        return
    item.mism = []
    if not item.cs:
        return
    pos = item.start
    blocks: list[tuple[int, int, int]] = []
    block_start = pos
    splice_starts: list[int] = []
    for tok in _CS_TOKEN.findall(item.cs):
        op, body = tok[0], tok[1:]
        if op == "=":
            pos += len(body)
        elif op == ":":
            pos += int(body)
        elif op == "*":
            item.mism.append((pos, body[1].upper()))
            pos += 1
        elif op == "+":
            item.ins.append(pos)
            item.info.setdefault("_ins", []).append((pos, len(body)))
        elif op in "-~":
            n = len(body) if op == "-" else int(body[2:-2])
            if pos > block_start:
                blocks.append((block_start, pos, 0))
            if op == "~":
                splice_starts.append(pos)
            pos += n
            block_start = pos
    if pos > block_start:
        blocks.append((block_start, pos, 0))
    if len(blocks) > 1:
        item.blocks = blocks
    try:
        item._nst = frozenset(splice_starts)
    except AttributeError:
        pass


class PafTrack(Track):
    format = "paf"

    def __init__(self, path: Path, name: str | None = None) -> None:
        super().__init__(path, name)
        by_chrom: dict[str, list[TrackItem]] = {}
        with _open_text(self.path) as fh:
            for line in fh:
                rec = parse_paf_record(line)
                if rec is not None:
                    by_chrom.setdefault(rec[0], []).append(rec[1])
        if not by_chrom:
            raise TrackError(f"No alignments found in {self.path.name} (not a PAF file?).")
        self._chroms = {c: ChromIndex(v) for c, v in by_chrom.items()}


# ---------------------------------------------------------------- BLAST

BLAST_DEFAULT_COLUMNS = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
                         "qstart", "qend", "sstart", "send", "evalue", "bitscore"]


def looks_like_blast_table(path: Path, lines: int = 20) -> bool:
    try:
        with _open_text(path) as fh:
            for _ in range(lines):
                line = fh.readline()
                if not line:
                    break
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 12:
                    return False
                float(cols[2])
                [int(c) for c in cols[6:10]]
                float(cols[10])
                return True
    except (OSError, ValueError):
        return False
    return False


class BlastTrack(Track):
    """BLAST tabular output. ``genome_side`` says which column holds the reference
    sequence: ``subject`` (TEs searched against a genome; the default), ``query``,
    or ``auto`` (whichever side's names match ``reference_names``)."""

    format = "blast"

    def __init__(self, path: Path, name: str | None = None, *, genome_side: str = "auto",
                 reference_names: Iterable[str] = ()) -> None:
        super().__init__(path, name)
        cols_names = list(BLAST_DEFAULT_COLUMNS)
        rows: list[list[str]] = []
        with _open_text(self.path) as fh:
            for line in fh:
                if line.startswith("#"):
                    if line.lower().startswith("# fields:"):
                        cols_names = _blast_fields(line)
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) >= 12:
                    rows.append(cols)
        if not rows:
            raise TrackError(f"No hits found in {self.path.name} (not BLAST tabular output?).")
        col = {n: i for i, n in enumerate(cols_names)}
        need = ("qseqid", "sseqid", "pident", "qstart", "qend", "sstart", "send")
        if any(k not in col for k in need):
            col = {n: i for i, n in enumerate(BLAST_DEFAULT_COLUMNS)}
        side = genome_side
        if side == "auto":
            refs = set(reference_names)
            subj = sum(1 for r in rows[:2000] if r[col["sseqid"]] in refs)
            qry = sum(1 for r in rows[:2000] if r[col["qseqid"]] in refs)
            side = "query" if qry > subj else "subject"
        self.genome_side = side
        on, other = ("sseqid", "qseqid") if side == "subject" else ("qseqid", "sseqid")
        s_key, e_key = ("sstart", "send") if side == "subject" else ("qstart", "qend")
        o_s, o_e = ("qstart", "qend") if side == "subject" else ("sstart", "send")
        by_chrom: dict[str, list[TrackItem]] = {}
        for r in rows:
            try:
                a, b = int(r[col[s_key]]), int(r[col[e_key]])
                oa, ob = int(r[col[o_s]]), int(r[col[o_e]])
                pident = float(r[col["pident"]])
            except (ValueError, IndexError):
                continue
            rev = (a > b) != (oa > ob)
            s, e = min(a, b) - 1, max(a, b)
            info = {"hit on": f"{min(oa, ob):,}–{max(oa, ob):,}",
                    "identity": f"{pident:.1f}%"}
            for k in ("length", "evalue", "bitscore", "mismatch", "gapopen"):
                if k in col and col[k] < len(r):
                    info[k] = r[col[k]]
            by_chrom.setdefault(r[col[on]], []).append(
                TrackItem(s, e, "-" if rev else "+", r[col[other]], "alignment",
                          score=pident / 100.0, info=info))
        self._chroms = {c: ChromIndex(v) for c, v in by_chrom.items()}


def _blast_fields(line: str) -> list[str]:
    names = {"query acc.ver": "qseqid", "query id": "qseqid", "subject acc.ver": "sseqid",
             "subject id": "sseqid", "% identity": "pident", "alignment length": "length",
             "mismatches": "mismatch", "gap opens": "gapopen", "q. start": "qstart",
             "q. end": "qend", "s. start": "sstart", "s. end": "send", "evalue": "evalue",
             "bit score": "bitscore"}
    fields = line.split(":", 1)[1].split(",")
    return [names.get(f.strip().lower(), f.strip().lower()) for f in fields]


# ---------------------------------------------------------------- SAM / BAM

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
_CIGAR_OPS = "MIDNSHP=X"


def cigar_layout(pos: int, ops: Iterable[tuple[str, int]]) -> tuple[int, list, list[int], int]:
    """(end, blocks (ref_start, ref_end, query_offset), insertion positions, matched bases)."""
    ref = pos
    q = 0
    blocks: list[tuple[int, int, int]] = []
    ins: list[int] = []
    aligned = 0
    for op, n in ops:
        if op in "M=X":
            if blocks and blocks[-1][1] == ref and blocks[-1][2] + (ref - blocks[-1][0]) == q:
                s0, _e0, q0 = blocks[-1]
                blocks[-1] = (s0, ref + n, q0)
            else:
                blocks.append((ref, ref + n, q))
            ref += n
            q += n
            aligned += n
        elif op == "I":
            ins.append(ref)
            q += n
        elif op == "S":
            q += n
        elif op in "DN":
            ref += n
    return ref, blocks, ins, aligned


def cigar_extras(pos: int, ops) -> tuple[list[tuple[int, int]], tuple[int, int]]:
    """(insertions as (reference position, length), (left, right) soft-clip lengths)."""
    ins: list[tuple[int, int]] = []
    ref = pos
    left = right = 0
    seen_aligned = False
    for op, n in ops:
        if op in "M=XDN":
            ref += n
            seen_aligned = True
        elif op == "I":
            ins.append((ref, n))
        elif op == "S":
            if seen_aligned:
                right += n
            else:
                left += n
    return ins, (left, right)


def _nm_identity(nm: int | None, aligned: int, ins_dels: int) -> float | None:
    if nm is None or aligned + ins_dels <= 0:
        return None
    return max(0.0, 1.0 - nm / (aligned + ins_dels))


def parse_read_groups(header_lines: Iterable[str]) -> dict[str, dict[str, str]]:
    """@RG lines of a SAM header -> {ID: {SM: …, LB: …}}."""
    groups: dict[str, dict[str, str]] = {}
    for line in header_lines:
        if not line.startswith("@RG"):
            continue
        fields = dict(f.split(":", 1) for f in line.rstrip("\n").split("\t")[1:] if ":" in f)
        if "ID" in fields:
            groups[fields.pop("ID")] = fields
    return groups


def parse_sam_record(line: str, keep_seq: bool = True) -> tuple[str, TrackItem] | None:
    if not line or line.startswith("@"):
        return None
    cols = line.rstrip("\n").split("\t")
    if len(cols) < 11:
        return None
    try:
        flag = int(cols[1])
        pos = int(cols[3]) - 1
        mapq = int(cols[4])
    except ValueError:
        return None
    if flag & 4 or cols[2] == "*" or cols[5] == "*":
        return None
    ops = [(op, int(n)) for n, op in _CIGAR.findall(cols[5])]
    end, blocks, ins, aligned = cigar_layout(pos, ops)
    tags = {t[:2]: t[5:] for t in cols[11:] if len(t) > 5}
    indel = sum(n for op, n in ops if op in "ID")
    nm = int(tags["NM"]) if "NM" in tags and tags["NM"].lstrip("-").isdigit() else None
    item = TrackItem(pos, end, "-" if flag & 16 else "+", cols[0], "alignment",
                     score=_nm_identity(nm, aligned, indel), mapq=mapq,
                     secondary=bool(flag & 0x900),
                     info={"flag": flag, "cigar": cols[5] if len(cols[5]) < 60 else
                           cols[5][:57] + "…",
                           "_rnext": cols[2] if cols[6] == "=" else cols[6],
                           "_pnext": int(cols[7]) - 1 if cols[7].isdigit() else -1,
                           "_tlen": int(cols[8]) if cols[8].lstrip("-").isdigit() else 0,
                           "_tags": {t[:2]: t[5:] for t in cols[11:] if len(t) > 5}},
                     blocks=blocks if len(blocks) > 1 or (blocks and blocks[0][2]) else [],
                     ins=ins, seq=cols[9] if keep_seq and cols[9] != "*" else "")
    if not item.blocks and blocks:
        item.blocks = blocks
    _put_extras(item, pos, ops, cols[10] if keep_seq and cols[10] != "*" else None)
    return cols[2], item


def _put_extras(item: TrackItem, pos: int, ops, qual) -> None:
    """Insertion lengths, soft clips and base qualities (only when present)."""
    ins, clip = cigar_extras(pos, ops)
    if any(n > 1 for _p, n in ins):
        item.info["_ins"] = ins
    if clip != (0, 0):
        item.info["_clip"] = clip
    if qual:
        item.info["_qual"] = qual


def mismatches_against(item: TrackItem, reference: str, start: int, end: int, *,
                       offsets: bool = False) -> list[tuple]:
    """Bases of ``item`` differing from ``reference`` within [start, end): (position,
    base), or (position, base, query offset or -1) with ``offsets``."""
    if item.mism is not None and not item.seq:
        hits = [m for m in item.mism if start <= m[0] < end]
        return [(m[0], m[1], -1) for m in hits] if offsets else hits
    if isinstance(item, BamItem):
        return _bam_mismatches(item, reference, start, end, offsets)
    if not item.seq or not reference:
        return []
    refb = _reference_codes(reference)
    seqb = np.frombuffer(item.seq.upper().encode("ascii", "replace"), dtype=np.uint8)
    n_ref = len(refb)
    out = []
    for s, e, q in item.blocks or [(item.start, item.end, 0)]:
        lo, hi = max(s, start), min(e, end, n_ref)
        if hi <= lo:
            continue
        k0 = q + lo - s
        k1 = min(k0 + hi - lo, len(seqb))
        if k1 <= k0:
            continue
        qa = seqb[k0:k1]
        ra = refb[lo:lo + (k1 - k0)]
        hit = np.nonzero((qa != ra) & (qa != 78) & (ra != 78))[0]
        for j in hit.tolist():
            base = chr(qa[j])
            out.append((lo + j, base, k0 + j) if offsets else (lo + j, base))
    return out


def _bam_mismatches(item, reference: str, start: int, end: int, offsets: bool) -> list:
    """A BAM read's differences, worked out once for the whole read (per reference)
    and then cut to [start, end). Tiles and frames ask for them again and again."""
    cached = item._mm
    if cached is None or cached[0] is not reference:
        full = _scan_mismatches(item, reference) if reference else []
        cached = item._mm = (reference, full, [m[0] for m in full])
    _ref, full, pos = cached
    if not full:
        return []
    i, j = bisect_left(pos, start), bisect_left(pos, end)
    hits = full[i:j]
    return hits if offsets else [(m[0], m[1]) for m in hits]


def prime_mismatches(items, reference: str) -> None:
    """Work out the differences of many BAM reads in one numpy pass (a tile's reads
    one by one spent most of their time in per-read numpy calls). Same result as
    ``_scan_mismatches``, kept on each read."""
    if not reference:
        return
    todo = [it for it in items if isinstance(it, BamItem)
            and (it._mm is None or it._mm[0] is not reference)]
    if not todo:
        return
    if _RS is not None:
        rec = _RS.Record
        fast = [it for it in todo if type(it.seg) is rec]
        if fast:
            got = _RS.mismatches([it.seg for it in fast], _reference_codes(reference))
            for it, (full, pos) in zip(fast, got):
                it._mm = (reference, full, pos)
            if len(fast) == len(todo):
                return
            todo = [it for it in todo if type(it.seg) is not rec]
    ref_up = _reference_upper(reference)
    n_ref = len(ref_up)
    owner, rpos, qpos, size = [], [], [], []
    qparts, rparts = [], []
    for i, it in enumerate(todo):
        seq = it.seq
        n_q = len(seq)
        if not n_q:
            continue
        for s_, e_, q in it.blocks or [(it.start, it.end, 0)]:
            n = min(min(e_, n_ref) - s_, n_q - q)
            if n > 0:
                owner.append(i)
                rpos.append(s_)
                qpos.append(q)
                size.append(n)
                qparts.append(seq[q:q + n])
                rparts.append(ref_up[s_:s_ + n])
    found: dict = {}
    if size:
        qa = np.frombuffer("".join(qparts).upper().encode("ascii", "replace"),
                           dtype=np.uint8)
        ra = np.frombuffer("".join(rparts).encode("ascii", "replace"), dtype=np.uint8)
        hit = np.nonzero((qa != ra) & (qa != 78) & (ra != 78))[0]
        if len(hit):
            first = np.zeros(len(size), dtype=np.int64)
            np.cumsum(np.asarray(size[:-1], dtype=np.int64), out=first[1:])
            seg = np.searchsorted(first, hit, side="right") - 1
            step = hit - first[seg]
            who = np.asarray(owner, dtype=np.int64)[seg].tolist()
            pos = (np.asarray(rpos, dtype=np.int64)[seg] + step).tolist()
            off = (np.asarray(qpos, dtype=np.int64)[seg] + step).tolist()
            base = [chr(c) for c in qa[hit].tolist()]
            for w, p_, b_, k_ in zip(who, pos, base, off):
                found.setdefault(w, []).append((p_, b_, k_))
    for i, it in enumerate(todo):
        got = found.get(i)
        if got is None:
            it._mm = (reference, [], [])
        else:
            got.sort()
            it._mm = (reference, got, [m[0] for m in got])


_REF_UPPER: list = [None, None]      # (reference str, its upper-case str)


def _reference_upper(reference: str) -> str:
    if _REF_UPPER[0] is not reference:
        _REF_UPPER[0] = reference
        _REF_UPPER[1] = reference.upper().encode("ascii", "replace").decode("ascii")
    return _REF_UPPER[1]


def _scan_mismatches(item, reference: str) -> list[tuple]:
    seq = item.seq
    if not seq:
        return []
    refb = _reference_codes(reference)
    seqb = np.frombuffer(seq.upper().encode("ascii", "replace"), dtype=np.uint8)
    n_ref = len(refb)
    out = []
    for s, e, q in item.blocks or [(item.start, item.end, 0)]:
        lo, hi = s, min(e, n_ref)
        if hi <= lo:
            continue
        k0 = q
        k1 = min(k0 + hi - lo, len(seqb))
        if k1 <= k0:
            continue
        qa = seqb[k0:k1]
        ra = refb[lo:lo + (k1 - k0)]
        hit = np.nonzero((qa != ra) & (qa != 78) & (ra != 78))[0]
        for j in hit.tolist():
            out.append((lo + j, chr(qa[j]), k0 + j))
    out.sort()
    return out


_REF_CODES: list = [None, None]      # (reference str, its upper-case bytes)


def _reference_codes(reference: str) -> np.ndarray:
    if _REF_CODES[0] is not reference:
        _REF_CODES[0] = reference
        _REF_CODES[1] = np.frombuffer(reference.upper().encode("ascii", "replace"),
                                      dtype=np.uint8)
    return _REF_CODES[1]


# BAM


def pysam_available() -> bool:
    try:
        import pysam  # noqa: F401
    except Exception:  # noqa: BLE001 - missing or broken build
        return False
    return True


def bam_index_path(path: Path) -> Path | None:
    for cand in (path.with_name(path.name + ".bai"), path.with_suffix(".bai"),
                 path.with_name(path.name + ".csi"), path.with_name(path.name + ".crai")):
        if cand.is_file():
            return cand
    return None


def rust_reads_bam(path: Path) -> bool:
    """An indexed BAM (not CRAM) that the compiled reader reads by region on its own,
    so pysam is not needed for it (Windows, where pysam does not install)."""
    path = Path(path)
    ix = bam_index_path(path)
    return (_RS is not None and path.suffix.lower() != ".cram" and ix is not None
            and ix.suffix.lower() in (".bai", ".csi"))


def _bam_header_text(path: Path) -> str:
    """The SAM header text of a BAM (BGZF is gzip, so the standard library reads it)."""
    import gzip
    import struct

    try:
        with gzip.open(path, "rb") as fh:
            if fh.read(4) != b"BAM\1":
                return ""
            (n,) = struct.unpack("<i", fh.read(4))
            return fh.read(max(0, min(n, 64 << 20))).split(b"\0", 1)[0].decode(
                "utf-8", "replace")
    except (OSError, EOFError, struct.error):
        return ""


def _header_read_groups(text: str) -> dict:
    """{ID: {tag: value}} of the @RG lines of a SAM header."""
    out: dict = {}
    for line in text.splitlines():
        if not line.startswith("@RG\t"):
            continue
        tags = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
        rid = tags.pop("ID", None)
        if rid is not None:
            out[str(rid)] = tags
    return out


def _bai_mapped_counts(ix: Path) -> dict[int, int]:
    """Mapped reads per sequence number, from a .bai's metadata bins (as
    ``samtools idxstats`` reads them); empty for a .csi or a damaged index."""
    import struct

    out: dict[int, int] = {}
    if ix.suffix.lower() != ".bai":
        return out
    try:
        data = ix.read_bytes()
        if data[:4] != b"BAI\1":
            return out
        p = 4
        (n_ref,) = struct.unpack_from("<i", data, p)
        p += 4
        for tid in range(n_ref):
            (n_bin,) = struct.unpack_from("<i", data, p)
            p += 4
            for _ in range(n_bin):
                b, n_chunk = struct.unpack_from("<Ii", data, p)
                p += 8
                if b == 37450 and n_chunk == 2:
                    mapped, _unmapped = struct.unpack_from("<QQ", data, p + 16)
                    out[tid] = int(mapped)
                p += 16 * n_chunk
            (n_intv,) = struct.unpack_from("<i", data, p)
            p += 4 + 8 * n_intv
    except (OSError, struct.error):
        return {}
    return out


#: bin of the coverage bigWig: one value per 50 bp is finer than a screen pixel at
#: a 100 kb view (well inside ``BAM_READ_WINDOW``) over ~1,500 px
COVERAGE_BIN = 50


def is_bam_coverage_bigwig(track) -> bool:
    """A BAM's coverage bigWig (``<name>_rv.bw``, or the older ``<name>.bam.bw``)."""
    return (getattr(track, "kind", None) == KIND_SIGNAL
            and Path(str(getattr(track, "path", ""))).name.endswith(("_rv.bw", ".bam.bw")))


def bam_bigwig_path(path: Path) -> Path:
    """The coverage bigWig of a BAM / CRAM: ``<name>_rv.bw`` beside it (sample.bam →
    sample_rv.bw)."""
    path = Path(path)
    return path.with_name(path.stem + "_rv.bw")


def bam_junctions_path(path: Path) -> Path:
    """Splice junctions of an RNA-seq BAM, found while building its coverage:
    ``<name>_rv.junctions.bed`` beside it."""
    path = Path(path)
    return path.with_name(path.stem + "_rv.junctions.bed")


def _early_bigwig_paths(path: Path) -> list[Path]:
    """Names the coverage files had for a day (``sample.bam.bw``,
    ``sample.bam.junctions.bed``): still read, replaced on the next build."""
    path = Path(path)
    return [path.with_name(path.name + ".bw"), path.with_name(path.name + ".junctions.bed")]


#: the old name of the coverage file (now the bigWig)
coverage_cache_path = bam_bigwig_path


def _legacy_cache_path(path: Path) -> Path:
    """Coverage + junctions in one file, as written before the bigWig (still read)."""
    path = Path(path)
    return path.with_name(path.name + ".rvcov.npz")


def _bam_hardlinks(path: Path) -> list[Path]:
    """BAM / CRAM paths in the same folder that are the same file (hard links)."""
    path = Path(path)
    try:
        st = path.stat()
    except OSError:
        return [path]
    out: list[Path] = []
    try:
        for p in path.parent.iterdir():
            if p.suffix.lower() not in (".bam", ".cram"):
                continue
            try:
                s = p.stat()
            except OSError:
                continue
            if s.st_ino == st.st_ino and s.st_dev == st.st_dev:
                out.append(p)
    except OSError:
        return [path]
    return out or [path]


def _share_cache_with_hardlinks(path: Path, cache: Path,
                                namer: Callable[[Path], Path] | None = None) -> None:
    """Give each hard-linked BAM its own cache name (same bytes); ``namer`` gives
    a BAM's cache path (default: the coverage bigWig)."""
    import os
    import shutil

    namer = namer or bam_bigwig_path
    for sib in _bam_hardlinks(path):
        dest = namer(sib)
        try:
            if dest.resolve() == cache.resolve():
                continue
        except OSError:
            if dest == cache:
                continue
        try:
            if dest.exists():
                dest.unlink()
            os.link(cache, dest)
        except OSError:
            try:
                shutil.copy2(cache, dest)
            except OSError:
                pass


def _junc_key(chrom: str) -> str:
    return f"__junc__{chrom}"


def _add_junction(store: dict, chrom: str, start: int, end: int, strand: int) -> None:
    """Accumulate one splice into store[chrom][(start, end)] = [+, -, ?]."""
    bucket = store.setdefault(chrom, {})
    key = (int(start), int(end))
    counts = bucket.get(key)
    if counts is None:
        counts = bucket[key] = [0, 0, 0]
    counts[min(2, max(0, int(strand)))] += 1


def _junction_arrays(store: dict) -> dict[str, np.ndarray]:
    """chrom → (N, 5) int64 rows of (start, end, +, -, ?)."""
    out: dict[str, np.ndarray] = {}
    for chrom, bucket in store.items():
        if not bucket:
            out[chrom] = np.zeros((0, 5), dtype=np.int64)
            continue
        rows = [[s, e, c[0], c[1], c[2]] for (s, e), c in bucket.items()]
        out[chrom] = np.asarray(rows, dtype=np.int64)
    return out


def _strand_from_pysam(aln) -> int:
    """0 +, 1 −, 2 unknown — same codes as ``item_junctions``."""
    for tag in ("XS", "TS"):
        if aln.has_tag(tag):
            v = aln.get_tag(tag)
            strand = 0 if v == "+" else 1 if v == "-" else 2
            if tag == "TS" and aln.is_reverse and strand < 2:
                strand = 1 - strand
            return strand
    return 2


_LAZY_READ_BYTES = 150    # a packed read's record and arrays, besides its bases
_ITEM_BYTES = 700         # a read made into a Python object (and what is drawn from it)


def _reads_bytes(items, starts=None, ends=None) -> int:
    """About how much memory a list of reads takes: ~700 bytes each (the read, its
    record and what is worked out from it) plus ~2 bytes per aligned base (bases and
    qualities: long reads are mostly that)."""
    n = len(items) if items is not None else 0
    if not n:
        return 0
    memo = getattr(items, "_memo", None)
    if memo is not None and starts is None:
        # a compiled tile (_LazyReads): its reads stay packed records (measured ~400
        # bytes for a 150 bp read, bases and qualities included) until drawn; only
        # the reads made into Python objects (``_memo``) take the full ~700 more.
        # Counting every read at 700 filled the budget at about a third of it, so
        # eight RNA-seq tracks dropped and re-read their tiles on every zoom step.
        cols = items.cols
        if cols is not None and len(cols[0]) == n:
            return (_LAZY_READ_BYTES * n + 2 * int(np.subtract(cols[1], cols[0]).sum())
                    + _ITEM_BYTES * len(memo))
    if starts is None:
        cols = getattr(items, "cols", None)
        if cols is not None and len(cols[0]) == n:
            starts, ends = cols[0], cols[1]
    if starts is not None and len(starts) == n:
        return 700 * n + 2 * int(np.subtract(ends, starts).sum())
    return 1500 * n


class _ReadMemory:
    """One budget for the decoded reads of every BAM track together: past it, the
    tile used longest ago (in any track) is let go. Six deep tracks each keeping up
    to 800,000 reads took 8 GB."""

    def __init__(self, budget: int) -> None:
        import threading
        import weakref

        self.budget = budget
        self.total = 0
        self.clock = 0
        self.lock = threading.RLock()
        self.caches = weakref.WeakSet()

    def tick(self) -> int:
        self.clock += 1
        return self.clock

    def shrink(self, keep) -> None:
        """Drop least recently used tiles until under budget (never ``keep``)."""
        while self.total > self.budget:
            best = None
            for cache in list(self.caches):
                for key in cache._data:
                    if cache is keep[0] and key == keep[1]:
                        continue
                    tk = cache._ticks.get(key, 0)
                    if best is None or tk < best[0]:
                        best = (tk, cache, key)
                    break                 # the first is the oldest of that cache
            if best is None:
                return
            best[1]._drop(best[2])


READ_CACHE_BYTES = 800_000_000      # decoded reads kept, all BAM tracks together
_READ_MEMORY = _ReadMemory(READ_CACHE_BYTES)


class _WindowCache:
    """Least recently used entries, at most ``size`` of them and, when ``max_reads``
    is set, at most that many reads in all (an entry is ``(reads, ...)``): many
    shallow tiles fit for a wide view, while deep tiles (each up to BAM_FETCH_LIMIT
    reads) still cannot fill the memory. With ``pool`` (a ``_ReadMemory``), every
    cache sharing it also stays under its byte budget together."""

    def __init__(self, size: int = 6, max_reads: int | None = None,
                 pool: _ReadMemory | None = None) -> None:
        import threading

        self._data: OrderedDict = OrderedDict()
        self.size = size
        self.max_reads = max_reads
        self._reads = 0
        self.pool = pool
        self._ticks: dict = {}
        self._bytes: dict = {}
        self._memo_seen: dict = {}
        self._lock = pool.lock if pool is not None else threading.RLock()
        if pool is not None:
            with self._lock:
                pool.caches.add(self)

    @staticmethod
    def _weight(value) -> int:
        try:
            return len(value[0])
        except (TypeError, IndexError, KeyError):
            return 0

    def get(self, key):
        with self._lock:
            if key in self._data:
                self._data.move_to_end(key)
                value = self._data[key]
                if self.pool is not None:
                    self._ticks[key] = self.pool.tick()
                    self._recount(key, value)
                return value
            return None

    def _recount(self, key, value) -> None:
        """A compiled tile grows as its reads are drawn (Python objects made): keep
        its share of the pool up to date (the next put lets go of the oldest)."""
        try:
            items = value[0]
            memo = items._memo
        except (AttributeError, TypeError, IndexError, KeyError):
            return
        seen = self._memo_seen.get(key, 0)
        grown = len(memo) - seen
        if grown > 64:
            b = grown * _ITEM_BYTES
            self._memo_seen[key] = len(memo)
            self._bytes[key] = self._bytes.get(key, 0) + b
            self.pool.total += b

    def _drop(self, key) -> None:
        gone = self._data.pop(key, None)
        if gone is None:
            return
        self._reads -= self._weight(gone)
        self._ticks.pop(key, None)
        self._memo_seen.pop(key, None)
        b = self._bytes.pop(key, 0)
        if self.pool is not None:
            self.pool.total -= b

    def clear(self) -> None:
        with self._lock:
            for key in list(self._data):
                self._drop(key)

    def put(self, key, value) -> None:
        with self._lock:
            if key in self._data:
                self._drop(key)
            self._data[key] = value
            self._reads += self._weight(value)
            if self.pool is not None:
                try:
                    b = _reads_bytes(value[0])
                except (TypeError, IndexError, KeyError):
                    b = 0
                self._bytes[key] = b
                memo = getattr(value[0] if isinstance(value, tuple) and value else None,
                               "_memo", None)
                self._memo_seen[key] = len(memo) if memo is not None else 0
                self._ticks[key] = self.pool.tick()
                self.pool.total += b
            while len(self._data) > 1 and (
                    len(self._data) > self.size
                    or (self.max_reads is not None and self._reads > self.max_reads)):
                self._drop(next(iter(self._data)))
            if self.pool is not None:
                self.pool.shrink((self, key))

    def __del__(self) -> None:
        pool = getattr(self, "pool", None)
        if pool is not None:
            try:
                pool.total -= sum(self._bytes.values())
            except Exception:  # noqa: BLE001, S110 - shutting down
                pass


def _pack_right(starts, ends, last_end: list[int], first_start: list[int],
                gap: int = 2) -> list[int]:
    """IGV pack into existing rows from each row's end, then new rows."""
    rows, le, fs = require_rust().pack_right(_i64(starts), _i64(ends), last_end,
                                             first_start, gap)
    last_end[:] = le
    first_start[:] = fs
    return rows


def _pack_left(starts, ends, last_end: list[int], first_start: list[int],
               gap: int = 2) -> list[int]:
    """Mirror of ``_pack_right`` for reads added on the left of the used rows."""
    rows, le, fs = require_rust().pack_left(_i64(starts), _i64(ends), last_end,
                                            first_start, gap)
    last_end[:] = le
    first_start[:] = fs
    return rows


def _pack_right_pairs(items, starts, ends, last_end: list[int], first_start: list[int],
                      placed: dict, chrom: str | None, gap: int = 2) -> list[int]:
    """``_pack_right`` for "view as pairs": a read whose mate lies to its right keeps
    the row free up to the mate, and the mate then takes that row."""
    import heapq

    free = [(le + gap, r) for r, le in enumerate(last_end)]
    heapq.heapify(free)
    spare: list[int] = []
    rows = []
    for it, s_, e_ in zip(items, starts.tolist(), ends.tolist()):
        span = _pair_span(it, chrom)
        if span is not None and span[0] in placed:
            r = placed.pop(span[0])
            rows.append(r)
            last_end[r] = max(last_end[r], e_)
            continue
        while free and free[0][0] <= s_:
            heapq.heappush(spare, heapq.heappop(free)[1])
        if spare:
            r = heapq.heappop(spare)
        else:
            r = len(last_end)
            last_end.append(e_)
            first_start.append(s_)
        end = e_
        if span is not None and span[1] >= s_:
            end = max(e_, span[2])
            placed[span[0]] = r
        last_end[r] = max(last_end[r], end)
        rows.append(r)
        heapq.heappush(free, (end + gap, r))
    return rows


def _pack_left_pairs(items, starts, ends, last_end: list[int], first_start: list[int],
                     placed: dict, chrom: str | None, gap: int = 2) -> list[int]:
    """Mirror of ``_pack_right_pairs`` for tiles added on the left."""
    import heapq

    s_list, e_list = starts.tolist(), ends.tolist()
    free = [(-(fs - gap), r) for r, fs in enumerate(first_start)]
    heapq.heapify(free)
    spare: list[int] = []
    rows = [0] * len(s_list)
    for i in sorted(range(len(s_list)), key=lambda k: -e_list[k]):
        it, s_, e_ = items[i], s_list[i], e_list[i]
        span = _pair_span(it, chrom)
        if span is not None and span[0] in placed:
            r = placed.pop(span[0])
            if first_start[r] >= e_ + gap or first_start[r] >= s_:
                rows[i] = r
                first_start[r] = min(first_start[r], s_)
                continue
        while free and -free[0][0] >= e_:
            heapq.heappush(spare, heapq.heappop(free)[1])
        if spare:
            r = heapq.heappop(spare)
        else:
            r = len(first_start)
            last_end.append(e_)
            first_start.append(s_)
        start = s_
        if span is not None and span[1] < s_:
            start = min(s_, span[1])
            placed[span[0]] = r
        first_start[r] = min(first_start[r], start)
        rows[i] = r
        heapq.heappush(free, (-(start - gap), r))
    return rows


class _FixedRows:
    """Rows of every read a sequence shows, worked out once from all its reads
    (``BamFile.fixed_rows``): long reads longest first, each in the lowest row free
    over its whole span (on top, as in IGV), short reads in file order. A read's
    row never depends on where the view is, so scrolling, stopping and jumping show
    the same rows and no read ever moves."""

    def __init__(self, offs, starts, ends, rows, n_rows: int, longest_first: bool) -> None:
        self.offs = np.asarray(offs, dtype=np.int64)    # index of each tile's first read
        self.n_rows = int(n_rows)
        self.longest_first = bool(longest_first)
        # 2 bytes a read (deep short reads: millions of them per sequence); the reads
        # of a tile are told apart from others by their count and position sums
        self.rows = np.asarray(rows).astype(np.uint16 if self.n_rows < 65535 else np.int32)
        self._sums = np.zeros((max(0, len(self.offs) - 1), 2), dtype=np.int64)
        for c, arr in enumerate((starts, ends)):
            cs = np.concatenate(([0], np.cumsum(np.asarray(arr, dtype=np.int64))))
            self._sums[:, c] = cs[self.offs[1:]] - cs[self.offs[:-1]]

    def rows_for(self, t: int, ix) -> list[int] | None:
        """The rows of tile ``t``'s reads (in the tile's order); None when the tile
        holds other reads than were laid out (then rows are packed as they come)."""
        n = len(ix)
        if t < 0 or t + 1 >= len(self.offs):
            return [] if n == 0 else None
        a, b = int(self.offs[t]), int(self.offs[t + 1])
        if b - a != n:
            return None
        if n and (int(self._sums[t, 0]) != int(np.sum(ix.starts, dtype=np.int64))
                  or int(self._sums[t, 1]) != int(np.sum(ix.ends, dtype=np.int64))):
            return None
        return self.rows[a:b].tolist()


_FIXED_POOL = None


def _fixed_pool():
    """One thread lays out the fixed rows of every BAM (a sequence at a time: each
    reads its whole sequence once, the file decompressed on all cores)."""
    global _FIXED_POOL
    if _FIXED_POOL is None:
        from concurrent.futures import ThreadPoolExecutor

        _FIXED_POOL = ThreadPoolExecutor(max_workers=1, thread_name_prefix="bam-fixed-rows")
    return _FIXED_POOL


class _BamRegion:
    """Reads of consecutive BAM tiles and their rows. With ``fixed`` (the rows of the
    whole sequence) every tile takes its reads' rows from it; until those are worked
    out, tiles are packed onto the rows as they are (IGV's packer), so reads already
    drawn never move, and once they are in the rows change once (``use_fixed``)."""

    MAX_TILES = 32       # at least; wider read windows hold more (see max_tiles)

    @staticmethod
    def max_tiles(tile: int) -> int:
        """Tiles one region may hold: three read windows and a little (the view, the
        rows laid out a view ahead of a scroll, and room behind), so a sideways scroll
        at the widest setting is not past it after a single view."""
        return max(_BamRegion.MAX_TILES, 3 * (-(-BAM_READ_WINDOW // tile)) + 6)

    def __init__(self, key: str, serial: int, tile: int, group_fn=None,
                 pairs: bool = False, fixed: _FixedRows | None = None) -> None:
        self.key = key
        self.serial = serial
        self.pack_id = 0                  # bumps when rows change
        self.tile = tile
        self.group_fn = group_fn
        self.pairs = pairs
        self.fixed = fixed if group_fn is None else None
        self.placed: dict = {}                # pair key -> row kept for the mate
        self.group_placed: dict = {}
        self.groups: dict = {}                # label -> (last_end, first_start)
        self.lo = self.hi = 0                 # tiles [lo, hi)
        self.chunks: dict[int, ChromIndex] = {}
        self.last_end: list[int] = []
        self.first_start: list[int] = []
        self.max_len = 0
        # Rows of reads already placed never move when a tile is added: only the
        # base pairs it reaches are drawn again. ``base`` changes when every read may
        # have moved (the fixed rows came in, groups packed again); ``edits`` are the
        # spans changed since.
        self.base = 0
        self.edits: list[tuple[int, int, int]] = []

    def _edited(self, lo_bp: int, hi_bp: int) -> None:
        self.pack_id += 1
        if len(self.edits) >= 256:         # a very long scroll: draw everything again
            self.base, self.edits = self.pack_id, []
        else:
            self.edits.append((self.pack_id, int(lo_bp), int(hi_bp)))

    def _all_changed(self) -> None:
        self.pack_id += 1
        self.base, self.edits = self.pack_id, []

    def version_for(self, start: int, end: int) -> int:
        """The last change of the rows over [start, end)."""
        v = self.base
        for i, lo, hi in self.edits:
            if lo < end and hi > start and i > v:
                v = i
        return v

    def _new_reads_span(self, t: int, ix) -> tuple[int, int]:
        lo = t * self.tile
        hi = int(ix.ends.max()) if len(ix) else lo + self.tile
        return lo, max(hi, lo + self.tile)

    def _chunk(self, items: list[TrackItem]) -> ChromIndex:
        ix = ChromIndex(items)
        pre = getattr(items, "prepared", None)
        if pre is not None:
            # block arrays and depth were worked out by the worker that read the tile
            ix._blk, ix._depth = pre
        if len(ix):
            self.max_len = max(self.max_len, int((ix.ends - ix.starts).max()))
        ix._mem = _reads_bytes(ix.items, ix.starts, ix.ends)
        return ix

    def mem(self) -> int:
        """About how much memory the reads of the rows take (see ``_reads_bytes``)."""
        return sum(getattr(ix, "_mem", 0) for ix in list(self.chunks.values()))

    def can_trim(self) -> bool:
        return self.group_fn is None and (self.fixed is not None or not self.pairs)

    def _row_bounds(self) -> None:
        """Each row's first start and last end from the reads still held (what the
        packer needs; the fixed rows need only how many rows there are)."""
        if self.fixed is not None:
            return
        n = len(self.last_end)
        le = [-(10 ** 18)] * n
        fs = [10 ** 18] * n
        for ix in list(self.chunks.values()):
            if not len(ix):
                continue
            lanes = np.asarray(ix._lanes, dtype=np.int64)
            for r_, s_, e_ in zip(lanes.tolist(), ix.starts.tolist(), ix.ends.tolist()):
                if s_ < fs[r_]:
                    fs[r_] = s_
                if e_ > le[r_]:
                    le[r_] = e_
        self.last_end, self.first_start = le, fs

    def _more_rows(self, lanes) -> None:
        n = (max(lanes) + 1) if len(lanes) else 0
        if n > len(self.last_end):
            k = n - len(self.last_end)
            self.last_end = self.last_end + [-(10 ** 18)] * k
            self.first_start = self.first_start + [10 ** 18] * k

    def drop_left(self, new_lo: int) -> None:
        """Forget the tiles left of ``new_lo``; every other read keeps its row."""
        if new_lo <= self.lo:
            return
        self.chunks = {t: ix for t, ix in self.chunks.items() if t >= new_lo}
        self._edited(self.lo * self.tile, new_lo * self.tile + self.max_len)
        self.lo = new_lo
        self._row_bounds()

    def drop_right(self, new_hi: int) -> None:
        """Forget the tiles from ``new_hi`` on; every other read keeps its row."""
        if new_hi >= self.hi:
            return
        self.chunks = {t: ix for t, ix in self.chunks.items() if t < new_hi}
        self._edited(new_hi * self.tile, self.hi * self.tile + self.max_len)
        self.hi = new_hi
        self._row_bounds()

    def _lay_out(self, t: int, ix, right: bool) -> None:
        """Give tile ``t``'s reads their rows (before the tile is in ``chunks``: a
        thread drawing meanwhile must never find a tile without rows)."""
        if self.fixed is not None:
            lanes = self.fixed.rows_for(t, ix)
            if lanes is not None:
                ix._lanes = lanes
                self._more_rows(lanes)
                return
            # other reads than were laid out (should not happen): pack from here on
            self.fixed = None
            self._row_bounds()
        if self.pairs:
            pack = _pack_right_pairs if right else _pack_left_pairs
            ix._lanes = pack(ix.items, ix.starts, ix.ends, self.last_end,
                             self.first_start, self.placed, self.key)
        else:
            pack = _pack_right if right else _pack_left
            ix._lanes = pack(ix.starts, ix.ends, self.last_end, self.first_start)

    def _add(self, t: int, items: list[TrackItem], right: bool) -> None:
        ix = self._chunk(items)
        if self.group_fn is not None and not self.pairs:
            # groups: every tile packed again together (rows inside each group)
            ix._lanes = [0] * len(ix)
            ix._labels = ix._group_rows = [0] * len(ix)
            chunks = dict(self.chunks)
            chunks[t] = ix
            self.chunks = chunks
            if right:
                if len(chunks) == 1:
                    self.lo = t
                self.hi = t + 1
            else:
                self.lo = t
            self._repack_all()
            return
        self._lay_out(t, ix, right)
        if self.group_fn is not None:          # pairs in groups: packed as they come
            self._pack_groups(ix, _pack_right_pairs if right else _pack_left_pairs)
        if right and not self.chunks:
            self.lo = t
        self.chunks[t] = ix
        if right:
            self.hi = t + 1
        else:
            self.lo = t
        self._edited(*self._new_reads_span(t, ix))

    def add_right(self, t: int, items: list[TrackItem]) -> None:
        self._add(t, items, True)

    def add_left(self, t: int, items: list[TrackItem]) -> None:
        self._add(t, items, False)

    def use_fixed(self, fixed: _FixedRows) -> bool:
        """The rows of the whole sequence are in: every read held takes its row from
        them (the one time the rows change). False when they do not fit the reads."""
        if self.group_fn is not None:
            return False
        got = {}
        for t, ix in list(self.chunks.items()):
            lanes = fixed.rows_for(t, ix)
            if lanes is None:
                return False
            got[t] = lanes
        for t, lanes in got.items():
            self.chunks[t]._lanes = lanes
        self.fixed = fixed
        self.placed = {}
        n = max((max(v) + 1 for v in got.values() if v), default=0)
        self.last_end = [-(10 ** 18)] * n
        self.first_start = [10 ** 18] * n
        self._all_changed()
        return True

    def _repack_all(self) -> None:
        """Pack every loaded tile again, each group on its own (grouped reads)."""
        self._all_changed()
        self.last_end = []
        self.first_start = []
        self.groups = {}
        self.group_placed = {}
        tiles = [self.chunks[t] for t in range(self.lo, self.hi) if t in self.chunks]
        if not tiles:
            return
        # group by label across all tiles, IGV-pack each group, map back
        labels_per: list[list] = []
        all_labels: list = []
        for ix in tiles:
            labs = [self.group_fn(it) for it in ix.items]
            labels_per.append(labs)
            all_labels.extend(labs)
        by: dict = {}
        flat_i = 0
        for ix, labs in zip(tiles, labels_per):
            for j, g in enumerate(labs):
                by.setdefault(g, []).append((ix, j, flat_i))
                flat_i += 1
        group_rows_flat = [0] * flat_i
        for g, members in by.items():
            s = np.fromiter((m[0].starts[m[1]] for m in members), dtype=np.int64,
                            count=len(members))
            e = np.fromiter((m[0].ends[m[1]] for m in members), dtype=np.int64,
                            count=len(members))
            got, _n = pack_rows(s, e)
            n_rows = (max(got) + 1) if got else 0
            le = [-(10 ** 18)] * n_rows
            fs = [10 ** 18] * n_rows
            for (_ix, _j, fi), r, s_, e_ in zip(members, got, s.tolist(), e.tolist()):
                group_rows_flat[fi] = r
                if s_ < fs[r]:
                    fs[r] = s_
                if e_ > le[r]:
                    le[r] = e_
            self.groups[g] = (le, fs)
        # also assign overall lanes (row within the track = group-local for paint)
        off = 0
        for ix, labs in zip(tiles, labels_per):
            n = len(ix)
            ix._labels = labs
            ix._group_rows = group_rows_flat[off:off + n]
            ix._lanes = list(ix._group_rows)
            off += n

    def _pack_groups(self, ix: ChromIndex, pack) -> None:
        """Incremental group pack (paired-read path only)."""
        if self.group_fn is None:
            return
        labels = [self.group_fn(it) for it in ix.items]
        rows = [0] * len(labels)
        by: dict = {}
        for i, g in enumerate(labels):
            by.setdefault(g, []).append(i)
        for g, idx in by.items():
            last_end, first_start = self.groups.setdefault(g, ([], []))
            arr = np.asarray(idx)
            got = pack([ix.items[i] for i in idx], ix.starts[arr], ix.ends[arr],
                       last_end, first_start, self.group_placed.setdefault(g, {}),
                       self.key)
            for i, r in zip(idx, got):
                rows[i] = r
        ix._labels, ix._group_rows = labels, rows

    def query_groups(self, start: int, end: int) -> list[tuple]:
        out = []
        for ix in self._chunks_for(start, end):
            labels, rows = ix._labels, ix._group_rows
            out.extend((ix.items[i], labels[i], rows[i]) for i in ix.query(start, end))
        return out

    def complete_from(self) -> int:
        return 0 if self.lo == 0 else self.lo * self.tile + self.max_len

    def covers(self, start: int, end: int, length: int) -> bool:
        return start >= self.complete_from() and (end <= self.hi * self.tile or
                                                  self.hi * self.tile >= length)

    def _chunks_for(self, start: int, end: int):
        chunks = self.chunks             # one dict: a trim swaps it, never edits it
        first = max(self.lo, (start - self.max_len) // self.tile)
        for t in range(first, min(self.hi, end // self.tile + 1)):
            ix = chunks.get(t)
            if ix is not None:
                yield ix

    def query(self, start: int, end: int) -> list[tuple[TrackItem, int]]:
        out = []
        for ix in self._chunks_for(start, end):
            rows = ix._lanes
            out.extend((ix.items[i], rows[i]) for i in ix.query(start, end))
        return out

    def _lanes_of(self, ix) -> np.ndarray:
        lanes = getattr(ix, "_lanes_np", None)
        if lanes is None or getattr(ix, "_lanes_of", None) is not ix._lanes:
            lanes = ix._lanes_np = np.asarray(ix._lanes, dtype=np.int64)
            ix._lanes_of = ix._lanes
        return lanes

    def query_below(self, start: int, end: int, rows: int) -> list[tuple[TrackItem, int]]:
        """Like ``query``, but only the reads in rows 0..rows-1 (the ones a track of
        that height shows): a deep place has far more reads than rows."""
        out = []
        for ix in self._chunks_for(start, end):
            lo, hi = ix.query_range(start, end)
            if hi <= lo:
                continue
            lanes = self._lanes_of(ix)
            sel = np.nonzero((ix.ends[lo:hi] > start) & (lanes[lo:hi] < rows))[0] + lo
            items = ix.items
            out.extend((items[i], int(lanes[i])) for i in sel.tolist())
        return out

    def max_row(self, start: int, end: int) -> int:
        """The lowest row used by the reads overlapping [start, end) (-1: none),
        without making a Python object per read. A tile whose reads all start inside
        the window counts with its own highest row, worked out once (asked on every
        frame of a scroll)."""
        top = -1
        T = self.tile
        chunks = self.chunks
        first = max(self.lo, (start - self.max_len) // T)
        for t in range(first, min(self.hi, end // T + 1)):
            ix = chunks.get(t)
            if ix is None:
                continue
            if t * T >= start and (t + 1) * T <= end:
                lanes = self._lanes_of(ix)
                got = getattr(ix, "_lane_top", None)
                if got is None or got[0] is not lanes:
                    got = ix._lane_top = (lanes, int(lanes.max()) if len(lanes) else -1)
                top = max(top, got[1])
                continue
            lo, hi = ix.query_range(start, end)
            if hi <= lo:
                continue
            idx = np.nonzero(ix.ends[lo:hi] > start)[0]
            if not len(idx):
                continue
            top = max(top, int(self._lanes_of(ix)[idx + lo].max()))
        return top

    def count(self, start: int, end: int) -> int:
        n = 0
        for ix in self._chunks_for(start, end):
            lo, hi = ix.query_range(start, end)
            n += hi - lo
        return n

    def _chunk_depth(self, t: int) -> tuple[int, np.ndarray]:
        """(first base, depth per base) of the reads starting in tile t, built once."""
        ix = self.chunks[t]
        got = getattr(ix, "_depth", None)
        if got is None:
            s0 = t * self.tile
            e0 = max(s0 + self.tile, int(ix.ends.max()) if len(ix) else s0 + self.tile)
            got = ix._depth = (s0, ix.window_depth(s0, e0))
        return got

    def peak(self, start: int, end: int) -> float:
        """The highest depth in [start, end): ``depth(start, end).max()``, from depths
        kept per tile (each frame of a scroll asked for a new window, which summed the
        whole view again)."""
        T = self.tile
        best = 0.0
        for t in range(max(self.lo, start // T), min(self.hi, (end - 1) // T + 1)):
            arr, top = self._tile_depth(t)
            a, b = max(start, t * T) - t * T, min(end, (t + 1) * T) - t * T
            if b <= a:
                continue
            best = max(best, top if (a == 0 and b == T) else float(arr[a:b].max()))
        return best

    def _tile_depth(self, t: int) -> tuple[np.ndarray, float]:
        """Depth per base across tile t from every loaded tile reaching into it, and its
        maximum; kept until those tiles change."""
        T = self.tile
        s0 = t * T
        chunks = self.chunks
        store = self.__dict__.setdefault("_tile_depths", {})
        got = store.get(t)
        # every add or trim of tiles counts up pack_id: until it moves, every tile's
        # depth stays (long reads reach back over many tiles: listing them took about
        # 80 us a tile a frame)
        sig = (self.pack_id, id(chunks), len(chunks), self.max_len)
        if got is not None and got[3] == sig:
            return got[1], got[2]
        parts = tuple((t2, chunks[t2]) for t2 in range(max(self.lo, (s0 - self.max_len) // T),
                                                       t + 1) if t2 in chunks)
        key = tuple(id(ix) for _t2, ix in parts)
        if got is not None and got[0] == key:
            store[t] = (key, got[1], got[2], sig)
            return got[1], got[2]
        arr = np.zeros(T, dtype=np.float32)
        for t2, _ix in parts:
            c0, d = self._chunk_depth(t2)
            a, b = max(s0, c0), min(s0 + T, c0 + d.size)
            if b > a:
                arr[a - s0:b - s0] += d[a - c0:b - c0]
        if len(store) > 96:
            store.clear()
        top = float(arr.max()) if arr.size else 0.0
        store[t] = (key, arr, top, sig)
        return arr, top

    def depth(self, start: int, end: int) -> np.ndarray:
        total = np.zeros(max(1, end - start), dtype=np.float32)
        for ix in self._chunks_for(start, end):
            t = ix.items[0].start // self.tile if len(ix) else None
            if t is None:
                continue
            s0, arr = self._chunk_depth(t)
            a, b = max(start, s0), min(end, s0 + arr.size)
            if b > a:
                total[a - start:b - start] += arr[a - s0:b - s0]
        return total


MIN_INTRON = 20      # without the CIGAR, a gap between blocks this long is a junction


def item_junctions(it) -> list[tuple[int, int, int]]:
    """(intron start, intron end, strand 0 + / 1 - / 2 unknown) of one alignment."""
    seg = getattr(it, "seg", None)
    out: list[tuple[int, int, int]] = []
    if seg is not None:
        cig = seg.cigartuples
        if not cig or not any(op == 3 for op, _n in cig):
            return out
        strand = 2
        for tag in ("XS", "TS"):
            if seg.has_tag(tag):
                v = seg.get_tag(tag)
                strand = 0 if v == "+" else 1 if v == "-" else 2
                if tag == "TS" and seg.is_reverse and strand < 2:
                    strand = 1 - strand      # TS is given relative to the read
                break
        ref = seg.reference_start
        for op, n in cig:
            if op == 3:
                out.append((ref, ref + n, strand))
            if op in (0, 2, 3, 7, 8):        # M D N = X move along the reference
                ref += n
        return out
    blocks = it.ref_blocks
    tags = it.info.get("_tags", {}) if isinstance(it.info, dict) else {}
    xs = str(tags.get("XS", tags.get("TS", "")))
    strand = 0 if xs.endswith("+") else 1 if xs.endswith("-") else 2
    for (s0, e0, _q0), (s1, _e1, _q1) in zip(blocks, blocks[1:]):
        if s1 - e0 >= MIN_INTRON:
            out.append((e0, s1, strand))
    return out


def _chunk_junctions(ix) -> np.ndarray:
    """Junction rows (start, end, strand) of every read in a chunk, worked out once."""
    got = getattr(ix, "_junctions", None)
    if got is None and isinstance(ix.items, _LazyReads):
        got = ix._junctions = ix.items.junctions()    # no read object made for it
    if got is None:
        rows = [j for it in ix.items for j in item_junctions(it)]
        got = np.array(rows, dtype=np.int64).reshape(-1, 3)
        ix._junctions = got
    return got


def _window_junctions(chunks, start: int, end: int) -> np.ndarray:
    """(start, end, + count, - count, unknown count) of the junctions overlapping
    [start, end), from the reads of ``chunks``."""
    parts = [_chunk_junctions(ix) for ix in chunks]
    parts = [a for a in parts if len(a)]
    if not parts:
        return np.zeros((0, 5), dtype=np.int64)
    j = np.concatenate(parts)
    j = j[(j[:, 1] > start) & (j[:, 0] < end)]
    if not len(j):
        return np.zeros((0, 5), dtype=np.int64)
    keys, inv = np.unique(j[:, :2], axis=0, return_inverse=True)
    counts = np.zeros((len(keys), 3), dtype=np.int64)
    np.add.at(counts, (inv.ravel(), j[:, 2]), 1)
    return np.concatenate([keys, counts], axis=1)


class CoverageTrack(Track):
    """Read-depth histogram of an alignment track (same BAM / SAM), as its own
    movable / resizable track. ``source`` is that alignment track when open."""

    kind = KIND_COVERAGE
    format = "coverage"

    def __init__(self, path: Path, name: str | None = None, source: Track | None = None,
                 reference_fasta: Path | None = None) -> None:
        super().__init__(path, name or f"{Path(path).name} coverage")
        self.source = source
        self._ref_fa = reference_fasta
        self.settings["view"] = "coverage"

    def _src(self) -> Track:
        if self.source is None:
            self.source = open_track(self.path, reference_fasta=self._ref_fa)
        return self.source

    def chrom_names(self) -> list[str]:
        return self._src().chrom_names()

    def resolve(self, ref_id: str) -> str | None:
        return self._src().resolve(ref_id)

    def reads_visible(self, start: int, end: int) -> bool:
        return self._src().reads_visible(start, end)

    def read_span_here(self, start: int, end: int) -> int:
        fn = getattr(self._src(), "read_span_here", None)
        return fn(start, end) if fn is not None else BAM_READ_WINDOW

    def reads_limited_by_depth(self, start: int, end: int) -> bool:
        fn = getattr(self._src(), "reads_limited_by_depth", None)
        return bool(fn(start, end)) if fn is not None else False

    def set_view_chrom(self, ref_id: str) -> None:
        src = self._src()
        fn = getattr(src, "set_view_chrom", None)
        if fn is not None:
            fn(ref_id)

    def fetch(self, ref_id: str, start: int, end: int) -> list[tuple[TrackItem, int]]:
        return []

    def row_count(self, ref_id: str) -> int:
        return 0

    def count(self, ref_id: str) -> int:
        return 0

    def count_in(self, ref_id: str, start: int, end: int) -> int:
        return 0

    def coverage(self, ref_id: str, start: int, end: int, n: int) -> np.ndarray | None:
        return self._src().coverage(ref_id, start, end, n)

    def coverage_peak(self, ref_id: str, start: int, end: int) -> float:
        return float(self._src().coverage_peak(ref_id, start, end) or 0)

    def drawing(self, deadline: float | None = None):
        d = getattr(self._src(), "drawing", None)
        if d is None:
            from contextlib import nullcontext

            return nullcontext()
        try:
            return d(deadline=deadline)
        except TypeError:
            return d()

    def request_reads(self, ref_id: str, start: int, end: int) -> None:
        req = getattr(self._src(), "request_reads", None)
        if req is not None:
            req(ref_id, start, end)

    def tile_complete(self, ref_id: str, start: int, end: int) -> bool:
        fn = getattr(self._src(), "tile_complete", None)
        return bool(fn(ref_id, start, end)) if fn is not None else True

    def loaded_near(self, ref_id: str, start: int, end: int) -> bool:
        fn = getattr(self._src(), "loaded_near", None)
        return bool(fn(ref_id, start, end)) if fn is not None else True


class JunctionTrack(Track):
    """The splice junctions of an alignment track (the same BAM / SAM file), drawn
    as arcs. ``source`` is that track; the view links it, or it is opened here."""

    kind = KIND_JUNCTION
    format = "junctions"

    def __init__(self, path: Path, name: str | None = None, source: Track | None = None,
                 reference_fasta: Path | None = None) -> None:
        super().__init__(path, name or f"{Path(path).name} junctions")
        self.source = source
        self._ref_fa = reference_fasta
        self.settings["view"] = "junctions"

    def _src(self) -> Track:
        if self.source is None:
            self.source = open_track(self.path, reference_fasta=self._ref_fa)
        return self.source

    def chrom_names(self) -> list[str]:
        return self._src().chrom_names()

    def resolve(self, ref_id: str) -> str | None:
        return self._src().resolve(ref_id)

    def reads_visible(self, start: int, end: int) -> bool:
        return self._src().reads_visible(start, end)

    def read_span_here(self, start: int, end: int) -> int:
        fn = getattr(self._src(), "read_span_here", None)
        return fn(start, end) if fn is not None else BAM_READ_WINDOW

    def reads_limited_by_depth(self, start: int, end: int) -> bool:
        fn = getattr(self._src(), "reads_limited_by_depth", None)
        return bool(fn(start, end)) if fn is not None else False

    def set_view_chrom(self, ref_id: str) -> None:
        src = self._src()
        fn = getattr(src, "set_view_chrom", None)
        if fn is not None:
            fn(ref_id)

    def has_junction_cache(self) -> bool:
        src = self._src()
        fn = getattr(src, "has_junction_cache", None)
        return bool(fn()) if callable(fn) else False

    def has_spliced_reads(self) -> bool:
        src = self._src()
        fn = getattr(src, "has_spliced_reads", None)
        return bool(fn()) if callable(fn) else False

    def fetch(self, ref_id: str, start: int, end: int) -> list[tuple[TrackItem, int]]:
        return []

    def row_count(self, ref_id: str) -> int:
        return 0

    def count(self, ref_id: str) -> int:
        return 0

    def count_in(self, ref_id: str, start: int, end: int) -> int:
        return 0

    def junctions(self, ref_id: str, start: int, end: int) -> np.ndarray:
        return self._src().junctions(ref_id, start, end)

    def drawing(self, deadline: float | None = None):
        d = getattr(self._src(), "drawing", None)
        if d is None:
            from contextlib import nullcontext

            return nullcontext()
        try:
            return d(deadline=deadline)
        except TypeError:
            return d()

    def request_reads(self, ref_id: str, start: int, end: int) -> None:
        req = getattr(self._src(), "request_reads", None)
        if req is not None:
            req(ref_id, start, end)

    def loaded_span(self, ref_id: str):
        fn = getattr(self._src(), "loaded_span", None)
        return fn(ref_id) if fn is not None else None


class _TileItems(list):
    """A decoded tile's reads, sorted, with their aligned blocks and depth already
    worked out (in the worker thread, so the screen does not wait for it)."""

    prepared: tuple | None = None
    kept: list | None = None          # the reads the filter keeps ...
    kept_for = None                   # ... and that filter
    # (starts, ends, flags, mapqs) of the reads as arrays, in the list's order, when
    # the compiled reader decoded the tile: sorting and filtering 50,000 reads then
    # needs no Python loop over them
    cols: tuple | None = None


class _LazyReads:
    """A decoded tile's reads (``editbrowser_rs.TileReads``) that become ``BamItem``
    objects only when asked for, each once (the same object every time: what is
    worked out for drawing is kept on it). A deep tile holds 50,000 reads, of which
    a view draws a few thousand; making all of them Python objects held Python for
    some 60 ms per tile while the window wanted to draw. Behaves as the list of
    reads (length, index, slices, iteration)."""

    __slots__ = ("_reads", "_idx", "_memo", "_base", "cols", "prepared", "kept",
                 "kept_for")

    def __init__(self, reads, cols, idx=None, memo=None, base=None) -> None:
        self._reads = reads
        self.cols = cols                              # (starts, ends, flags, mapqs)
        self._base = cols if base is None else base   # the same, for every read
        self._idx = np.arange(len(cols[0]), dtype=np.int64) if idx is None else idx
        self._memo = {} if memo is None else memo
        self.prepared = self.kept = self.kept_for = None

    def __len__(self) -> int:
        return len(self._idx)

    def _item(self, k: int):
        it = self._memo.get(k)
        if it is None:
            b = self._base
            it = self._memo[k] = _rs_item(self._reads.record(k), int(b[0][k]),
                                          int(b[1][k]), int(b[2][k]), int(b[3][k]))
        return it

    def __getitem__(self, i):
        if isinstance(i, slice):
            return [self._item(int(k)) for k in self._idx[i].tolist()]
        return self._item(int(self._idx[i]))

    def __iter__(self):
        item = self._item
        for k in self._idx.tolist():
            yield item(k)

    def __bool__(self) -> bool:
        return len(self._idx) > 0

    def subset(self, mask) -> "_LazyReads":
        """The reads where ``mask`` is True (sharing the objects made so far)."""
        return _LazyReads(self._reads, tuple(c[mask] for c in self.cols),
                          self._idx[mask], self._memo, self._base)

    def reorder(self, order) -> None:
        self._idx = self._idx[order]
        self.cols = tuple(c[order] for c in self.cols)

    def block_arrays(self):
        return self._reads.block_arrays(self._idx)

    def junctions(self) -> np.ndarray:
        """``item_junctions`` of every read, as (n, 3) rows (start, end, strand)."""
        return self._reads.junctions(self._idx)


# Decoding BAM tiles into reads is Python work in background threads. One pool per BAM
# meant up to 18 threads wanting Python at once with six BAMs, and the window got a
# small share of it (a 20 ms frame took 150 ms and more). Python runs one thread at a
# time anyway, so one shared reader loses no speed (reads came in faster: 1.7 s instead
# of 5.6 s for six dense BAMs) and keeps the window responsive.
class _ReadQueue:
    """The BAM tiles of every track, decoded by a few shared threads in order of need:
    tiles the view shows now first (the newest view first, so a scroll or zoom is not
    stuck behind places already left), then tiles read ahead. Six BAMs each reading a
    view ahead used to make the last track's visible reads wait for all of that."""

    def __init__(self, workers: int) -> None:
        import threading

        self._cv = threading.Condition()
        self._heap: list = []
        self._seq = 0
        self._workers = max(1, workers)
        self._threads: list = []

    def submit(self, fn, *args, urgent: bool = False):
        import threading
        from concurrent.futures import Future

        fut = Future()
        fut._read_job = (fn, args)        # noqa: SLF001 - kept with the future
        with self._cv:
            self._push(fut, urgent)
            if len(self._threads) < self._workers:
                th = threading.Thread(target=self._run, name="bam-read", daemon=True)
                self._threads.append(th)
                th.start()
            self._cv.notify()
        return fut

    def hurry(self, fut) -> None:
        """A tile queued as read-ahead is now in view: move it to the front."""
        with self._cv:
            if not fut.done() and not getattr(fut, "_read_urgent", False):
                self._push(fut, True)
                self._cv.notify()

    def _push(self, fut, urgent: bool) -> None:
        import heapq

        self._seq += 1
        fut._read_urgent = urgent         # noqa: SLF001
        heapq.heappush(self._heap, ((0, -self._seq) if urgent else (1, self._seq),
                                    self._seq, fut))

    def _run(self) -> None:
        import heapq

        while True:
            with self._cv:
                while not self._heap:
                    self._cv.wait()
                _p, _s, fut = heapq.heappop(self._heap)
            if fut.done() or fut.running():
                continue                  # a second entry of a hurried tile, or cancelled
            if not fut.set_running_or_notify_cancel():
                continue
            fn, args = fut._read_job      # noqa: SLF001
            try:
                fut.set_result(fn(*args))
            except BaseException as exc:  # noqa: BLE001 - handed to whoever waits
                fut.set_exception(exc)


_READS = _ReadQueue(int((os.environ.get("EDITBROWSER_READ_WORKERS") or os.environ.get("GENOMEFLOW_READ_WORKERS", "5"))))


def _prepare_tile(items: list, s0: int, tile: int, keep=None) -> list:
    lazy = isinstance(items, _LazyReads)
    out = items if lazy else _TileItems(items)
    out.cols = cols = getattr(items, "cols", None)
    try:
        shown = out
        if keep is not None:
            mask = getattr(keep, "flag_mask", None)
            if cols is not None and mask is not None and len(cols[0]) == len(out):
                # the filter of the track settings, on the arrays (same reads kept)
                ok = (cols[2] & mask) == 0
                min_mapq = getattr(keep, "min_mapq", 0)
                if min_mapq > 0:
                    ok &= cols[3] >= min_mapq
                if lazy:
                    shown = out.subset(ok)
                elif ok.all():
                    shown = _TileItems(out)
                    shown.cols = cols
                else:
                    from itertools import compress

                    shown = _TileItems(compress(out, ok.tolist()))
                    shown.cols = tuple(c[ok] for c in cols)
                out.kept = shown
            else:
                shown = out.kept = _TileItems(it for it in out if keep(it))
            out.kept_for = keep
        ix = ChromIndex(shown)                # sorts the list in place
        e0 = max(s0 + tile, int(ix.ends.max()) if len(ix) else s0 + tile)
        shown.prepared = (ix.block_arrays(), (s0, ix.window_depth(s0, e0)))
    except Exception:  # noqa: BLE001 - worked out on the main thread instead
        out.prepared = out.kept = out.kept_for = None
    return out


class IndexedBamTrack(Track):
    """BAM / CRAM with an index, read window by window through pysam."""

    format = "bam"
    read_window = BAM_READ_WINDOW     # set for every BAM by ``set_read_limits``
    LEAD_ROWS_MAX = 500_000           # rows laid out ahead of a scroll at most (bp)
    REGION_BYTES = 250_000_000        # reads in one track's rows, about, before trimming
    TILE = 25_000               # smaller tiles: the first reads of a new place come sooner
    PAINT_WAIT = 0.015          # while drawing, wait at most this long for a tile (s)
    SAMPLE_BP = 50              # deep tiles keep at most a few reads starting per 50 bp
    VIEW_READ_BUDGET = VIEW_READ_BUDGET   # reads scanned for one view at most
    HTS_THREADS = max(2, min(4, (os.cpu_count() or 2) // 2))   # htslib decompression threads

    def __init__(self, path: Path, name: str | None = None, *,
                 reference_fasta: Path | None = None) -> None:
        super().__init__(path, name)
        kw = {}
        if self.path.suffix.lower() == ".cram" and reference_fasta:
            kw["reference_filename"] = str(reference_fasta)
        # without pysam (Windows) a BAM is read by the compiled reader alone
        self._bam = None
        if self.path.suffix.lower() == ".cram" or pysam_available():
            import pysam

            try:
                self._bam = pysam.AlignmentFile(str(self.path), "rc" if self.path.suffix.lower()
                                                == ".cram" else "rb", threads=self.HTS_THREADS,
                                                **kw)
            except (OSError, ValueError) as exc:
                raise TrackError(f"Cannot open {self.path.name}: {exc}") from exc
            if not self._bam.has_index():
                raise TrackError(f"{self.path.name} has no index (.bai / .csi). "
                                 "Sort and index it first (samtools sort, samtools index).")
            self._lengths = dict(zip(self._bam.references, self._bam.lengths))
        # neighbouring tiles are decoded ahead in a worker (own pysam handle), so panning
        # rarely waits for the BAM
        import threading

        self._open_args = (str(self.path), "rc" if self.path.suffix.lower() == ".cram"
                           else "rb", kw)
        self._lock = threading.Lock()
        self._pending: dict = {}
        self._local = threading.local()
        ix_path = bam_index_path(self.path)
        self._rs_index = str(ix_path) if ix_path is not None else ""
        # a BAM is read only by the compiled reader (fast at any depth); CRAM, which
        # it does not read, goes through pysam
        self._rs_ok = self._open_args[1] == "rb"
        if self._rs_ok:
            if ix_path is None or ix_path.suffix.lower() not in (".bai", ".csi"):
                raise TrackError(f"{self.path.name} has no .bai / .csi index. Index it "
                                 "first (samtools index), then add the track again.")
            try:
                rs = require_rust().BamFile(str(self.path), self._rs_index)
                if self._bam is None:
                    self._lengths = dict(zip(rs.references, rs.lengths))
            except TrackError:
                raise
            except Exception as exc:
                raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        self._want = None           # (chromosome, first tile, last tile) the view shows
        self.read_lead = 0          # the view scrolls right (1) / left (-1) / not (0)
        self._view_key = None       # chromosome on screen, kept after reads are dropped
        self._probe_pending: set = set()
        self._probe_pool = None
        self._density: dict = {}    # (chromosome, tile) -> reads starting per base
        self._probes: dict = {}     # the same, guessed from a tile's first reads
        # last known read-span / depth-limit note per chromosome: probes catching up
        # after a zoom used to flip the zoom note between 100 kb and the depth limit
        self._span_here_cache: dict = {}
        self._depth_limited_cache: dict = {}
        self.on_tile_ready = None   # called (from a worker) when a tile is decoded
        self._region_lock = threading.RLock()
        self._fixed: dict = {}      # _fixed_params -> _FixedRows ("busy", "failed")
        self._layout_pool = None    # one worker laying out rows while the view draws
        self._layout_busy = None
        self._nonblocking = 0       # > 0 while the view draws: never wait long for a tile
        self._deadline = 0.0
        # a wide, sparse view reads up to three view widths of tiles while scrolling;
        # deep tiles are capped by reads (16 full tiles, as before) so memory does
        # not grow
        self._cache = _WindowCache(size=3 * BAM_READ_WINDOW_MAX // self.TILE + 8,
                                   max_reads=16 * BAM_FETCH_LIMIT, pool=_READ_MEMORY)
        self._region = None          # (name, start, end, ChromIndex, serial)
        self._view_req = None        # (chromosome, start, end) the view last asked for
        self._region_serial = 0
        self._cov_cache, self._junc_cache, self._junc_count = load_bam_caches(self.path)
        try:
            if self._bam is None:
                self.read_groups = _header_read_groups(_bam_header_text(self.path))
            else:
                self.read_groups = {str(g.get("ID")): {k: str(v) for k, v in g.items()
                                                       if k != "ID"}
                                    for g in self._bam.header.to_dict().get("RG", [])
                                    if "ID" in g}
        except (AttributeError, ValueError):
            self.read_groups = {}

    def chrom_names(self) -> list[str]:
        return list(self._lengths)

    def _insert_sample(self, ref_id: str):
        """Up to 20,000 proper pairs from the middle of the sequence."""
        key = self.resolve(ref_id)
        if key is None:
            return []
        mid = self._lengths.get(key, 0) // 2
        out = []
        if self._bam is None:
            return self._insert_sample_rs(key, mid)
        with self._lock:
            for start in (mid, 0):
                for n, a in enumerate(self._bam.fetch(key, start)):
                    if a.is_proper_pair and not a.is_secondary and not a.is_supplementary:
                        out.append(BamItem(a))
                        if len(out) >= 20000:
                            return out
                    if n > 200_000:
                        break
                if len(out) >= 20:
                    break
        return out

    def _insert_sample_rs(self, key: str, mid: int) -> list:
        """``_insert_sample`` through the compiled reader (no pysam)."""
        rs = self._rs_bam()
        length = self._lengths.get(key, 0)
        out: list = []
        for start in (mid, 0):
            seen = 0
            s = start
            while s < length and seen <= 200_000 and len(out) < 20000:
                e = min(length, s + 100_000)
                recs, starts, ends, flags, mapqs, n, _cut = rs.decode_tile(
                    key, s, e, 1, 1 << 30, 200_000)
                seen += int(n)
                for rec, a, b, f, q in zip(recs, starts.tolist(), ends.tolist(),
                                           flags.tolist(), mapqs.tolist()):
                    if f & 0x2 and not f & 0x900:
                        out.append(_rs_item(rec, a, b, f, q))
                        if len(out) >= 20000:
                            return out
                s = e
            if len(out) >= 20:
                break
        return out

    def count(self, ref_id: str) -> int:
        key = self.resolve(ref_id)
        if key is None:
            return 0
        if self._bam is None:
            counts = getattr(self, "_bai_counts", None)
            if counts is None:
                counts = self._bai_counts = _bai_mapped_counts(Path(self._rs_index))
            tid = list(self._lengths).index(key)
            return counts.get(tid, -1)
        try:
            for st in self._bam.get_index_statistics():
                if st.contig == key:
                    return int(st.mapped)
        except (AttributeError, ValueError):
            pass
        return -1

    def _decode_tile(self, bam, key: str, t: int) -> tuple[list[TrackItem], bool]:
        """The reads starting in tile ``t``: all of them up to BAM_FETCH_LIMIT. A deeper
        tile is sampled evenly, at most a few reads starting in every SAMPLE_BP (as IGV
        does); keeping the first BAM_FETCH_LIMIT reads put them all in the tile's first
        few hundred bases."""
        s, e = t * self.TILE, (t + 1) * self.TILE
        items: list[TrackItem] = []
        truncated = False
        step = self.SAMPLE_BP
        cap = max(1, BAM_FETCH_LIMIT * step // self.TILE)
        rs = self._rs_bam()
        if rs is not None:
            # the compiled reader: reads picked evenly, without holding Python while
            # the file is read (the window stays responsive)
            if hasattr(rs, "decode_tile_reads"):
                reads, starts, ends, flags, mapqs, n, truncated = rs.decode_tile_reads(
                    key, s, e, step, cap, BAM_FETCH_LIMIT)
                self._density[(key, t)] = n / self.TILE
                return _LazyReads(reads, (starts, ends, flags, mapqs)), truncated
            recs, starts, ends, flags, mapqs, n, truncated = rs.decode_tile(
                key, s, e, step, cap, BAM_FETCH_LIMIT)
            self._density[(key, t)] = n / self.TILE
            items = _TileItems(map(_rs_item, recs, starts.tolist(), ends.tolist(),
                                   flags.tolist(), mapqs.tolist()))
            items.cols = (starts, ends, flags, mapqs)
            return items, truncated
        # CRAM only (pysam)
        if bam is None:
            bam = self._thread_bam()
        counts = [0] * (self.TILE // step + 1)
        n = 0
        for a in bam.fetch(key, s, e):
            # each read belongs to the tile it starts in
            if a.is_unmapped:
                continue
            rs = a.reference_start
            if rs < s:
                continue
            n += 1
            b = (rs - s) // step
            if truncated:
                if counts[b] >= cap:
                    continue
            elif len(items) >= BAM_FETCH_LIMIT:
                # too many: from here on sampled, and the reads kept so far thinned
                # the same way (they are in start order)
                truncated = True
                counts = [0] * len(counts)
                kept = []
                for it in items:
                    bb = (it.start - s) // step
                    if counts[bb] < cap:
                        counts[bb] += 1
                        kept.append(it)
                items = kept
                if counts[b] >= cap:
                    continue
            counts[b] += 1
            items.append(BamItem(a))
        self._density[(key, t)] = n / self.TILE
        return items, truncated

    def _thread_bam(self):
        """This thread's own pysam handle (opened when first needed)."""
        import pysam

        bam = getattr(self._local, "bam", None)
        if bam is None:
            path, mode, kw = self._open_args
            bam = self._local.bam = pysam.AlignmentFile(path, mode,
                                                        threads=self.HTS_THREADS, **kw)
        return bam

    def _rs_bam(self):
        """This thread's handle of the compiled BAM reader; None only for CRAM."""
        if not self._rs_ok:
            return None
        rs = getattr(self._local, "rs", None)
        if rs is None:
            rs = self._local.rs = require_rust().BamFile(str(self.path), self._rs_index)
        return rs

    def _density_near(self, start: int, end: int) -> float | None:
        """Reads per base where [start, end) is, from the tiles read so far (None when
        none of them is near)."""
        # The chromosome on screen, not only a region still held: dropping the reads
        # (zoomed out, or too deep) used to forget it, and the next frame decided
        # "show reads" again (the coverage strip jumped up and down).
        key = self._view_key
        if key is None and self._want:
            key = self._want[0]
        if key is None and self._region is not None:
            key = self._region.key
        if key is None:
            return None
        T = self.TILE
        lo, hi = max(0, start) // T, max(start, end - 1) // T
        got = [d for tt in range(lo - 2, hi + 3)
               if (d := self._density.get((key, tt))) is not None]
        if hi - lo > 4:
            # a wide view: also sample depth at a few places across it (probes are
            # ~1 ms, off the UI thread). Use whatever is known and queue the rest;
            # requiring every probe used to return None on each zoom step and flip
            # the "Zoom in below …" note between 100 kb and the depth limit.
            for tt in sorted({lo, lo + (hi - lo) // 4, (lo + hi) // 2,
                              lo + 3 * (hi - lo) // 4, hi}):
                d = self._density.get((key, tt))
                if d is None:
                    d = self._probe_density(key, tt)
                if d is not None:
                    got.append(d)
        if got:
            return max(got)
        return self._probe_density(key, (lo + hi) // 2)

    def _probe_density(self, key: str, t: int) -> float | None:
        """Reads per base at tile ``t``, from a cache filled off the UI thread.

        Scanning the BAM here used to run on the thread that decided whether reads
        should appear (every zoom step that crossed the read window). At high depth
        that scan holds the file for a long time, so the window froze and the reads
        then all appeared at once. A miss only queues the scan and returns None.
        """
        got = self._probes.get((key, t))
        if got is not None or t < 0 or t * self.TILE >= self._lengths.get(key, 0):
            return got
        self._schedule_probe(key, t)
        return None

    def _schedule_probe(self, key: str, t: int) -> None:
        token = (key, t)
        with self._lock:
            if token in self._probes or token in self._probe_pending:
                return
            self._probe_pending.add(token)
        if self._probe_pool is None:
            from concurrent.futures import ThreadPoolExecutor

            # its own thread: a probe is ~1 ms and must not queue behind tile decodes
            self._probe_pool = ThreadPoolExecutor(max_workers=1,
                                                  thread_name_prefix="bam-probe")
        self._probe_pool.submit(self._probe_job, key, t)

    def _probe_job(self, key: str, t: int) -> None:
        """First couple of thousand reads of tile ``t`` (own BAM handle, not the UI's)."""
        d = None
        try:
            # from a 16 kb index step: reading from inside one first skips (in htslib)
            # every read since that step, ~180 ms at 13,000x; from its start it is ~1 ms
            s = (t * self.TILE) >> 14 << 14
            n, first, last = 0, None, s
            rs = self._rs_bam()
            if rs is not None:
                try:
                    n, first, last = rs.probe(key, s, s + self.TILE, 2000)
                except Exception:  # noqa: BLE001 - a broken stretch: no reads known
                    d = 0.0
            try:
                for a in (() if rs is not None else
                          self._thread_bam().fetch(key, s, s + self.TILE)):
                    rs = a.reference_start
                    if rs < s:
                        continue
                    n += 1
                    last = rs
                    if first is None:
                        first = rs
                    if n >= 2000:
                        break
            except (OSError, ValueError):
                d = 0.0
            # over the bases the reads cover (a deep stretch may start late in the tile)
            if d is None:
                d = n / max(1, last - first + 1) if n >= 2000 else n / self.TILE
            with self._lock:
                self._probes[(key, t)] = d
        finally:
            with self._lock:
                self._probe_pending.discard((key, t))
            if d is not None:
                self._tell_view()

    def reads_visible(self, start: int, end: int) -> bool:
        if end - start > self.read_window:
            return False
        # very deep data: reads only where reading them stays quick (every read in
        # view is scanned to pick the sample); coverage only further out
        # Limited by the number of reads, not by width: a sparse place shows reads
        # far wider than a deep one.
        d = self._density_near(start, end)
        if d is None:
            return end - start <= READS_UNKNOWN_DEPTH_SPAN
        return (end - start) * d <= self.VIEW_READ_BUDGET

    def _span_cache_key(self) -> str | None:
        if self._view_key is not None:
            return self._view_key
        if self._want:
            return self._want[0]
        if self._region is not None:
            return self._region.key
        return None

    def read_span_here(self, start: int, end: int) -> int:
        """Widest view (bp) that shows reads around here."""
        d = self._density_near(start, end)
        key = self._span_cache_key()
        if d is None:
            # Keep the zoom note steady while probes catch up after a zoom: the
            # unknown-depth gate (100 kb) is only for fetching, not the label.
            if key is not None and key in self._span_here_cache:
                return self._span_here_cache[key]
            return self.read_window
        span = (self.read_window if not d
                else int(min(self.read_window, self.VIEW_READ_BUDGET / d)))
        if key is not None:
            self._span_here_cache[key] = span
        return span

    def reads_limited_by_depth(self, start: int, end: int) -> bool:
        """True when reads are hidden here for their number (not the width)."""
        d = self._density_near(start, end)
        key = self._span_cache_key()
        if d is None:
            return bool(key is not None and self._depth_limited_cache.get(key))
        limited = bool(d) and self.VIEW_READ_BUDGET / d < self.read_window
        if key is not None:
            self._depth_limited_cache[key] = limited
        return limited

    def _tile(self, key: str, t: int, deadline: float | None = None):
        """Tile ``t``'s reads. With a ``deadline`` (while the view draws) a tile that
        is not decoded by then is left to a worker and None comes back: the view
        draws what it has and is told (``on_tile_ready``) when the tile is there."""
        with self._lock:
            hit = self._cache.get((key, t))
            fut = self._pending.get((key, t))
        if hit is not None:
            return hit
        if deadline is not None:
            import time
            from concurrent.futures import TimeoutError as _Timeout

            if fut is None:
                self._prefetch(key, t)
                with self._lock:
                    fut = self._pending.get((key, t))
                    hit = self._cache.get((key, t))
                if hit is not None:
                    return hit
            if fut is None:
                return None
            try:
                return fut.result(timeout=max(0.0, deadline - time.monotonic()))
            except _Timeout:
                return None
            except Exception:  # noqa: BLE001 - decode it here instead
                pass
        elif fut is not None:
            try:
                return fut.result()
            except Exception:  # noqa: BLE001, S110 - decode it here instead
                pass
        res = self._decode_tile(self._bam, key, t)
        with self._lock:
            self._cache.put((key, t), res)
        return res

    def drawing(self, deadline: float | None = None):
        """``with track.drawing():`` the view's paint never blocks long on the BAM.

        Pass a shared ``deadline`` (``time.monotonic()`` seconds) so every BAM
        track in one frame shares one short wait budget instead of stacking
        ``PAINT_WAIT`` per track when jumping into the read window.
        """
        from contextlib import contextmanager

        @contextmanager
        def _ctx():
            import time

            if not self._nonblocking:
                self._deadline = (deadline if deadline is not None
                                  else time.monotonic() + self.PAINT_WAIT)
            self._nonblocking += 1
            try:
                yield
            finally:
                self._nonblocking -= 1
        return _ctx()

    def set_view_chrom(self, ref_id: str) -> None:
        """Remember which sequence is on screen, even when its reads are not loaded."""
        key = self.resolve(ref_id)
        if key is not None:
            self._view_key = key

    def request_reads(self, ref_id: str, start: int, end: int) -> None:
        """Queue BAM tiles for ``[start, end)`` without waiting (for a jump into view)."""
        key = self.resolve(ref_id)
        if key is not None:
            self._view_key = key
            self._view_req = (key, int(start), int(end))
        if key is None or not self.reads_visible(start, end):
            return
        self.fixed_rows(key)          # rows of the whole sequence, worked out once
        length = self._lengths.get(key, end)
        span = max(1, end - start)
        T = self.TILE
        lo = max(0, (start - span // 2) // T)
        hi = min(length, end + span // 2) // T + 1
        # Drop work for another chromosome so the new place gets the workers.
        keep = {(key, t) for t in range(lo, hi)}
        self._want = (key, max(0, start) // T, max(start, end - 1) // T)
        self._cancel_far(key, keep)
        for t in range(self._want[1], self._want[2] + 1):
            self._prefetch(key, t)
        self._prefetch_ahead(key, range(lo, hi), self._region)

    def prewarm_reads(self, ref_id: str, start: int, end: int) -> None:
        """Queue [start, end)'s tiles behind everything else (a zoom heading for the
        read window), when reads would show there at all (not too deep)."""
        key = self.resolve(ref_id)
        if key is None or end - start > self.read_window:
            return
        d = self._density_near(start, end) if self._view_key == key else None
        if d is not None and (end - start) * d > self.VIEW_READ_BUDGET:
            return
        self.fixed_rows(key)
        T = self.TILE
        for t in range(max(0, start) // T, max(start, end - 1) // T + 1):
            if t < 0 or t * T >= self._lengths.get(key, 0):
                continue
            with self._lock:
                if self._cache.get((key, t)) is not None or (key, t) in self._pending:
                    continue
                self._pending[(key, t)] = _READS.submit(self._prefetch_job, key, t,
                                                        urgent=False)

    def _cancel_far(self, key: str, keep: set) -> None:
        """Drop queued (not started) decodes of tiles the view no longer needs."""
        with self._lock:
            for k, fut in list(self._pending.items()):
                if k not in keep and fut.cancel():
                    self._pending.pop(k, None)

    def _prefetch(self, key: str, t: int) -> None:
        if t < 0 or t * self.TILE >= self._lengths.get(key, 0):
            return
        w = self._want
        urgent = w is not None and w[0] == key and w[1] <= t <= w[2]
        with self._lock:
            if self._cache.get((key, t)) is not None:
                return
            fut = self._pending.get((key, t))
            if fut is not None:
                if urgent:
                    _READS.hurry(fut)
                return
            self._pending[(key, t)] = _READS.submit(self._prefetch_job, key, t,
                                                    urgent=urgent)

    def _prefetch_job(self, key: str, t: int):
        try:
            # None: the compiled reader needs no pysam handle in this thread (one is
            # opened if it has to fall back)
            res = self._decode_tile(None if self._rs_bam() is not None
                                    else self._thread_bam(), key, t)
            res = (_prepare_tile(res[0], t * self.TILE, self.TILE, self._filter_fn),
                   res[1])
            with self._lock:
                self._cache.put((key, t), res)
            return res
        finally:
            with self._lock:
                self._pending.pop((key, t), None)
            cb = self.on_tile_ready
            if cb is not None:
                try:
                    cb()
                except Exception:  # noqa: BLE001, S110 - the view may be gone
                    pass

    def _region_for(self, ref_id: str, start: int, end: int) -> _BamRegion | None:
        """Reads from one view width left to one right of [start, end), in tiles that
        are added as the view moves (decoded ahead in the background)."""
        key = self.resolve(ref_id)
        if key is None:
            return None
        vr = self._view_req
        if not self._nonblocking and vr is not None and vr[0] == key:
            # Not the view drawing (the gene editor's evidence, say): never move the
            # rows away from the place on screen. Asking for reads somewhere else (or
            # a window several views wide) used to start new rows there, then the
            # view's next frame started its own again: the reads flashed between two
            # layouts. Only the part on screen may load; past it, what is loaded.
            near_lo, near_hi = vr[1] - self.TILE, vr[2] + self.TILE
            if start < near_lo or end > near_hi:
                r = self._region
                return r if r is not None and r.key == key else None
        if not self.reads_visible(start, end):
            return None
        length = self._lengths.get(key, end)
        span = max(1, end - start)
        # what must be loaded: the view itself; half a view either side is read ahead
        # in the background (so the first reads of a new place come sooner)
        want_lo, want_hi = max(0, start), min(length, end)
        T = self.TILE
        self._want = (key, want_lo // T, max(want_lo, want_hi - 1) // T)
        # scrolling (set by the view): the rows reach a whole view past the edge it
        # moves toward (laid out in the background, a tile per frame), so the columns
        # about to come in are drawn before they do; the reads of two views further
        # on are read from the file meanwhile. ``span`` may be one picture tile: the
        # view's own width sets how far.
        view_span = span
        if vr is not None and vr[0] == key and vr[2] > vr[1]:
            view_span = max(span, vr[2] - vr[1])
        lead_rows = max(T, min(view_span, self.LEAD_ROWS_MAX))
        if self.read_lead > 0:
            want_hi = min(length, want_hi + lead_rows)
        elif self.read_lead < 0:
            want_lo = max(0, want_lo - lead_rows)
        lo_x, hi_x = span // 2, span // 2
        if self.read_lead > 0:
            hi_x += lead_rows + 2 * view_span
        elif self.read_lead < 0:
            lo_x += lead_rows + 2 * view_span
        ahead = range(max(0, (start - lo_x) // T), min(length, end + hi_x) // T + 1)
        deadline = self._deadline if self._nonblocking else None
        r = self._region
        if r is not None and r.key == key and r.covers(want_lo, want_hi, length):
            self._prefetch_ahead(key, ahead, r)
            return r
        # One thread at a time adds tiles to the rows. While the view draws it never
        # waits for that: if rows are being laid out, it draws what is there.
        drawing = bool(self._nonblocking)
        if not self._region_lock.acquire(blocking=not drawing):
            return r if r is not None and r.key == key else None
        try:
            return self._grow_region(key, length, want_lo, want_hi, ahead, deadline,
                                     drawing)
        finally:
            self._region_lock.release()

    def _grow_region(self, key, length, want_lo, want_hi, ahead, deadline, drawing):
        T = self.TILE
        r = self._region
        if r is not None and r.key == key and r.covers(want_lo, want_hi, length):
            return r
        # While drawing, rows are laid out by a worker (packing a 25 kb tile's reads
        # takes ~30 ms): the view keeps its picture and is told when they are in.
        # Pairs and groups keep their own placement state, so they stay inline.
        bg = drawing and not self.pairs and self._group_fn is None
        cap = _BamRegion.max_tiles(T)
        vr = self._view_req
        mine = r is not None and r.key == key
        # The rows still reach the place on screen (or its edge): a request a few
        # tiles away is the view having moved on. Grow the rows toward it, tile by
        # tile, rather than starting them over there (that blanked the reads and
        # rebuilt them, again and again while the tiles of a wide view came in).
        near_view = (mine and vr is not None and vr[0] == key
                     and not (vr[2] // T < r.lo - 1 or vr[1] // T > r.hi))
        apart = mine and (want_hi // T < r.lo - 1 or want_lo // T > r.hi)
        # too many tiles, or (deep reads) too much memory: six deep tracks each with
        # 30 tiles of 30,000 reads took gigabytes
        big = mine and (r.hi - r.lo >= cap or r.mem() > self.REGION_BYTES)
        if (big and r.can_trim() and (not apart or near_view)):
            # A long scroll: drop the far side instead of starting the rows again
            # (that blanked the reads and filled them back tile by tile: the flash
            # after scrolling a wide view of long reads). Rows on screen stay put.
            keep = -(-r.max_len // T) + 2      # the long reads reaching into the view
            k_lo, k_hi = want_lo, want_hi
            if near_view:                      # never drop what is on screen
                k_lo, k_hi = min(k_lo, vr[1]), max(k_hi, vr[2])
            if k_lo // T > r.lo + keep:
                r.drop_left(min(k_lo // T - keep, r.hi - 1))
            if (r.hi - r.lo >= cap or r.mem() > self.REGION_BYTES) \
                    and k_hi // T + 2 < r.hi:
                r.drop_right(max(k_hi // T + 2, r.lo + 1))
        if (vr is not None and vr[0] == key and (not mine or apart)
                and (want_hi < vr[1] - T or want_lo > vr[2] + T)):
            # A tile beside the view (drawn ahead in the background) is not where the
            # view is: it must not start the rows over there (only the view may). That threw the view's
            # rows away again and again (reads flashed for seconds after a scroll).
            return r if r is not None and r.key == key else None
        if (not mine or (apart and not near_view) or r.hi - r.lo >= cap):
            first = want_lo // T
            # a new place: the tiles of the view first, queued reads elsewhere dropped
            self._cancel_far(key, {(key, t) for t in ahead})
            for t in range(first, want_hi // T + 1):
                self._prefetch(key, t)
            got = self._tile(key, first, deadline)
            old = r if r is not None and r.key == key else None
            if got is None:
                self._prefetch_ahead(key, ahead, old)
                return old
            self.truncated = False
            if bg:
                self._layout_later("new", r, first, self._kept(got[0]), key, want_hi)
                return old
            self._region_serial += 1
            r = self._region = _BamRegion(key, self._region_serial, T, self._group_fn,
                                          self.pairs, self.fixed_rows(key))
            r.add_right(first, self._kept(got[0]))
            added = 1
        else:
            added = 0
            self.truncated = False
        # While the view draws, lay out at most one new tile per frame (a jump brought
        # several at once: one long frame). The next frame adds the next one.
        more = False
        while r.hi * T < want_hi:
            if added and drawing:
                more = True
                break
            got = self._tile(key, r.hi, deadline)
            if got is None:
                more = True
                break
            items, cut = got
            self.truncated |= cut
            if bg:
                self._layout_later("right", r, r.hi, self._kept(items), key, want_hi)
                added = 1
                break
            r.add_right(r.hi, self._kept(items))
            added += 1
        while r.lo > 0 and r.complete_from() > want_lo and not (added and bg):
            if added and drawing:
                more = True
                break
            got = self._tile(key, r.lo - 1, deadline)
            if got is None:
                more = True
                break
            items, cut = got
            self.truncated |= cut
            if bg:
                self._layout_later("left", r, r.lo - 1, self._kept(items), key, want_lo)
                break
            r.add_left(r.lo - 1, self._kept(items))
            added += 1
        self._prefetch_ahead(key, ahead, r)
        if more:
            self._tell_view()                 # draw again: the next tile goes in then
        return r

    def _ahead_cap(self, key: str) -> int:
        """How many tiles past the rows may be read ahead: as many as the decoded
        tile cache keeps for this track (its read cap and its share of the memory
        of every BAM). A 0.8 Mb view scrolled left asked for 100 tiles ahead per
        track while 16 deep ones fit: tiles were let go before the rows took them
        and read again, about 5,000 decodes in 6 s for 8 tracks (qian's Mac,
        2026-12-16); that kept Python busy and the scroll itself slow."""
        T = self.TILE
        w = self._want
        d = None
        if w is not None and w[0] == key:
            got = [v for tt in range(w[1] - 2, w[2] + 3)
                   if (v := self._density.get((key, tt))) is not None]
            d = max(got) if got else None
        per_tile = float(BAM_FETCH_LIMIT) if d is None else min(
            float(BAM_FETCH_LIMIT), max(1.0, d * T))
        reads = float(self._cache.max_reads or BAM_FETCH_LIMIT * 16)
        pool = self._cache.pool
        if pool is not None:
            share = pool.budget / max(1, len(pool.caches))
            reads = min(reads, share / float(_LAZY_READ_BYTES + 300))
        return max(2, min(self._cache.size, int(0.8 * reads / per_tile)))

    def _prefetch_ahead(self, key: str, ahead, r) -> None:
        """Queue the read-ahead tiles that are not in the rows yet, nearest to the
        view first, as many as the cache holds (see ``_ahead_cap``)."""
        held = (r.lo, r.hi) if r is not None and r.key == key else (0, 0)
        w = self._want
        lo, hi = (w[1], w[2]) if w is not None and w[0] == key else (0, 0)
        todo = [t for t in ahead if not (held[0] <= t < held[1])]
        if r is not None and r.key == key:
            todo += [t for t in (r.lo - 1, r.hi) if t not in todo]
        view = [t for t in todo if lo <= t <= hi]          # on screen: always
        rest = sorted((t for t in todo if not lo <= t <= hi),
                      key=lambda t: min(abs(t - lo), abs(t - hi)))
        for t in view + rest[:self._ahead_cap(key)]:
            self._prefetch(key, t)

    def _tell_view(self) -> None:
        cb = self.on_tile_ready
        if cb is not None:
            try:
                cb()
            except Exception:  # noqa: BLE001, S110 - the view may be gone
                pass

    FIXED_KEEP = 2               # sequences whose fixed rows are kept (per track)

    def _fixed_params(self, key: str) -> tuple | None:
        """What the fixed rows of ``key`` depend on (None: not laid out that way:
        grouped reads, CRAM, a filter the compiled reader cannot apply)."""
        if not self._rs_ok or self._group_fn is not None:
            return None
        mask, min_mapq = 0, 0
        keep = self._filter_fn
        if keep is not None:
            mask = getattr(keep, "flag_mask", None)
            if mask is None:
                return None
            min_mapq = getattr(keep, "min_mapq", 0) or 0
        step = self.SAMPLE_BP
        cap = max(1, BAM_FETCH_LIMIT * step // self.TILE)
        return (key, self.TILE, step, cap, BAM_FETCH_LIMIT, int(mask),
                max(0, min(255, int(min_mapq))), bool(self.pairs))

    def fixed_rows(self, ref_id: str) -> _FixedRows | None:
        """The rows of every read of the sequence, when worked out; else they are
        started (in the background) and None comes back."""
        key = self.resolve(ref_id)
        p = self._fixed_params(key) if key is not None else None
        if p is None:
            return None
        with self._lock:
            got = self._fixed.get(p)
            if got is not None:
                return got if isinstance(got, _FixedRows) else None
            self._fixed[p] = "busy"
            done = [k for k, v in self._fixed.items() if v != "busy" and k != p]
            for k in done[:max(0, len(self._fixed) - self.FIXED_KEEP)]:
                self._fixed.pop(k, None)
        _fixed_pool().submit(self._fixed_job, p)
        return None

    def _fixed_job(self, p: tuple) -> None:
        fx = None
        try:
            bam = require_rust().BamFile(str(self.path), self._rs_index)
            got = bam.fixed_rows(p[0], *p[1:8])
            fx = _FixedRows(*got)
        except Exception:  # noqa: BLE001 - rows are then packed as the tiles come
            fx = None
        with self._lock:
            if p in self._fixed:
                self._fixed[p] = fx if fx is not None else "failed"
        if fx is None:
            return
        with self._region_lock:
            r = self._region
            if (r is None or r.key != p[0] or r.fixed is not None
                    or self._fixed_params(p[0]) != p or r.pairs != p[7]
                    or not r.use_fixed(fx)):
                return
        self._tell_view()

    LAYOUT_CHAIN_S = 0.008      # a layout job goes on with the next decoded tiles this long

    def _layout_later(self, side: str, r, t: int, items: list, key: str,
                      until: int | None = None) -> None:
        """Lay out a decoded tile's rows in the layout worker, one tile at a time and
        against the rows as they are then, so every read lands in the row it got when
        this was done while drawing. A job for a place the view left is dropped.
        ``until`` (bp): the job goes on with the next tiles toward it that are
        decoded already, for up to ``LAYOUT_CHAIN_S`` (one tile per frame fell behind
        a fast scroll of a wide view: reads came in late at the edge it moved to)."""
        busy = self._layout_busy
        if busy is not None and not busy.done():
            return                            # one at a time; asked again next frame
        if self._layout_pool is None:
            from concurrent.futures import ThreadPoolExecutor

            self._layout_pool = ThreadPoolExecutor(max_workers=1,
                                                   thread_name_prefix="bam-rows")

        def job():
            with self._region_lock:
                cur = self._region
                if side == "new":
                    if cur is not r:
                        return
                    self._region_serial += 1
                    nr = _BamRegion(key, self._region_serial, self.TILE, self._group_fn,
                                    self.pairs, self.fixed_rows(key))
                    nr.add_right(t, items)
                    self._region = nr
                elif cur is not r:
                    return
                elif side == "right" and r.hi == t:
                    r.add_right(t, items)
                elif side == "left" and r.lo - 1 == t:
                    r.add_left(t, items)
                else:
                    return
                if until is not None:
                    self._layout_more(self._region, side, until, key)
            self._tell_view()

        self._layout_busy = self._layout_pool.submit(job)

    def _layout_more(self, r, side: str, until: int, key: str) -> None:
        """More tiles into the rows ``r`` toward ``until`` (see ``_layout_later``):
        only tiles decoded already, never past the rows' size cap. Holds the region
        lock (the caller's)."""
        import time

        if r is None or r.key != key:
            return
        T = self.TILE
        stop = time.monotonic() + self.LAYOUT_CHAIN_S
        cap = _BamRegion.max_tiles(T)
        while time.monotonic() < stop and r.hi - r.lo < cap \
                and r.mem() <= self.REGION_BYTES:
            if side == "left":
                if r.lo <= 0 or r.complete_from() <= until:
                    return
                t = r.lo - 1
            else:
                if r.hi * T >= until or r.hi * T >= self._lengths.get(key, 0):
                    return
                t = r.hi
            with self._lock:
                hit = self._cache.get((key, t))
            if hit is None:
                return
            items, cut = hit
            self.truncated |= cut
            if side == "left":
                r.add_left(t, self._kept(items))
            else:
                r.add_right(t, self._kept(items))

    def fetch(self, ref_id: str, start: int, end: int) -> list[tuple[TrackItem, int]]:
        r = self._region_for(ref_id, start, end)
        return r.query(start, end) if r is not None else []

    def fetch_shown(self, ref_id: str, start: int, end: int,
                    rows: int) -> list[tuple[TrackItem, int]]:
        """``fetch`` limited to the reads in the first ``rows`` rows."""
        r = self._region_for(ref_id, start, end)
        return r.query_below(start, end, rows) if r is not None else []

    def max_row_in(self, ref_id: str, start: int, end: int) -> int:
        """The lowest row of the reads overlapping [start, end) (-1: none)."""
        r = self._region_for(ref_id, start, end)
        return r.max_row(start, end) if r is not None else -1

    def max_row_loaded(self, ref_id: str, start: int, end: int) -> int:
        """Like ``max_row_in`` but only among reads already in memory.

        Laying out the track height must not decode the rest of the view: that ran
        on the UI thread the moment the first tile of a zoom-in arrived, and the
        reads then appeared all at once.
        """
        r = self._region
        key = self.resolve(ref_id)
        if r is None or key is None or r.key != key or not r.chunks:
            return -1
        return r.max_row(start, end)

    def row_count(self, ref_id: str) -> int:
        r = self._region
        return len(r.last_end) if r is not None else 0

    def loaded_span(self, ref_id: str) -> tuple[int, int] | None:
        """[start, end) of the sequence whose reads are all laid out (None: none)."""
        r = self._region
        if r is None or r.key != self.resolve(ref_id) or not r.chunks:
            return None
        hi = r.hi * r.tile
        if hi >= self._lengths.get(r.key, hi):
            hi = 1 << 62
        return r.complete_from(), hi

    def loaded_near(self, ref_id: str, start: int, end: int) -> bool:
        """Whether any reads of [start, end) are loaded (a new place: not yet).

        Tiles decoded for this place but not yet in the rows are put in now. Only a
        coverage or junction track of the same BAM used to do that, so a read track
        shown without either stayed at "Loading reads…" with its tiles decoded."""
        key = self.resolve(ref_id)
        r = self._region
        if (r is not None and r.key == key and bool(r.chunks)
                and r.lo * r.tile < end and r.hi * r.tile > start):
            return True
        if key is None or end <= start or not self.reads_visible(start, end):
            return False
        T = self.TILE
        with self._lock:
            ready = all(self._cache.get((key, t)) is not None
                        for t in range(max(0, start) // T, max(start, end - 1) // T + 1))
        if not ready:
            return False
        r = self._region_for(ref_id, start, end)
        return (r is not None and r.key == key and bool(r.chunks)
                and r.lo * r.tile < end and r.hi * r.tile > start)

    def fetch_loaded(self, ref_id: str, start: int, end: int,
                     rows: int | None = None) -> list[tuple[TrackItem, int]]:
        """Reads already in memory. Does not decode or replace the region.

        Hover hit-testing uses this so moving across reads does not rebuild tiles.
        """
        r = self._region
        key = self.resolve(ref_id)
        if r is None or key is None or r.key != key or not r.chunks:
            return []
        if rows is None:
            return r.query(start, end)
        return r.query_below(start, end, rows)

    def fetch_groups_loaded(self, ref_id: str, start: int, end: int) -> list[tuple]:
        r = self._region
        key = self.resolve(ref_id)
        if r is None or key is None or r.key != key or not self.grouped:
            return []
        return r.query_groups(start, end)

    def rows_known(self, ref_id: str) -> bool:
        """Whether reads of this sequence are loaded, so row_count means something
        (not while another sequence's reads are still in memory, or none yet)."""
        r = self._region
        return r is not None and r.key == self.resolve(ref_id)

    def count_in(self, ref_id: str, start: int, end: int) -> int:
        r = self._region_for(ref_id, start, end)
        return r.count(start, end) if r is not None else 0

    def count_loaded(self, ref_id: str, start: int, end: int) -> int:
        """How many reads of [start, end) are already in memory (no decode)."""
        r = self._region
        key = self.resolve(ref_id)
        if r is None or key is None or r.key != key or not r.chunks:
            return 0
        return r.count(start, end)

    def layout_version(self, ref_id: str, start: int, end: int):
        # never start a BAM fetch just to version tiles (wide views call this with
        # sub-window ranges that are still under BAM_READ_WINDOW)
        if not self.reads_visible(start, end):
            return 0
        r = self._region
        if r is None or r.key != self.resolve(ref_id):
            return 0
        # Do not require covers(). Waiting for the last tile used to flip the
        # version from 0 → serial and wipe every painted column, so later BAM
        # tracks (and the left of the view) showed coverage with no reads until
        # the bake budget caught up.
        # changes over [start, end) when a tile's reads are added there, or everywhere
        # when the fixed rows come in
        ver = (r.serial, r.version_for(start, end))
        return (*ver, tuple(sorted(r.groups))) if self.grouped else ver

    def layout_base(self, ref_id: str, start: int, end: int):
        """The rows' version for a whole view: changes only when every read may move
        (a new region, the fixed rows of the sequence coming in, groups packed again).
        A tile added at the edge changes just the tiles it reaches, which
        ``layout_version`` over one tile tells; keying the whole view on that made
        every tile in view redraw each time a tile came in at the edge."""
        if not self.reads_visible(start, end):
            return 0
        r = self._region
        if r is None or r.key != self.resolve(ref_id):
            return 0
        ver = (r.serial, r.base)
        return (*ver, tuple(sorted(r.groups))) if self.grouped else ver

    def _grouping_changed(self) -> None:
        self._region = None              # rows are packed again (groups, pairs, filter)

    def _kept(self, items: list) -> list:
        keep = self._filter_fn
        if keep is not None and getattr(items, "kept_for", None) is keep:
            return items.kept             # filtered by the worker already
        return items if keep is None else [it for it in items if keep(it)]

    def fetch_groups(self, ref_id: str, start: int, end: int) -> list[tuple]:
        if not self.grouped:
            return []
        r = self._region_for(ref_id, start, end)
        return r.query_groups(start, end) if r is not None else []

    def group_rows(self, ref_id: str) -> dict:
        r = self._region
        if r is None or r.key != self.resolve(ref_id) or not self.grouped:
            return {}
        return {g: len(le) for g, (le, _fs) in r.groups.items()}

    def coverage_peak(self, ref_id: str, start: int, end: int) -> float:
        """Highest depth in [start, end).

        Zoomed in: from loaded BAM tiles (matches the live coverage strip).
        Zoomed out: from the coverage bigWig — the tile-only path returned 0, which made
        whole-scaffold views scale bars to peak 1 (solid grey) and show
        "depth max 1".
        """
        key = self.resolve(ref_id)
        if key is None:
            return 0.0
        if not self.reads_visible(start, end):
            if self._cov_cache is not None and key in self._cov_cache:
                # Coarse bins: a short profile is enough for the scale / label.
                cov = self._cov_cache.profile(key, start, end, 512)
                return float(cov.max()) if len(cov) else 0.0
            return 0.0
        r = self._region
        if r is None or r.key != key:
            # Tiles not in yet: coarse cache beats an empty strip / "depth max 1".
            if self._cov_cache is not None and key in self._cov_cache:
                cov = self._cov_cache.profile(key, start, end, 512)
                return float(cov.max()) if len(cov) else 0.0
            return 0.0
        a, b = max(start, r.lo * r.tile), min(end, r.hi * r.tile)
        if b <= a:
            return 0.0
        # remembered per region and loaded tiles: the same view asks on every frame
        memo = r.__dict__.setdefault("_peaks", {})
        k = (a, b, r.lo, r.hi)
        if k not in memo:
            if len(memo) > 64:
                memo.clear()
            memo[k] = r.peak(a, b)
        return memo[k]

    def tile_complete(self, ref_id: str, start: int, end: int) -> bool:
        # coverage-only windows are complete without loading reads
        if not self.reads_visible(start, end):
            return True
        r = self._region
        key = self.resolve(ref_id)
        return r is not None and r.key == key and r.covers(start, end,
                                                          self._lengths.get(key, end))

    def coverage(self, ref_id: str, start: int, end: int, n: int) -> np.ndarray | None:
        key = self.resolve(ref_id)
        if key is None:
            return None
        # Zoomed in (reads shown): use live per-base depth so the histogram matches
        # ``coverage_peak`` / "depth max". The coverage bigWig holds bin means —
        # using it here made bars look empty against a true peak of hundreds.
        if self.reads_visible(start, end):
            r = self._region_for(ref_id, start, end)
            if r is not None:
                # remembered per region and loaded tiles: a tile still being drawn by a
                # worker shows this in its place on every frame until it arrives
                memo = r.__dict__.setdefault("_covs", {})
                k = (start, end, n, r.lo, r.hi)
                got = memo.get(k)
                if got is None:
                    if len(memo) > 64:
                        memo.clear()
                    got = memo[k] = _max_per_point(r.depth(start, end), n)
                return got
            # tiles still loading: coarse cache is better than a blank band
            if self._cov_cache is not None and key in self._cov_cache:
                return self._cov_cache.profile(key, start, end, n)
            return None
        # Zoomed out: cache only (no read fetch just for coverage).
        if self._cov_cache is not None and key in self._cov_cache:
            return self._cov_cache.profile(key, start, end, n)
        return None

    def find(self, text: str, limit: int = 50) -> list[tuple[str, TrackItem]]:
        return []

    def has_junction_cache(self) -> bool:
        """True when junctions were scanned (coverage built; ``.junctions.bed`` for RNA)."""
        return self._junc_cache is not None

    def has_spliced_reads(self) -> bool:
        """True when the junction cache found at least one CIGAR ``N`` splice
        (RNA-seq). False for unspliced / DNA BAMs after a cache build, or when
        junctions have not been scanned yet."""
        return self._junc_count is not None and self._junc_count > 0

    def junctions(self, ref_id: str, start: int, end: int) -> np.ndarray:
        # whole-genome cache (built with the coverage): no BAM tile wait
        if self._junc_cache is not None:
            key = self.resolve(ref_id)
            if key is None:
                return np.zeros((0, 5), dtype=np.int64)
            got = self._junc_cache.get(key)
            if got is None or not len(got):
                return np.zeros((0, 5), dtype=np.int64)
            return got[(got[:, 1] > start) & (got[:, 0] < end)]
        if not self.reads_visible(start, end):
            return np.zeros((0, 5), dtype=np.int64)
        r = self._region_for(ref_id, start, end)
        if r is None:
            return np.zeros((0, 5), dtype=np.int64)
        chunks = list(r._chunks_for(start, end))
        # the junctions of a set of loaded chunks are merged once; a window of them
        # is then a cheap filter (panning asks for a new window every frame)
        ckey = (id(r), tuple(id(ix) for ix in chunks))
        cache = self.__dict__.setdefault("_junction_cache", {})
        hit = cache.get(ckey)
        # the chunks themselves are kept with it: an id is only theirs while they live
        got = hit[1] if hit is not None and all(
            a is b for a, b in zip(hit[0], chunks)) else None
        if got is None:
            lo = min((int(ix.starts.min()) for ix in chunks if len(ix)), default=start)
            hi = max((int(ix.ends.max()) for ix in chunks if len(ix)), default=end)
            got = _window_junctions(chunks, lo - 1, hi + 1)
            cache[ckey] = (tuple(chunks), got)
            while len(cache) > 6:
                cache.pop(next(iter(cache)))
        if not len(got):
            return got
        return got[(got[:, 1] > start) & (got[:, 0] < end)]

    def reload_coverage(self) -> None:
        old = self._cov_cache
        self._cov_cache, self._junc_cache, self._junc_count = load_bam_caches(self.path)
        if old is not None and old is not self._cov_cache:
            old.close()


class BamItem:
    """A BAM record shown as a track item. Only position, strand and flags are read
    when the tile is decoded; blocks, identity, bases and tags come from the record
    when first needed, so a tile of 10,000 reads decodes in a few milliseconds."""

    __slots__ = ("_clip", "_gp", "_ia", "_ins", "_layout", "_mk", "_mm", "_mod", "_nst",
                 "_rb", "end", "mapq", "secondary",
                 "seg", "start", "strand")
    kind = "alignment"
    cs = ""
    mism = None
    thick = ()

    def __init__(self, a) -> None:
        self.seg = a
        self.start = a.reference_start
        self.end = a.reference_end or self.start + 1
        flag = a.flag
        self.strand = "-" if flag & 16 else "+"
        self.mapq = a.mapping_quality
        self.secondary = bool(flag & 0x900)
        self._layout = None
        self._rb = None
        self._mm = None
        self._clip = None       # alignment_style.clips / insertions, kept once read
        self._ins = None
        self._mod = None        # base modifications (MM / ML), kept once read

    def _lay(self):
        if self._layout is None:
            ops = [(_CIGAR_OPS[op], n) for op, n in (self.seg.cigartuples or [])]
            _end, blocks, ins, aligned = cigar_layout(self.start, ops)
            indel = sum(n for op, n in ops if op in "ID")
            self._layout = (blocks, ins, aligned, indel)
        return self._layout

    @property
    def name(self) -> str:
        return self.seg.query_name or ""

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def ref_blocks(self):
        # read once: every tile and every frame walks these
        rb = self._rb
        if rb is None:
            blocks = self.seg.get_blocks()
            rb = self._rb = (tuple((s, e, 0) for s, e in blocks) if blocks
                             else ((self.start, self.end, 0),))
        return rb

    @property
    def blocks(self):
        return self._lay()[0]

    @property
    def ins(self):
        return self._lay()[1]

    @property
    def seq(self) -> str:
        return self.seg.query_sequence or ""

    @property
    def score(self):
        a = self.seg
        nm = a.get_tag("NM") if a.has_tag("NM") else None
        _b, _i, aligned, indel = self._lay()
        return _nm_identity(nm, aligned, indel)

    @property
    def info(self) -> dict:
        return {"flag": self.seg.flag, "cigar": self.seg.cigarstring or ""}


def _rs_item(rec, start: int, end: int, flag: int, mapq: int) -> BamItem:
    """A ``BamItem`` on a record of the compiled reader (which has pysam's names for
    everything a read is asked for), with the fields the decode already read."""
    it = BamItem.__new__(BamItem)
    it.seg = rec
    it.start = start
    it.end = end
    it.strand = "-" if flag & 16 else "+"
    it.mapq = mapq
    it.secondary = bool(flag & 0x900)
    it._layout = it._rb = it._mm = it._clip = it._ins = it._mod = None
    return it


def _from_pysam(a) -> TrackItem:
    ops = [(_CIGAR_OPS[op], n) for op, n in (a.cigartuples or [])]
    end, blocks, ins, aligned = cigar_layout(a.reference_start, ops)
    indel = sum(n for op, n in ops if op in "ID")
    nm = a.get_tag("NM") if a.has_tag("NM") else None
    return TrackItem(a.reference_start, end, "-" if a.is_reverse else "+", a.query_name,
                     "alignment", score=_nm_identity(nm, aligned, indel),
                     mapq=a.mapping_quality, secondary=a.is_secondary or a.is_supplementary,
                     info={"flag": a.flag}, blocks=blocks, ins=ins,
                     seq=a.query_sequence or "")


class MemoryBamTrack(Track):
    """Pure-Python BAM reader (no pysam, e.g. on Windows): decodes the whole file
    into memory, so it is limited to ``BAM_MEMORY_LIMIT`` bytes."""

    format = "bam"

    def __init__(self, path: Path, name: str | None = None, *,
                 limit: int = BAM_MEMORY_LIMIT) -> None:
        super().__init__(path, name)
        size = self.path.stat().st_size
        if size > limit:
            raise TrackError(
                f"{self.path.name} is {size / 1e6:,.0f} MB. Without pysam, BAM files up to "
                f"{limit / 1e6:,.0f} MB are read into memory. Install pysam (macOS / Linux: "
                "pip install pysam) to browse large indexed BAM files, or convert a region to "
                "SAM/PAF (samtools view file.bam chr:start-end).")
        by_chrom: dict[str, list[TrackItem]] = {}
        header: list[str] = []
        for chrom, item in iter_bam(self.path, header_out=header):
            by_chrom.setdefault(chrom, []).append(item)
        if not by_chrom:
            raise TrackError(f"No mapped reads found in {self.path.name}.")
        self._chroms = {c: ChromIndex(v) for c, v in by_chrom.items()}
        self.read_groups = parse_read_groups(header)


def _bam_header_refs(path: Path) -> list[tuple[str, int]]:
    """(name, length) of each reference sequence in a BAM header."""
    with gzip.open(path, "rb") as fh:
        if fh.read(4) != b"BAM\x01":
            raise TrackError(f"{Path(path).name} is not a BAM file.")
        (l_text,) = struct.unpack("<i", fh.read(4))
        fh.read(l_text)
        (n_ref,) = struct.unpack("<i", fh.read(4))
        out = []
        for _ in range(n_ref):
            (l_name,) = struct.unpack("<i", fh.read(4))
            name = fh.read(l_name)[:-1].decode()
            (l_ref,) = struct.unpack("<i", fh.read(4))
            out.append((name, l_ref))
        return out


def iter_bam(path: Path, *, keep_seq: bool = True,
             header_out: list[str] | None = None) -> Iterable[tuple[str, TrackItem]]:
    """Decode a BAM file sequentially (BGZF is plain multi-member gzip). The SAM
    header lines go to ``header_out`` when given."""
    with gzip.open(path, "rb") as fh:
        if fh.read(4) != b"BAM\x01":
            raise TrackError(f"{Path(path).name} is not a BAM file.")
        (l_text,) = struct.unpack("<i", fh.read(4))
        text = fh.read(l_text)
        if header_out is not None:
            header_out.extend(text.rstrip(b"\x00").decode(errors="replace").splitlines())
        (n_ref,) = struct.unpack("<i", fh.read(4))
        names = []
        for _ in range(n_ref):
            (l_name,) = struct.unpack("<i", fh.read(4))
            names.append(fh.read(l_name)[:-1].decode())
            fh.read(4)
        seq_codes = "=ACMGRSVTWYHKDBN"
        while True:
            head = fh.read(4)
            if len(head) < 4:
                break
            (block_size,) = struct.unpack("<i", head)
            rec = fh.read(block_size)
            (ref_id, pos, l_name, mapq, _bin, n_cig, flag, l_seq, nref, npos,
             tlen) = struct.unpack("<iiBBHHHiiii", rec[:32])
            if ref_id < 0 or flag & 4:
                continue
            o = 32
            qname = rec[o:o + l_name - 1].decode(errors="replace")
            o += l_name
            cig = struct.unpack(f"<{n_cig}I", rec[o:o + 4 * n_cig])
            o += 4 * n_cig
            ops = [(_CIGAR_OPS[c & 0xF], c >> 4) for c in cig]
            seq = ""
            if keep_seq and l_seq:
                raw = rec[o:o + (l_seq + 1) // 2]
                seq = "".join(seq_codes[b >> 4] + seq_codes[b & 0xF] for b in raw)[:l_seq]
            o += (l_seq + 1) // 2
            qual = rec[o:o + l_seq] if keep_seq and l_seq and rec[o] != 0xFF else None
            o += l_seq
            nm = _bam_int_tag(rec[o:], b"NM")
            end, blocks, ins, aligned = cigar_layout(pos, ops)
            indel = sum(n for op, n in ops if op in "ID")
            item = TrackItem(
                pos, end, "-" if flag & 16 else "+", qname, "alignment",
                score=_nm_identity(nm, aligned, indel), mapq=mapq,
                secondary=bool(flag & 0x900),
                info={"flag": flag, "_rnext": names[nref] if 0 <= nref < len(names) else "*",
                      "_pnext": npos, "_tlen": tlen, "_rawtags": rec[o:]},
                blocks=blocks, ins=ins, seq=seq)
            _put_extras(item, pos, ops, qual)
            yield names[ref_id], item


_TAG_SIZES = {b"A": 1, b"c": 1, b"C": 1, b"s": 2, b"S": 2, b"i": 4, b"I": 4, b"f": 4}
_TAG_FMT = {b"c": "<b", b"C": "<B", b"s": "<h", b"S": "<H", b"i": "<i", b"I": "<I"}


def _bam_int_tag(buf: bytes, want: bytes) -> int | None:
    o = 0
    n = len(buf)
    while o + 3 <= n:
        tag, typ = buf[o:o + 2], buf[o + 2:o + 3]
        o += 3
        if typ in _TAG_SIZES:
            size = _TAG_SIZES[typ]
            if tag == want and typ in _TAG_FMT:
                return struct.unpack(_TAG_FMT[typ], buf[o:o + size])[0]
            o += size
        elif typ in (b"Z", b"H"):
            end = buf.find(b"\x00", o)
            o = (end if end >= 0 else n) + 1
        elif typ == b"B":
            sub = buf[o:o + 1]
            (count,) = struct.unpack("<i", buf[o + 1:o + 5])
            o += 5 + count * _TAG_SIZES.get(sub, 1)
        else:
            return None
    return None


def bam_tags(buf: bytes) -> dict[str, object]:
    """All optional fields of a BAM record (the bytes after the qualities)."""
    out: dict[str, object] = {}
    o, n = 0, len(buf)
    while o + 3 <= n:
        name, typ = buf[o:o + 2].decode(errors="replace"), buf[o + 2:o + 3]
        o += 3
        if typ == b"A":
            out[name] = buf[o:o + 1].decode(errors="replace")
            o += 1
        elif typ in _TAG_FMT:
            size = _TAG_SIZES[typ]
            out[name] = struct.unpack(_TAG_FMT[typ], buf[o:o + size])[0]
            o += size
        elif typ == b"f":
            out[name] = round(struct.unpack("<f", buf[o:o + 4])[0], 6)
            o += 4
        elif typ in (b"Z", b"H"):
            end = buf.find(b"\x00", o)
            end = n if end < 0 else end
            out[name] = buf[o:end].decode(errors="replace")
            o = end + 1
        elif typ == b"B":
            sub = buf[o:o + 1]
            (count,) = struct.unpack("<i", buf[o + 1:o + 5])
            o += 5 + count * _TAG_SIZES.get(sub, 1)
            out[name] = f"array of {count}"
        else:
            break
    return out


# Coverage + junction cache for BAM (one file, built once)

# Skip unmapped (4) + secondary (256) + supplementary (2048).
_RVC_SKIP_FLAGS = 0x904
# Shard large contigs so many cores stay busy (one chrom alone used to serialize).
_RVC_SHARD_BP = 2_000_000
_RVC_MAX_WORKERS = 32


def _rvc_strand_fast(aln) -> int:
    """0 +, 1 −, 2 unknown — avoid double ``has_tag`` lookups."""
    try:
        v = aln.get_tag("XS")
    except KeyError:
        try:
            v = aln.get_tag("TS")
        except KeyError:
            return 2
        strand = 0 if v == "+" else 1 if v == "-" else 2
        if aln.is_reverse and strand < 2:
            strand = 1 - strand
        return strand
    return 0 if v == "+" else 1 if v == "-" else 2


def _rvc_scan_on_bam(bam, name: str, length: int, start: int, end: int,
                     bin_size: int) -> tuple[str, np.ndarray, dict, int]:
    """Scan ``[start, end)`` using an already-open BAM handle.

    A read is owned by the shard that contains ``reference_start`` so overlapping
    fetches never double-count. Coverage uses a sparse difference array (same
    mean as the old full-chrom reshape) plus one CIGAR pass for junctions.
    """
    n = -(-length // bin_size)
    # Pad past ``end`` so a long alignment that starts in this shard still fits.
    pad = 1 << 17  # 128 kb
    local_lo = start
    local_hi = min(n * bin_size, end + pad)
    diff = np.zeros(local_hi - local_lo + 1, dtype=np.int32)
    bucket: dict = {}
    for a in bam.fetch(name, start, end):
        if a.flag & _RVC_SKIP_FLAGS:
            continue
        rs = a.reference_start
        if rs < start or rs >= end:
            continue
        for s, e in a.get_blocks():
            if s < local_lo:
                s = local_lo
            if e > local_hi:
                e = local_hi
            if e <= s:
                continue
            diff[s - local_lo] += 1
            diff[e - local_lo] -= 1
        cig = a.cigartuples
        if not cig:
            continue
        # Cheap "any N?" without building a list of ops twice.
        has_n = False
        for op, _ln in cig:
            if op == 3:
                has_n = True
                break
        if not has_n:
            continue
        strand = _rvc_strand_fast(a)
        ref = rs
        for op, ln in cig:
            if op == 3:
                key = (ref, ref + ln)
                counts = bucket.get(key)
                if counts is None:
                    counts = bucket[key] = [0, 0, 0]
                counts[strand if strand < 2 else 2] += 1
                ref += ln
            elif op == 0 or op == 2 or op == 7 or op == 8:
                ref += ln
    depth = np.cumsum(diff[:-1])
    sums = np.zeros(n, dtype=np.float64)
    # depth[i] = coverage at genome coordinate local_lo + i. Fold into bin sums
    # (zeros past ``length`` match the old n*bin_size reshape mean).
    usable = min(len(depth), max(0, length - local_lo))
    if usable:
        d = depth[:usable]
        offset = local_lo % bin_size
        bin_i = local_lo // bin_size
        if offset and bin_i < n:
            take = min(usable, bin_size - offset)
            sums[bin_i] += float(d[:take].sum())
            d = d[take:]
            bin_i += 1
        n_full = min(len(d) // bin_size, max(0, n - bin_i))
        if n_full:
            sums[bin_i:bin_i + n_full] += d[:n_full * bin_size].reshape(
                n_full, bin_size).sum(axis=1)
            d = d[n_full * bin_size:]
            bin_i += n_full
        if len(d) and bin_i < n:
            sums[bin_i] += float(d.sum())
    return name, sums, bucket, max(1, end - start)


def _rvc_scan_batch(path_str: str, mode: str, open_kw: dict, bin_size: int,
                    shards: list[tuple[str, int, int, int]],
                    ) -> list[tuple[str, np.ndarray, dict, int]]:
    """One process: open the BAM once, scan every shard in ``shards``."""
    out: list[tuple[str, np.ndarray, dict, int]] = []
    ix_path = bam_index_path(Path(path_str))
    if mode == "rb":                     # a BAM: only the compiled reader
        if ix_path is None or ix_path.suffix.lower() not in (".bai", ".csi"):
            raise TrackError(f"{Path(path_str).name} has no .bai / .csi index.")
        rs = require_rust().BamFile(path_str, str(ix_path))
        for name, length, start, end in shards:
            sums, junc = rs.coverage_scan(name, length, start, end, bin_size,
                                          _RVC_SKIP_FLAGS)
            bucket = {(a, b): [p, m, u] for a, b, p, m, u in junc.tolist()}
            out.append((name, sums, bucket, max(1, end - start)))
        return out
    import pysam  # CRAM

    with pysam.AlignmentFile(path_str, mode, threads=1, **(open_kw or {})) as bam:
        for name, length, start, end in shards:
            out.append(_rvc_scan_on_bam(bam, name, length, start, end, bin_size))
    return out


def _rvc_scan_shard(path_str: str, mode: str, open_kw: dict, name: str, length: int,
                    start: int, end: int, bin_size: int,
                    ) -> tuple[str, np.ndarray, dict, int]:
    """Single-shard helper (tests / serial path)."""
    return _rvc_scan_batch(path_str, mode, open_kw or {}, bin_size,
                           [(name, length, start, end)])[0]


def _rvc_plan_shards(refs: list[tuple[str, int]], shard_bp: int
                     ) -> list[tuple[str, int, int, int]]:
    """(name, length, start, end) covering every base; large contigs are split."""
    shards: list[tuple[str, int, int, int]] = []
    for name, length in refs:
        if length <= shard_bp:
            shards.append((name, length, 0, length))
            continue
        for s in range(0, length, shard_bp):
            shards.append((name, length, s, min(length, s + shard_bp)))
    return shards


def _rvc_partition_shards(shards: list[tuple[str, int, int, int]], n_batches: int
                          ) -> list[list[tuple[str, int, int, int]]]:
    """Spread shards into ``n_batches`` lists balanced by base count."""
    if n_batches <= 1 or len(shards) <= 1:
        return [shards]
    n_batches = min(n_batches, len(shards))
    batches: list[list[tuple[str, int, int, int]]] = [[] for _ in range(n_batches)]
    weights = [0] * n_batches
    # largest first → greedy into the lightest batch
    ordered = sorted(shards, key=lambda x: x[3] - x[2], reverse=True)
    for sh in ordered:
        i = weights.index(min(weights))
        batches[i].append(sh)
        weights[i] += sh[3] - sh[2]
    return [b for b in batches if b]


def build_bam_coverage(path: Path, *, bin_size: int = COVERAGE_BIN,
                       progress: Callable[[str, float], None] | None = None,
                       cancel: Callable[[], bool] | None = None,
                       workers: int | None = None,
                       reference_fasta: Path | None = None,
                       shard_bp: int | None = None) -> Path:
    """Mean depth per ``bin_size`` bin for every sequence, saved as the bigWig
    ``<bam>.bw`` (returned; any genome browser opens it). When reads are spliced
    (RNA-seq), their junctions are saved as ``<bam>.junctions.bed`` from the same
    pass; for a DNA BAM no BED is written (and an old one is removed). An older
    ``.rvcov.npz`` of the same BAM is removed, being replaced by these files.

    With pysam, the genome is split into ~2 Mb shards and scanned across multiple
    processes (one BAM handle per process; true multi-core). Without pysam, a
    single-threaded pure-Python pass is used.
    """
    import os
    from concurrent.futures import ProcessPoolExecutor, as_completed

    path = Path(path)
    from .web_files import coverage_needs_all

    coverage_needs_all(path, progress, cancel)     # a web BAM: all of it, first
    profiles: dict[str, np.ndarray] = {}
    junc_store: dict = {}
    if pysam_available() or rust_reads_bam(path):
        import multiprocessing as mp

        open_kw: dict = {}
        if path.suffix.lower() == ".cram" and reference_fasta:
            open_kw["reference_filename"] = str(reference_fasta)
        mode = "rc" if path.suffix.lower() == ".cram" else "rb"
        if not pysam_available():               # Windows: the compiled reader
            rs = require_rust().BamFile(str(path), str(bam_index_path(path)))
            refs = list(zip(rs.references, rs.lengths))
            del rs
        else:
            import pysam

            with pysam.AlignmentFile(str(path), mode, threads=1, **open_kw) as bam:
                refs = list(zip(bam.references, bam.lengths))
                if not bam.has_index():
                    raise TrackError(f"{path.name} has no index (.bai / .csi). Sort and "
                                     "index it first (samtools sort, samtools index).")
        total = sum(length for _n, length in refs) or 1
        chunk = shard_bp if shard_bp is not None else _RVC_SHARD_BP
        shards = _rvc_plan_shards(refs, chunk)
        cpu = max(1, os.cpu_count() or 4)
        n_workers = workers if workers is not None else min(
            _RVC_MAX_WORKERS, cpu, max(1, len(shards)))
        path_str = str(path)
        done_bases = 0
        acc = {name: np.zeros(-(-length // bin_size), dtype=np.float64)
               for name, length in refs}

        def _merge_bucket(chrom: str, bucket: dict) -> None:
            dest = junc_store.setdefault(chrom, {})
            for key, counts in bucket.items():
                got = dest.get(key)
                if got is None:
                    dest[key] = list(counts)
                else:
                    got[0] += counts[0]
                    got[1] += counts[1]
                    got[2] += counts[2]

        def _consume(name: str, sums: np.ndarray, bucket: dict, weight: int) -> None:
            nonlocal done_bases
            acc[name][:len(sums)] += sums
            if bucket:
                _merge_bucket(name, bucket)
            done_bases += weight
            if progress:
                progress(name, min(1.0, done_bases / total))

        if n_workers <= 1 or len(shards) <= 1:
            for name, length, s, e in shards:
                if cancel is not None and cancel():
                    raise TrackError("Cancelled.")
                for row in _rvc_scan_batch(path_str, mode, open_kw, bin_size,
                                           [(name, length, s, e)]):
                    _consume(*row)
        else:
            # Several batches per worker: each opens the BAM once for its shards
            # (amortized), while progress still advances mid-run. "spawn" avoids
            # forking a Qt/GUI parent (unsafe on macOS). Fall back to a serial
            # multi-batch walk if processes cannot start (restricted CI, etc.).
            n_batches = max(n_workers, min(len(shards), n_workers * 3))
            batches = _rvc_partition_shards(shards, n_batches)
            ctx = mp.get_context("spawn")
            try:
                pool = ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx)
            except (OSError, PermissionError, RuntimeError):
                pool = None
            if pool is None:
                for batch in batches:
                    if cancel is not None and cancel():
                        raise TrackError("Cancelled.")
                    for row in _rvc_scan_batch(path_str, mode, open_kw, bin_size, batch):
                        _consume(*row)
            else:
                with pool:
                    futures = {
                        pool.submit(_rvc_scan_batch, path_str, mode, open_kw,
                                    bin_size, batch): batch
                        for batch in batches
                    }
                    for fut in as_completed(futures):
                        if cancel is not None and cancel():
                            for other in futures:
                                other.cancel()
                            raise TrackError("Cancelled.")
                        for row in fut.result():
                            _consume(*row)

        for name, length in refs:
            prof = acc[name] / bin_size
            if length % bin_size and len(prof):
                prof[-1] = acc[name][-1] / (length % bin_size)   # the last bin is shorter
            profiles[name] = prof.astype(np.float32)
    else:
        by: dict[str, list[tuple[int, int]]] = {}
        for k, (chrom, it) in enumerate(iter_bam(path, keep_seq=False)):
            if cancel is not None and k % 10000 == 0 and cancel():
                raise TrackError("Cancelled.")
            if it.secondary:
                continue
            by.setdefault(chrom, []).extend((s, e) for s, e, _q in it.blocks or
                                            [(it.start, it.end, 0)])
            for s, e, strand in item_junctions(it):
                _add_junction(junc_store, chrom, s, e, strand)
        for chrom, spans in by.items():
            arr = np.array(spans, dtype=np.int64)
            profiles[chrom] = coverage_bins(arr[:, 0], arr[:, 1], bin_size)
        refs = _bam_reference_lengths(path, profiles, bin_size)
        if progress:
            progress(path.name, 1.0)
    from .bigwig_io import write_bigwig

    out = write_bigwig(bam_bigwig_path(path), refs, profiles, bin_size)
    junc_arrays = _junction_arrays(junc_store)
    junc_out = bam_junctions_path(path)
    if any(len(a) for a in junc_arrays.values()):
        write_junction_bed(junc_out, junc_arrays, [n for n, _l in refs], path.name)
        _share_cache_with_hardlinks(path, junc_out, bam_junctions_path)
    else:                                       # DNA / unspliced: no junctions file
        for sib in _bam_hardlinks(path):
            try:
                bam_junctions_path(sib).unlink(missing_ok=True)
            except OSError:
                pass
    _share_cache_with_hardlinks(path, out)
    for sib in _bam_hardlinks(path):           # replaced by the files above
        for old in (_legacy_cache_path(sib), *_early_bigwig_paths(sib)):
            try:
                old.unlink(missing_ok=True)
            except OSError:
                pass
    return out


_STRANDS = ("+", "-", ".")


def write_junction_bed(path: Path, junctions: dict, order: list[str] | None = None,
                       source: str = "") -> Path:
    """Write junctions (chrom → (N, 5) rows of start, end, +, -, ? read counts) as
    BED6: one line per intron and strand, the score being the supporting reads
    (as regtools and STAR-based tools write it). Sorted by sequence, then start."""
    path = Path(path)
    names = list(order or []) + sorted(c for c in junctions if c not in set(order or []))
    tmp = path.with_name(path.name + ".part")
    k = 0
    with open(tmp, "w", encoding="utf-8") as fh:
        what = f" from {source}" if source else ""
        fh.write(f'track name=junctions description="Splice junctions{what} '
                 f'(score = supporting reads)"\n')
        for chrom in names:
            arr = junctions.get(chrom)
            if arr is None or not len(arr):
                continue
            arr = np.asarray(arr, dtype=np.int64)
            arr = arr[np.lexsort((arr[:, 1], arr[:, 0]))]
            for start, end, *counts in arr.tolist():
                for strand, n in zip(_STRANDS, counts):
                    if n > 0:
                        k += 1
                        fh.write(f"{chrom}\t{start}\t{end}\tJUNC{k:07d}\t{n}\t{strand}\n")
    tmp.replace(path)
    return path


def read_junction_bed(path: Path) -> dict[str, np.ndarray]:
    """Junctions from a BED (``write_junction_bed``, or any BED of introns with the
    read count as score; BED12 two-block junctions such as TopHat's give the gap
    between the blocks) → chrom → (N, 5) rows of start, end, +, -, ?."""
    store: dict = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            chrom, start, end = f[0], int(f[1]), int(f[2])
            if len(f) >= 12 and f[9].strip() == "2":      # BED12: anchors around the intron
                sizes = [int(x) for x in f[10].strip(",").split(",")]
                starts = [int(x) for x in f[11].strip(",").split(",")]
                start, end = start + starts[0] + sizes[0], start + starts[1]
            try:
                n = int(float(f[4])) if len(f) > 4 else 1
            except ValueError:
                n = 1
            strand = {"+": 0, "-": 1}.get(f[5].strip() if len(f) > 5 else ".", 2)
            counts = store.setdefault(chrom, {}).setdefault((start, end), [0, 0, 0])
            counts[strand] += max(0, n)
    out = _junction_arrays(store)
    for chrom, arr in out.items():
        if len(arr):
            out[chrom] = arr[np.lexsort((arr[:, 1], arr[:, 0]))]
    return out


def _bam_reference_lengths(path: Path, profiles: dict,
                           bin_size: int) -> list[tuple[str, int]]:
    """(name, length) of every sequence in a BAM header (pure-Python reader), or
    from the profiles when the header cannot be read."""
    try:
        refs = [(str(n), int(ln)) for n, ln in _bam_header_refs(path)]
    except (OSError, ValueError, TrackError, zlib.error, struct.error):
        refs = []
    return refs or [(c, len(p) * bin_size) for c, p in profiles.items()]


class BamCoverage:
    """Whole-genome coverage of a BAM for wide views: the ``<bam>.bw`` bigWig, or
    an older ``.rvcov.npz`` cache. ``key in cov`` tells whether a sequence is
    covered; ``profile`` gives the highest depth under each of ``n`` columns."""

    def __init__(self, bigwig=None, legacy: dict | None = None) -> None:
        self._bw = bigwig
        self._legacy = legacy
        self._memo: OrderedDict = OrderedDict()
        if bigwig is not None:
            self._names = set(bigwig.chroms())
        else:
            self._names = {k for k in (legacy or {}) if not k.startswith("__")}

    @property
    def source(self) -> Path | None:
        return self._bw.path if self._bw is not None else None

    def __contains__(self, key: str) -> bool:
        return key in self._names

    def profile(self, key: str, start: int, end: int, n: int) -> np.ndarray:
        mk = (key, int(start), int(end), int(n))
        got = self._memo.get(mk)
        if got is not None:
            return got
        if self._bw is not None:
            got = self._bw.max_profile(key, int(start), int(end), int(n))
            if got is None:
                got = np.zeros(max(0, int(n)), dtype=np.float32)
        else:
            got = window_profile(self._legacy[key], self._legacy["__bin__"],
                                 start, end, n)
        self._memo[mk] = got
        while len(self._memo) > 32:      # each view asks for a few tiles and the peak
            self._memo.popitem(last=False)
        return got

    def bins(self, key: str) -> tuple[np.ndarray, int] | None:
        """All values of one sequence (one per bin from base 0) and the bin size."""
        if key not in self._names:
            return None
        if self._bw is not None:
            return self._bw.bins(key)
        return self._legacy[key], int(self._legacy["__bin__"])

    def close(self) -> None:
        if self._bw is not None:
            self._bw.close()


def _read_junctions(data) -> tuple[dict | None, int | None]:
    """Junctions from a loaded ``.rvcov.npz``: (chrom → array, or
    None when the file never scanned junctions; total supporting reads)."""
    junc: dict = {}
    junc_ok = False
    junc_count: int | None = None
    for k in data.files:
        if k == "__junc_ok__":
            junc_ok = True
        elif k == "__junc_count__":
            junc_count = int(data[k][0])
            junc_ok = True
        elif k.startswith("__junc__"):
            junc[k[len("__junc__"):]] = np.asarray(data[k], dtype=np.int64)
            junc_ok = True
    if junc_ok and junc_count is None:
        junc_count = int(sum(int(a[:, 2:].sum()) for a in junc.values() if len(a)))
    return (junc if junc_ok else None), (junc_count if junc_ok else None)


def _fresh_candidates(path: Path, namer: Callable[[Path], Path]) -> list[Path]:
    """Cache files of a BAM and of its hard links (each file once)."""
    seen: set = set()
    out: list[Path] = []
    for sib in [path, *_bam_hardlinks(path)]:
        cache = namer(sib)
        try:
            key = cache.resolve()
        except OSError:
            key = cache
        if key in seen or not cache.is_file():
            continue
        seen.add(key)
        out.append(cache)
    return out


def load_bam_caches(path: Path) -> tuple[BamCoverage | None, dict | None, int | None]:
    """Coverage and junctions built by ``build_bam_coverage`` → ``(coverage,
    junctions, junc_count)``.

    Coverage: a ``BamCoverage`` over ``<bam>.bw`` (or an older ``.rvcov.npz``).
    Junctions: chrom → (N, 5) array of (start, end, +, -, ?) from
    ``<bam>.junctions.bed``, or None if they were never scanned. An empty dict
    means the coverage was built and no splices found (no BED is written then). ``junc_count`` is the total supporting reads (0 = unspliced), or None
    when the file never scanned junctions. Files older than the BAM are ignored;
    hard-linked BAM copies share the files.
    """
    from .bigwig_io import open_bigwig

    path = Path(path)
    try:
        bam_mtime = path.stat().st_mtime
    except OSError:
        return None, None, None
    cov: BamCoverage | None = None
    for cache in (_fresh_candidates(path, bam_bigwig_path)
                  + _fresh_candidates(path, lambda p: _early_bigwig_paths(p)[0])):
        try:
            if cache.stat().st_mtime < bam_mtime - 1:
                continue
            cov = BamCoverage(bigwig=open_bigwig(cache))
            break
        except (OSError, ValueError, struct.error, zlib.error):
            continue
    junc: dict | None = None
    junc_count: int | None = None
    for cache in (_fresh_candidates(path, bam_junctions_path)
                  + _fresh_candidates(path, lambda p: _early_bigwig_paths(p)[1])):
        try:
            if cache.stat().st_mtime < bam_mtime - 1:
                continue
            junc = read_junction_bed(cache)
            junc_count = int(sum(int(a[:, 2:].sum()) for a in junc.values() if len(a)))
            break
        except (OSError, ValueError, IndexError):
            continue
    if cov is not None and junc is None:
        junc, junc_count = {}, 0         # built here and no splices: DNA / unspliced
    if cov is not None:
        return cov, junc, junc_count
    # an older single-file cache (coverage + junctions), read until rebuilt
    for cache in _fresh_candidates(path, _legacy_cache_path):
        try:
            with np.load(cache) as data:
                if float(data["__mtime__"][0]) < bam_mtime - 1:
                    continue
                legacy = {k: data[k] for k in data.files if not k.startswith("__")}
                legacy["__bin__"] = int(data["__bin__"][0])
                junc, junc_count = _read_junctions(data)
            return BamCoverage(legacy=legacy), junc, junc_count
        except (OSError, ValueError, KeyError, zlib.error):
            continue
    return None, junc, junc_count


def load_coverage_cache(path: Path) -> dict | None:
    """Coverage of a BAM as plain arrays: chrom → one value per bin from base 0,
    plus ``__bin__`` (junctions ignored). None when nothing was built."""
    cov, _junc, _n = load_bam_caches(path)
    if cov is None:
        return None
    out: dict = {}
    step = None
    for name in sorted(cov._names):  # noqa: SLF001
        got = cov.bins(name)
        if got is None:
            continue
        out[name], st = got
        if len(out[name]):
            step = st
    out["__bin__"] = step or COVERAGE_BIN
    cov.close()
    return out


# --------------------------------------------------------------------------
# Signal tracks: a number along the genome (bigWig, bedGraph)
# --------------------------------------------------------------------------


class SignalTrack(Track):
    """A value per base range, drawn as bars. ``signal`` gives one value per pixel
    column: the highest in that column (NaN where the file has no data)."""

    kind = KIND_SIGNAL

    def fetch(self, ref_id: str, start: int, end: int) -> list[tuple[TrackItem, int]]:
        return []

    def row_count(self, ref_id: str) -> int:
        return 0

    def count(self, ref_id: str) -> int:
        return 0

    def count_in(self, ref_id: str, start: int, end: int) -> int:
        return 0

    def coverage(self, ref_id: str, start: int, end: int, n: int) -> np.ndarray | None:
        return self.signal(ref_id, start, end, n)

    def signal(self, ref_id: str, start: int, end: int, n: int) -> np.ndarray | None:
        raise NotImplementedError

    def value_at(self, ref_id: str, pos: int) -> float | None:
        got = self.signal(ref_id, pos, pos + 1, 1)
        if got is None or not len(got) or np.isnan(got[0]):
            return None
        return float(got[0])


class BigWigTrack(SignalTrack):
    """Any bigWig file. Read with ``bigwig_io.BigWigReader``: each column's highest
    value from the file's zoom levels, a few milliseconds even for a whole sequence
    (pyBigWig's ``stats`` took ~0.1 ms per column), and no pyBigWig needed."""

    format = "bigwig"

    def __init__(self, path: Path, name: str | None = None) -> None:
        super().__init__(path, name)
        from .bigwig_io import open_bigwig

        try:
            self._bw = open_bigwig(self.path)
        except (OSError, ValueError, struct.error, zlib.error) as exc:
            raise TrackError(f"Cannot open {self.path.name} as a bigWig file: {exc}") from exc
        self._lengths = self._bw.chroms()

    def chrom_names(self) -> list[str]:
        return list(self._lengths)

    def summary(self) -> str:
        """What one column of a zoomed-out view shows: "max" (the highest value under
        it: coverage peaks stay visible) or "mean". Set per track (right-click,
        or a hub's windowingFunction); a GC percent track (one value per 5 bases)
        is a mean by default, since nearly every wide column holds a 100 % window."""
        how = str(self.settings.get("summary", "") or "")
        if how in ("max", "mean"):
            return how
        return "mean" if _looks_like_gc(self) else "max"

    def signal(self, ref_id: str, start: int, end: int, n: int) -> np.ndarray | None:
        key = self.resolve(ref_id)
        if key is None or n <= 0:
            return None
        try:
            # NaN where the file has no data (past the sequence end too)
            return self._bw.profile(key, int(start), int(end), int(n), empty=np.nan,
                                    how=self.summary())
        except (OSError, ValueError, struct.error, zlib.error):
            return None


def _looks_like_gc(track) -> bool:
    """A GC percent track (UCSC's gc5Base, or one named GC percent / GC content)."""
    words = " ".join((str(getattr(track, "name", "") or ""),
                      Path(str(getattr(track, "path", "") or "")).name,
                      str(track.settings.get("label", "") or ""))).lower()
    words = words.replace("_", " ").replace("-", " ")
    return ("gc5base" in words.replace(" ", "") or "gc percent" in words
            or "gc content" in words or "gcpercent" in words.replace(" ", ""))


def _resample(values: np.ndarray, n: int) -> np.ndarray:
    if n <= 0 or not len(values):
        return np.full(max(0, n), np.nan, dtype=np.float32)
    idx = np.minimum((np.arange(n) * len(values)) // n, len(values) - 1)
    return values[idx]


class BedGraphTrack(SignalTrack):
    """bedGraph (chrom, start, end, value), read into memory, sorted per sequence."""

    format = "bedgraph"

    def __init__(self, path: Path, name: str | None = None) -> None:
        super().__init__(path, name)
        rows: dict[str, tuple[list, list, list]] = {}
        try:
            with _open_text(self.path) as fh:
                for line in fh:
                    if not line.strip() or line.startswith(("#", "track", "browser")):
                        continue
                    f = line.split()
                    if len(f) < 4:
                        continue
                    try:
                        s0, e0, v = int(f[1]), int(f[2]), float(f[3])
                    except ValueError:
                        continue
                    r = rows.setdefault(f[0], ([], [], []))
                    r[0].append(s0)
                    r[1].append(e0)
                    r[2].append(v)
        except (OSError, EOFError) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        if not rows:
            raise TrackError(f"No values found in {self.path.name}.")
        self._data: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        for chrom, (st, en, va) in rows.items():
            st_a = np.asarray(st, dtype=np.int64)
            order = np.argsort(st_a, kind="stable")
            self._data[chrom] = (st_a[order], np.asarray(en, dtype=np.int64)[order],
                                 np.asarray(va, dtype=np.float32)[order])
        # ends in order too (intervals that do not overlap, the usual case): the
        # first interval of a window is found by a search
        self._ends_sorted = {c: _sorted(d[1]) for c, d in self._data.items()}

    def chrom_names(self) -> list[str]:
        return list(self._data)

    def signal(self, ref_id: str, start: int, end: int, n: int) -> np.ndarray | None:
        key = self.resolve(ref_id)
        if key is None or n <= 0:
            return None
        st, en, va = self._data[key]
        out = np.full(n, np.nan, dtype=np.float32)
        span = max(1, end - start)
        lo = int(np.searchsorted(en, start, side="right")) if self._ends_sorted[key] else 0
        hi = int(np.searchsorted(st, end, side="left"))
        if hi <= lo:
            return out
        s_, e_, v_ = st[lo:hi], en[lo:hi], va[lo:hi]
        keep = (e_ > start) & (s_ < end)
        s_, e_, v_ = s_[keep], e_[keep], v_[keep]
        if not len(v_):
            return out
        # every interval counts in the columns its two ends fall in ...
        b0 = np.clip(((s_ - start) * n) // span, 0, n - 1)
        b1 = np.clip(((e_ - 1 - start) * n) // span, 0, n - 1)
        np.fmax.at(out, b0, v_)
        np.fmax.at(out, b1, v_)
        # ... and in every column between, through the column centres it covers
        centre = start + (np.arange(n) + 0.5) * span / n
        j = np.searchsorted(s_, centre, side="right") - 1
        ok = j >= 0
        jj = np.where(ok, j, 0)
        inside = ok & (e_[jj] > centre)
        out = np.where(inside, np.fmax(out, v_[jj]), out)
        return out.astype(np.float32)


def _sorted(arr: np.ndarray) -> bool:
    return len(arr) < 2 or bool((arr[1:] >= arr[:-1]).all())


class MethylationTrack(SignalTrack):
    """Percent methylated along the sequence, one cytosine context (CG, CHG or CHH)
    and one modification (5mC, 5hmC…) per track, from a modkit bedMethyl or a Bismark
    file (``backends.methylation``). The scale is fixed at 0 to 100 %.

    A file added by hand opens as its first context; ``more_tracks`` gives the
    others, so one file becomes a track per context. A session names the context
    of each (``settings["context"]``, ``settings["mod"]``)."""

    format = "methylation"
    zero_is_data = True            # 0 % is a measurement, drawn apart from "no data"

    def __init__(self, path: Path, name: str | None = None, *, context: str | None = None,
                 code: str | None = None, reference_fasta: Path | None = None,
                 progress=None, cancel=None, _file=None) -> None:
        super().__init__(path, name)
        from . import methylation as me

        try:
            self._file = _file or me.open_file(self.path, reference_fasta, progress, cancel)
        except me.MethylationError as exc:
            raise TrackError(str(exc)) from exc
        pairs = self._file.pairs
        self._first = context is None
        if context is None:
            code, context = pairs[0]
        self.context = str(context)
        self.code = str(code or "m")
        mod = me.MOD_NAMES.get(self.code, self.code)
        what = mod if self.context == me.ALL else f"{self.context} {mod}"
        if name is None:
            self.name = f"{self.path.name} · {what}"
        self.settings.update({
            "context": self.context, "mod": self.code, "range_min": 0.0,
            "range_max": 100.0,
            "color": me.CONTEXT_COLORS.get(self.context, me.CONTEXT_COLORS[me.ALL])})
        if self.context != me.ALL and self._file.needs_reference() \
                and not self._file.has_reference():
            self.warnings.append(
                "This file does not say each site's context and no reference is open "
                "to work it out.")

    def more_tracks(self) -> list["MethylationTrack"]:
        """The file's other contexts and modifications, for a file opened without
        naming one."""
        if not self._first:
            return []
        return [MethylationTrack(self.path, context=ctx, code=code, _file=self._file)
                for code, ctx in self._file.pairs[1:]]

    def chrom_names(self) -> list[str]:
        return self._file.contigs()

    def min_cov(self) -> int:
        try:
            return max(1, int(self.settings.get("min_cov", 1)))
        except (TypeError, ValueError):
            return 1

    def signal(self, ref_id: str, start: int, end: int, n: int) -> np.ndarray | None:
        key = self.resolve(ref_id)
        if key is None or n <= 0:
            return None
        return self._file.signal(key, ref_id, int(start), int(end), int(n),
                                 context=self.context, code=self.code,
                                 min_cov=self.min_cov())

    def sampled(self, start: int, end: int) -> bool:
        """True when a view this wide shows a sample of the sites."""
        return self._file.sampled(int(start), int(end))

    def region_totals(self, ref_id: str, start: int, end: int) -> dict:
        key = self.resolve(ref_id)
        if key is None:
            return {}
        return self._file.region_totals(key, ref_id, int(start), int(end),
                                        code=self.code, min_cov=self.min_cov())


# --------------------------------------------------------------------------
# Variant tracks: VCF sites and per-sample genotypes
# --------------------------------------------------------------------------

GT_NONE, GT_NOCALL, GT_HOMREF, GT_HET, GT_HOMALT = 0, 1, 2, 3, 4
GT_NAMES = {GT_NOCALL: "no call", GT_HOMREF: "hom ref", GT_HET: "het",
            GT_HOMALT: "hom var"}
VARIANT_WINDOW = 2_000_000       # an indexed VCF is read for views up to this wide
VARIANT_FETCH_LIMIT = 200_000    # variants read per window at most


def genotype_code(gt: str) -> int:
    """VCF GT text ("0/1", "1|1", "./.", "0") -> GT_* code."""
    if not gt:
        return GT_NOCALL
    alleles = gt.replace("|", "/").split("/")
    if any(a in (".", "") for a in alleles):
        return GT_NOCALL
    if all(a == "0" for a in alleles):
        return GT_HOMREF
    if len(set(alleles)) == 1:
        return GT_HOMALT
    return GT_HET


def _variant_item(chrom: str, pos: int, vid: str, ref: str, alt: str, qual: str,
                  filt: str, info_raw: str) -> TrackItem:
    from editbrowser.backends.gff_features import _parse_vcf_info, _vcf_variant_type

    start = pos - 1
    end = start + max(1, len(ref) if ref not in (".", "") else 1)
    info = _parse_vcf_info(info_raw)
    info["REF"], info["ALT"] = ref, alt
    if qual not in (".", ""):
        info["QUAL"] = qual
    if filt not in (".", ""):
        info["FILTER"] = filt
    name = vid if vid not in (".", "") else f"{ref}>{alt.split(',')[0]}"
    return TrackItem(start, end, ".", name, _vcf_variant_type(ref, alt), info=info)


class VariantTrack(Track):
    """VCF / BCF. Each variant is a TrackItem (ID or REF>ALT as its name, INFO,
    REF, ALT, QUAL, FILTER in ``info``); ``variants`` adds a genotype matrix
    (variants x samples, GT_* codes). A bgzipped file with a tabix / CSI index is
    read window by window (pysam); any other file is read whole."""

    kind = KIND_VARIANT
    format = "vcf"

    def __init__(self, path: Path, name: str | None = None) -> None:
        super().__init__(path, name)
        self.samples: list[str] = []
        self._gts: dict[str, np.ndarray] = {}
        self._vf = None
        self._win: tuple | None = None          # (key, lo, hi, ChromIndex, gts)
        low = self.path.name.lower()
        indexed = low.endswith((".gz", ".bgz", ".bcf")) and any(
            Path(str(self.path) + ext).is_file() for ext in (".tbi", ".csi"))
        if indexed and pysam_available():
            self._open_indexed()
        elif indexed and not low.endswith(".bcf"):
            self._open_indexed_text()           # no pysam (Windows): tabix_reader
        elif low.endswith(".bcf"):
            raise TrackError("BCF files need pysam and an index (bcftools index).")
        else:
            self._read_all()

    # ---- whole file

    def _read_all(self) -> None:
        rows: dict[str, list] = {}
        try:
            with _open_text(self.path) as fh:
                for line in fh:
                    if line.startswith("##"):
                        continue
                    if line.startswith("#"):
                        cols = line.rstrip("\n").split("\t")
                        self.samples = cols[9:] if len(cols) > 9 else []
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 8:
                        continue
                    try:
                        pos = int(f[1])
                    except ValueError:
                        continue
                    it = _variant_item(f[0], pos, f[2], f[3], f[4], f[5], f[6], f[7])
                    codes = b""
                    if len(f) > 9:
                        fmt = f[8].split(":")
                        gi = fmt.index("GT") if "GT" in fmt else -1
                        codes = bytes(genotype_code(c.split(":")[gi]) if gi >= 0
                                      else GT_NOCALL for c in f[9:])
                    rows.setdefault(f[0], []).append((it, codes))
        except (OSError, EOFError, UnicodeDecodeError) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        if not rows:
            raise TrackError(f"No variants found in {self.path.name}.")
        n = len(self.samples)
        for chrom, got in rows.items():
            got.sort(key=lambda r: (r[0].start, r[0].end))
            self._chroms[chrom] = ChromIndex([it for it, _c in got])
            gts = np.full((len(got), n), GT_NOCALL, dtype=np.uint8)
            for i, (_it, codes) in enumerate(got):
                if codes:
                    gts[i, :min(n, len(codes))] = np.frombuffer(codes, dtype=np.uint8)[:n]
            self._gts[chrom] = gts

    # ---- indexed

    def _open_indexed(self) -> None:
        import pysam

        try:
            self._vf = pysam.VariantFile(str(self.path))
        except (OSError, ValueError) as exc:
            raise TrackError(f"Cannot open {self.path.name}: {exc}") from exc
        self.samples = list(self._vf.header.samples)
        self.read_window = VARIANT_WINDOW
        self._names = list(self._vf.header.contigs) or list(self._vf.index.keys())

    def _open_indexed_text(self) -> None:
        """``_open_indexed`` for a bgzipped VCF without pysam: its lines through the
        index, parsed as ``_read_all`` parses them."""
        from .tabix_reader import TabixFile

        try:
            self._vf = TabixFile(self.path)
            head = self._vf.header
        except (OSError, ValueError) as exc:
            raise TrackError(f"Cannot open {self.path.name}: {exc}") from exc
        cols = head[-1].split("\t") if head and head[-1].startswith("#CHROM") else []
        self.samples = cols[9:] if len(cols) > 9 else []
        self.read_window = VARIANT_WINDOW
        contigs = [ln.split("ID=", 1)[1].split(",", 1)[0].rstrip(">")
                   for ln in head if ln.startswith("##contig=<") and "ID=" in ln]
        self._names = contigs or self._vf.contigs

    def _window_text(self, key: str, lo: int, hi: int):
        """``_window``'s reads for a ``TabixFile`` (no pysam)."""
        items: list[TrackItem] = []
        codes: list[bytes] = []
        try:
            lines = self._vf.fetch(key, lo, hi) if key in self._vf.contigs else ()
            for line in lines:
                f = line.split("\t")
                if len(f) < 8:
                    continue
                try:
                    pos = int(f[1])
                except ValueError:
                    continue
                it = _variant_item(f[0], pos, f[2], f[3], f[4], f[5], f[6], f[7])
                items.append(it)
                c = b""
                if len(f) > 9:
                    fmt = f[8].split(":")
                    gi = fmt.index("GT") if "GT" in fmt else -1
                    c = bytes(genotype_code(x.split(":")[gi]) if gi >= 0 else GT_NOCALL
                              for x in f[9:])
                codes.append(c)
                if len(items) >= VARIANT_FETCH_LIMIT:
                    hi = it.end            # what was read is complete up to here
                    break
        except (ValueError, OSError) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        return items, codes, hi

    def chrom_names(self) -> list[str]:
        return self._names if self._vf is not None else list(self._chroms)

    def _window(self, key: str, start: int, end: int):
        w = self._win
        if w is not None and w[0] == key and w[1] <= start and end <= w[2]:
            return w[3], w[4]
        span = max(1, end - start)
        lo, hi = max(0, start - span), end + span
        items: list[TrackItem] = []
        codes: list[bytes] = []
        try:
            from .tabix_reader import TabixFile

            text = isinstance(self._vf, TabixFile)
            if text:
                items, codes, hi = self._window_text(key, lo, hi)
            for rec in (() if text else self._vf.fetch(key, lo, hi)):
                alts = ",".join(rec.alts or ())
                info = ";".join(f"{k}={v if not isinstance(v, tuple) else ','.join(map(str, v))}"
                                for k, v in rec.info.items())
                it = _variant_item(key, rec.pos, rec.id or ".", rec.ref or ".", alts or ".",
                                   "." if rec.qual is None else f"{rec.qual:g}",
                                   ";".join(rec.filter.keys()) or ".", info)
                items.append(it)
                row = []
                for smp in rec.samples.values():
                    g = smp.get("GT") if "GT" in rec.format else None
                    if not g or any(a is None for a in g):
                        row.append(GT_NOCALL)
                    elif all(a == 0 for a in g):
                        row.append(GT_HOMREF)
                    elif len(set(g)) == 1:
                        row.append(GT_HOMALT)
                    else:
                        row.append(GT_HET)
                codes.append(bytes(row))
                if len(items) >= VARIANT_FETCH_LIMIT:
                    hi = it.end            # what was read is complete up to here
                    break
        except (ValueError, OSError) as exc:
            raise TrackError(f"Cannot read {self.path.name}: {exc}") from exc
        ix = ChromIndex(items)
        n = len(self.samples)
        gts = np.full((len(items), n), GT_NOCALL, dtype=np.uint8)
        for i, c in enumerate(codes):
            if c:
                gts[i, :n] = np.frombuffer(c, dtype=np.uint8)[:n]
        self._win = (key, lo, hi, ix, gts)
        return ix, gts

    # ---- queries

    def index(self, ref_id: str) -> ChromIndex | None:
        key = self.resolve(ref_id)
        if key is None:
            return None
        if self._vf is not None:
            w = self._win
            return w[3] if w is not None and w[0] == key else None
        return self._chroms.get(key)

    def variants(self, ref_id: str, start: int, end: int):
        """(variant items overlapping [start, end), their genotypes: an array of
        len(items) x len(samples) GT_* codes)."""
        key = self.resolve(ref_id)
        empty = ([], np.zeros((0, len(self.samples)), dtype=np.uint8))
        if key is None:
            return empty
        if self._vf is not None:
            if not self.reads_visible(start, end):
                return empty
            ix, gts = self._window(key, start, end)
        else:
            ix, gts = self._chroms.get(key), self._gts.get(key)
            if ix is None:
                return empty
        idx = ix.query(start, end)
        return [ix.items[i] for i in idx], gts[idx] if len(idx) else empty[1]

    def fetch(self, ref_id: str, start: int, end: int) -> list[tuple[TrackItem, int]]:
        return [(it, 0) for it in self.variants(ref_id, start, end)[0]]

    def row_count(self, ref_id: str) -> int:
        return len(self.samples)

    def count(self, ref_id: str) -> int:
        if self._vf is not None:
            return 0                    # not known without reading the whole file
        ix = self._chroms.get(self.resolve(ref_id) or "")
        return len(ix) if ix is not None else 0

    def count_in(self, ref_id: str, start: int, end: int) -> int:
        return len(self.variants(ref_id, start, end)[0])

    def allele_freq(self, item: TrackItem, gts_row: np.ndarray | None) -> float | None:
        """Alternate allele frequency: INFO AF, or worked out from the genotypes."""
        af = item.info.get("AF")
        if af:
            try:
                return max(0.0, min(1.0, float(str(af).split(",")[0])))
            except ValueError:
                pass
        if gts_row is None or not len(gts_row):
            return None
        called = gts_row[gts_row >= GT_HOMREF]
        if not len(called):
            return None
        alt = (called == GT_HET).sum() + 2 * (called == GT_HOMALT).sum()
        return float(alt) / (2 * len(called))

    def search(self, text: str, limit: int = 200):
        """Variants whose ID or INFO contains ``text`` (whole-file VCFs only)."""
        if self._vf is not None:
            return [], 0
        q = text.strip().lower()
        if not q:
            return [], 0
        hits = [(c, it) for c, ix in self._chroms.items() for it in ix.items
                if q in it.name.lower() or any(q in str(v).lower() for v in it.info.values())]
        return hits[:limit], len(hits)


# --------------------------------------------------------------------------
# Opening files and sessions
# --------------------------------------------------------------------------


def track_kind_for(path: Path) -> str | None:
    """'annotation' / 'paf' / 'sam' / 'bam' / 'bigwig' / 'bedgraph' / 'repeatmasker' /
    'blast', or None for an unknown file."""
    name = Path(path).name.lower()
    if name.endswith(VCF_SUFFIXES):
        return "vcf"
    from . import methylation as me

    # modkit bedMethyl and Bismark files are told by their columns, not their names
    # (a bedMethyl is often called .bed, a cytosine report .txt)
    if name.endswith(me.SNIFF_SUFFIXES) and me.sniff(Path(path)) is not None:
        return "methylation"

    from .maf_align import is_maf_file   # genome alignments (Multiz, LAST, Cactus)

    if is_maf_file(Path(path)):
        return "maf"
    from .peaks import is_peak_file      # ChIP / ATAC / CUT&RUN peaks (narrowPeak…)

    if is_peak_file(Path(path)):
        return "peaks"
    from .bigbed import BIGBED_SUFFIXES
    from .genbank import GENBANK_SUFFIXES

    if name.endswith(BIGBED_SUFFIXES):
        return "bigbed"            # bigBed, bigGenePred, bigNarrowPeak (told apart inside)
    if name.endswith(GENBANK_SUFFIXES):
        return "genbank"
    if name.endswith(BIGWIG_SUFFIXES):
        return "bigwig"
    if name.endswith(BEDGRAPH_SUFFIXES):
        return "bedgraph"
    if name.endswith(ANNOTATION_SUFFIXES):
        return "annotation"
    if name.endswith(PAF_SUFFIXES):
        return "paf"
    if name.endswith(SAM_SUFFIXES):
        return "sam"
    if name.endswith(BAM_SUFFIXES):
        return "bam"
    if name.endswith(REPEATMASKER_SUFFIXES) or looks_like_repeatmasker(Path(path)):
        return "repeatmasker"
    if looks_like_blast_table(Path(path)):
        return "blast"
    return None


def _open_alignment_track(path: Path, *, kind: str,
                          reference_fasta: Path | None = None) -> Track:
    """BAM / CRAM (a SAM is opened as the BAM made from it, see ``open_track``).
    Indexing is done by the UI before open (ask + progress); a BAM without pysam
    (Windows) uses the in-memory reader.
    """
    path = Path(path)
    if (pysam_available() and bam_index_path(path) is not None) or rust_reads_bam(path):
        return IndexedBamTrack(path, reference_fasta=reference_fasta)
    if path.suffix.lower() == ".cram":
        raise TrackError(
            f"{path.name} has no index (.crai). Sort and index it first "
            "(Tools → samtools), or open a BAM.")
    if pysam_available():
        raise TrackError(
            f"{path.name} has no index (.bai / .csi). Sort and index it first "
            "(Tools → samtools), then add the track again.")
    return MemoryBamTrack(path)


def open_track(path: Path, *, reference_names: Iterable[str] = (),
               reference_fasta: Path | None = None, settings: dict | None = None,
               progress=None, cancel=None) -> Track:
    """Open a track file.

    ``progress(status, frac)`` reports 0..1 for the current file (annotation parses
    stream with byte progress). ``cancel()`` returning True aborts with
    ``TrackError("Cancelled.")``.
    """
    # a web address, or a file in the web cache (web_tracks.py)
    from .web_tracks import open_web_track

    web = open_web_track(path, reference_names=reference_names,
                         reference_fasta=reference_fasta, settings=settings,
                         progress=progress, cancel=cancel)
    if web is not None:
        return web
    path = Path(path)
    if not path.is_file():
        raise TrackError(f"{path} does not exist.")
    if cancel is not None and cancel():
        raise TrackError("Cancelled.")
    kind = track_kind_for(path)
    if kind == "sam" or path.name.lower().endswith(".cram"):
        # SAM (text, no index) and CRAM (not read by the Rust reader) are converted
        # once to a sorted, indexed BAM beside them (reused after that) and read by
        # the Rust reader like any BAM
        from .samtools_cli import ensure_indexed_bam

        path, kind = ensure_indexed_bam(path, reference_fasta=reference_fasta), "bam"
    if (settings or {}).get("view") == "junctions" and kind in ("bam", "sam"):
        track: Track = JunctionTrack(path, reference_fasta=reference_fasta)
        track.settings.update(settings or {})
        return track
    if (settings or {}).get("view") == "coverage" and kind in ("bam", "sam"):
        track = CoverageTrack(path, reference_fasta=reference_fasta)
        track.settings.update(settings or {})
        return track
    if progress is not None:
        progress("Opening…", 0.0)
    if kind == "annotation" and (settings or {}).get("editable"):
        from editbrowser.backends.gene_models import GeneEditTrack

        track = GeneEditTrack(path, progress=progress, cancel=cancel)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "annotation":
        from .tabix_tracks import TabixAnnotationTrack, can_read_by_region

        if can_read_by_region(path):          # bgzip + tabix: one sequence at a time
            track = TabixAnnotationTrack(path, progress=progress, cancel=cancel)
        else:
            track = AnnotationTrack(path, progress=progress, cancel=cancel)
    elif kind == "genbank":
        track = AnnotationTrack(path, progress=progress, cancel=cancel)
    elif kind == "bigbed":
        from .bigbed import BigBedReader, BigBedTrack, BigPeakTrack

        try:
            reader = BigBedReader(path)
        except (OSError, ValueError, struct.error) as exc:
            raise TrackError(f"Cannot read {path.name}: {exc}") from exc
        if reader.kind in ("narrowpeak", "broadpeak"):
            track = BigPeakTrack(path, reader=reader)
            kind = "peaks"
        else:
            track = BigBedTrack(path, reader=reader, progress=progress)
    elif kind == "paf":
        track = PafTrack(path)
        if progress is not None:
            progress("Done", 1.0)
    elif kind in ("sam", "bam"):
        track = _open_alignment_track(path, kind=kind, reference_fasta=reference_fasta)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "vcf":
        track = VariantTrack(path)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "bigwig":
        track = BigWigTrack(path)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "bedgraph":
        track = BedGraphTrack(path)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "peaks":
        from .peaks import PeakTrack

        track = PeakTrack(path)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "methylation":
        st = settings or {}
        track = MethylationTrack(path, context=st.get("context"), code=st.get("mod"),
                                 reference_fasta=reference_fasta, progress=progress,
                                 cancel=cancel)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "maf":
        from .maf_align import MafTrack

        track = MafTrack(path, reference_names=reference_names, progress=progress,
                         cancel=cancel)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "repeatmasker":
        track = RepeatMaskerTrack(path)
        if progress is not None:
            progress("Done", 1.0)
    elif kind == "blast":
        track = BlastTrack(path, genome_side=(settings or {}).get("genome_side", "auto"),
                           reference_names=reference_names)
        if progress is not None:
            progress("Done", 1.0)
    else:
        raise TrackError(f"{path.name}: unknown track format. Use GFF/GTF/BED/VCF, GenBank, "
                         "bigBed, PAF, SAM, "
                         "BAM, bigWig, bedGraph, narrowPeak / broadPeak, methylation calls "
                         "(modkit bedMethyl, Bismark), RepeatMasker (.out) or BLAST tabular "
                         "output (-outfmt 6).")
    if settings:
        track.settings.update(settings)
        if settings.get("igv_name"):
            track.name = str(settings["igv_name"])   # named in IGV (an IGV session)
        if kind == "peaks":
            track.shade()               # a saved "Shade peaks by"
    return track


SESSION_EXTRAS = ("bookmarks", "bookmark_groups", "bookmark_shown", "recent",
                  "density_track")     # kept when only the tracks are rewritten


def write_session(path: Path, reference: Path, tracks: list[Track] | list[dict],
                  locus: str = "", extras: dict | None = None) -> Path:
    """Write a session. ``extras`` (bookmarks, recent places) replace the file's own;
    those not given are kept from the file as it is."""
    data = {"format": SESSION_FORMAT, "version": 1, "reference": str(reference),
            "tracks": [t.to_json() if isinstance(t, Track) else t for t in tracks],
            "locus": locus,
            # where the session was when written: after the folder is moved or
            # copied to another computer, its files are found from here
            "written_in": str(Path(path).resolve().parent)}
    old: dict = {}
    if Path(path).is_file():
        try:
            old = load_session_data(Path(path))
        except (OSError, ValueError):
            old = {}
    for key in SESSION_EXTRAS:
        if extras is not None and key in extras:
            data[key] = extras[key]
        elif isinstance(old, dict) and key in old:
            data[key] = old[key]
    from .web_files import session_add_urls

    session_add_urls(data)          # files from the web keep their address too
    if isinstance(old, dict) and isinstance(old.get("igv"), dict):
        data["igv"] = old["igv"]    # parts of an IGV session EditBrowser does not show
    save_session_data(Path(path), data)
    return Path(path)


def update_session_extras(path: Path, extras: dict) -> None:
    """Rewrite only the bookmarks / recent places of a session file."""
    try:
        data = load_session_data(Path(path))
    except (OSError, ValueError):
        return
    if not isinstance(data, dict) or data.get("format") != SESSION_FORMAT:
        return
    for key in SESSION_EXTRAS:
        if key in extras:
            data[key] = extras[key]
    save_session_data(Path(path), data)


IGV_SESSION_SUFFIX = ".xml"     # a session IGV saved (EditBrowser opens it too)
JBROWSE_SESSION_SUFFIX = ".jbrowse"   # a JBrowse Desktop session (JSON)


def session_stem(path: Path) -> str:
    """The name of a session file without its ending (.ebsession, .rvgb, .xml, .jbrowse)."""
    name = Path(path).name
    for suf in SESSION_SUFFIXES + (IGV_SESSION_SUFFIX, JBROWSE_SESSION_SUFFIX, ".json"):
        if name.lower().endswith(suf):
            return name[: -len(suf)]
    return Path(path).stem


# Save session as: the formats offered, EditBrowser's own first (qian 2026-12-17)
SAVE_FORMATS = (("EditBrowser session (*.ebsession)", SESSION_SUFFIX),
                ("IGV session (*.xml)", IGV_SESSION_SUFFIX),
                ("JBrowse 2 session (*.jbrowse)", JBROWSE_SESSION_SUFFIX))
SAVE_FILTER = ";;".join(f for f, _s in SAVE_FORMATS)
OPEN_FILTER = ("Session (*.ebsession *.ebgb *.rvgb *.xml *.jbrowse *.json *.txt);;All files (*)")


def _server_address(p) -> bool:
    """A file from the person's own server (sftp://), or the cached copy of one."""
    if not p:
        return False
    from .sftp_files import is_sftp

    if is_sftp(p):
        return True
    try:
        from .web_files import is_web_path, url_of

        return is_web_path(p) and is_sftp(url_of(p) or "")
    except Exception:  # noqa: BLE001
        return False


def session_save_formats(reference, tracks, reference_url: str = "") -> tuple:
    """The formats a session can be saved in (qian 2026-12-17: only those whose
    program can open what it holds). IGV, JBrowse and UCSC cannot read files from
    the person's own server (sftp://), so a session with any such file, genome or
    track, is saved as an EditBrowser session only."""
    items = [reference, reference_url]
    for t in tracks or []:
        d = t.to_json() if hasattr(t, "to_json") else t
        if isinstance(d, dict):
            items += [d.get("path"), d.get("url")]
    if any(_server_address(str(x)) for x in items if x):
        return SAVE_FORMATS[:1]
    return SAVE_FORMATS


def save_filter_for(formats) -> str:
    return ";;".join(f for f, _s in formats)


def with_session_suffix(path, chosen_filter: str = "", formats=None) -> Path:
    """A name typed in Save session as, with the ending of the format chosen when it
    has no session ending of its own."""
    path = Path(path)
    low = path.name.lower()
    allowed = tuple(s for _f, s in (formats or SAVE_FORMATS)) + (OLD_SESSION_SUFFIX,)
    if low.endswith(allowed):
        return path
    for suf in (IGV_SESSION_SUFFIX, JBROWSE_SESSION_SUFFIX):
        if low.endswith(suf):            # a format this session cannot be saved in
            return path.with_name(path.name[: -len(suf)] + SESSION_SUFFIX)
    suffix = next((s for f, s in (formats or SAVE_FORMATS)
                   if chosen_filter and f == chosen_filter), SESSION_SUFFIX)
    return path.with_name(path.name + suffix)


def is_session_path(path: Path) -> bool:
    """A session file EditBrowser opens: ``.ebsession`` (or an older ``.ebgb`` / ``.rvgb``), an IGV
    session ``.xml``, or a JBrowse 2 session (``.jbrowse``, or a JBrowse ``.json``)."""
    path = Path(path)
    low = path.name.lower()
    if low.endswith(SESSION_SUFFIXES) or low.endswith(JBROWSE_SESSION_SUFFIX):
        return True
    if low.endswith(IGV_SESSION_SUFFIX):
        from .igv_session import looks_like_igv_session

        return looks_like_igv_session(path)
    if low.endswith(".json"):
        from .jbrowse_session import looks_like_jbrowse_file

        return looks_like_jbrowse_file(path)
    return False


def load_session_data(path: Path) -> dict:
    """A session file's own data, paths as written: EditBrowser's JSON (.ebsession, .rvgb),
    an IGV session (XML) or a JBrowse 2 session, told apart by what they hold. Raises
    OSError or ValueError."""
    text = Path(path).read_text(encoding="utf-8")
    from . import igv_session as igv

    if igv.is_xml_text(text):
        data = igv.from_igv_xml(text, Path(path))
    else:
        data = json.loads(text)
        if isinstance(data, dict) and data.get("format") != SESSION_FORMAT:
            from . import jbrowse_session as jbs

            if jbs.looks_like_jbrowse(data):
                data = jbs.from_jbrowse(text, Path(path))
    if not isinstance(data, dict):
        raise ValueError("not a session")
    return data


def save_session_data(path: Path, data: dict) -> None:
    """Write a session in the format its name says: ``.xml`` an IGV session,
    ``.jbrowse`` (or ``.json``) a JBrowse 2 session, anything else EditBrowser's own
    (.ebsession). IGV and JBrowse files carry the whole EditBrowser session in a part
    those programs skip, so nothing is lost when EditBrowser opens them again."""
    low = Path(path).name.lower()
    if low.endswith(IGV_SESSION_SUFFIX):
        from . import igv_session as igv

        text = igv.to_igv_xml(data, session_path=Path(path))
    elif low.endswith((JBROWSE_SESSION_SUFFIX, ".json")):
        from . import jbrowse_session as jbs

        text = jbs.to_jbrowse(data, session_path=Path(path))
    else:
        text = json.dumps(data, indent=1)
    tmp = Path(str(path) + ".saving")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def read_session(path: Path) -> dict:
    try:
        data = load_session_data(Path(path))
    except (OSError, ValueError) as exc:
        raise TrackError(f"Cannot read {Path(path).name}: {exc}") from exc
    if data.get("format") != SESSION_FORMAT:
        raise TrackError(f"{Path(path).name} is not a genome browser session.")
    base = Path(path).parent
    old_base = data.get("written_in") or ""

    def resolve(p: str) -> str:
        q = Path(p)
        if not q.is_absolute():
            return str(base / q)
        if not p or q.exists():
            return p
        # the file is not where the session says: the session's folder was moved
        # (or sent to someone). Look in the same place under the new folder, then
        # beside the session.
        if old_base:
            try:
                moved = base / q.relative_to(old_base)
            except ValueError:
                moved = None
            if moved is not None and moved.exists():
                return str(moved)
        beside = base / q.name
        return str(beside) if beside.exists() else p

    data["reference"] = resolve(data.get("reference", ""))
    for t in data.get("tracks", []):
        t["path"] = resolve(t.get("path", ""))
    from .web_files import session_use_urls

    session_use_urls(data)          # a web file not in this computer's cache: its address
    return data


def session_path_for(reference: Path) -> Path:
    """``<reference name>_browser.ebsession`` next to the reference (never overwrites)."""
    reference = Path(reference)
    base = reference.with_name(reference.name + "_browser")
    cand = Path(str(base) + SESSION_SUFFIX)
    k = 2
    while cand.exists():
        cand = Path(f"{base}_{k}{SESSION_SUFFIX}")
        k += 1
    return cand


def parse_locus(text: str) -> tuple[str, int, int] | None:
    """``chr5:35,618,000-35,630,000`` / ``chr5:35618000`` / ``chr5`` → (name, start1, end1)."""
    t = text.strip().replace(",", "")
    m = re.fullmatch(r"(.+?):(\d+)(?:\s*[-–.]+\s*(\d+))?", t)
    if m:
        a = int(m.group(2))
        b = int(m.group(3)) if m.group(3) else a
        return m.group(1), min(a, b), max(a, b)
    return None


# --------------------------------------------------------------------------
# Reference FASTA with random access (samtools-style .fai)
# --------------------------------------------------------------------------


@dataclass
class FaiEntry:
    name: str
    length: int
    offset: int
    line_bases: int
    line_bytes: int


def fai_path(path: Path) -> Path:
    path = Path(path)
    return path.with_name(path.name + ".fai")


def fai_is_current(path: Path) -> bool:
    """True when ``<fasta>.fai`` exists and is at least as new as the FASTA."""
    path = Path(path)
    if path.name.lower().endswith(".2bit"):
        return path.is_file()            # a .2bit holds its own index
    fai = fai_path(path)
    try:
        return fai.is_file() and fai.stat().st_size > 0 and fai.stat().st_mtime >= path.stat().st_mtime
    except OSError:
        return False


class PlainGzipFasta(TrackError):
    """A FASTA compressed with plain gzip: it cannot be read by position (the app
    offers a bgzip or an uncompressed copy, see seq_files)."""


def fasta_index(path: Path, progress=None, cancel=None) -> dict[str, FaiEntry]:
    """Read ``<fasta>.fai`` when current, otherwise build it in one pass (and save it
    next to the FASTA when the folder is writable).

    Also reads a UCSC .2bit (its own index) and a bgzip-compressed FASTA (``.fai``
    of the uncompressed text, plus ``.gzi``, the same files ``samtools faidx``
    writes). A FASTA compressed with plain gzip raises ``PlainGzipFasta``.

    ``progress(done_bytes, total_bytes)`` is called while a new index is built.
    ``cancel()`` returning true raises ``IndexCancelled`` and writes nothing.
    Indexing is this one pass over the file; it does not call pysam."""
    from . import seq_files as sf

    path = Path(path)
    if sf.is_twobit(path):
        try:
            reader = sf.open_twobit(path)
            return {n: FaiEntry(n, ln, 0, 0, 0) for n, ln in reader.lengths().items()}
        except (ValueError, struct.error) as exc:
            raise TrackError(f"Cannot read {path.name}: {exc}") from exc
    bgzf = False
    if path.name.lower().endswith((".gz", ".bgz")):
        kind = sf.gzip_kind(path)
        if kind == "gzip":
            raise PlainGzipFasta(
                f"{path.name} is compressed with gzip, which cannot be read by "
                "position. Open it again to make a bgzip or an uncompressed copy, or "
                "compress it with bgzip (bgzip -d then bgzip).")
        bgzf = kind == "bgzf"
        if bgzf:
            sf.ensure_gzi(path, cancel=cancel)
    fai = fai_path(path)
    if fai_is_current(path):
        try:
            out = _read_fai(fai)
            if out:
                return out
        except (OSError, ValueError):
            pass
    total = path.stat().st_size
    out: dict[str, FaiEntry] = {}
    cur: FaiEntry | None = None
    step = max(1, total // 200) if total else 1
    next_report = step
    if bgzf:
        lines, done = sf.iter_text_lines(path)
    else:
        fh = path.open("rb")
        lines, done = fh, None
    try:
        pos = 0
        for raw in lines:
            n = len(raw)
            if raw.startswith(b">"):
                words = raw[1:].split()
                name = words[0].decode(errors="replace") if words else ""
                cur = FaiEntry(name, 0, pos + n, 0, 0)
                out[name] = cur
            elif cur is not None:
                bases = len(raw.rstrip(b"\r\n"))
                if cur.line_bases == 0:
                    cur.line_bases, cur.line_bytes = bases, n
                cur.length += bases
            pos += n
            at = done() if done is not None else pos
            if at >= next_report:
                if cancel is not None and cancel():
                    raise IndexCancelled("Indexing cancelled.")
                if progress is not None:
                    progress(min(at, total), total)
                next_report = at + step
    except (OSError, EOFError, zlib.error) as exc:
        raise TrackError(f"Cannot read {path.name}: {exc}") from exc
    finally:
        if done is None:
            fh.close()
        else:
            lines.close()
    if cancel is not None and cancel():
        raise IndexCancelled("Indexing cancelled.")
    if progress is not None:
        progress(total, total)
    try:
        fai.write_text("".join(f"{e.name}\t{e.length}\t{e.offset}\t{e.line_bases}\t"
                               f"{e.line_bytes}\n" for e in out.values()), encoding="utf-8")
    except OSError:
        pass
    return out


def _read_fai(fai: Path) -> dict[str, FaiEntry]:
    out: dict[str, FaiEntry] = {}
    for line in Path(fai).read_text(encoding="utf-8").splitlines():
        c = line.split("\t")
        if len(c) >= 5:
            out[c[0]] = FaiEntry(c[0], int(c[1]), int(c[2]), int(c[3]), int(c[4]))
    return out


def fetch_sequence(path: Path, entry: FaiEntry, start: int = 0, end: int | None = None) -> str:
    """Bases [start, end) of one record, read by offset (upper case)."""
    end = entry.length if end is None else min(end, entry.length)
    if end <= start:
        return ""
    if Path(path).name.lower().endswith(".2bit"):
        from . import seq_files as sf

        return sf.open_twobit(Path(path)).fetch(entry.name, start, end)
    if entry.line_bases <= 0:
        return ""
    lb, lB = entry.line_bases, entry.line_bytes
    first = entry.offset + (start // lb) * lB + start % lb
    last = entry.offset + ((end - 1) // lb) * lB + (end - 1) % lb
    if Path(path).name.lower().endswith((".gz", ".bgz")):
        from . import seq_files as sf

        raw = sf.open_bgzf(Path(path)).read(first, last - first + 1)
    else:
        from .web_genome import read_bytes

        raw = read_bytes(path, first, last - first + 1)   # a FASTA from the web
        if raw is None:
            with Path(path).open("rb") as fh:
                fh.seek(first)
                raw = fh.read(last - first + 1)
    # one step at a time, each dropping the copy before it: a whole 669 Mb scaffold
    # peaks at two copies in memory, not four
    raw = raw.translate(None, b"\r\n")
    raw = raw.upper()
    return raw.decode("ascii", errors="replace")
