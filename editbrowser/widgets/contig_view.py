"""Contig view: the result of Tools → Map to Reference (``*.rvmap``).

Like Geneious' contig view: the reference with its annotations on top, then the
consensus, the coverage and the reference bases, then every placed sequence,
with the bases that differ from the reference highlighted. Zoom in far enough
and the bases are written out.

Below, four tables: Sequences (placement, strand, identity…), Features (every
reference feature in every placed sequence: intact, changed, partial, lost),
Variants (every difference, its frequency, cytosine context and the feature it
falls in) and Not used (with the reason). Clicking a row moves the view there.

Pure helpers (lane packing, difference marks, feature cells) have no Qt
drawing and are tested in ``tests/test_contig_view.py``.
"""

from __future__ import annotations

import bisect
import os
import sys
import threading
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from PySide6.QtCore import (
    QAbstractTableModel,
    QObject,
    QEvent,
    QModelIndex,
    QPoint,
    QPointF,
    QRectF,
    Qt,
    QTimer,
    Signal,
)
from PySide6.QtGui import QAction, QColor, QCursor, QFont, QFontMetrics, QPainter, QPen, QPolygonF
from PySide6.QtWidgets import (
    QAbstractItemView,
    QAbstractScrollArea,
    QApplication,
    QComboBox,
    QDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMenu,
    QSplitter,
    QTableView,
    QTabWidget,
    QToolButton,
    QToolTip,
    QVBoxLayout,
    QWidget,
)

from editbrowser.ui.palette import pick as _ink
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import rvmap as mr
from editbrowser.widgets.genome_navigator import TRACK_HOVER_DELAY_MS
from editbrowser.widgets.genome_tracks_view import PPB_PINS, GenomeTracksMixin

LABEL_W = 150             # default width of the name column (draggable)
LABEL_W_MIN = 80
RULER_H = 24
TRACKPAD_V_GAIN = 2.0     # genome browser: trackpad up/down speed (3.0 felt too fast)
WHEEL_NOTCH_VIEW = 0.4    # Windows / Linux: one mouse wheel notch scrolls 40% of the view
FEATURE_ROW_H = 14
TRACK_H = 16
FRAME_H = 13              # one translation frame under the reference (genome browser)
TRANSLATION_MAX_BP = 60_000   # wider views: no translation (zoom in)
COVERAGE_H = 30
IDENTITY_H = 6
LOGO_H = 34
READ_FEAT_H = 10          # one row of lifted features under a sequence
READ_H = 12
READ_H_LETTERS = 16
LETTER_PPB = 6.0
MAX_PPB = 18.0
H_UNIT_LIMIT = 1 << 30   # widest a horizontal scrollbar range may get (< 2**31)
ONE_PER_ROW_LIMIT = 200

STATUS_COLORS = {
    mr.STATUS_INTACT: "#cdebd3",
    mr.STATUS_CHANGED: "#fbe3b4",
    mr.STATUS_PARTIAL: "#e4e4e4",
    mr.STATUS_LOST: "#f6c4c0",
}
_READ_FILL = QColor("#cfcfcf")
_READ_FILL_SEL = QColor("#9cc0ef")
_INSERT_COLOR = QColor("#f07800")     # as the read tracks: orange, apart from C (violet)
_DELETE_COLOR = QColor("#5a5a5a")
_REVERSE_TINT = QColor(123, 63, 181, 22)    # reverse-strand rows, light lavender
_ARROW_FWD = QColor("#1f5fbf")
_ARROW_REV = QColor("#7b3fb5")
_MARK_FILL = QColor(31, 95, 191, 28)        # current difference column
_MARK_EDGE = QColor("#1f5fbf")
_NO_COVERAGE = QColor("#d9d9d6")
_IDENTITY_OK = QColor("#5fae66")
_IDENTITY_SOME = QColor("#e0b43a")
_IDENTITY_MANY = QColor("#d0574a")
_CONS_DIFF_MARK = QColor("#e0a020")
# Identity bar / overview: a position counts as variable when at least this
# share of the covering sequences differ (single-copy noise stays green).
VARIABLE_SHARE = 0.25
STRONG_SHARE = 0.5

# IUPAC codes: which plain bases each letter stands for. A read base "matches"
# the reference when it is one of the bases the reference letter allows, so an
# ambiguity code in the reference (Y, R, N…) is not drawn as a difference.
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


# --------------------------------------------------------------------------
# Pure helpers
# --------------------------------------------------------------------------


def _is_reads_track(t) -> bool:
    """A BAM / SAM / CRAM of reads: these get a coverage track when opened. A PAF or
    BLAST table is an alignment track too, but of whole sequences; its coverage
    is only shown when asked for (track menu)."""
    return t.kind == gt.KIND_ALIGNMENT and getattr(t, "format", "") == "bam"


def wrap_name_lines(name: str, fm: QFontMetrics, width: int, max_lines: int = 5) -> list[str]:
    """Break a file name (often with no spaces) anywhere so each line fits ``width``;
    at most ``max_lines`` lines, the last one ending in "…" when the name goes on."""
    lines: list[str] = []
    rest = name
    width = max(40, int(width))
    while rest and len(lines) < max_lines:
        if fm.horizontalAdvance(rest) <= width:
            lines.append(rest)
            rest = ""
            break
        n = 1
        while n < len(rest) and fm.horizontalAdvance(rest[:n + 1]) <= width:
            n += 1
        lines.append(rest[:n])
        rest = rest[n:]
    if rest and lines:
        lines[-1] = fm.elidedText(lines[-1] + rest, Qt.TextElideMode.ElideRight, width)
    return lines


class _NameLabel(QLabel):
    """A progress window's file name: wraps anywhere, at most 5 lines, then "…";
    the full name shows on hover. The window grows to fit the lines."""

    MAX_LINES = 5

    def __init__(self, text: str = "", text_width: int = 380, parent=None) -> None:
        super().__init__(parent)
        self._full = ""
        self._text_width = text_width
        self.setWordWrap(False)
        self.setText(text)

    def setText(self, text: str) -> None:  # noqa: N802
        try:
            self._full = text or ""
            w = self.contentsRect().width() if self.isVisible() else 0
            w = w if w > 40 else self._text_width
            lines = wrap_name_lines(self._full, self.fontMetrics(), w, self.MAX_LINES)
            super().setText("\n".join(lines))
            self.setToolTip(self._full if len(lines) > 1 or "…" in "".join(lines) else "")
            self.updateGeometry()
            win = self.window()
            if win is not None and win is not self and win.isVisible():
                win.adjustSize()
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            super().setText(text or "")

    def full_text(self) -> str:
        return self._full


def pack_lanes(spans: list[tuple[int, int]], gap: int = 2) -> tuple[list[int], int]:
    """Lane per (start, end) span, greedily, in the given order sorted by start."""
    order = sorted(range(len(spans)), key=lambda i: (spans[i][0], spans[i][1]))
    lane_ends: list[int] = []
    lanes = [0] * len(spans)
    for i in order:
        s, e = spans[i]
        for lane, last in enumerate(lane_ends):
            if s >= last + gap:
                lane_ends[lane] = e
                lanes[i] = lane
                break
        else:
            lanes[i] = len(lane_ends)
            lane_ends.append(e)
    return lanes, len(lane_ends)


def _compat_table() -> np.ndarray:
    """256 x 256 table: True when read byte b agrees with reference byte a."""
    table = np.zeros((256, 256), dtype=bool)
    for i in range(256):
        table[i, i] = True
    for ref_code, allowed in IUPAC.items():
        for ref_c in (ref_code, ref_code.lower()):
            for base in allowed:
                for read_c in (base, base.lower()):
                    table[ord(ref_c), ord(read_c)] = True
            for read_c in (ref_code, ref_code.lower()):
                table[ord(ref_c), ord(read_c)] = True
    # case never makes a difference
    for c in range(ord("A"), ord("Z") + 1):
        table[c, c + 32] = table[c + 32, c] = True
    return table


_COMPAT = _compat_table()


def bases_match(ref_base: str, base: str) -> bool:
    """True when ``base`` agrees with ``ref_base`` (IUPAC aware, case blind)."""
    if not ref_base or not base:
        return False
    a, b = ord(ref_base[0]), ord(base[0])
    return bool(a < 256 and b < 256 and _COMPAT[a, b])


def difference_profile(reads: list, length: int) -> np.ndarray:
    """Number of placed sequences that differ from the reference at each position
    (a mismatch or a deleted base)."""
    out = np.zeros(max(0, int(length)), dtype=np.int32)
    for r in reads:
        if r.mism_pos:
            pos = np.asarray(r.mism_pos, dtype=np.int64)
            pos = pos[(pos >= 0) & (pos < length)]
            np.add.at(out, pos, 1)
        for s, e in r.del_runs:
            s, e = max(0, s), min(length, e)
            if e > s:
                out[s:e] += 1
    return out


def difference_positions(variants: list) -> list[int]:
    """Sorted 0-based reference positions that have a variant (Variants table)."""
    out = set()
    for v in variants:
        try:
            out.add(int(v[0]) - 1)
        except (TypeError, ValueError, IndexError):
            continue
    return sorted(p for p in out if p >= 0)


def step_difference(positions: list[int], current: int | None, direction: int) -> int | None:
    """Next (direction > 0) or previous difference from ``current``; wraps around."""
    if not positions:
        return None
    if current is None:
        return positions[0] if direction > 0 else positions[-1]
    if direction > 0:
        k = bisect.bisect_right(positions, current)
        return positions[k] if k < len(positions) else positions[0]
    k = bisect.bisect_left(positions, current) - 1
    return positions[k] if k >= 0 else positions[-1]


SORT_START = "start"
SORT_STRAND = "strand"
SORT_IDENTITY = "identity"
SORT_NAME = "name"
COLOR_STRAND = "strand"
COLOR_IDENTITY = "identity"
COLOR_MAPQ = "mapq"


def read_passes(data: dict, identity: float, *, min_identity: float = 0.0,
                min_mapq: int = 0, hide_secondary: bool = False) -> bool:
    """Whether a placement is shown under the current filters. MAPQ < 0 (not
    reported by the mapper) never fails the MAPQ filter."""
    if identity < min_identity:
        return False
    mapq = data.get("mapq", -1)
    if min_mapq > 0 and mapq is not None and mapq >= 0 and mapq < min_mapq:
        return False
    if hide_secondary and str(data.get("kind", "primary")) != "primary":
        return False
    return True


def sort_order(reads: list, key: str) -> list[int]:
    """Indices of ``reads`` in display order for one-per-row layout."""
    idx = list(range(len(reads)))
    if key == SORT_STRAND:
        return sorted(idx, key=lambda i: (reads[i].strand == "-", reads[i].start, reads[i].end))
    if key == SORT_IDENTITY:
        return sorted(idx, key=lambda i: (-reads[i].identity, reads[i].start))
    if key == SORT_NAME:
        return sorted(idx, key=lambda i: (reads[i].name.lower(), reads[i].start))
    return sorted(idx, key=lambda i: (reads[i].start, reads[i].end))


def _mix(a: tuple[int, int, int], b: tuple[int, int, int], t: float) -> str:
    t = min(1.0, max(0.0, t))
    return "#{:02x}{:02x}{:02x}".format(*(round(x + (y - x) * t) for x, y in zip(a, b)))


def read_color_hex(strand: str, identity: float, mapq: int | None, mode: str) -> str:
    """Bar colour of a placement when zoomed out."""
    if mode == COLOR_IDENTITY:
        # 80 % or lower = red, 100 % = green
        return _mix((208, 87, 74), (95, 174, 102), (identity - 0.8) / 0.2)
    if mode == COLOR_MAPQ:
        if mapq is None or mapq < 0:
            return "#cfcfcf"
        return _mix((224, 180, 58), (63, 120, 201), mapq / 60.0)
    return "#a98bd6" if strand == "-" else "#8fb3e6"


def feature_status_text(summary: dict) -> str:
    """Short status for a reference feature over all placements:
    "intact", "changed", … or "mixed" (the details are in the tooltip)."""
    counts = {k: int(summary.get(k, 0) or 0) for k in
              (mr.STATUS_INTACT, mr.STATUS_CHANGED, mr.STATUS_PARTIAL, mr.STATUS_LOST)}
    total = sum(counts.values())
    if total == 0:
        return ""
    for status, n in counts.items():
        if n == total:
            return status
    return "mixed"


NO_COVERAGE_CALLS = ("N", "?", "-")
CONSENSUS_THRESHOLDS = ((None, "As saved"), (0.0, "Majority"), (0.5, "50 %"),
                        (0.75, "75 %"), (0.95, "95 %"), (1.0, "100 % (strict)"))


def count_matrix(reads: list, length: int) -> np.ndarray:
    """(length, 6) counts of A C G T other gap at every reference position, from the
    placed rows (shown sequences only)."""
    counts = np.zeros((max(0, int(length)), 6), dtype=np.int32)
    for r in reads:
        if getattr(r, "hidden", False):
            continue
        row = r.data.get("row", "") if isinstance(r.data, dict) else ""
        if not row:
            continue
        idx = mr.row_indices(row).astype(np.intp)
        pos = np.arange(r.start, r.start + len(idx))
        ok = (pos >= 0) & (pos < length)
        np.add.at(counts, (pos[ok], idx[ok]), 1)
    return counts


def strand_coverage(reads: list, length: int) -> tuple[np.ndarray, np.ndarray]:
    """Per-position coverage by forward and by reverse placements (shown only)."""
    fwd = np.zeros(max(0, int(length)) + 1, dtype=np.int32)
    rev = np.zeros_like(fwd)
    for r in reads:
        if getattr(r, "hidden", False):
            continue
        s, e = max(0, r.start), min(length, r.end)
        if e <= s:
            continue
        arr = rev if r.strand == "-" else fwd
        arr[s] += 1
        arr[e] -= 1
    return np.cumsum(fwd)[:length], np.cumsum(rev)[:length]


def consensus_from_counts(counts: np.ndarray, threshold: float, no_coverage: str = "N") -> str:
    """Consensus on reference coordinates at ``threshold`` (0 = majority, else the
    fewest bases reaching that share, as an IUPAC code). Deleted positions are
    '-', positions without coverage get ``no_coverage``. Insertions are not shown."""
    if counts.size == 0:
        return ""
    calls = mr.consensus_calls(counts, threshold)
    out = []
    for c in calls:
        if c == "?":
            out.append(no_coverage or "N")
        elif c == "":
            out.append("-")
        else:
            out.append(c)
    return "".join(out)


def feature_type_counts(features: list) -> list[tuple[str, int, str]]:
    """(type, number, colour of the first feature of that type), in first-seen order."""
    seen: dict[str, list] = {}
    for f in features:
        key = str(getattr(f, "feature_type", "") or "other")
        if key not in seen:
            seen[key] = [0, str(getattr(f, "color", "") or "#888888")]
        seen[key][0] += 1
    return [(k, v[0], v[1]) for k, v in seen.items()]


def contig_statistics(m: "ContigModel") -> list[tuple[str, str]]:
    """Statistics rows for one reference (like Geneious' Statistics panel)."""
    shown = [r for r in m.reads if not r.hidden]
    cov = np.asarray(m.coverage, dtype=float)
    step = max(1, m.bin_size)
    per_bp = np.repeat(cov, step)[:m.length] if step > 1 else cov[:m.length]
    covered = int((per_bp > 0).sum()) if per_bp.size else 0
    rows: list[tuple[str, str]] = [
        ("Reference length", f"{m.length:,} bp"),
        ("Sequences placed", f"{len(shown):,}" + (f" of {len(m.reads):,} (filters)"
                                                   if len(shown) < len(m.reads) else "")),
        ("Forward / reverse", f"{sum(r.strand != '-' for r in shown):,} / "
                              f"{sum(r.strand == '-' for r in shown):,}"),
        ("Reference covered", f"{covered:,} bp ({covered / max(1, m.length):.1%})"),
    ]
    if per_bp.size:
        rows.append(("Coverage mean ± SD", f"{per_bp.mean():.1f} ± {per_bp.std():.1f}"))
        rows.append(("Coverage min / max", f"{per_bp.min():.0f} / {per_bp.max():.0f}"))
    if m.detailed and m.diff_count.size and covered:
        mask = per_bp[:len(m.diff_count)] > 0
        identical = int(((m.diff_count[:len(mask)] == 0) & mask).sum())
        rows.append(("Identical sites", f"{identical:,} of {covered:,} covered "
                                        f"({identical / covered:.1%})"))
    if shown:
        ident = np.array([r.identity for r in shown], dtype=float)
        rows.append(("Identity to reference", f"mean {ident.mean():.1%}, "
                                              f"min {ident.min():.1%}, max {ident.max():.1%}"))
    rows.append(("Variant positions", f"{len(m.diff_pos):,}"))
    cons = "".join(c for c in (m.cons_on_ref or "").upper() if c in "ACGT")
    if cons:
        n = len(cons)
        freq = {b: cons.count(b) for b in "ACGT"}
        rows.append(("Consensus bases", "  ".join(f"{b} {freq[b] / n:.1%}" for b in "ACGT")))
        rows.append(("Consensus GC", f"{(freq['G'] + freq['C']) / n:.1%}"))
    totals = {k: 0 for k in (mr.STATUS_INTACT, mr.STATUS_CHANGED, mr.STATUS_PARTIAL,
                             mr.STATUS_LOST)}
    for s_ in m.feature_summary:
        for k in totals:
            totals[k] += int(s_.get(k, 0) or 0)
    if any(totals.values()):
        rows.append(("Features in sequences", ", ".join(f"{v:,} {k}" for k, v in totals.items())))
    return rows


def difference_marks(row: str, start: int, reference: str) -> tuple[list[int], list[str],
                                                                   list[tuple[int, int]]]:
    """(mismatch positions, their bases, deletion runs [s, e)) of a placed row."""
    if not row:
        return [], [], []
    a = np.frombuffer(row.encode("ascii", "replace"), dtype=np.uint8)
    gap = a == ord("-")
    positions: list[int] = []
    bases: list[str] = []
    if reference:
        ref = reference[start:start + len(row)]
        b = np.frombuffer(ref.encode("ascii", "replace"), dtype=np.uint8)
        n = min(len(a), len(b))
        # IUPAC aware: a read C or T under a reference Y is not a difference.
        diff = np.flatnonzero(~_COMPAT[b[:n], a[:n]] & ~gap[:n])
        positions = (diff + start).tolist()
        bases = [row[k] for k in diff.tolist()]
    runs: list[tuple[int, int]] = []
    if gap.any():
        edges = np.diff(np.concatenate(([0], gap.astype(np.int8), [0])))
        run_starts = np.flatnonzero(edges == 1)
        run_ends = np.flatnonzero(edges == -1)
        runs = [(int(s) + start, int(e) + start) for s, e in zip(run_starts, run_ends)]
    return positions, bases, runs


def feature_cell_text(status: str, differences: int) -> str:
    if status == mr.STATUS_INTACT:
        return "intact"
    if status == mr.STATUS_CHANGED:
        return f"{differences} diff"
    return status


def consensus_on_reference(consensus: str, ref_to_cons: np.ndarray, length: int) -> str:
    """Consensus character at every reference position ('-' where it was deleted)."""
    if not consensus or ref_to_cons is None or len(ref_to_cons) == 0:
        return ""
    m = np.asarray(ref_to_cons[:length], dtype=np.int64)
    chars = np.array(list(consensus) + ["-"])
    return "".join(chars[np.where(m >= 0, m, len(consensus))].tolist())


def nice_step(bp_per_px: float, min_px: int = 70) -> int:
    raw = bp_per_px * min_px
    for mag in (1, 10, 100, 1000, 10_000, 100_000, 1_000_000, 10_000_000):
        for m in (1, 2, 5):
            if m * mag >= raw:
                return m * mag
    return 100_000_000


@dataclass
class ReadView:
    """One drawn placement."""

    data: dict
    name: str
    start: int
    end: int
    strand: str
    identity: float
    mism_pos: list[int] = field(default_factory=list)
    mism_base: list[str] = field(default_factory=list)
    del_runs: list[tuple[int, int]] = field(default_factory=list)
    ins_pos: list[int] = field(default_factory=list)
    lane: int = 0
    hidden: bool = False    # filtered out (identity / MAPQ / secondary) or hidden by the user
    user_hidden: bool = False   # right-click > Hide (this session only, not the file)

    @property
    def label(self) -> str:
        base = f"{self.name} (reversed)" if self.strand == "-" else self.name
        pl = int(self.data.get("placement", 1) or 1)
        return base if pl == 1 else f"{base} #{pl}"


@dataclass
class ContigModel:
    """What the canvas draws for one reference sequence."""

    ref_id: str
    length: int
    detailed: bool
    reference: str
    consensus: str
    cons_on_ref: str
    coverage: np.ndarray
    bin_size: int
    features: list
    reads: list[ReadView]
    variants: list
    feature_summary: list
    n_reads: int
    diff_count: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.int32))
    diff_pos: list[int] = field(default_factory=list)
    cache: dict = field(default_factory=dict, repr=False)
    browser: bool = False    # a reference opened on its own (genome browser, no mapping)

    def counts(self) -> np.ndarray:
        if "counts" not in self.cache:
            self.cache["counts"] = count_matrix(self.reads, self.length) if self.detailed \
                else np.zeros((0, 6), dtype=np.int32)
        return self.cache["counts"]

    def strands(self) -> tuple[np.ndarray, np.ndarray]:
        if "strands" not in self.cache:
            self.cache["strands"] = strand_coverage(self.reads, self.length)
        return self.cache["strands"]

    def consensus_with(self, threshold: float | None, no_coverage: str) -> str:
        """Consensus on the reference: as saved (threshold None) or recomputed."""
        if threshold is None or not self.detailed:
            return self.cons_on_ref
        key = ("cons", threshold, no_coverage)
        if key not in self.cache:
            self.cache[key] = consensus_from_counts(self.counts(), threshold, no_coverage)
        return self.cache[key]

    @classmethod
    def from_json(cls, entry: dict) -> "ContigModel":
        from editbrowser.backends.features import SequenceFeature

        reference = entry.get("reference") or ""
        reads = []
        for r in entry.get("reads", []):
            pos, bases, runs = difference_marks(r["row"], r["start"], reference)
            if not reference and r.get("mism"):
                pos = [int(x[0]) for x in r["mism"]]
                bases = [str(x[1]) for x in r["mism"]]
            reads.append(ReadView(r, r["name"], r["start"], r["end"], r["strand"],
                                  float(r.get("identity", 0)), pos, bases, runs,
                                  sorted(p for p, _s in r.get("ins", []))))
        ref_to_cons = mr.unrle(entry.get("ref_to_cons") or []).astype(np.int64)
        features = []
        for d in entry.get("features", []):
            try:
                features.append(SequenceFeature.from_dict(d))
            except (TypeError, ValueError):
                continue
        length = int(entry["length"])
        variants = entry.get("variants", [])
        return cls(
            ref_id=entry["id"], length=length, detailed=bool(entry["detailed"]),
            reference=reference, consensus=entry.get("consensus") or "",
            cons_on_ref=consensus_on_reference(entry.get("consensus") or "", ref_to_cons,
                                               int(entry["length"])),
            coverage=mr.unrle(entry.get("coverage") or []), bin_size=int(entry.get("bin_size", 1)),
            features=features, reads=reads, variants=variants,
            feature_summary=entry.get("feature_summary", []), n_reads=int(entry.get("n_reads", 0)),
            diff_count=difference_profile(reads, length),
            diff_pos=difference_positions(variants))

    @classmethod
    def for_reference(cls, ref_id: str, length: int, reference: str = "") -> "ContigModel":
        """A reference opened in the genome browser: no placed sequences, only tracks."""
        return cls(ref_id=ref_id, length=int(length), detailed=False, reference=reference,
                   consensus="", cons_on_ref="", coverage=np.zeros(0, dtype=np.float32),
                   bin_size=1, features=[], reads=[], variants=[], feature_summary=[],
                   n_reads=0, browser=True)

    def coverage_at(self, bp: int) -> float:
        i = bp // max(1, self.bin_size)
        return float(self.coverage[i]) if 0 <= i < len(self.coverage) else 0.0


# --------------------------------------------------------------------------
# Canvas
# --------------------------------------------------------------------------


_CODONS = {
    a + b + c: aa for (a, b, c), aa in zip(
        ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", strict=True)}
_COMPLEMENT = str.maketrans("ACGTUNacgtunRYKMSWBDHVrykmswbdhv",
                            "TGCAANtgcaanYRMKSWVHDByrmkswvhdb")


def translate_codons(seq: str) -> str:
    """Amino acids (one letter, * for stop, X for unknown) of seq read in threes."""
    seq = seq.upper()
    get = _CODONS.get
    return "".join(get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def frame_codons(ref: str, strand: str, k: int, bp0: int, bp1: int) -> list[tuple[int, str]]:
    """(start of the codon on the forward strand, amino acid) of frame k (0-2) on
    strand "+" or "−", for the codons touching [bp0, bp1). Frame +k starts at base k;
    frame −k starts k bases from the end, reading the reverse complement."""
    n = len(ref)
    if strand == "+":
        first = k + max(0, (bp0 - k) // 3) * 3
        last = min(n, bp1 + 3)
        last = first + ((last - first) // 3) * 3
        aas = translate_codons(ref[first:last])
        return list(zip(range(first, last, 3), aas, strict=False))
    end0 = n - k                         # codons end at n - k, n - k - 3, …
    hi = end0 - max(0, (end0 - min(n, bp1 + 3)) // 3) * 3
    lo = max(0, bp0 - 3)
    lo = hi - ((hi - lo) // 3) * 3
    if hi - lo < 3:
        return []
    aas = translate_codons(ref[lo:hi].translate(_COMPLEMENT)[::-1])[::-1]
    return list(zip(range(lo, hi, 3), aas, strict=False))


def _mono(size: int) -> QFont:
    font = QFont()
    font.setFamilies(["Menlo", "Monaco", "Consolas", "Courier New", "monospace"])
    font.setStyleHint(QFont.StyleHint.Monospace)
    font.setPointSize(max(6, size))
    return font


def _base_colors() -> dict[str, tuple[QColor, QColor]]:
    """Base → (background, text) from the app's nucleotide colour scheme."""
    try:
        from editbrowser.widgets.common import nucleotide_base_color_map

        return {k: (QColor(v[0]), QColor(v[1])) for k, v in nucleotide_base_color_map().items()}
    except Exception:  # noqa: BLE001 - drawing falls back to fixed colours
        black = QColor("#000000")
        return {"A": (QColor("#6fbf73"), black), "C": (QColor("#5b9bd5"), black),
                "G": (QColor("#f2b134"), black), "T": (QColor("#e0605e"), black),
                "N": (QColor("#bdbdbd"), black)}


_FALLBACK = (QColor("#dddddd"), QColor("#000000"))


def _no_raise(handler):
    """A Qt event handler that reports an error instead of raising it: PySide 6.12
    crashed the whole app (a segmentation fault) passing a handler's exception on."""
    import functools

    @functools.wraps(handler)
    def run(self, event):
        try:
            return handler(self, event)
        except Exception:          # noqa: BLE001 - shown, never lost
            import traceback

            traceback.print_exc()
            return None

    return run


_SEQ_FIND_JOBS: set = set()        # sequence searches still running (see _nav_find_sequence)



def _zoom_log(canvas, what: str, x, **more) -> None:
    """EDITBROWSER_ZOOM_LOG=1 (or a file path): one line per zoom event, to see
    where a zoom is anchored (the pointer, a marked spot, the view middle)."""
    dest = os.environ.get("EDITBROWSER_ZOOM_LOG")
    if not dest:
        return
    try:
        import time as _t

        bp = None if x is None else round(canvas.bp_at(float(x)), 1)
        line = (f"{_t.strftime('%H:%M:%S')} {what} x={x} bp_at_x={bp} "
                + " ".join(f"{k}={v}" for k, v in more.items()))
        if dest in ("1", "yes", "on"):
            print(line, file=sys.stderr, flush=True)
        else:
            with open(dest, "a", encoding="utf-8") as fh:
                fh.write(line + "\n")
    except Exception:  # noqa: BLE001, S110 - a log line never stops a zoom
        pass


class _OpaqueFoldButton(QToolButton):
    """The name column's ‹ / › button. On the GPU view it floats over the native GPU
    window, where nothing paints behind a see-through button: dragging the column edge
    left a smear of old buttons. It paints the canvas's background first (qian
    2026-12-16)."""

    def paintEvent(self, event) -> None:  # noqa: N802
        try:
            from PySide6.QtGui import QPainter

            vp = self.parentWidget()
            canvas = vp.parentWidget() if vp is not None and vp.parentWidget() else vp
            src = canvas if canvas is not None else self
            p = QPainter(self)
            p.fillRect(self.rect(), src.palette().color(src.palette().ColorRole.Window))
            p.end()
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass
        super().paintEvent(event)


class ContigCanvas(GenomeTracksMixin, QAbstractScrollArea):
    INFO_H = 48          # details of the selected sequence, foot of the name column

    # Defaults for state read with getattr(self, name, default) on every frame (never a
    # name the mixin keeps per thread, such as _hval_pin: this would hide it). A name
    # missing on a Qt widget costs about 5 us to look up (PySide searches the Qt
    # properties first), 60 times a plain attribute; scrolling asked ~100k a second.
    _hunit = 1
    _exporting = False
    _zoom_live = False
    _ty_painting = False     # inside paintEvent: _track_y is worked out once
    _ty_frame = None
    _view_live = False
    _frozen_pin_i = None
    _pinned_pass = False
    menu_track = None
    _ruler_hover = None
    _interactive_at = 0.0
    _track_hover_timer = None
    _holding = False
    _extra_tiles = 0
    _zoom_snaps = None

    def _get_ppb(self) -> float:
        if PPB_PINS:      # a tile worker draws at the zoom its tile was asked for
            pin = PPB_PINS.get((threading.get_ident(), id(self)))
            if pin is not None:
                return pin
        return self._ppb

    def _set_ppb(self, value: float) -> None:
        # no upper limit from the sequence's length: the scroll bar counts in units of
        # several pixels once the sequence is wider than it can hold (_hunit), so even
        # a 700 Mb scaffold zooms to its bases
        self._ppb = float(value)

    ppb = property(_get_ppb, _set_ppb)        # pixels per base (zoom)
    readClicked = Signal(int)
    readDoubleClicked = Signal(int)
    viewChanged = Signal()       # zoom or scroll (the overview strip follows)
    labelWidthChanged = Signal(int)   # the name column was resized by the user
    labelsFoldedChanged = Signal(bool)   # the name column was hidden / shown (‹ ›)
    readContextMenu = Signal(int, object)  # sequence index (-1: none), global QPoint
    trackContextMenu = Signal(int, object)  # extra track index, global QPoint
    sequenceContextMenu = Signal(int, object)  # bp clicked on the reference rows, global QPoint
    tracksReordered = Signal()              # a track was dragged to a new place
    tracksRemoveRequested = Signal(object)  # list of track indices (Delete / menu)
    trackItemClicked = Signal(int, object, object)  # track index, item, global QPoint
    regionSelectionChanged = Signal()       # a region was selected on the ruler, or cleared
    bookmarkRequested = Signal()            # B pressed in the genome browser
    geneSelectionChanged = Signal()         # a transcript was picked on a curated track
    geneEdgeMoved = Signal(int, str, int, str, int)  # track, transcript, exon, side, position
    tileReady = Signal()                    # a BAM tile was decoded in the background

    HIGHLIGHT_DIFF = "diff"
    HIGHLIGHT_ALL = "all"
    HIGHLIGHT_NONE = "none"
    # Highlighting (Geneious): what to colour, compared to what
    SHOW_DISAGREE = "disagree"
    SHOW_AGREE = "agree"
    SHOW_ALL = "all"
    SHOW_NONE = "none"
    TO_REFERENCE = "reference"
    TO_CONSENSUS = "consensus"
    # annotation names
    LABELS_INSIDE = "inside"
    LABELS_OUTSIDE = "outside"
    LABELS_NONE = "none"
    OUTSIDE_LABEL_H = 10
    WRAP_GAP = 18           # space between wrapped blocks

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        # reads drawn on the GPU (the ggv way, qian 2026-12-15): the viewport is a
        # QRhiWidget; every read stays on the GPU and a zoom or scroll only moves
        # the camera. The rest is painted with QPainter on an overlay. On unless
        # Settings > Graphics turns GPU acceleration off (or EDITBROWSER_GPU=0); the
        # ordinary viewport stays when no GPU device can be made.
        self._gpu_vp = None
        self._gpu_frame = False
        from editbrowser.ui import gpu_canvas

        if gpu_canvas.enabled():
            self._gpu_on()
        self._init_tracks()
        # emitted from a decoding thread, so it arrives queued in this (GUI) thread
        self.tileReady.connect(self._on_tile_ready)
        self.model: ContigModel | None = None
        self.label_w = LABEL_W          # name column width; drag its edge to change
        self._edge_drag = False
        # genome browser: ‹ in the name column's top cell hides the column to a thin
        # strip; › there brings it back (at the width it had)
        self.labels_folded = False
        self._label_w_open = LABEL_W
        self._fold_btn = None
        self.ppb = 1.0
        self.highlight = self.HIGHLIGHT_DIFF
        self.hl_show = self.SHOW_DISAGREE
        self.hl_target = self.TO_REFERENCE
        self.hl_dots = True
        self.label_mode = self.LABELS_INSIDE
        self.type_colors: dict[str, str] = {}     # feature type -> colour chosen by the user
        self.wrap = False
        self._wrap_origin: int | None = None      # first base of the block being painted
        self.one_per_row = True
        # genome browser: rows under the reference
        self.seq_revcomp = False
        self.seq_frames = "off"            # off / forward / reverse / all
        self._comp_cache: tuple[int, str] | None = None
        self.selected = -1
        self.mark_bp: int | None = None     # current difference column (0-based)
        self._pointer_x: float | None = None  # last pointer x over the sequence (zoom fallback)
        self.sort_key = SORT_START
        self.color_by = COLOR_STRAND
        self.min_identity = 0.0
        self.min_mapq = 0
        self.hide_secondary = False
        # Annotations & Tracks
        self.hidden_types: set[str] = set()
        self.show_read_features = True
        self._feat_row: list[int] = []        # row of each reference feature (-1 hidden)
        # Graphs
        self.coverage_log = True
        self.cov_low: int | None = None       # highlight coverage below
        self.cov_high: int | None = None      # highlight coverage above
        self.highlight_single_strand = False
        self.show_logo = False
        # Consensus (None = as saved by the run)
        self.consensus_threshold: float | None = None
        self.no_coverage_call = "N"
        self._lane_count = 0
        self._feature_rows: list[int] = []
        self._feature_row_count = 0
        self._colors = _base_colors()
        from editbrowser.ui.gpu_rects import warmup

        warmup()          # Metal / D3D / Vulkan rasterizer for dense alignment rectangles
        self.setMouseTracking(True)
        self._setup_viewport()
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.horizontalScrollBar().valueChanged.connect(self._on_hscroll)
        self.horizontalScrollBar().valueChanged.connect(lambda _v: self.viewChanged.emit())
        self.horizontalScrollBar().rangeChanged.connect(lambda _a, _b: self.viewChanged.emit())
        self.verticalScrollBar().valueChanged.connect(self._on_vscroll)
        self.verticalScrollBar().valueChanged.connect(
            lambda _v: self.viewChanged.emit() if self.wrap_active() else None)
        self.style_scrollbars()
        self.setMinimumHeight(220)

    def style_scrollbars(self) -> None:
        """Both scroll bars in the browser view's own, easier to see style (light or
        dark as the theme now; again on a theme switch, _color_scheme_applied)."""
        from editbrowser.ui import palette
        from editbrowser.ui.theme import (
            BROWSER_SCROLL_EDGE_DARK,
            BROWSER_SCROLL_EDGE_LIGHT,
            BROWSER_SCROLL_TRACK_DARK,
            BROWSER_SCROLL_TRACK_LIGHT,
            browser_scrollbar_stylesheet,
        )

        # the track and the corner where the two bars meet: a faint tint of the view's
        # background (qian 2026-12-22: no strong strip, but some difference)
        dark = palette.is_dark()
        base = BROWSER_SCROLL_TRACK_DARK if dark else BROWSER_SCROLL_TRACK_LIGHT
        # and a clear line where each bar meets the view (qian 2026-12-22)
        edge = BROWSER_SCROLL_EDGE_DARK if dark else BROWSER_SCROLL_EDGE_LIGHT
        sheet = browser_scrollbar_stylesheet(dark, base, edge)
        for bar in (self.horizontalScrollBar(), self.verticalScrollBar()):
            if bar.styleSheet() != sheet:
                bar.setStyleSheet(sheet)
        corner = self.cornerWidget()
        if corner is None:
            corner = QWidget(self)
            corner.setObjectName("ScrollCorner")
            self.setCornerWidget(corner)
        corner_sheet = (f"QWidget#ScrollCorner {{ background: {base}; "
                        f"border-left: 1px solid {edge}; border-top: 1px solid {edge}; }}")
        if corner.styleSheet() != corner_sheet:
            corner.setStyleSheet(corner_sheet)
            corner.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)

    def _setup_viewport(self) -> None:
        vp = self.viewport()
        vp.setMouseTracking(True)
        if sys.platform != "darwin":
            # macOS sends a pinch as native gestures (_gesture). Grabbing Qt's pinch
            # there made Qt swallow them for its own pinch, so the native Begin / End
            # never came: the small two-finger scrolls of a pinch slid the view and the
            # zoom was not at the pointer
            vp.grabGesture(Qt.GestureType.PinchGesture)
        vp.setAttribute(Qt.WidgetAttribute.WA_AcceptTouchEvents, True)
        # We paint every pixel. Auto-fill erases BAM pixels that sideways scroll just
        # shifted, so mapping tracks go white until the pan settles.
        vp.setAutoFillBackground(False)
        vp.setAttribute(Qt.WidgetAttribute.WA_OpaquePaintEvent, True)

    def gpu_active(self) -> bool:
        """Whether the reads are drawn on the GPU (see editbrowser/ui/gpu_canvas.py)."""
        vp = self._gpu_vp
        return vp is not None and not vp.failed

    def _gpu_on(self) -> None:
        from editbrowser.ui import gpu_canvas

        gvp = gpu_canvas.GpuHost() if gpu_canvas.native_wanted() else gpu_canvas.GpuViewport()
        gvp.on_failed = self._gpu_fallback
        gvp.paint_now = self._gpu_paint
        self._gpu_vp = gvp
        self.setViewport(gvp)

    def set_gpu(self, on: bool) -> None:
        """Switch the reads between the GPU view and the CPU tiles."""
        from editbrowser.ui import gpu_canvas

        old = self.viewport()
        # floating widgets on the view (the region chip) move to the new viewport;
        # Qt deletes the old one with its children
        kids = [(w, w.isVisible()) for w in old.findChildren(
            QWidget, options=Qt.FindChildOption.FindDirectChildrenOnly)]
        for w, _shown in kids:
            w.setParent(self)
        if on and self._gpu_vp is None and gpu_canvas.enabled():
            self._gpu_on()
            self._setup_viewport()
        elif not on and self._gpu_vp is not None:
            self._gpu_vp.chunks.clear()
            self._gpu_fallback()
        new = self.viewport()
        for w, shown in kids:
            w.setParent(new)
            w.setVisible(shown)
        new.update()
        # tiles made while the other view was in use are not kept
        self._tiles_epoch = getattr(self, "_tiles_epoch", 0) + 1

    def _gpu_fallback(self) -> None:
        """No GPU device after all: back to the ordinary viewport and CPU tiles."""
        if self._gpu_vp is None:
            return
        self._gpu_vp = None
        # the floating widgets on the view (name column fold button, region chip)
        # move to the new viewport: Qt deletes the old one with its children
        old = self.viewport()
        kids = [(w, w.isVisible()) for w in old.findChildren(
            QWidget, options=Qt.FindChildOption.FindDirectChildrenOnly)
            if w is not getattr(old, "box", None)]
        for w, _shown in kids:
            w.setParent(self)
        self.setViewport(QWidget())
        self._setup_viewport()
        new = self.viewport()
        for w, shown in kids:
            w.setParent(new)
            w.setVisible(shown)
        self.viewport().update()

    # ---------------------------------------------------------------- model

    def set_model(self, model: ContigModel | None) -> None:
        self.model = model
        self.selected = -1
        self.mark_bp = None
        if model is not None:
            self._repack_features()
            self.one_per_row = len(model.reads) <= ONE_PER_ROW_LIMIT
            self._apply_filters()
            self._relayout()
            self._frame_pending = True
            self._frame_if_ready()
        self._place_fold_button()
        self.viewport().update()

    def _frame_if_ready(self) -> None:
        """Opening view (whole reference, or the region the reads cover). Waits
        until the view has its real width: framing a 100 px wide widget left the
        result squeezed to one pixel column."""
        if not getattr(self, "_frame_pending", False) or self.model is None:
            return
        if not self.isVisible() or self.viewport().width() < self.label_w + 80:
            return
        self._frame_pending = False
        self.fit()
        self.fit_to_reads()

    def reads_span(self) -> tuple[int, int] | None:
        """[start, end) covered by the shown placements, or None."""
        m = self.model
        shown = [r for r in (m.reads if m else []) if not r.hidden]
        if not shown:
            return None
        return min(r.start for r in shown), max(r.end for r in shown)

    def fit_to_reads(self) -> None:
        """Open on the part of the reference the sequences cover (Geneious-like):
        a 455 bp read on a 3 kb reference fills the view instead of a thin strip.
        Nothing changes when the reads already cover most of the reference."""
        m = self.model
        span = self.reads_span()
        if m is None or span is None:
            return
        s0, e0 = span
        if e0 - s0 >= 0.6 * m.length:
            return
        pad = max(5, int((e0 - s0) * 0.03))
        s0, e0 = max(0, s0 - pad), min(m.length, e0 + pad)
        self.ppb = min(MAX_PPB, max(1e-6, (self._data_w() - 12) / max(1, e0 - s0)))
        self._update_scrollbars()
        self._scroll_to(int(s0 * self.ppb))
        self.viewport().update()
        self.viewChanged.emit()

    # ---------------------------------------------------------------- tracks

    def _repack_features(self) -> None:
        """Rows for the shown feature types only, so hidden types leave no gaps."""
        from editbrowser.widgets.common import _pack_feature_rows

        m = self.model
        if m is None:
            self._feat_row, self._feature_row_count = [], 0
            return
        shown = [i for i, f in enumerate(m.features)
                 if str(f.feature_type or "other") not in self.hidden_types]
        rows, count = _pack_feature_rows([m.features[i] for i in shown])
        self._feat_row = [-1] * len(m.features)
        for i, r in zip(shown, rows):
            self._feat_row[i] = r
        self._feature_rows = [r for r in self._feat_row]
        self._feature_row_count = count

    def set_hidden_types(self, types: set[str]) -> None:
        self.hidden_types = set(types)
        self._repack_features()
        self._update_scrollbars()
        self.viewport().update()
        self.viewChanged.emit()

    def set_show_read_features(self, on: bool) -> None:
        self.show_read_features = bool(on)
        self._update_scrollbars()
        self.viewport().update()

    def set_graph_options(self, *, log_scale: bool, low: int | None, high: int | None,
                          single_strand: bool, logo: bool) -> None:
        self.coverage_log = bool(log_scale)
        self.cov_low = low
        self.cov_high = high
        self.highlight_single_strand = bool(single_strand)
        self.show_logo = bool(logo)
        self._update_scrollbars()
        self.viewport().update()

    def set_consensus(self, threshold: float | None, no_coverage: str) -> None:
        self.consensus_threshold = threshold
        self.no_coverage_call = no_coverage or "N"
        self.viewport().update()

    def consensus_seq(self) -> str:
        m = self.model
        return m.consensus_with(self.consensus_threshold, self.no_coverage_call) if m else ""

    def read_features_on(self) -> bool:
        m = self.model
        return bool(m and self.show_read_features and self.one_per_row and m.features
                    and self._feature_row_count)

    def logo_on(self) -> bool:
        return bool(self.show_logo and self.model and self.model.detailed)

    # ---------------------------------------------------------------- highlighting

    def set_highlighting(self, show: str, target: str, dots: bool) -> None:
        self.hl_show = show
        self.hl_target = target
        self.hl_dots = bool(dots)
        # older single setting, still read by the legend
        self.highlight = (self.HIGHLIGHT_DIFF if show == self.SHOW_DISAGREE and dots else
                          self.HIGHLIGHT_ALL if show == self.SHOW_ALL else
                          self.HIGHLIGHT_NONE if show == self.SHOW_NONE else show)
        self.viewport().update()

    def compare_seq(self) -> str:
        """What the sequences are compared with: the reference or the consensus."""
        m = self.model
        if m is None:
            return ""
        return self.consensus_seq() if self.hl_target == self.TO_CONSENSUS else m.reference

    def diff_positions(self) -> list[int]:
        """Positions (0-based) where a shown sequence differs from the comparison; the
        toolbar's ◀ ▶ steps through these."""
        m = self.model
        if m is None:
            return []
        if self.hl_target != self.TO_CONSENSUS or not m.detailed:
            return m.diff_pos
        key = ("cons_diff", self.consensus_threshold)
        if key not in m.cache:
            cons = self.consensus_seq()
            found: set[int] = set()
            for r in m.reads:
                if r.hidden:
                    continue
                pos, _b, runs = difference_marks(r.data.get("row", ""), r.start, cons)
                found.update(pos)
                found.update(s for s, _e in runs)
            m.cache[key] = sorted(found)
        return m.cache[key]

    def _marks(self, index: int, r: "ReadView") -> tuple[list[int], list[str]]:
        """Difference marks of one sequence against the current comparison."""
        m = self.model
        if self.hl_target != self.TO_CONSENSUS or not m.detailed or not r.data.get("row"):
            return r.mism_pos, r.mism_base
        cache = m.cache.setdefault(("cons_marks", self.consensus_threshold), {})
        if index not in cache:
            pos, bases, _runs = difference_marks(r.data["row"], r.start, self.consensus_seq())
            cache[index] = (pos, bases)
        return cache[index]

    # ---------------------------------------------------------------- labels and colours

    def set_label_mode(self, mode: str) -> None:
        self.label_mode = mode
        self._update_scrollbars()
        self.viewport().update()

    def feature_row_h(self) -> int:
        return FEATURE_ROW_H + (self.OUTSIDE_LABEL_H if self.label_mode == self.LABELS_OUTSIDE
                                else 0)

    def feature_color(self, f) -> QColor:
        return QColor(self.type_colors.get(str(f.feature_type or "other"))
                      or f.color or "#888888")

    def set_type_colors(self, colors: dict[str, str]) -> None:
        self.type_colors = dict(colors)
        self.viewport().update()
        self.viewChanged.emit()

    # ---------------------------------------------------------------- wrap

    def set_wrap(self, on: bool) -> None:
        keep = self.view_center_bp()
        self.wrap = bool(on)
        self._update_scrollbars()
        if keep is not None:
            self.show_base(keep)
        self.viewport().update()
        self.viewChanged.emit()

    def wrap_active(self) -> bool:
        """Wrapping only applies while the bases are written out."""
        return bool(self.wrap and self.model is not None and self.letters())

    def _wrap_block_bp(self) -> int:
        return max(10, int((self._data_w() - 8) / self.ppb))

    def _wrap_block_h(self) -> int:
        return self.header_h() + self._lane_count * self.read_h() + 10 + self.WRAP_GAP

    def _wrap_blocks(self) -> int:
        m = self.model
        return 0 if m is None else -(-m.length // self._wrap_block_bp())

    def view_center_bp(self) -> int | None:
        span = self.visible_span()
        return None if span is None else (span[0] + span[1]) // 2

    def visible_span(self) -> tuple[int, int] | None:
        """[first, last) reference positions on screen (wrapped: all visible blocks)."""
        m = self.model
        if m is None:
            return None
        if self.wrap_active():
            bh, bbp = self._wrap_block_h(), self._wrap_block_bp()
            v = self.verticalScrollBar().value()
            first = v // bh
            last = (v + self.viewport().height()) // bh
            return first * bbp, min(m.length, (last + 1) * bbp)
        return (max(0, self.bp_at(self.label_w)),
                min(m.length, self.bp_at(self.viewport().width())))

    def _wrap_scroll_to(self, bp: int, lane: int | None = None) -> None:
        """Scroll so the block holding ``bp`` (and the given sequence row) is in view."""
        bh = self._wrap_block_h()
        block = max(0, int(bp) // self._wrap_block_bp())
        y = block * bh
        if lane is not None and lane >= 0:
            y += self._track_y()["reads"] + lane * self.read_h() - self.viewport().height() // 2
        v = self.verticalScrollBar()
        top, bottom = v.value(), v.value() + self.viewport().height()
        block_top, block_bottom = block * bh, block * bh + self.header_h() + 40
        if lane is None and top <= block_top and block_bottom <= bottom:
            return
        v.setValue(max(0, min(v.maximum(), y)))

    def set_one_per_row(self, on: bool) -> None:
        self.one_per_row = on
        self._relayout()
        self.viewport().update()

    def set_sort(self, key: str) -> None:
        self.sort_key = key
        self._relayout()
        self.viewport().update()

    def set_color_by(self, mode: str) -> None:
        self.color_by = mode
        self.viewport().update()

    def set_filters(self, *, min_identity: float, min_mapq: int, hide_secondary: bool) -> None:
        self.min_identity = float(min_identity)
        self.min_mapq = int(min_mapq)
        self.hide_secondary = bool(hide_secondary)
        self._apply_filters()
        self._relayout()
        self.viewport().update()

    def hidden_count(self) -> int:
        return sum(1 for r in self.model.reads if r.hidden) if self.model else 0

    def _apply_filters(self) -> None:
        m = self.model
        if m is None:
            return
        for i, r in enumerate(m.reads):
            r.hidden = r.user_hidden or not read_passes(
                r.data, r.identity, min_identity=self.min_identity, min_mapq=self.min_mapq,
                hide_secondary=self.hide_secondary)
            if r.hidden:
                self.selection.discard(i)
                if i == self._selected:
                    self._selected = -1
        m.cache.clear()    # counts, strands and recomputed consensus follow the filters

    def _relayout(self) -> None:
        m = self.model
        if m is None:
            return
        shown = [i for i, r in enumerate(m.reads) if not r.hidden]
        for r in m.reads:
            r.lane = -1
        if self.one_per_row:
            order = sort_order([m.reads[i] for i in shown], self.sort_key)
            for lane, k in enumerate(order):
                m.reads[shown[k]].lane = lane
            self._lane_count = len(shown)
        else:
            lanes, self._lane_count = pack_lanes([(m.reads[i].start, m.reads[i].end)
                                                  for i in shown])
            for i, lane in zip(shown, lanes):
                m.reads[i].lane = lane
        self._update_scrollbars()

    def _read_fill(self, r: ReadView) -> QColor:
        mapq = r.data.get("mapq", -1)
        return QColor(read_color_hex(r.strand, r.identity,
                                     None if mapq is None else int(mapq), self.color_by))

    # ---------------------------------------------------------------- geometry

    # ---------------------------------------------------------------- reference rows

    TRANSLATION_MAX_BP = 3_000     # the translation rows show in views up to this wide

    def translation_frames(self) -> list[tuple[str, int]]:
        """[(strand, frame)] shown under the reference: + frames 0..2, − frames 0..2."""
        m = self.model
        if m is None or not m.browser or not m.reference:
            return []
        span = self.visible_span()
        if span is not None and span[1] - span[0] > self.TRANSLATION_MAX_BP:
            return []           # zoomed out: the frames would be a blur of starts and stops
        fwd = [("+", k) for k in range(3)]
        rev = [("−", k) for k in range(3)]
        return {"forward": fwd, "reverse": rev, "all": fwd + rev}.get(self.seq_frames, [])

    def set_sequence_rows(self, revcomp: bool | None = None, frames: str | None = None) -> None:
        if revcomp is not None:
            self.seq_revcomp = bool(revcomp)
        if frames is not None:
            self.seq_frames = frames
        self._update_scrollbars()
        self.viewport().update()
        self.viewChanged.emit()

    def complement_seq(self) -> str:
        """The reference's complement base by base (read right to left it is the
        reverse complement), cached for the sequence in view."""
        m = self.model
        ref = m.reference if m is not None else ""
        key = id(ref)
        if self._comp_cache is None or self._comp_cache[0] != key:
            self._comp_cache = (key, ref.translate(_COMPLEMENT))
        return self._comp_cache[1]

    def _paint_translation(self, p: QPainter, y: int, bp0: int, bp1: int, fg: QColor) -> None:
        """Amino acids of each frame as boxes three bases wide: M green, stops red, the
        others in two alternating greys; letters when there is room. Frame +k starts
        at base k of the sequence, frame −k reads the reverse strand from its end."""
        m = self.model
        ref = m.reference
        frames = self.translation_frames()
        if bp1 - bp0 > TRANSLATION_MAX_BP:
            p.setPen(QColor("#9aa3ad"))
            f = QFont(p.font())
            f.setPointSize(8)
            p.setFont(f)
            p.drawText(QRectF(self.x_of(bp0) + 8, y, 600, FRAME_H * len(frames)),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                       f"Zoom in below {TRANSLATION_MAX_BP // 1000} kb to see the translation")
            return
        cw = 3 * self.ppb
        letters = cw >= 8
        font = _mono(int(min(10, max(7, cw * 0.45))))
        p.setFont(font)
        green, red = QColor("#4caf50"), QColor("#d9534f")
        greys = (QColor("#e6eaef"), QColor("#d6dce4"))
        dark = QColor("#3a3f47")
        for row, (strand, k) in enumerate(frames):
            top = y + row * FRAME_H

            for s0, aa in frame_codons(ref, strand, k, bp0, bp1):
                x = self.x_of(s0)
                color = green if aa == "M" else red if aa == "*" else greys[(s0 // 3) % 2]
                if not letters and aa not in "M*":
                    if cw < 1.0:
                        continue            # too small: only starts and stops
                p.fillRect(QRectF(x, top + 1, max(1.0, cw - (0.5 if cw > 3 else 0)),
                                  FRAME_H - 2), color)
                if letters:
                    p.setPen(QColor("#ffffff") if aa in "M*" else dark)
                    p.drawText(QRectF(x, top, cw, FRAME_H), Qt.AlignmentFlag.AlignCenter, aa)
        del fg

    def letters(self) -> bool:
        m = self.model
        return self.ppb >= LETTER_PPB and bool(m and (m.detailed or (m.browser and m.reference)))

    def read_base_h(self) -> int:
        """Height of the sequence bar itself."""
        return READ_H_LETTERS if (self.letters() or self.one_per_row) else READ_H

    def read_h(self) -> int:
        """Lane height: the bar plus its lifted features when they are shown."""
        extra = self._feature_row_count * READ_FEAT_H + 3 if self.read_features_on() else 0
        return self.read_base_h() + extra

    def header_h(self) -> int:
        return self._track_y()["reads"]

    def _track_y(self) -> dict[str, int]:
        if self._ty_painting:
            got = self._ty_frame
            if got is None:
                got = self._ty_frame = self._track_y_now()
            return dict(got)
        return self._track_y_now()

    def _track_y_now(self) -> dict[str, int]:
        m = self.model
        detailed = bool(m and m.detailed)
        y = RULER_H
        out = {"features": y}
        if m is not None and m.browser and not m.features:
            y += 2              # browser: no empty annotation band under the ruler
        else:
            y += max(1, self._feature_row_count) * self.feature_row_h() + 6
        if detailed:
            out["consensus"] = y
            y += TRACK_H
            out["identity"] = y + 1
            y += IDENTITY_H + 3
        if not (m and m.browser):
            out["coverage"] = y
            y += COVERAGE_H + 4
        if self.logo_on():
            out["logo"] = y
            y += LOGO_H + 4
        if detailed or (m and m.browser and m.reference):
            out["reference"] = y
            y += TRACK_H
            if m.browser and not detailed:
                # optional rows under the reference: its reverse complement and the
                # amino-acid translation in 3 or 6 frames (right-click the sequence)
                if self.seq_revcomp and self.letters():
                    # only once the bases are drawn: before that it is just a grey bar
                    out["revcomp"] = y
                    y += TRACK_H
                frames = self.translation_frames()
                if frames:
                    out["frames"] = y
                    y += FRAME_H * len(frames) + 2
        # genome-browser tracks (annotation / alignment files added by the user)
        spans = []
        y += 2
        for t in self.tracks:
            h = self._extra_track_h(t)
            spans.append((y, h))
            y += h
        self._extra_spans = spans
        out["reads"] = y + 4
        return out

    def _data_w(self) -> int:
        return max(1, self.viewport().width() - self.label_w)

    def _update_scrollbars(self) -> None:
        m = self.model
        if m is None:
            return
        if self.wrap_active():
            # blocks stacked down the page: no sideways scrolling
            h = self.horizontalScrollBar()
            h.setRange(0, 0)
            total = self._wrap_blocks() * self._wrap_block_h() + self.INFO_H
            v = self.verticalScrollBar()
            v.setRange(0, max(0, total - self.viewport().height()))
            v.setPageStep(max(1, self.viewport().height()))
            v.setSingleStep(max(1, self.read_h()))
            return
        content = int(m.length * self.ppb) + 20
        h = self.horizontalScrollBar()
        # QScrollBar holds a 32-bit int: a long contig at base zoom is billions of
        # pixels wide, so one scrollbar step then stands for several pixels
        unit = max(1, -(-content // H_UNIT_LIMIT))
        old_unit = getattr(self, "_hunit", 1)
        px = h.value() * old_unit
        hi = max(0, content - self._data_w()) // unit
        if unit != old_unit:
            # same pixel offset in the new units, without a scroll event in between
            self._hunit = unit
            blocked = h.blockSignals(True)
            try:
                h.setRange(0, hi)
                h.setValue(min(hi, int(round(px / unit))))
            finally:
                h.blockSignals(blocked)
            self._hscroll_last = h.value() * unit
            self.viewport().update()
            self.viewChanged.emit()
        else:
            h.setRange(0, hi)
        h.setPageStep(max(1, self._data_w() // unit))
        # one wheel / arrow step moves a twentieth of the view, whatever the zoom
        h.setSingleStep(max(1, self._data_w() // 20 // unit))
        reads_h = self._lane_count * self.read_h() + 10 + self.INFO_H
        v = self.verticalScrollBar()
        v.setRange(0, max(0, reads_h - (self.viewport().height() - self.header_h())))
        v.setPageStep(max(1, self.viewport().height() - self.header_h()))
        if getattr(m, "browser", False):
            # the browser page is tall (tracks, many read rows): a wheel notch (3 steps)
            # moves about a quarter of the view instead of three rows
            v.setSingleStep(max(self.read_h() * 2, self.viewport().height() // 16))
        else:
            v.setSingleStep(self.read_h())

    @_no_raise
    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        m = self.model
        # a view showing the whole sequence keeps doing so when the window is resized
        # (it is first fitted before the window has its final size)
        if m is not None and not self.wrap_active() and (
                getattr(self, "_fit_ppb", None) == self.ppb
                or m.length * self.ppb < self._data_w() - 13):
            self.fit()
        else:
            self._update_scrollbars()
        self._place_fold_button()
        self._frame_if_ready()
        # the GPU view's own window never sees the viewport's resize (the scroll
        # area takes that event): fit it here and draw a frame at the new size. A
        # blank "No genome" tab asks for no other frame, and the Mac stretched its
        # first, small picture over the view (qian 2026-12-16)
        fit = getattr(getattr(self, "_gpu_vp", None), "_fit", None)
        if fit is not None:
            fit()

    def showEvent(self, event) -> None:  # noqa: N802
        super().showEvent(event)
        self._frame_if_ready()

    def hideEvent(self, event) -> None:  # noqa: N802
        self._apply_resize_cursor(False)
        self._resize_hover = None
        self._hide_track_hover()
        super().hideEvent(event)

    def x_of(self, bp: float) -> float:
        if self._wrap_origin is not None:
            return self.label_w + (bp - self._wrap_origin) * self.ppb
        return self.label_w + bp * self.ppb - self._hval()

    def _hval(self) -> float:
        """The scroll position drawing uses: a tile worker's own (see _hval_pin)."""
        pin = getattr(self, "_hval_pin", None)
        return self._hpx() if pin is None else pin

    def _hpx(self) -> int:
        """Horizontal scroll position in pixels (the scrollbar counts in _hunit px)."""
        return self.horizontalScrollBar().value() * getattr(self, "_hunit", 1)

    def _set_hpx(self, px: float) -> None:
        """Scroll sideways to ``px`` pixels (clamped to the scrollbar's range)."""
        h = self.horizontalScrollBar()
        v = int(px / getattr(self, "_hunit", 1))
        h.setValue(max(h.minimum(), min(h.maximum(), v)))

    def bp_at(self, x: float) -> int:
        if self._wrap_origin is not None:
            return int(self._wrap_origin + (x - self.label_w) / self.ppb)
        return int((x - self.label_w + self._hval()) / self.ppb)

    def _wrap_locate(self, pos: QPointF) -> tuple[int, float] | None:
        """Wrapped view: (block, y inside the block) under ``pos``."""
        bh = self._wrap_block_h()
        y = pos.y() + self.verticalScrollBar().value()
        block = int(y // bh)
        if block < 0 or block >= self._wrap_blocks():
            return None
        return block, y - block * bh

    def bp_at_pos(self, pos: QPointF) -> int:
        """Reference position under the mouse, wrapped or not."""
        if self.wrap_active():
            loc = self._wrap_locate(pos)
            if loc is None:
                return -1
            return int(loc[0] * self._wrap_block_bp() + (pos.x() - self.label_w) / self.ppb)
        return self.bp_at(pos.x())

    # ---------------------------------------------------------------- zoom and scroll

    VIEW_HISTORY = 50          # views kept for "back to the previous view"
    VIEW_GESTURE_S = 1.0       # zoom steps closer than this are one zoom (one view kept)

    def remember_view(self) -> None:
        """Keep the view as it is now, before a zoom or jump changes it, for
        ``back_to_previous_view`` (right-click / two-finger click on the ruler). The
        steps of one wheel or pinch zoom keep only the view it started from.

        History is indexed: a new zoom drops any forward branch left by Back, so
        repeated ruler right-clicks can step back through several stops."""
        import time

        m = self.model
        if m is None or not m.browser or self.wrap_active() \
                or getattr(self, "_restoring_view", False):
            return
        now = time.monotonic()
        last = getattr(self, "_view_mark_t", 0.0)
        self._view_mark_t = now
        if now - last < self.VIEW_GESTURE_S:
            return
        hist = self.__dict__.setdefault("_view_history", [])
        i = int(getattr(self, "_view_hist_i", len(hist)))
        if i < len(hist):
            del hist[i:]                 # new navigation clears the forward branch
        here = (m.ref_id, float(self.ppb), int(self._hpx()))
        if hist and hist[-1] == here:
            self._view_hist_i = len(hist)
            return
        hist.append(here)
        del hist[:-self.VIEW_HISTORY]
        self._view_hist_i = len(hist)

    def back_to_previous_view(self) -> bool:
        """Back one stop in the ruler view history. False when there is none (the
        caller then zooms out). Does not discard older stops, so another right-click
        can go further back."""
        m = self.model
        if m is None or self.wrap_active():
            return False
        hist = self.__dict__.setdefault("_view_history", [])
        i = int(getattr(self, "_view_hist_i", len(hist)))
        here = (m.ref_id, float(self.ppb), int(self._hpx()))
        # Park the live view at the tip once, so the first Back leaves it behind and
        # further Backs can walk the older stops (pop-based history only allowed one).
        if i >= len(hist) and (not hist or hist[-1] != here):
            hist.append(here)
            del hist[:-self.VIEW_HISTORY]
            i = len(hist)
        while i > 0:
            i -= 1
            ref, ppb, hval = hist[i]
            if ref != m.ref_id:
                continue
            if abs(ppb - self.ppb) < 1e-12 and hval == self._hpx():
                continue                   # that is the view on screen now
            self._view_hist_i = i
            self._restoring_view = True
            try:
                self.ppb = ppb
                self._update_scrollbars()
                self._scroll_to(hval)
            finally:
                self._restoring_view = False
            self._view_mark_t = 0.0
            kick = getattr(self, "_kick_bam_reads", None)
            if kick is not None:
                kick()
            self.viewport().update()
            self.viewChanged.emit()
            return True
        self._view_hist_i = i
        return False

    def _scroll_to(self, value: int) -> None:
        """Set the horizontal scroll without treating it as a user camera move."""
        self._scroll_guard = getattr(self, "_scroll_guard", 0) + 1
        try:
            self._set_hpx(value)
        finally:
            self._scroll_guard -= 1

    def fit(self) -> None:
        if self.model is None:
            return
        self.ppb = max(1e-6, (self._data_w() - 12) / max(1, self.model.length))
        self._fit_ppb = self.ppb
        self._update_scrollbars()
        self._scroll_to(0)
        self.viewport().update()
        self.viewChanged.emit()

    PINCH_SCROLL_QUIET = 0.4   # s after a pinch in which trackpad scrolling is ignored

    def view_middle_x(self) -> float:
        """The middle of the tracks: where the − / + buttons and the slider zoom
        (a marked spot in view still wins, see _zoom_anchor)."""
        return self.label_w + self._data_w() / 2

    def _zoom_anchor(self, anchor_x: float | None) -> tuple[float, float]:
        """Where a zoom step stays fixed: ``(anchor_bp, anchor_x)``.

        Genome browser: a ruler selection on screen wins (midpoint of the marked
        columns). Otherwise the base under the mouse (the wheel's or pinch's spot,
        else the live cursor when it is over the tracks), then the middle of the
        view. A selection scrolled out of view no longer pulls every zoom back to
        it, and the − / + buttons and the slider no longer zoom around the last
        place the mouse crossed the tracks (it is on the button then): the middle.
        """
        m = self.model
        assert m is not None
        mid_x = self.label_w + self._data_w() / 2
        browser = bool(getattr(m, "browser", False))
        sel = getattr(self, "region_sel", None) if browser else None
        if sel is not None:
            bp = (sel[0] + sel[1]) / 2.0
            x = self.x_of(bp)
            if self.label_w <= x <= self.label_w + self._data_w():
                return bp, x
            # selection off-screen: zoom at the mouse as if there were none
        if anchor_x is None and browser:
            hover = getattr(self, "_ruler_hover", None)
            pos = self.viewport().mapFromGlobal(QCursor.pos())
            if hover is not None and hover >= self.label_w:
                anchor_x = float(hover)
            elif self.viewport().rect().contains(pos) and pos.x() >= self.label_w:
                anchor_x = float(pos.x())
        if anchor_x is None:
            anchor_x = mid_x
        if self.wrap_active():
            bp = float(self.bp_at(anchor_x))
        else:
            bp = (anchor_x - self.label_w + self._hpx()) / self.ppb
        return bp, anchor_x

    def zoom(self, factor: float, anchor_x: float | None = None) -> None:
        if self.model is None:
            return
        if self.gpu_active():
            self._quiet_side()        # bars, overview and zoom slider follow ~15/s
        self.remember_view()
        asked = anchor_x
        bp, anchor_x = self._zoom_anchor(anchor_x)
        _zoom_log(self, "zoom", asked, anchor_x=anchor_x, anchor_bp=round(bp, 1),
                  factor=round(factor, 3), sel=getattr(self, "region_sel", None))
        if self.wrap_active():
            keep = bp
            fit = (self._data_w() - 12) / max(1, self.model.length)
            self.ppb = min(MAX_PPB, max(fit, self.ppb * factor))
            self._update_scrollbars()
            if self.wrap_active() and keep is not None:
                self._wrap_scroll_to(keep)
            elif keep is not None:
                self._scroll_to(int(keep * self.ppb - self._data_w() / 2))
            kick = getattr(self, "_kick_bam_reads", None)
            if kick is not None:
                kick()
            self.viewport().update()
            self.viewChanged.emit()
            return
        # Zooming in and out again: the scroll position is whole pixels, so the anchor
        # read back from it moved by up to a pixel per step, and a pixel zoomed out is
        # many bases: the view crept sideways (the selection drifted to the right).
        # While nothing else moved the view, the same anchor (base and x) is reused.
        h = self.horizontalScrollBar()
        keep = getattr(self, "_zoom_keep", None)
        if (keep is not None and keep[0] == self.model.ref_id and keep[3] == self._hpx()
                and keep[4] == self.ppb and abs(keep[1] - bp) * self.ppb <= 1.5
                and abs(keep[2] - anchor_x) <= 1.5):
            bp, anchor_x = keep[1], keep[2]
        self._zoom_keep = None
        was_letters = self.letters()
        if getattr(self.model, "browser", False) and hasattr(self, "begin_zoom_preview"):
            self.begin_zoom_preview()
        fit = (self._data_w() - 12) / max(1, self.model.length)
        self.ppb = min(MAX_PPB, max(fit, self.ppb * factor))
        self._update_scrollbars()
        if not was_letters and self.wrap_active():
            self._wrap_scroll_to(int(bp))          # just reached the bases: blocks start
        else:
            want = int(round(bp * self.ppb - (anchor_x - self.label_w)))
            self._scroll_to(want)
            got = self._hpx()                      # pixels; a scroll-bar unit may be several
            if abs(got - want) < getattr(self, "_hunit", 1):   # not stopped by the end
                self._zoom_keep = (self.model.ref_id, bp, anchor_x, got, self.ppb)
        if os.environ.get("EDITBROWSER_ZOOM_LOG"):
            err = (anchor_x - self.label_w + self._hpx()) - bp * self.ppb
            _zoom_log(self, "after", anchor_x, bp_per_px=round(1 / self.ppb, 3),
                      off_by_px=round(err, 2))
        # Crossing from coverage into reads: start the BAM workers now. Waiting
        # for the settled paint left the window frozen until every tile was in.
        kick = getattr(self, "_kick_bam_reads", None)
        if kick is not None:
            kick()
        self.viewport().update()
        self.viewChanged.emit()

    def show_base(self, bp: int, *, zoom_to_letters: bool = False, mark: bool = False) -> None:
        self.remember_view()
        if mark:
            self.mark_bp = int(bp)
        if zoom_to_letters and self.ppb < LETTER_PPB:
            self.ppb = 12.0
            self._update_scrollbars()
        if self.wrap_active():
            self._wrap_scroll_to(bp)
            kick = getattr(self, "_kick_bam_reads", None)
            if kick is not None:
                kick()
            self.viewport().update()
            self.viewChanged.emit()
            return
        self._scroll_to(int(bp * self.ppb - self._data_w() / 2))
        kick = getattr(self, "_kick_bam_reads", None)
        if kick is not None:
            kick()
        self.viewport().update()
        self.viewChanged.emit()

    def show_read(self, index: int) -> None:
        m = self.model
        if m is None or not 0 <= index < len(m.reads):
            return
        r = m.reads[index]
        if r.hidden:
            return
        self.selected = index
        if self.wrap_active():
            self._wrap_scroll_to(r.start, lane=r.lane)
            self.viewport().update()
            return
        span = (r.end - r.start) * self.ppb
        if span > self._data_w():
            self._set_hpx(int(r.start * self.ppb) - 10)
        else:
            self._set_hpx(int((r.start + r.end) / 2 * self.ppb - self._data_w() / 2))
        v = self.verticalScrollBar()
        y = r.lane * self.read_h()
        visible = self.viewport().height() - self.header_h()
        if y < v.value() or y > v.value() + visible - self.read_h():
            v.setValue(max(0, y - visible // 2))
        self.viewport().update()

    def _zoom_at(self, factor: float, x: float) -> None:
        if factor > 0 and abs(factor - 1.0) > 1e-4:
            self.zoom(min(4.0, max(0.25, factor)), x)

    def event(self, event) -> bool:  # noqa: N802
        if self._gesture(event):
            return True
        return super().event(event)

    def viewportEvent(self, event) -> bool:  # noqa: N802
        if self._gesture(event):
            return True
        # Hover cursor for exon edges: apply here so a missed mouseMoveEvent cannot
        # leave the plain arrow on a green exon border.
        if event.type() == QEvent.Type.MouseMove and self._gene_drag is None \
                and self._track_resize is None and not self._edge_drag:
            self._sync_hover_cursor(event.position())
        if event.type() == QEvent.Type.Leave:
            # the GPU view's own window sends its Leave to the viewport only; the
            # canvas's leaveEvent may never come (pointer out over the toolbar)
            self._pointer_left()
        return super().viewportEvent(event)

    def _sync_hover_cursor(self, pos: QPointF) -> None:
        """Set the left-right / up-down resize cursor for the pointer at ``pos``."""
        hint = self.tracks_hover_cursor(pos)
        vp = self.viewport()
        if hint == Qt.CursorShape.SplitVCursor:
            self._apply_resize_cursor(True)
            return
        # SizeHor = exon edge; SplitH kept for older paths / label-edge style
        if hint in (Qt.CursorShape.SizeHorCursor, Qt.CursorShape.SplitHCursor,
                    Qt.CursorShape.PointingHandCursor):
            self._apply_resize_cursor(hint)
            vp.setCursor(hint)
            return
        if self._on_edge(pos.x()):
            self._apply_resize_cursor(False)
            vp.setCursor(Qt.CursorShape.SplitHCursor)
            return
        self._apply_resize_cursor(False)
        if hint is not None:
            vp.setCursor(hint)
        else:
            vp.unsetCursor()

    def _gesture(self, event) -> bool:
        """Trackpad pinch zooms around the fingers.

        macOS delivers pinch as native gestures (Begin / Zoom / End); the begin and end
        events must be accepted too, or the zoom steps never arrive. Platforms that only
        offer Qt's gesture framework send a QPinchGesture instead."""
        et = event.type()
        if et == QEvent.Type.NativeGesture:
            import time as _time

            kind = event.gestureType()
            # while two fingers pinch, macOS also sends small two-finger scroll
            # events (a pinch is never quite even): they slid the view sideways
            # under the pointer. They are ignored from the pinch's start until
            # shortly after it ends (wheelEvent, _pinch_until).
            if kind == Qt.NativeGestureType.BeginNativeGesture:
                self._pinch_until = float("inf")
            elif kind == Qt.NativeGestureType.EndNativeGesture:
                self._pinch_until = _time.monotonic() + self.PINCH_SCROLL_QUIET
            elif kind == Qt.NativeGestureType.ZoomNativeGesture:
                self._pinch_until = max(getattr(self, "_pinch_until", 0.0),
                                        _time.monotonic() + self.PINCH_SCROLL_QUIET)
            if kind == Qt.NativeGestureType.ZoomNativeGesture:
                # the pointer itself: a pinch's own position was not always where the
                # mouse pointer is (the zoom did not stay under it on the Mac)
                vp = self.viewport()
                cur = vp.mapFromGlobal(QCursor.pos())
                x = float(cur.x()) if (vp.rect().contains(cur)
                                       and cur.x() >= self.label_w) else \
                    vp.mapFromGlobal(event.globalPosition().toPoint()).x()
                _zoom_log(self, "pinch", x, event_x=vp.mapFromGlobal(
                    event.globalPosition().toPoint()).x(), cursor_x=cur.x())
                self._zoom_at(1.0 + float(event.value()), x)
            elif kind == Qt.NativeGestureType.SmartZoomNativeGesture:
                self.fit()
            elif kind not in (Qt.NativeGestureType.BeginNativeGesture,
                              Qt.NativeGestureType.EndNativeGesture):
                return False
            event.accept()
            return True
        if et == QEvent.Type.Gesture:
            pinch = event.gesture(Qt.GestureType.PinchGesture)
            if pinch is None:
                return False
            x = self.viewport().mapFromGlobal(pinch.centerPoint().toPoint()).x()
            self._zoom_at(float(pinch.scaleFactor()), x)
            event.accept(pinch)
            return True
        return False

    @_no_raise
    def wheelEvent(self, event) -> None:  # noqa: N802
        """Mouse wheel: zoom around the mouse (Option/Alt: along the sequence). A trackpad
        scrolls as usual (two fingers up/down and sideways) and zooms with a pinch.
        Shift or Cmd/Ctrl + scroll zooms with either."""
        import time

        self._interactive_at = time.monotonic()   # scrolling: see _nav_sync_soon
        mods = event.modifiers()
        d = event.angleDelta()
        step = d.y() or d.x()           # macOS turns Shift + wheel into a sideways delta
        trackpad = event.phase() != Qt.ScrollPhase.NoScrollPhase
        if trackpad and time.monotonic() < getattr(self, "_pinch_until", 0.0):
            # two-finger scroll that comes with a pinch (or its momentum after it):
            # moving the view then slid the picture away from under the pointer
            _zoom_log(self, "scroll-ignored", event.position().x(),
                      dx=event.pixelDelta().x(), dy=event.pixelDelta().y(),
                      phase=int(event.phase().value))
            event.accept()
            return
        if trackpad:
            _zoom_log(self, "scroll", event.position().x(), dx=event.pixelDelta().x(),
                      dy=event.pixelDelta().y(), phase=int(event.phase().value))
        if sys.platform != "darwin" and not trackpad and not mods & (
                Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier
                | Qt.KeyboardModifier.AltModifier):
            # Linux / Windows: a trackpad (also one on a remote screen) arrives as plain
            # wheel steps, so the wheel scrolls as in other programs there: up and
            # down; Shift or a sideways wheel along the sequence; Ctrl + wheel zooms
            if mods & Qt.KeyboardModifier.ShiftModifier or d.x():
                self._set_hpx(self._hpx() - int(step / 120.0 * max(10, self._data_w() / 10)))
                event.accept()
                return
            if not mods:
                # a mouse wheel notch there moved about a sixth of the view, too little
                # (qian 2026-12-16): one notch now moves WHEEL_NOTCH_VIEW of the view
                v = self.verticalScrollBar()
                if d.y() and v.maximum() > 0:
                    view_h = max(1, self.viewport().height() - self.header_h())
                    notch = max(v.singleStep() * 3, int(view_h * WHEEL_NOTCH_VIEW))
                    v.setValue(v.value() - int(round(d.y() / 120.0 * notch)))
                    event.accept()
                    return
                super().wheelEvent(event)
                return
        zoom_key = mods & (Qt.KeyboardModifier.ShiftModifier | Qt.KeyboardModifier.ControlModifier
                           | Qt.KeyboardModifier.MetaModifier)
        if zoom_key or (not trackpad and not mods and d.x() == 0):
            # zoom only: mark busy. Do NOT mark on pan — that forced coverage-LOD and
            # blanked the mapping tracks on every trackpad swipe.
            self._mark_view_interaction()
            delta = step or (event.pixelDelta().y() or event.pixelDelta().x()) * 2
            if delta:
                _zoom_log(self, "wheel", event.position().x(),
                          cursor_x=self.viewport().mapFromGlobal(QCursor.pos()).x())
                self._zoom_at(1.25 ** (delta / 120.0), event.position().x())
            event.accept()
            return
        m = self.model
        if trackpad and m is not None and m.browser and not mods:
            # browser pages are tall: a trackpad swipe moves 2x its pixel distance
            px = event.pixelDelta()
            dy = px.y() if not px.isNull() else d.y() / 4
            dx = px.x() if not px.isNull() else d.x() / 4
            if abs(dy) >= abs(dx) and dy:
                self._mark_view_interaction()   # vertical: page is tall, keep builds light
                v = self.verticalScrollBar()
                v.setValue(v.value() - int(round(dy * TRACKPAD_V_GAIN)))
                event.accept()
                return
        if not trackpad and mods & Qt.KeyboardModifier.AltModifier:
            # one notch moves a tenth of the view, so zoomed out it covers more bases
            self._set_hpx(self._hpx() - int(step / 120.0 * max(10, self._data_w() / 10)))
            event.accept()
            return
        super().wheelEvent(event)

    # ---------------------------------------------------------------- hit testing

    def read_at(self, pos: QPointF) -> int:
        m = self.model
        if m is None:
            return -1
        top = self._track_y()["reads"]
        if self.wrap_active():
            loc = self._wrap_locate(pos)
            if loc is None:
                return -1
            y = loc[1] - top
            if y < 0:
                return -1
        else:
            y = pos.y() - top + self.verticalScrollBar().value()
            if pos.y() < self.header_h() or y < 0:
                return -1
        lane = int(y // self.read_h())
        bp = self.bp_at_pos(pos)
        for i, r in enumerate(m.reads):
            if r.hidden:
                continue
            if r.lane == lane and r.start <= bp < r.end:
                return i
            if r.lane == lane and self.one_per_row and pos.x() < self.label_w:
                return i
        return -1

    FOLDED_W = 16       # the name column hidden: a strip with › to bring it back

    def _fold_button(self):
        btn = self._fold_btn
        if btn is None:
            btn = self._fold_btn = _OpaqueFoldButton(self.viewport())
            btn.setObjectName("LabelFold")
            btn.setCursor(Qt.CursorShape.PointingHandCursor)
            btn.setAutoRaise(True)
            btn.setFixedSize(14, 18)
            btn.clicked.connect(lambda: self.fold_labels(not self.labels_folded,
                                                         notify=True))
            self._style_fold_button()
        return btn

    def _style_fold_button(self) -> None:
        btn = self._fold_btn
        if btn is None:
            return
        pal = self.palette()
        win = pal.color(pal.ColorRole.Window)
        dark = win.lightness() < 128
        grey = "#9aa0a6" if dark else "#8a9099"
        hover = win.lighter(150).name() if dark else win.darker(110).name()
        btn.setStyleSheet(
            f"QToolButton#LabelFold {{ border: none; border-radius: 4px; background:"
            f" transparent; color: {grey}; font-size: 14px; padding: 0px 0px 2px 0px; }}"
            f"QToolButton#LabelFold:hover {{ background: {hover};"
            f" color: palette(button-text); }}")

    def _place_fold_button(self) -> None:
        m = self.model
        show = m is not None and bool(getattr(m, "browser", False)) \
            and self._wrap_origin is None
        if not show and self._fold_btn is None:
            return
        btn = self._fold_button()
        btn.setVisible(show)
        if not show:
            return
        btn.setText("›" if self.labels_folded else "‹")
        btn.setToolTip("Show the track names" if self.labels_folded
                       else "Hide the track names (more room for the tracks)")
        x = 1 if self.labels_folded else int(self.label_w) - btn.width() - 3
        btn.move(x, max(0, (RULER_H - btn.height()) // 2))
        btn.raise_()

    def fold_labels(self, on: bool, *, notify: bool = False) -> None:
        """Hide the name column to a thin strip (on) or bring it back."""
        on = bool(on)
        if on == self.labels_folded:
            self._place_fold_button()
            return
        if on:
            self._label_w_open = self.label_w
            self.labels_folded = True
            self.label_w = self.FOLDED_W
        else:
            self.labels_folded = False
            self.label_w = max(LABEL_W_MIN, int(self._label_w_open or LABEL_W))
        self._update_scrollbars()
        self._place_fold_button()
        self.viewport().update()
        self.viewChanged.emit()
        if notify:
            self.labelsFoldedChanged.emit(on)

    EDGE_GRIP = 4      # px either side of the name column's edge that grab it

    def _on_edge(self, x: float) -> bool:
        if self.labels_folded:                # folded: › opens it, no edge to drag
            return False
        return abs(x - self.label_w) <= self.EDGE_GRIP

    def set_label_width(self, width: int, *, notify: bool = False) -> None:
        """Name column width, kept between LABEL_W_MIN and half the view."""
        if self.labels_folded:               # the width it opens to again
            self._label_w_open = max(LABEL_W_MIN, int(width))
            return
        hi = max(LABEL_W_MIN, int(self.viewport().width() * 0.5)) if self.isVisible() else 600
        width = int(min(hi, max(LABEL_W_MIN, width)))
        if width == self.label_w:
            return
        self.label_w = width
        self._update_scrollbars()
        self._place_fold_button()
        self.viewport().update()
        self.viewChanged.emit()
        if notify:
            self.labelWidthChanged.emit(width)

    def fit_label_width(self) -> None:
        """Wide enough for the longest name (and the track labels), within the limits."""
        m = self.model
        f = QFont(self.font())
        f.setPointSize(9)
        fm = QFontMetrics(f)
        names = [r.label for r in (m.reads if m else []) if not r.hidden]
        widest = max([fm.horizontalAdvance(n) + 34 for n in names]
                     + [fm.horizontalAdvance("Coverage (max 10,000)") + 16, LABEL_W_MIN])
        self.set_label_width(widest, notify=True)

    @_no_raise
    def keyPressEvent(self, event) -> None:  # noqa: N802
        if self.tracks_key_press(event):
            event.accept()
            return
        super().keyPressEvent(event)

    @_no_raise
    def keyReleaseEvent(self, event) -> None:  # noqa: N802
        if self.tracks_key_release(event):
            event.accept()
            return
        super().keyReleaseEvent(event)

    @_no_raise
    def mouseReleaseEvent(self, event) -> None:  # noqa: N802
        if self.tracks_mouse_release(event):
            event.accept()
            return
        if self._edge_drag:
            self._edge_drag = False
            self.labelWidthChanged.emit(self.label_w)
            event.accept()
            return
        super().mouseReleaseEvent(event)

    def leaveEvent(self, event) -> None:  # noqa: N802
        self._pointer_left()
        super().leaveEvent(event)

    def _pointer_in_view(self) -> bool:
        vp = self.viewport()
        return vp.isVisible() and vp.rect().contains(vp.mapFromGlobal(QCursor.pos()))

    def _pointer_left(self) -> None:
        # A tooltip (or the viewport, which is a child) sends Leave while the pointer
        # is still over the tracks. The height cursor is an app override so a tooltip
        # Leave cannot steal it; only drop it once the pointer has actually left.
        try:
            dragging = self._gene_drag is not None or self._track_resize is not None
            if not self._edge_drag and not dragging and not self._pointer_in_view():
                self._apply_resize_cursor(False)
                self._resize_hover = None
                self.viewport().unsetCursor()
                self._hide_track_hover()
            self.set_ruler_hover(None)
        except Exception:  # noqa: BLE001, S110 - a Qt handler must not raise
            pass

    def set_ruler_hover(self, x: float | None) -> None:
        super().set_ruler_hover(x)
        # The position line must go when the pointer leaves, even when no Leave
        # comes: with the GPU view in its own window, leaving fast over the toolbar
        # sometimes sends none and the line stayed (qian 2026-12-16). While the line
        # shows, look where the pointer is a few times a second.
        t = getattr(self, "_hover_watch", None)
        if x is None:
            if t is not None:
                t.stop()
            return
        if t is None:
            t = QTimer(self)
            t.setInterval(150)
            t.timeout.connect(self._check_hover_left)
            self._hover_watch = t
        if not t.isActive():
            t.start()

    def _check_hover_left(self) -> None:
        try:
            if getattr(self, "_ruler_hover", None) is None:
                self._hover_watch.stop()
            elif not self._pointer_in_view():
                self._pointer_left()
        except Exception:  # noqa: BLE001, S110 - a Qt handler must not raise
            pass

    def _hover_timer(self) -> QTimer:
        t = getattr(self, "_track_hover_timer", None)
        if t is None:
            t = QTimer(self)
            t.setSingleShot(True)
            t.timeout.connect(self._fire_track_hover)
            self._track_hover_timer = t
        return t

    def _hide_track_hover(self) -> None:
        timer = getattr(self, "_track_hover_timer", None)
        if timer is not None:
            timer.stop()
        self._hover_pending = None
        tip = getattr(self, "_hover_card", None)
        self._hover_card = None
        if tip is not None:
            tip.hide()          # drop any platform shadow immediately
            tip.close()
            tip.deleteLater()

    def _hover_card_key(self, card: dict) -> tuple:
        rows = list(card.get("rows") or ())
        lines = list(card.get("lines") or ())
        return (tuple(rows), tuple(lines), card.get("track_name") or "", card.get("footer"))

    def _hover_allowed(self, global_pos=None) -> bool:
        """Track hover cards only while this browser window is the active one and the
        pointer is on it, never over the Help colour window or another dialog (qian
        2026-11-20)."""
        win = self.window()
        if not self._our_window_active():
            return False
        pt = QCursor.pos() if global_pos is None else (
            global_pos.toPoint() if hasattr(global_pos, "toPoint") else global_pos)
        under = QApplication.widgetAt(pt)
        return under is not None and under.window() is win

    def _our_window_active(self) -> bool:
        """This browser window (or its own hover card, which some platforms activate)
        is the active window."""
        aw = QApplication.activeWindow()
        return aw is self.window() or (aw is not None and (
            aw is getattr(self, "_hover_card", None) or aw.objectName() == "trackHoverCard"))

    def _hide_hover_on_focus_change(self, *_args) -> None:
        """Another window took the focus (Help, a dialog, another app): drop the card."""
        try:
            if not self._our_window_active():
                self._hide_track_hover()
        except RuntimeError:   # canvas already deleted
            pass

    def _request_track_hover(self, global_pos, card: dict) -> None:
        """Show tip now for reads/features; dwell first for name+path (like Tracks list)."""
        if self._view_busy() or not self._hover_allowed(global_pos):
            self._hide_track_hover()
            return
        pos = global_pos.toPoint() if hasattr(global_pos, "toPoint") else global_pos
        key = self._hover_card_key(card)
        tip = getattr(self, "_hover_card", None)
        if tip is not None and getattr(tip, "_key", None) == key:
            tip.show_at(pos)
            return
        lines = list(card.get("lines") or ())
        rows = list(card.get("rows") or ())
        # Coverage / value under the pointer: show at once and follow the mouse.
        # The track-name dwell restarted on every base, so this window rarely appeared.
        if card.get("compact") and lines and not rows:
            self._hover_pending = None
            self._hover_timer().stop()
            tip = getattr(self, "_hover_card", None)
            if (tip is not None and getattr(tip, "compact", False)
                    and not getattr(tip, "rows", None)
                    and len(getattr(tip, "lines", ()) or ()) == len(lines)):
                tip.retarget(lines)
                tip.show_at(pos)
                return
            self._show_track_hover(pos, card)
            return
        # Track label tip: same delay as the rail Tracks list (less twitchy).
        if lines and not rows:
            pending = getattr(self, "_hover_pending", None)
            self._hover_pending = (pos, card, key)
            timer = self._hover_timer()
            if pending is None or pending[2] != key or not timer.isActive():
                timer.start(TRACK_HOVER_DELAY_MS)
            return
        self._hover_pending = None
        self._hover_timer().stop()
        self._show_track_hover(pos, card)

    def _fire_track_hover(self) -> None:
        pending = getattr(self, "_hover_pending", None)
        self._hover_pending = None
        if pending is None:
            return
        pos, card, _key = pending
        self._show_track_hover(pos, card)

    def _show_track_hover(self, global_pos, card: dict) -> None:
        """Figure-1 style card inside the viewport (not a system tooltip over other apps)."""
        from editbrowser.widgets.track_item_popup import HoverCard

        # Camera moving: never pin a hover card over a shifting view; nor over another
        # window (Help colours, a dialog) or while this window is not the active one
        if self._view_busy() or not self._hover_allowed(global_pos):
            self._hide_track_hover()
            return
        if not getattr(self, "_hover_focus_hooked", False):
            self._hover_focus_hooked = True
            QApplication.instance().focusWindowChanged.connect(
                self._hide_hover_on_focus_change)
        rows = list(card.get("rows") or ())
        lines = list(card.get("lines") or ())
        key = (tuple(rows), tuple(lines), card.get("track_name") or "", card.get("footer"))
        tip = getattr(self, "_hover_card", None)
        pos = global_pos.toPoint() if hasattr(global_pos, "toPoint") else global_pos
        if tip is not None and getattr(tip, "_key", None) == key:
            tip.show_at(pos)
            return
        # Drop the visible tip only — keep any armed dwell for a different card.
        old = getattr(self, "_hover_card", None)
        self._hover_card = None
        if old is not None:
            old.hide()
            old.close()
            old.deleteLater()
        # A viewport child forces that view to repaint under the card. The paint
        # fills those pixels first, so the reads flash white until tiles return.
        # A floating tool window does not touch the track backing store.
        tip = HoverCard(rows, lines=lines, track_name=card.get("track_name") or "",
                        footer=card.get("footer"), parent=self.window(),
                        compact=bool(card.get("compact")))
        tip.setWindowFlags(
            Qt.WindowType.Tool | Qt.WindowType.FramelessWindowHint
            | Qt.WindowType.WindowDoesNotAcceptFocus
            | Qt.WindowType.WindowTransparentForInput)
        tip.setAttribute(Qt.WidgetAttribute.WA_ShowWithoutActivating, True)
        tip.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground, True)
        tip.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents, True)
        self._hover_card = tip
        tip.show_at(pos)

    # ---------------------------------------------------------------- selection

    @property
    def selected(self) -> int:
        """The current (last clicked) sequence, or -1."""
        return getattr(self, "_selected", -1)

    @selected.setter
    def selected(self, index: int) -> None:
        self._selected = int(index)
        self.selection = {self._selected} if self._selected >= 0 else set()

    def display_order(self) -> list[int]:
        """Shown sequences top to bottom (lane, then start), for Shift-click ranges."""
        m = self.model
        if m is None:
            return []
        return sorted((i for i, r in enumerate(m.reads) if not r.hidden),
                      key=lambda i: (m.reads[i].lane, m.reads[i].start))

    def select_at(self, i: int, *, add: bool = False, extend: bool = False) -> None:
        """Click: select one. Cmd/Ctrl-click: add or remove. Shift-click: the range
        from the current one."""
        if extend and self._selected >= 0:
            order = self.display_order()
            if i in order and self._selected in order:
                a, b = sorted((order.index(self._selected), order.index(i)))
                self.selection = set(self.selection) | set(order[a:b + 1])
                self.viewport().update()
                return
        if add:
            if i in self.selection:
                self.selection.discard(i)
                self._selected = next(iter(self.selection), -1) if self._selected == i \
                    else self._selected
            else:
                self.selection.add(i)
                self._selected = i
        else:
            self.selected = i
        self.viewport().update()

    def hide_reads(self, indices) -> None:
        """Right-click > Hide: out of the view until Show hidden (not the file)."""
        m = self.model
        if m is None:
            return
        for i in indices:
            if 0 <= i < len(m.reads):
                m.reads[i].user_hidden = True
        self.selected = -1
        self._apply_filters()
        self._relayout()
        self.viewport().update()

    def show_hidden_reads(self) -> None:
        m = self.model
        if m is None:
            return
        for r in m.reads:
            r.user_hidden = False
        self._apply_filters()
        self._relayout()
        self.viewport().update()

    def user_hidden_count(self) -> int:
        return sum(1 for r in self.model.reads if r.user_hidden) if self.model else 0

    def _sequence_rows_span(self) -> tuple[float, float] | None:
        """(top, height) of the reference row with its reverse complement and
        translation rows, or None."""
        ys = self._track_y()
        if "reference" not in ys:
            return None
        end = ys.get("frames", ys.get("revcomp", ys["reference"]))
        end += (FRAME_H * len(self.translation_frames()) + 2 if "frames" in ys else TRACK_H)
        return ys["reference"], end - ys["reference"]

    def _in_sequence_rows(self, pos: QPointF) -> bool:
        """Over the reference row, its reverse complement or the translation frames."""
        y = self._header_y(pos)
        got = self._sequence_rows_span()
        if y is None or got is None:
            return False
        return got[0] <= y < got[0] + got[1]

    @_no_raise
    def contextMenuEvent(self, event) -> None:  # noqa: N802
        m = self.model
        if m is not None and m.browser and self._in_ruler(QPointF(event.pos())):
            event.accept()              # a right-click on the ruler zoomed out instead
            return
        # S held: right-click on the tracking display backs one view (like the ruler)
        if m is not None and m.browser and self._select_mode_data_area(QPointF(event.pos())):
            event.accept()
            return
        if m is not None and m.browser and event.pos().x() >= 0:
            y = self._header_y(QPointF(event.pos()))
            ys = self._track_y()
            if y is not None and "reference" in ys:
                end = ys.get("frames", ys.get("revcomp", ys["reference"]))
                end += (FRAME_H * len(self.translation_frames()) + 2 if "frames" in ys
                        else TRACK_H)
                if ys["reference"] <= y < end:
                    bp = self.bp_at_pos(QPointF(event.pos())) \
                        if event.pos().x() >= self.label_w else -1
                    self.sequenceContextMenu.emit(bp, event.globalPos())
                    event.accept()
                    return
        if self.tracks:
            y = self._header_y(QPointF(event.pos()))
            k = self.track_at_y(y) if y is not None else -1
            if k >= 0 and self.in_header(QPointF(event.pos())):
                # the reference position clicked: "Sort reads here" sorts there
                self.track_menu_bp = self.bp_at_pos(QPointF(event.pos())) \
                    if event.pos().x() >= self.label_w else None
                self.track_menu_pos = QPointF(event.pos())
                self.trackContextMenu.emit(k, event.globalPos())
                event.accept()
                return
        i = self.read_at(QPointF(event.pos()))
        if i >= 0 and i not in self.selection:
            self.selected = i
            self.viewport().update()
        self.readContextMenu.emit(i, event.globalPos())
        event.accept()

    @_no_raise
    def mousePressEvent(self, event) -> None:  # noqa: N802
        pos = event.position()
        # Name-column track select wins over the label-edge grip: a click near the
        # divider on a track name used to start a width drag and never select.
        if (event.button() == Qt.MouseButton.LeftButton and self._on_edge(pos.x())
                and not (self.model is not None and self.model.browser
                         and pos.x() < self.label_w
                         and self.track_at_y(self._header_y(pos) or -1) >= 0)):
            self._edge_drag = True
            event.accept()
            return
        if self.tracks_mouse_press(event):
            event.accept()
            return
        if (self.model is not None and self.model.browser
                and event.button() == Qt.MouseButton.LeftButton
                and pos.x() >= self.label_w and self.region_sel is not None):
            self.set_region_selection(None)      # a click below the tracks clears it too
        if (self.model is not None and self.model.browser
                and event.button() == Qt.MouseButton.LeftButton
                and self.selected_tracks):
            self.set_selected_track(None)        # click away from the name column
        i = self.read_at(pos)
        mods = event.modifiers()
        if i >= 0:
            if event.button() == Qt.MouseButton.RightButton:
                if i not in self.selection:     # right-click outside the selection
                    self.selected = i
                    self.viewport().update()
            else:
                self.select_at(
                    i, add=bool(mods & (Qt.KeyboardModifier.ControlModifier
                                        | Qt.KeyboardModifier.MetaModifier)),
                    extend=bool(mods & Qt.KeyboardModifier.ShiftModifier))
            self.readClicked.emit(i)
        super().mousePressEvent(event)

    @_no_raise
    def mouseDoubleClickEvent(self, event) -> None:  # noqa: N802
        if self._on_edge(event.position().x()):
            self.fit_label_width()
            event.accept()
            return
        if self.ruler_double_click(event.position()):
            event.accept()
            return
        if self.model is not None and self.model.browser:
            # genome browser: zoom in 2x around the spot (never Fit, which would
            # throw away the place in view); the names column does nothing. With a
            # column marked (Select), around that column; a marked region: to it.
            x = event.position().x()
            if x >= self.label_w and event.button() == Qt.MouseButton.LeftButton:
                import time

                from PySide6.QtWidgets import QApplication

                sel = getattr(self, "region_sel", None)
                gone = getattr(self, "_sel_cleared", None)
                if sel is None and gone is not None and time.monotonic() - gone[1] \
                        <= QApplication.doubleClickInterval() / 1000 + 0.2:
                    sel = gone[0]          # the first click of this double-click cleared it
                self._sel_cleared = None
                if sel is not None and sel[1] - sel[0] > 1:
                    self.show_range(*sel)
                    self.set_region_selection(*sel)
                elif sel is not None:
                    self.zoom_in_at(self.x_of(sel[0] + 0.5))
                    self.set_region_selection(*sel)
                else:
                    self.zoom_in_at(x)
            event.accept()
            return
        i = self.read_at(event.position())
        if i < 0:
            self.fit()
        else:
            self.readDoubleClicked.emit(i)
        super().mouseDoubleClickEvent(event)

    def zoom_in_at(self, x: float, factor: float = 2.0) -> None:
        """Zoom in ``factor`` times with the base at ``x`` moved to the middle."""
        m = self.model
        if m is None:
            return
        bp = max(0.0, min(m.length - 1.0, (x - self.label_w + self._hpx())
                          / self.ppb)) if not self.wrap_active() else float(self.bp_at(x))
        half = self._data_w() / (self.ppb * factor) / 2
        self.show_range(int(bp - half), int(bp + half))

    def show_range(self, start0: int, end0: int) -> None:
        """Zoom so [start0, end0) fills the view (a single position: zoom to bases)."""
        m = self.model
        if m is None:
            return
        start0, end0 = max(0, start0), min(m.length, max(end0, start0 + 1))
        self.remember_view()
        self._view_mark_t = 0.0 if end0 - start0 > 1 else self._view_mark_t
        if end0 - start0 <= 1:
            self.show_base(start0, zoom_to_letters=True, mark=True)
            return
        self.ppb = min(MAX_PPB, max(1e-6, (self._data_w() - 12) / (end0 - start0)))
        self._update_scrollbars()
        # centred: a short range shown at the maximum zoom sits in the middle
        mid = (start0 + end0) / 2 * self.ppb
        self._scroll_to(int(mid - self._data_w() / 2))
        # Coverage-only → reads: start BAM workers before the first paint.
        kick = getattr(self, "_kick_bam_reads", None)
        if kick is not None:
            kick()
        self.viewport().update()
        self.viewChanged.emit()

    @_no_raise
    def mouseMoveEvent(self, event) -> None:  # noqa: N802
        x = event.position().x()
        pos = event.position()
        if x >= self.label_w:
            self._pointer_x = float(x)
        if self._edge_drag:
            self.set_label_width(int(x))
            return
        if self.tracks_mouse_move(event):
            if self._track_resize is not None:
                self._apply_resize_cursor(True)
            elif self._gene_drag is not None:
                self._apply_resize_cursor(Qt.CursorShape.SizeHorCursor)
                self.viewport().setCursor(Qt.CursorShape.SizeHorCursor)
            self._hide_track_hover()
            QToolTip.hideText()
            return
        self._sync_hover_cursor(pos)
        if self._on_edge(x):
            self._hide_track_hover()
            QToolTip.hideText()
            return
        if self.tracks_hover_cursor(pos) in (Qt.CursorShape.SplitVCursor,
                                             Qt.CursorShape.SizeHorCursor,
                                             Qt.CursorShape.SplitHCursor,
                                             Qt.CursorShape.PointingHandCursor):
            self._hide_track_hover()
            QToolTip.hideText()
            return
        m = self.model
        if m is not None and m.browser:
            # the ruler and the sequence rows (reference, reverse complement,
            # translation): the position under the mouse as a line and a tag, no popup
            on_ruler = x >= self.label_w and (self._in_ruler(pos)
                                              or self._in_sequence_rows(pos)
                                              or getattr(self, "select_mode", False))
            self.set_ruler_hover(x if on_ruler else None)
            if on_ruler:
                self._hide_track_hover()
                QToolTip.hideText()
                return
        if m is not None and self.tracks:
            card = self.track_hover_card(pos) if hasattr(self, "track_hover_card") else None
            if card:
                QToolTip.hideText()
                self._request_track_hover(event.globalPosition(), card)
                return
            # Off the feature (or hover disabled): drop any tip still pinned.
            self._hide_track_hover()
        if m is not None and x < self.label_w:
            # the name column: the full name of the sequence under the mouse
            self._hide_track_hover()
            i = self.read_at(pos)
            if i >= 0:
                QToolTip.showText(event.globalPosition().toPoint(), m.reads[i].label, self)
            else:
                QToolTip.hideText()
            return
        if m is None:
            self._hide_track_hover()
            QToolTip.hideText()
            return
        bp = self.bp_at_pos(pos)
        if m.browser or not 0 <= bp < m.length:
            # genome browser: only the track items have hover text, never the
            # "Position … · No coverage" box
            self._hide_track_hover()
            QToolTip.hideText()
            return
        lines = [f"Position {bp + 1:,}"]
        if m.reference and bp < len(m.reference):
            ctx = mr.methylation_context(m.reference, bp)
            if ctx:
                lines[0] += f"; {ctx} context"
        if m.reference and bp < len(m.reference):
            lines[0] += f"; reference {m.reference[bp]}"
        cons = self.consensus_seq()
        if cons and bp < len(cons):
            lines[0] += f"; consensus {cons[bp]}"
        cov = m.coverage_at(bp)
        if cov <= 0:
            lines.append("No coverage")
        else:
            line = f"Depth {cov:.0f}"
            if m.detailed and bp < len(m.diff_count) and m.diff_count[bp]:
                k = int(m.diff_count[bp])
                line += f"; {k} differ ({k / cov:.0%})"
            counts = self._base_counts(bp)
            if counts:
                line += "; " + " ".join(f"{b} {n}" for b, n in counts)
            lines.append(line)
        here = [k for k, f in enumerate(m.features) if f.start <= bp + 1 <= f.end
                and (k >= len(self._feat_row) or self._feat_row[k] >= 0)]
        for k in here[:6]:
            f = m.features[k]
            s_ = m.feature_summary[k] if k < len(m.feature_summary) else {}
            counts = ", ".join(f"{int(s_.get(st, 0) or 0)} {st}" for st in
                               (mr.STATUS_INTACT, mr.STATUS_CHANGED, mr.STATUS_PARTIAL,
                                mr.STATUS_LOST) if int(s_.get(st, 0) or 0))
            lines.append(f"{f.name} ({f.start:,}–{f.end:,})" + (f": {counts}" if counts else ""))
        i = self.read_at(pos)
        if i >= 0:
            r = m.reads[i]
            d = r.data
            lines.append(f"{r.label}: {r.start + 1:,}–{r.end:,}, identity {r.identity:.1%}, "
                         f"{d.get('mismatches', 0)} mismatches, {d.get('deleted', 0)} deleted, "
                         f"{d.get('inserted', 0)} inserted")
            k = bp - r.start
            row = d.get("row", "")
            if 0 <= k < len(row):
                lines.append(f"Base here: {row[k]}")
            for fi, status, ndiff, ident, _s, _e in d.get("lift", []):
                if 0 <= fi < len(m.features):
                    f = m.features[fi]
                    if f.start <= bp + 1 <= f.end and status != mr.STATUS_NOT_COVERED:
                        extra = f", {ndiff} differences" if status == mr.STATUS_CHANGED else ""
                        lines.append(f"{f.name} here: {status}{extra}, identity {ident:.1%}")
        self._hide_track_hover()
        QToolTip.showText(event.globalPosition().toPoint(), "\n".join(lines), self)

    def _base_counts(self, bp: int, limit: int = 5000) -> list[tuple[str, int]]:
        """Bases of the placed sequences at ``bp`` (detailed results only)."""
        m = self.model
        if m is None or not m.detailed:
            return []
        counts: dict[str, int] = {}
        for r in m.reads[:limit]:
            if r.start <= bp < r.end:
                row = r.data.get("row", "")
                k = bp - r.start
                if 0 <= k < len(row):
                    c = row[k].upper()
                    counts[c] = counts.get(c, 0) + 1
        order = "ACGT-"
        return sorted(counts.items(), key=lambda kv: (order.find(kv[0]) % 9, kv[0]))

    # ---------------------------------------------------------------- painting

    def scrollContentsBy(self, dx: int, dy: int) -> None:  # noqa: N802
        """Qt's default redraws the whole view on every scroll step. Both scroll
        bars already ask for exactly the redraw they need (_on_hscroll for
        sideways, a full update for up and down), so nothing more is done here."""

    def _mark_view_interaction(self) -> None:
        """User is moving the camera: keep tile builds in a frame budget (not on
        programmatic show_range / zoom scrollbar writes)."""
        if getattr(self, "_scroll_guard", 0):
            return
        if hasattr(self, "begin_view_interaction"):
            self.begin_view_interaction()

    def _on_vscroll(self, _value: int = 0) -> None:
        """Vertical scroll: mark the camera as moving so tile builds stay in budget."""
        self._hide_track_hover()
        self._mark_view_interaction()
        self.viewport().update()

    SCROLL_HOLD_S = 1.5     # longest a sideways scroll stands still for reads
    scroll_reads_pct = 60   # % of the read columns in view drawn before it scrolls on

    def _hold_for_reads(self, value: int) -> bool:
        """Sideways scroll at read zoom: the view moves only as far as every read
        track on screen has at least ``scroll_reads_pct`` % of the columns in view
        drawn; the rest of the scroll follows as reads come in (a slower scroll
        instead of blank read tracks; 100 %: never a blank column). True when the
        scroll was held back (the scrollbar was set to the allowed place, which has
        been handled)."""
        import time

        if getattr(self, "_holding", False):
            return False
        old = getattr(self, "_hscroll_last", None)
        m = self.model
        dx = 0 if old is None else value - old
        ppb = self.ppb
        frac = max(0.0, min(1.0, self.scroll_reads_pct / 100.0))
        if (not dx or frac <= 0 or m is None or not m.browser or self.wrap_active()
                or getattr(self, "_zoom_live", False)
                or getattr(self, "_hold_ppb", ppb) != ppb
                or abs(dx) >= self._data_w()):
            self._hold_ppb = ppb
            self._scroll_target = None
            return False
        now = time.monotonic()
        since = getattr(self, "_hold_since", None)
        if since is not None and now - since > self.SCROLL_HOLD_S:
            self._hold_since = None
            self._scroll_target = None
            return False                   # reads this slow: scroll on (coverage shows)
        dw = self._data_w()
        a, b = value / ppb, (value + dw) / ppb
        allowed = value
        spans = getattr(self, "_extra_spans", ())
        vtop = self.verticalScrollBar().value()
        vh = self.viewport().height()
        for i, t in enumerate(getattr(self, "tracks", ())):
            span_of = getattr(t, "loaded_span", None)
            if span_of is None or t.kind == gt.KIND_ANNOTATION or not t.reads_visible(
                    int(a), int(b) + 1):
                continue
            if i < len(spans) and not (spans[i][0] - vtop < vh
                                       and spans[i][0] + spans[i][1] - vtop > 0):
                continue                   # scrolled out of sight: not waited for
            got = span_of(m.ref_id)
            if got is None:
                continue
            lo, hi = got
            # the view may reach (1 - frac) of its width past where reads are
            slack = (1.0 - frac) * dw
            if dx > 0 and b > hi + slack / ppb:
                allowed = min(allowed, int(hi * ppb + slack) - dw)
            elif dx < 0 and a < lo - slack / ppb:
                allowed = max(allowed, int(np.ceil(lo * ppb - slack)))
            # and drawn: a column whose reads are in but not yet drawn shows only
            # its coverage for a moment
            edge = self._drawn_frontier(t, old, dx) if hasattr(
                self, "_drawn_frontier") else None
            if edge is not None:
                if dx > 0 and value + dw > edge + slack:
                    allowed = min(allowed, int(edge + slack) - dw - 1)
                elif dx < 0 and value < edge - slack:
                    allowed = max(allowed, int(np.ceil(edge - slack)))
        if allowed == value:
            self._hold_since = None
            self._scroll_target = None
            return False
        # never backwards: at most where we were
        allowed = max(old, allowed) if dx > 0 else min(old, allowed)
        tgt = getattr(self, "_scroll_target", None)
        self._scroll_target = value if tgt is None or (tgt - old) * dx <= 0 else tgt + dx
        if since is None or allowed != old:
            self._hold_since = now          # waits counted from the last step forward
        self._schedule_hold_retry()
        if allowed == old:
            self._holding = True
            try:
                self._set_hpx(old)
            finally:
                self._holding = False
            return True
        self._holding = True
        try:
            self._set_hpx(allowed)
        finally:
            self._holding = False
        return True

    def _schedule_hold_retry(self) -> None:
        if getattr(self, "_hold_timer_on", False):
            return
        from PySide6.QtCore import QTimer

        self._hold_timer_on = True

        def go():
            self._hold_timer_on = False
            tgt = getattr(self, "_scroll_target", None)
            if tgt is None:
                return
            if abs(self._hpx() - tgt) < getattr(self, "_hunit", 1):
                self._scroll_target = None
                self._hold_since = None
                return
            self._scroll_target = None
            self._set_hpx(tgt)             # held again if reads are still not there
            if getattr(self, "_scroll_target", None) is not None:
                self._schedule_hold_retry()

        QTimer.singleShot(16, go)

    def _on_hscroll(self, value: int) -> None:
        """Sideways scroll. Genome browser: the read tracks' pixels are shifted (the
        screen copies them) and only the strip that comes into view is drawn; the
        ruler, sequence, names and labels are drawn again as usual."""
        from PySide6.QtCore import QRect
        from PySide6.QtGui import QRegion

        value = value * getattr(self, "_hunit", 1)   # scrollbar units -> pixels
        if self._hold_for_reads(value):
            return
        self._hide_track_hover()
        vp = self.viewport()
        old = getattr(self, "_hscroll_last", value)
        self._hscroll_last = value
        dx = old - value
        if dx:
            self._pan_dir = -1 if dx > 0 else 1     # which way new tiles come from
        gpu = self.gpu_active()
        m = self.model
        rects = getattr(self, "_blit_rects", [])
        w = vp.width()
        # Zoom recenters the scrollbar: pixel-shifting the old frame is wrong at the
        # new ppb and left ghosted labels / broken selection bars on the screen.
        if getattr(self, "_zoom_live", False):
            vp.update()
            return
        if m is not None and m.browser and rects:
            self._track_y()
            if tuple(self._extra_spans) != getattr(self, "_spans_sig", None):
                rects = []             # a track's height changed with the view: redraw all
        if (not dx or m is None or not m.browser or self.wrap_active() or not rects
                or abs(dx) >= (w - self.label_w) // 2 or self._ruler_drag is not None):
            # full redraw with real BAM tiles (no view_live) — coverage-LOD while
            # busy was why mapping went white on every sideways move
            vp.update()
            return
        v = self.verticalScrollBar().value()
        rest = QRegion(vp.rect())
        below = vp.rect()
        if v > 0:
            # tracks pass under the pinned ruler rows: never shift those pixels
            pin = self.browser_pinned_h()
            below = QRect(0, pin, w, max(0, vp.height() - pin))
        for top, hh in rects:
            r = QRect(self.label_w, int(top - v), w - self.label_w, int(hh))
            r = r.intersected(below)
            if r.isEmpty():
                continue
            if gpu:
                # the reads move on the GPU; the overlay over them (labels, holes)
                # is shifted the same way, and the strip that comes in is drawn
                if not vp.shift(dx, r):
                    vp.update()
                    return
                strip = QRect(r.x(), r.y(), dx, r.height()) if dx > 0 else \
                    QRect(r.x() + r.width() + dx, r.y(), -dx, r.height())
                rest = rest.subtracted(QRegion(r)).united(QRegion(strip))
                continue
            vp.scroll(dx, 0, r)              # shifts the pixels, asks for the new strip
            rest = rest.subtracted(QRegion(r))
        # redraw ruler / labels / new edge with real tiles (not coverage-LOD)
        if gpu:
            later = QRegion()
            for top, hh, t in getattr(self, "_cov_blit", []):
                # coverage tracks move too while their depth scale holds: the strip
                # and the scale boxes are drawn again, the whole track once it stops
                r = QRect(self.label_w, int(top - v), w - self.label_w, int(hh)).intersected(below)
                if r.isEmpty() or not self._cov_scale_holds(t):
                    continue
                if not vp.shift(dx, r):
                    vp.update()
                    return
                strip = QRect(r.x(), r.y(), dx, r.height()) if dx > 0 else \
                    QRect(r.x() + r.width() + dx, r.y(), -dx, r.height())
                box = QRect(r.x(), r.y(), self.COV_LABEL_W + abs(dx), r.height())
                rest = rest.subtracted(QRegion(r)).united(QRegion(strip)).united(QRegion(box))
                later = later.united(QRegion(r))
            if os.environ.get("EDITBROWSER_GPU_KEEP_NAMES") != "0":
                # the name column does not move sideways: it is left as it is while
                # scrolling (its blocks took ~0.6 ms a step on the Mac) and drawn
                # again once the scroll pauses, for notes that follow the view
                col = QRect(0, below.y(), self.label_w, below.height())
                rest = rest.subtracted(QRegion(col))
                later = later.united(QRegion(col))
            if not later.isEmpty():
                self._names_after_scroll(later)
            self._quiet_side()
            vp.update_part(rest)
            return
        vp.update(rest)

    SIDE_MS = int(os.environ.get("EDITBROWSER_SIDE_MS", "66") or 0)

    def _quiet_side(self) -> None:
        """A sideways GPU scroll step: the scroll bar and the overview strip follow
        the view about 15 times a second instead of on every step. Any widget painted
        makes Qt copy the whole window to the screen again (about 7 ms a step on the
        Mac with the GPU window inside it); only the GPU window has to change."""
        from PySide6.QtCore import QTimer

        if self.SIDE_MS <= 0:
            return
        tm = getattr(self, "_side_timer", None)
        if tm is None:
            tm = self._side_timer = QTimer(self)
            tm.setSingleShot(True)
            tm.timeout.connect(self._side_catch_up)
            self._side_later = []
        if tm.isActive():
            return
        # both bars: a sideways step makes Qt flash the vertical bar too, and the
        # bars lie over the GPU window, so each flash repainted the window under it
        for bar in (self.horizontalScrollBar(), self.verticalScrollBar()):
            bar.setUpdatesEnabled(False)
        tm.start(self.SIDE_MS)

    def side_quiet(self) -> bool:
        tm = getattr(self, "_side_timer", None)
        return tm is not None and tm.isActive()

    def side_later(self, fn) -> None:
        """Call fn when the quiet time ends (once)."""
        if fn not in self._side_later:
            self._side_later.append(fn)

    def _side_catch_up(self) -> None:
        try:
            for bar in (self.horizontalScrollBar(), self.verticalScrollBar()):
                bar.setUpdatesEnabled(True)       # repaints the bar
            later, self._side_later = self._side_later, []
            for fn in later:
                fn()
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass

    def _names_after_scroll(self, col) -> None:
        """Draw the name column (and moved coverage tracks) again 150 ms after the
        last sideways step."""
        from PySide6.QtCore import QTimer

        tm = getattr(self, "_names_timer", None)
        if tm is None:
            tm = self._names_timer = QTimer(self)
            tm.setSingleShot(True)
            tm.setInterval(150)
            tm.timeout.connect(self._names_now)
        self._names_col = col
        tm.start()

    def _names_now(self) -> None:
        vp = self._gpu_vp
        col = getattr(self, "_names_col", None)
        if vp is None or col is None or vp.failed:
            return
        try:
            vp.update_part(col)
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass

    def paintEvent(self, event) -> None:  # noqa: N802
        vp = self._gpu_vp
        if vp is not None and not vp.failed:
            from PySide6.QtWidgets import QRhiWidget

            if not isinstance(vp, QRhiWidget):
                return                    # its own native window draws the frames
            self._gpu_paint(event)
            QRhiWidget.paintEvent(vp, event)     # the GPU draws the reads, then the overlay
            return
        self._paint_frame(event, None)

    def _paint_frame(self, event, p) -> None:
        # the track layout is asked for several times a frame (about 0.25 ms each
        # with six tracks): worked out once per frame
        self._ty_frame = None
        self._ty_painting = True
        try:
            self._paint_event(event, p)
        finally:
            self._ty_painting = False
            self._ty_frame = None

    def _gpu_paint(self, event=None) -> None:
        """The overlay picture and the list of reads for the GPU (the frame's CPU
        part); the GPU draws both on its next frame."""
        from PySide6.QtGui import QPaintEvent

        from editbrowser.widgets import gpu_reads

        vp = self._gpu_vp
        img = vp.target(vp.devicePixelRatioF())
        # the overlay keeps its pixels: only what was asked for is painted again
        # (Qt's own event is for the whole widget)
        region = vp.take_dirty()
        self._gpu_region = region          # what this frame paints (name column test)
        event = QPaintEvent(region)
        p = vp.begin(img, region)
        self._gpu_frame = True
        gpu_reads.begin_frame(self)
        try:
            self._paint_frame(event, p)
        finally:
            self._gpu_frame = False
            if p.isActive():
                p.end()
        gpu_reads.end_frame(self)

    def _paint_event(self, event, p=None) -> None:
        if p is None:
            p = QPainter(self.viewport())
        pal = self.palette()
        bg = pal.color(pal.ColorRole.Base)
        mid = pal.color(pal.ColorRole.Mid)
        m = self.model
        if m is None:
            p.fillRect(self.viewport().rect(), bg)
            empty = getattr(self, "empty_text", "")
            if empty:
                # the browser with no genome yet: its name column, ruler and sequence
                # rows as with a genome, only empty, and one faint hint (qian)
                w, h = self.viewport().width(), self.viewport().height()
                header = RULER_H + TRACK_H
                p.fillRect(QRectF(0, 0, self.label_w, h), pal.color(pal.ColorRole.Window))
                p.setPen(QPen(mid, 1))
                p.drawLine(self.label_w - 1, 0, self.label_w - 1, h)
                p.drawLine(0, header - 2, w, header - 2)
                p.setPen(pal.color(pal.ColorRole.PlaceholderText))
                r = QRectF(self.label_w + 40, header, max(10, w - self.label_w - 80),
                           max(10, h - header))
                p.drawText(r, Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap, empty)
                return
            p.setPen(mid)
            p.drawText(self.viewport().rect(), Qt.AlignmentFlag.AlignCenter, "No mapping loaded")
            return
        w, h = self.viewport().width(), self.viewport().height()
        if self.wrap_active():
            p.fillRect(self.viewport().rect(), bg)
            self._paint_wrapped(p, w, h)
        else:
            bp0 = max(0, self.bp_at(self.label_w) - 1)
            bp1 = min(m.length, self.bp_at(w) + 2)
            if m.browser:
                # no placed sequences: the tracks themselves scroll up and down,
                # under the ruler and sequence rows, which stay pinned at the top
                v = self.verticalScrollBar().value()
                pin = self.browser_pinned_h() if v > 0 else 0
                from PySide6.QtCore import QRect
                from PySide6.QtGui import QRegion

                # Clip + fill ONLY the dirty region. Painting the viewport from this
                # scroll-area paintEvent has no system clip — fillRect(viewport) was
                # wiping BAM pixels that _on_hscroll had just shifted, so mapping
                # tracks went white while genes/junctions (redrawn in `rest`) stayed.
                # Mid-zoom: always clear the whole page — partial dirty regions left a
                # prior-zoom rectangle sitting beside the new stretch (Retina ghosts).
                page = QRect(0, pin, w, max(0, h - pin))
                if getattr(self, "_zoom_live", False):
                    dirty = QRegion(page)
                else:
                    dirty = QRegion(event.region()).intersected(page)
                # GPU reads are drawn for the whole page, whatever part of the
                # overlay is painted again (see gpu_reads._job_geometry)
                self._gpu_struct = QRectF(page) if self._gpu_frame else None
                p.setClipRegion(dirty)
                for r in dirty:
                    p.fillRect(r, bg)
                p.translate(0, -v)
                self._paint_page(p, w, h + v, bp0, bp1, 0)
                self._paint_drag_overlay(p)
                p.resetTransform()
                self._gpu_struct = None
                if pin:
                    self._paint_pinned(p, w, pin, bp0, bp1, bg)
                self._place_sel_chip()
                self._spans_sig = tuple(self._extra_spans)
                page = self.header_h()
                if page != getattr(self, "_page_h_seen", page):
                    # tracks fit what is in view: the page grew or shrank
                    from PySide6.QtCore import QTimer

                    QTimer.singleShot(0, self._update_scrollbars)
                self._page_h_seen = page
                return
            p.fillRect(self.viewport().rect(), bg)
            self._paint_page(p, w, h, bp0, bp1, self.verticalScrollBar().value())
            self._paint_drag_overlay(p)
            self._place_sel_chip()
        self._paint_info(p, h)

    def _ruler_pin_h(self) -> int:
        """Height of the ruler and sequence rows (no frozen tracks)."""
        ys = self._track_y()
        if self._extra_spans:
            return int(self._extra_spans[0][0]) - 2
        return int(ys["reads"])

    def stuck_frozen_tracks(self, v: int | None = None) -> list[tuple[int, int, int, int]]:
        """Frozen tracks that have scrolled up to the pin: each
        ``(index, page_top, height, viewport_y)``. Stacked under the ruler in
        track order; tracks below keep scrolling and pass beneath them."""
        if v is None:
            v = self.verticalScrollBar().value()
        if v <= 0 or not self._extra_spans:
            return []
        y = self._ruler_pin_h()
        out: list[tuple[int, int, int, int]] = []
        for i, (top, h) in enumerate(self._extra_spans):
            if h <= 0 or not self.tracks[i].settings.get("frozen"):
                continue
            # stick once its top would go under (or at) the current pin floor
            if top <= v + y:
                out.append((i, int(top), int(h), int(y)))
                y += int(h)
        return out

    def browser_pinned_h(self) -> int:
        """Genome browser: height kept at the top of the view while the rest
        scrolls — ruler / sequence rows, plus any frozen tracks that have hit
        the top."""
        base = self._ruler_pin_h()
        stuck = self.stuck_frozen_tracks()
        if not stuck:
            return base
        _i, _top, h, vy = stuck[-1]
        return int(vy + h)

    def _paint_pinned(self, p: QPainter, w: int, pin: int, bp0: int, bp1: int,
                      bg: QColor) -> None:
        """The pinned rows, drawn over the scrolled page: ruler / sequence, then
        any frozen tracks stuck at the top (scrolled tracks pass beneath)."""
        from PySide6.QtCore import QRect

        base = self._ruler_pin_h()
        p.setClipRect(QRect(0, 0, w, base))
        p.fillRect(QRect(0, 0, w, base), bg)
        self._pinned_pass = True
        try:
            self._paint_page(p, w, max(base, pin), bp0, bp1, 0)
            self._paint_drag_overlay(p)
        finally:
            self._pinned_pass = False
        # frozen tracks: each painted as it is when not frozen, only held at its sticky
        # y (qian: "just frozen on the top, don't change others")
        pal = self.palette()
        fg = pal.color(pal.ColorRole.Text)
        mid = pal.color(pal.ColorRole.Mid)
        lw = int(self.label_w)
        for i, top, h, vy in self.stuck_frozen_tracks():
            p.setClipRect(QRect(0, vy, w, h))
            p.fillRect(QRect(0, vy, w, h), bg)
            p.save()
            p.translate(0, vy - top)
            self._frozen_pin_i = i
            try:
                # the track in the data area only (it ran over the name column)
                p.setClipRect(QRectF(lw, top, w - lw, h))
                self._paint_extra_tracks(p, bp0, bp1, w)
                # the name column as for every track: its colour, edge and labels
                p.setClipRect(QRectF(0, top, w, h))
                p.fillRect(QRectF(0, top, lw, h), pal.color(pal.ColorRole.Window))
                p.setPen(QPen(mid, 1))
                p.drawLine(QPointF(lw - 1, top), QPointF(lw - 1, top + h))
                if not self.labels_folded:
                    label_font = QFont(p.font())
                    label_font.setPointSize(9)
                    p.setFont(label_font)
                    self._paint_extra_labels(p, fg, fg)   # notes and keys in the text colour
                self._paint_menu_track(p)
            finally:
                self._frozen_pin_i = None
            p.restore()
        stuck = self.stuck_frozen_tracks()
        if stuck:
            # the lines through every track (position, intron edges, mark, region)
            # run on through the frozen rows as well
            p.setClipRect(QRect(lw, base, w - lw, pin - base))
            self._paint_lines_through(p, base, pin)
        p.setClipping(False)
        # a rule under the pinned rows, so scrolled tracks clearly pass beneath it
        p.setPen(QPen(self._track_rule_color(), 1))
        p.drawLine(0, pin - 1, w, pin - 1)

    def info_lines(self) -> tuple[str, str, str]:
        """Three short lines for the foot of the name column: the selected sequence, or
        how many are shown."""
        m = self.model
        if m is None:
            return "", "", ""
        n_sel = len(self.selection)
        if n_sel > 1:
            return f"{n_sel:,} sequences selected", "Right-click to copy,", "extract or hide"
        if 0 <= self._selected < len(m.reads):
            r = m.reads[self._selected]
            mapq = r.data.get("mapq", -1)
            third = "reverse" if r.strand == "-" else "forward"
            if mapq is not None and int(mapq) >= 0:
                third += f"; mapping quality {int(mapq)}"
            return (r.label.replace(" (reversed)", ""),
                    f"{r.start + 1:,}–{r.end:,}; identity {r.identity:.1%}", third)
        shown = len(m.reads) - self.hidden_count()
        first = (f"{shown:,} of {m.n_reads:,} shown" if shown < m.n_reads
                 else f"{m.n_reads:,} sequences")
        hidden = self.user_hidden_count()
        if hidden:
            return first, f"{hidden:,} hidden", "Right-click to show them"
        return first, "Click a sequence", "for its details"

    def _paint_info(self, p: QPainter, h: int) -> None:
        p.setClipping(False)
        pal = self.palette()
        rect = QRectF(0, h - self.INFO_H, self.label_w - 1, self.INFO_H)
        p.fillRect(rect, pal.color(pal.ColorRole.Window))
        p.setPen(QPen(pal.color(pal.ColorRole.Mid), 1))
        p.drawLine(QPointF(0, rect.top()), QPointF(self.label_w - 1, rect.top()))
        first, second, third = self.info_lines()
        f = QFont(self.font())
        f.setPointSize(9)
        small = QFont(f)
        small.setPointSize(8)
        width = self.label_w - 12
        p.setPen(pal.color(pal.ColorRole.Text))
        p.setFont(f)
        p.drawText(QRectF(6, rect.top() + 2, width, 16),
                   Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                   QFontMetrics(f).elidedText(first, Qt.TextElideMode.ElideMiddle, width))
        p.setPen(pal.color(pal.ColorRole.PlaceholderText))
        p.setFont(small)
        for k, text in enumerate((second, third)):
            p.drawText(QRectF(6, rect.top() + 17 + 14 * k, width, 14),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                       QFontMetrics(small).elidedText(text, Qt.TextElideMode.ElideRight, width))

    def _paint_wrapped(self, p: QPainter, w: int, h: int) -> None:
        """Wrap contig: the alignment in blocks one view wide, stacked down the page,
        each with its own ruler, tracks and sequences."""
        m = self.model
        bh, bbp = self._wrap_block_h(), self._wrap_block_bp()
        v = self.verticalScrollBar().value()
        pal = self.palette()
        try:
            for block in range(max(0, v // bh), self._wrap_blocks()):
                top = block * bh - v
                if top > h:
                    break
                bp0 = block * bbp
                bp1 = min(m.length, bp0 + bbp)
                self._wrap_origin = bp0
                p.save()
                p.translate(0, top)
                self._paint_page(p, w, bh - self.WRAP_GAP, bp0, bp1, 0)
                p.restore()
                # gap between blocks
                p.setClipping(False)
                p.fillRect(QRectF(0, top + bh - self.WRAP_GAP, w, self.WRAP_GAP),
                           pal.color(pal.ColorRole.Base))
                p.setPen(QPen(pal.color(pal.ColorRole.Midlight), 1))
                y_sep = top + bh - self.WRAP_GAP / 2
                p.drawLine(QPointF(self.label_w, y_sep), QPointF(w, y_sep))
        finally:
            self._wrap_origin = None

    def _paint_page(self, p: QPainter, w: int, h: int, bp0: int, bp1: int,
                    scroll: int) -> None:
        """Ruler, annotations, consensus / identity / coverage / logo / reference, the
        sequences (scrolled by ``scroll``) and the label column, for bp0..bp1."""
        m = self.model
        pal = self.palette()
        fg = pal.color(pal.ColorRole.Text)
        mid = pal.color(pal.ColorRole.Mid)
        ys = self._track_y()
        letters = self.letters()
        font = QFont(p.font())
        font.setPointSize(8)
        p.setFont(font)
        header = self.header_h()
        # within the part being redrawn (the tracks skip pictures outside it)
        p.setClipRect(QRectF(self.label_w, 0, w - self.label_w, header),
                      Qt.ClipOperation.IntersectClip if p.hasClipping()
                      else Qt.ClipOperation.ReplaceClip)
        self._paint_ruler(p, bp0, bp1, fg, mid)
        self._paint_features(p, ys["features"], bp0, bp1)
        if m.detailed:
            to_cons = self.hl_target == self.TO_CONSENSUS
            cons = self.consensus_seq()
            self._paint_sequence_track(p, ys["consensus"], cons, bp0, bp1, letters,
                                       compare="" if to_cons else m.reference, fg=fg,
                                       consensus_track=True)
            self._paint_identity(p, ys["identity"], bp0, bp1, w)
            self._paint_sequence_track(p, ys["reference"], m.reference, bp0, bp1, letters,
                                       compare=cons if to_cons else "", fg=fg,
                                       consensus_track=False)
        if "coverage" in ys:
            self._paint_coverage(p, ys["coverage"], bp0, bp1, w)
        elif "reference" in ys:
            self._paint_sequence_track(p, ys["reference"], m.reference, bp0, bp1, letters,
                                       compare="", fg=fg, consensus_track=False)
            if "revcomp" in ys:
                self._paint_sequence_track(p, ys["revcomp"], self.complement_seq(), bp0, bp1,
                                           letters, compare="", fg=fg, consensus_track=False)
            if "frames" in ys:
                self._paint_translation(p, ys["frames"], bp0, bp1, fg)
        self._paint_extra_tracks(p, bp0, bp1, w)
        if "logo" in ys:
            self._paint_logo(p, ys["logo"], bp0, bp1, fg)
        p.setClipRect(QRectF(self.label_w, header, w - self.label_w, h - header))
        self._paint_reads(p, ys["reads"], bp0, bp1, letters, fg, h, scroll)
        if self.mark_bp is not None and bp0 <= self.mark_bp <= bp1:
            p.setClipRect(QRectF(self.label_w, RULER_H, w - self.label_w, h - RULER_H))
            x = self.x_of(self.mark_bp)
            col = QRectF(x, RULER_H, max(2.0, self.ppb), h - RULER_H)
            p.fillRect(col, _MARK_FILL)
            p.setPen(QPen(_MARK_EDGE, 1))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawRect(col)
        # label column
        p.setClipRect(QRectF(0, 0, w, h))
        p.fillRect(QRectF(0, 0, self.label_w, h), pal.color(pal.ColorRole.Window))
        p.setPen(QPen(mid, 1))
        p.drawLine(self.label_w - 1, 0, self.label_w - 1, h)
        p.drawLine(0, header - 2, w, header - 2)
        if self.labels_folded:               # a thin strip: the › button only
            p.setClipping(False)
            return
        p.setPen(fg)
        # from the view's font, not whatever the tracks above left on the painter
        # (the sequence letters are monospaced)
        label_font = QFont(font)
        label_font.setPointSize(9)
        p.setFont(label_font)

        def label(y: float, text: str, height: float = TRACK_H) -> None:
            p.drawText(QRectF(6, y, self.label_w - 10, height),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, text)

        if self._wrap_origin is not None:
            label(0, f"{bp0 + 1:,}–{bp1:,}", RULER_H)
        elif m.browser and self.visible_span() is not None:
            # the browser: the width of the region in view (the length is in the strip)
            a, b = self.visible_span()
            # room left for the ‹ that hides the column
            p.drawText(QRectF(6, 0, self.label_w - 26, RULER_H),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                       f"{max(0, min(b, m.length) - a):,} bp in view")
        else:
            label(0, f"{m.length:,} bp", RULER_H)
        label(ys["features"], "Annotations" if m.features else
              ("" if m.browser else "No annotations"),
              self.feature_row_h())
        if m.detailed:
            label(ys["consensus"], "Consensus")
            small = QFont(label_font)
            small.setPointSize(7)
            p.setFont(small)
            p.drawText(QRectF(6, ys["identity"] - 3, self.label_w - 10, IDENTITY_H + 6),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, "Identity")
            p.setFont(label_font)
            fm_ref = QFontMetrics(label_font)
            label(ys["reference"], fm_ref.elidedText(f"Reference: {m.ref_id}",
                                                     Qt.TextElideMode.ElideMiddle, self.label_w - 12))
        if "coverage" in ys:
            top = max(1.0, float(m.coverage[max(0, bp0 // m.bin_size):
                                             max(1, bp1 // m.bin_size + 1)].max(initial=0)))
            label(ys["coverage"], f"Coverage (max {top:.0f})", COVERAGE_H)
        elif "reference" in ys:
            fm_ref = QFontMetrics(label_font)
            # the browser: just the sequence name
            ref_text = m.ref_id if m.browser else f"Sequence: {m.ref_id}"
            room = self.label_w - 12
            if getattr(self, "genome_online", False):
                # a genome read from the web: "Online" in bold, as on its tracks (qian)
                from editbrowser.widgets.genome_tracks_view import ONLINE, online_ink

                bold = QFont(label_font)
                bold.setBold(True)
                bold.setPointSize(8)
                bw = QFontMetrics(bold).horizontalAdvance(ONLINE)
                p.save()
                p.setFont(bold)
                p.setPen(online_ink())       # blue, as on its tracks (qian 2026-12-18)
                p.drawText(QRectF(self.label_w - 8 - bw, ys["reference"], bw, TRACK_H),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight, ONLINE)
                p.restore()
                room -= bw + 8
            label(ys["reference"], fm_ref.elidedText(ref_text,
                                                     Qt.TextElideMode.ElideMiddle, max(10, room)))
            if "revcomp" in ys:
                label(ys["revcomp"], "reverse complement")
            if "frames" in ys:
                small = QFont(label_font)
                small.setPointSize(8)
                p.setFont(small)
                for k, (strand, frame) in enumerate(self.translation_frames()):
                    p.setPen(fg)
                    p.drawText(QRectF(6, ys["frames"] + k * FRAME_H, self.label_w - 10, FRAME_H),
                               Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                               f"translation {strand}{frame + 1}")
                p.setFont(label_font)
                p.setPen(fg)
        self._paint_extra_labels(p, fg, fg)   # notes and keys in the text colour
        p.setFont(label_font)
        if "logo" in ys:
            label(ys["logo"], "Logo", LOGO_H)
        if self.one_per_row:
            p.setClipRect(QRectF(0, header, self.label_w - 1, h - header))
            rh = self.read_h()
            off = ys["reads"] - scroll
            fm = QFontMetrics(label_font)
            for i, r in enumerate(m.reads):
                if r.hidden:
                    continue
                y = off + r.lane * rh
                if y < header - rh or y > h:
                    continue
                if i in self.selection:
                    p.fillRect(QRectF(0, y, self.label_w - 1, rh), _READ_FILL_SEL)
                elif r.strand == "-":
                    p.fillRect(QRectF(0, y, self.label_w - 1, rh), _REVERSE_TINT)
                bh_ = self.read_base_h()
                rev = r.strand == "-"
                p.setPen(_ARROW_REV if rev else _ARROW_FWD)
                p.drawText(QRectF(6, y, 14, bh_), Qt.AlignmentFlag.AlignCenter,
                           "←" if rev else "→")
                p.setPen(fg)
                pl = int(r.data.get("placement", 1) or 1)
                name = r.name if pl == 1 else f"{r.name} #{pl}"
                p.drawText(QRectF(24, y, self.label_w - 28, bh_),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                           fm.elidedText(name, Qt.TextElideMode.ElideMiddle, self.label_w - 30))
                if self.read_features_on() and y + rh < h:
                    # light rule between sequences when their features are shown
                    p.setPen(QPen(QColor(0, 0, 0, 28), 1))
                    p.drawLine(QPointF(0, y + rh - 1), QPointF(w, y + rh - 1))
        else:
            # Packed: several sequences share a line, so only the selected ones are named
            p.setClipRect(QRectF(0, header, self.label_w - 1, h - header))
            rh = self.read_h()
            off = ys["reads"] - scroll
            fm = QFontMetrics(label_font)
            bh_ = self.read_base_h()
            for i in sorted(self.selection)[:200]:
                if not 0 <= i < len(m.reads) or m.reads[i].hidden:
                    continue
                r = m.reads[i]
                y = off + r.lane * rh
                if y < header - rh or y > h:
                    continue
                p.fillRect(QRectF(0, y, self.label_w - 1, rh), _READ_FILL_SEL)
                rev = r.strand == "-"
                p.setPen(_ARROW_REV if rev else _ARROW_FWD)
                p.drawText(QRectF(6, y, 14, bh_), Qt.AlignmentFlag.AlignCenter,
                           "←" if rev else "→")
                p.setPen(fg)
                p.drawText(QRectF(24, y, self.label_w - 28, bh_),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                           fm.elidedText(r.label.replace(" (reversed)", ""),
                                         Qt.TextElideMode.ElideMiddle, self.label_w - 30))
        p.setClipping(False)

    def _paint_ruler(self, p: QPainter, bp0: int, bp1: int, fg: QColor, mid: QColor) -> None:
        step = nice_step(1.0 / self.ppb)
        p.setPen(QPen(mid, 1))
        p.drawLine(QPointF(self.x_of(0), RULER_H - 4), QPointF(self.x_of(self.model.length),
                                                              RULER_H - 4))
        first = (bp0 // step) * step
        p.setPen(fg)
        for bp in range(int(first), int(bp1) + step, step):
            if bp > self.model.length:
                break
            x = self.x_of(bp)
            p.drawLine(QPointF(x, RULER_H - 8), QPointF(x, RULER_H - 4))
            p.drawText(QPointF(x + 2, RULER_H - 10), f"{max(1, bp):,}")

    def _paint_features(self, p: QPainter, y0: int, bp0: int, bp1: int) -> None:
        m = self.model
        summary = m.feature_summary
        row_h = self.feature_row_h()
        outside = self.label_mode == self.LABELS_OUTSIDE
        pal = self.palette()
        text_c = pal.color(pal.ColorRole.Text)
        next_start: dict[int, int] = {}
        if outside:
            # an outside label may run past its bar, up to the next annotation in its row
            by_row: dict[int, list[int]] = {}
            for k, row in enumerate(self._feat_row):
                if row >= 0:
                    by_row.setdefault(row, []).append(k)
            for ks in by_row.values():
                ks.sort(key=lambda k: m.features[k].start)
                for a_, b_ in zip(ks, ks[1:]):
                    next_start[a_] = m.features[b_].start - 1
        for k, (f, row) in enumerate(zip(m.features, self._feat_row)):
            if row < 0 or f.end < bp0 or f.start - 1 > bp1:
                continue
            x0, x1 = self.x_of(f.start - 1), self.x_of(f.end)
            top = y0 + row * row_h
            bar_top = top + (self.OUTSIDE_LABEL_H if outside else 0) + 1
            rect = QRectF(x0, bar_top, max(2.0, x1 - x0), FEATURE_ROW_H - 3)
            status = feature_status_text(summary[k]) if k < len(summary) else ""
            text = f"{f.name} ({status})" if status else f.name
            _feature_bar(p, rect, self.feature_color(f), forward=f.is_forward(),
                         label=text if self.label_mode == self.LABELS_INSIDE else "",
                         point_size=7, left_edge=self.label_w, right_edge=self.viewport().width())
            if outside:
                limit = self.x_of(next_start[k]) - 6 if k in next_start else \
                    self.viewport().width()
                room = QRectF(rect.left(), rect.top(), max(rect.width(), limit - rect.left()),
                              rect.height())
                _outside_label(p, room, text, top, self.OUTSIDE_LABEL_H + 1, text_c,
                               left_edge=self.label_w, right_edge=self.viewport().width())

    def _hatch(self, p: QPainter, rect: QRectF) -> None:
        """No coverage: light diagonal hatching, never a difference colour."""
        from PySide6.QtGui import QBrush

        p.fillRect(rect, QBrush(_NO_COVERAGE, Qt.BrushStyle.BDiagPattern))

    def _uncovered_runs(self, bp0: int, bp1: int) -> list[tuple[int, int]]:
        """[start, end) runs without coverage between bp0 and bp1 (vectorised)."""
        m = self.model
        step = max(1, m.bin_size)
        i0, i1 = bp0 // step, min(len(m.coverage), bp1 // step + 1)
        if i1 <= i0:
            return []
        empty = (np.asarray(m.coverage[i0:i1]) <= 0).astype(np.int8)
        if not empty.any():
            return []
        edges = np.diff(np.concatenate(([0], empty, [0])))
        starts = np.flatnonzero(edges == 1)
        ends = np.flatnonzero(edges == -1)
        return [(max(bp0, (i0 + int(a)) * step), min(bp1, (i0 + int(b)) * step))
                for a, b in zip(starts, ends)]

    def _base_style(self, differs: bool) -> str:
        """How one compared base is drawn under the Highlighting settings:
        'colour' (filled), 'dot', or 'plain' (letter only)."""
        show = self.hl_show
        if show == self.SHOW_ALL:
            return "colour"
        if show == self.SHOW_NONE:
            return "plain"
        if show == self.SHOW_AGREE:
            return "plain" if differs else "colour"
        # disagreements
        if differs:
            return "colour"
        return "dot" if self.hl_dots else "plain"

    def _paint_sequence_track(self, p: QPainter, y: int, seq: str, bp0: int, bp1: int,
                              letters: bool, *, compare: str, fg: QColor,
                              consensus_track: bool) -> None:
        """Consensus or reference. The track that is the comparison target (compare
        == "") is drawn fully coloured; the other one is compared with it."""
        if not seq:
            return
        m = self.model
        rect_h = TRACK_H - 3
        uncovered = self._uncovered_runs(bp0, bp1) if consensus_track else []

        def covered(bp: int) -> bool:
            return not consensus_track or m.coverage_at(bp) > 0

        if not letters:
            p.fillRect(QRectF(self.x_of(0), y + 4, m.length * self.ppb, rect_h - 6),
                       QColor(_ink("#b9b9b9", "#5a5e66")))
            for s0, e0 in uncovered:
                r = QRectF(self.x_of(s0), y + 1, max(1.0, (e0 - s0) * self.ppb), rect_h)
                p.fillRect(r, pal_base(self))
                self._hatch(p, r)
            if compare and self.hl_show in (self.SHOW_DISAGREE, self.SHOW_ALL):
                hi = min(bp1, len(seq), len(compare))
                if hi > bp0:
                    a = np.frombuffer(seq[bp0:hi].encode("ascii", "replace"), dtype=np.uint8)
                    b = np.frombuffer(compare[bp0:hi].encode("ascii", "replace"), dtype=np.uint8)
                    step = max(1, m.bin_size)
                    cov = np.repeat(np.asarray(m.coverage), step)[bp0:hi] if step > 1 else \
                        np.asarray(m.coverage)[bp0:hi]
                    n = min(len(a), len(cov))
                    bad = np.flatnonzero(~_COMPAT[b[:n], a[:n]] & (cov[:n] > 0)) + bp0
                    red = QColor("#d9534f")
                    for bp in bad.tolist():
                        p.fillRect(QRectF(self.x_of(bp), y + 1, max(1.0, self.ppb), rect_h), red)
            return
        font = _mono(int(min(11, max(7, self.ppb * 0.85))))
        p.setFont(font)
        dot_color = QColor("#9a9a96")
        # a genome from the web whose bases here are still coming: a quiet grey bar
        known = getattr(seq, "is_known", None)
        part = known is not None and not known(bp0, min(bp1, len(seq)))
        for bp in range(bp0, min(bp1, len(seq))):
            rect = QRectF(self.x_of(bp), y, self.ppb, rect_h)
            if not covered(bp):
                self._hatch(p, rect)
                continue
            if part and not known(bp, bp + 1):
                p.fillRect(rect.adjusted(0, 4, 0, -2), QColor(_ink("#e2e2e2", "#3c3f45")))
                continue
            c = seq[bp]
            bg_c, fg_c = self._colors.get(c.upper(), _FALLBACK)
            ambiguous = c.upper() not in "ACGT-"
            if ambiguous and not consensus_track:
                # ambiguity code in the reference: pale fill, dashed outline
                p.fillRect(rect, QColor(_ink("#fff4d6", "#4a3d1f")))
                p.setPen(QPen(QColor(_ink("#a35f00", "#e0a040")), 1, Qt.PenStyle.DashLine))
                p.drawRect(rect.adjusted(0.5, 0.5, -0.5, -0.5))
                p.setPen(QColor(_ink("#6b4100", "#f3c77a")))
                p.drawText(rect, Qt.AlignmentFlag.AlignCenter, c)
                continue
            if not compare:
                style = "colour"                         # the comparison target itself
            else:
                differs = bp < len(compare) and not bases_match(compare[bp], c)
                style = self._base_style(differs)
                if style == "dot":
                    style = "plain"                      # tracks keep their letters
            if style == "colour":
                p.fillRect(rect, bg_c)
                p.setPen(fg_c)
            else:
                p.setPen(fg if compare else dot_color)
            p.drawText(rect, Qt.AlignmentFlag.AlignCenter, c)
            if (consensus_track and bp < len(m.diff_count) and m.diff_count[bp]
                    and self.hl_show != self.SHOW_NONE):
                # some sequences differ here: amber underline
                p.fillRect(QRectF(rect.left(), rect.bottom() - 2, rect.width(), 2),
                           _CONS_DIFF_MARK)

    def _paint_read_features(self, p: QPainter, r: ReadView, y0: float, bp0: int,
                             bp1: int) -> None:
        """The reference features as they came out in this sequence: intact and
        changed in the feature colour ("n diff" in the label), partial faded and
        dashed, lost in grey."""
        _paint_read_features_impl(self, p, r, y0, bp0, bp1)

    def _paint_logo(self, p: QPainter, y: int, bp0: int, bp1: int, fg: QColor) -> None:
        """Frequency logo: at each position the bases stacked by their share of the
        shown sequences, most common on top (letters once there is room)."""
        m = self.model
        counts = m.counts()
        if counts.size == 0:
            return
        hi = min(bp1, counts.shape[0])
        if hi <= bp0:
            return
        if self.ppb < LETTER_PPB:
            p.setPen(QColor("#9a9a96"))
            p.drawText(QRectF(self.x_of(bp0) if bp0 > 0 else self.label_w, y, 400, LOGO_H),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                       "  Zoom in to see the logo")
            return
        sub = counts[bp0:hi, :4].astype(float)
        depth = sub.sum(axis=1)
        letters = True
        font = _mono(9)
        p.setFont(font)
        step = 1 if self.ppb >= 1 else max(1, int(1 / self.ppb))
        for k in range(0, hi - bp0, step):
            d = depth[k]
            if d <= 0:
                continue
            x = self.x_of(bp0 + k)
            wpx = max(1.0, self.ppb * step)
            base_y = y + LOGO_H
            for b in np.argsort(sub[k]):            # smallest first, at the bottom
                share = sub[k, b] / d
                if share <= 0:
                    continue
                hgt = share * (LOGO_H - 2)
                base = "ACGT"[b]
                bg_c, fg_c = self._colors.get(base, _FALLBACK)
                rect = QRectF(x, base_y - hgt, wpx, hgt)
                p.fillRect(rect, bg_c)
                if letters and hgt >= 9:
                    p.setPen(fg_c)
                    p.drawText(rect, Qt.AlignmentFlag.AlignCenter, base)
                base_y -= hgt

    def _paint_identity(self, p: QPainter, y: int, bp0: int, bp1: int, w: int) -> None:
        """Green where (almost) all sequences agree with the reference, yellow where a
        quarter or more differ, red where half or more differ; nothing where there is
        no coverage. Single-copy differences stay green so real variants stand out."""
        m = self.model
        if m.diff_count.size == 0:
            return
        x_start = int(max(self.label_w, self.x_of(bp0)))
        x_end = int(min(w, self.x_of(bp1)))
        step = max(1, int(round(self.ppb))) if self.ppb >= 1 else 1
        for x in range(x_start, x_end + 1, step):
            a = max(0, self.bp_at(x))
            b = min(m.length, max(a + 1, self.bp_at(x + step)))
            if a >= m.length:
                break
            cov = max(m.coverage_at(k) for k in range(a, b)) if b - a <= 64 else \
                m.coverage_at((a + b) // 2)
            if cov <= 0:
                continue
            share = float(m.diff_count[a:b].max(initial=0)) / cov
            color = _IDENTITY_OK if share < VARIABLE_SHARE else (
                _IDENTITY_SOME if share < STRONG_SHARE else _IDENTITY_MANY)
            p.fillRect(QRectF(x, y, step, IDENTITY_H), color)

    def _paint_coverage(self, p: QPainter, y: int, bp0: int, bp1: int, w: int) -> None:
        """Coverage (log scale by default, so one or two sequences do not fill the
        track), with optional highlight bands along its foot: red below the low
        threshold, orange above the high one, purple where only one strand covers."""
        import math

        m = self.model
        cov = m.coverage
        if cov.size == 0:
            return
        x_start = int(max(self.label_w, self.x_of(bp0)))
        x_end = int(min(w, self.x_of(bp1)))
        xs, vals, spans = [], [], []
        for x in range(x_start, x_end + 1, 2):
            a = max(0, self.bp_at(x))
            b = max(a + 1, self.bp_at(x + 2))
            ia, ib = a // m.bin_size, max(a // m.bin_size + 1, b // m.bin_size)
            seg = cov[ia:ib]
            xs.append(x)
            vals.append(float(seg.max()) if seg.size else 0.0)
            spans.append((a, b))
        if not vals:
            return
        top = max(1.0, max(vals))
        span = COVERAGE_H - 9
        base = y + COVERAGE_H - 5
        if self.coverage_log:
            scale = math.log1p(max(top, 4.0))
            height = [math.log1p(v) / scale * span for v in vals]
        else:
            height = [v / top * span for v in vals]
        poly = QPolygonF([QPointF(xs[0], base)] + [
            QPointF(x, base - hv) for x, hv in zip(xs, height)] + [QPointF(xs[-1], base)])
        p.setPen(QPen(QColor("#3b6fb6"), 1))
        p.setBrush(QColor("#cfe0f5"))
        p.drawPolygon(poly)
        p.setBrush(Qt.BrushStyle.NoBrush)
        band_y = base + 1
        if self.cov_low is not None or self.cov_high is not None:
            for x, v in zip(xs, vals):
                if self.cov_low is not None and v < self.cov_low:
                    p.fillRect(QRectF(x, band_y, 2, 3), QColor("#d0574a"))
                elif self.cov_high is not None and v > self.cov_high:
                    p.fillRect(QRectF(x, band_y, 2, 3), QColor("#e8913a"))
        if self.highlight_single_strand:
            fwd, rev = m.strands()
            for x, (a, b) in zip(xs, spans):
                b = min(b, len(fwd))
                if b <= a:
                    continue
                f_, r_ = int(fwd[a:b].max(initial=0)), int(rev[a:b].max(initial=0))
                if (f_ > 0) != (r_ > 0):
                    p.fillRect(QRectF(x, band_y + 3, 2, 2), QColor("#7b3fb5"))

    def _paint_reads(self, p: QPainter, top: int, bp0: int, bp1: int, letters: bool,
                     fg: QColor, h: int, scroll: int | None = None) -> None:
        from editbrowser.widgets.common import _draw_directed_feature

        m = self.model
        rh = self.read_h()
        bh = self.read_base_h()
        feats_on = self.read_features_on()
        if scroll is None:
            scroll = self.verticalScrollBar().value()
        off = top - scroll
        header = self.header_h()
        w = self.viewport().width()
        font = _mono(int(min(11, max(7, self.ppb * 0.85))))
        bold = QFont(font)
        bold.setBold(True)
        dot_color = QColor("#9a9a96")
        ref = self.compare_seq()
        show_marks = self.hl_show in (self.SHOW_DISAGREE, self.SHOW_ALL)
        for i, r in enumerate(m.reads):
            if r.hidden:
                continue
            y = off + r.lane * rh
            if y + rh < header or y > h:
                continue
            sel = i in self.selection
            if self.one_per_row and r.strand == "-" and not sel:
                p.fillRect(QRectF(self.label_w, y, w - self.label_w, rh), _REVERSE_TINT)
            if r.end < bp0 or r.start > bp1:
                continue
            if not letters:
                rect = QRectF(self.x_of(r.start), y + 1, max(2.0, (r.end - r.start) * self.ppb),
                              bh - 3)
                _draw_directed_feature(p, rect, _READ_FILL_SEL if sel else self._read_fill(r),
                                       forward=r.strand != "-")
                if sel:
                    p.setPen(QPen(QColor(_ink("#1d1d1f", "#f2f2f2")), 1.5))
                    p.setBrush(Qt.BrushStyle.NoBrush)
                    p.drawRect(rect.adjusted(-1, -1, 1, 1))
                if show_marks:
                    mism_pos, mism_base = self._marks(i, r)
                    lo = bisect.bisect_left(mism_pos, bp0)
                    hi = bisect.bisect_right(mism_pos, bp1)
                    for k in range(lo, hi):
                        p.fillRect(QRectF(self.x_of(mism_pos[k]), y + 1,
                                          max(1.0, self.ppb), bh - 3),
                                   self._colors.get(mism_base[k].upper(), _FALLBACK)[0])
                for s, e in r.del_runs:
                    if e < bp0 or s > bp1:
                        continue
                    x0, x1 = self.x_of(s), self.x_of(e)
                    p.fillRect(QRectF(x0, y + 1, max(1.0, x1 - x0), bh - 3), QColor("#ffffff"))
                    p.setPen(QPen(_DELETE_COLOR, 1))
                    p.drawLine(QPointF(x0, y + bh / 2 - 0.5), QPointF(x1, y + bh / 2 - 0.5))
            else:
                p.setFont(font)
                row = r.data["row"]
                if sel:
                    p.fillRect(QRectF(self.x_of(max(bp0, r.start)), y,
                                      (min(bp1, r.end) - max(bp0, r.start)) * self.ppb, bh - 2),
                               _READ_FILL_SEL)
                for bp in range(max(bp0, r.start), min(bp1, r.end)):
                    c = row[bp - r.start]
                    rect = QRectF(self.x_of(bp), y, self.ppb, bh - 2)
                    if c == "-":
                        # deleted base: dark cell with a dash
                        p.fillRect(rect.adjusted(0, 1, 0, -1), _DELETE_COLOR)
                        p.setPen(QColor("#ffffff"))
                        p.drawText(rect, Qt.AlignmentFlag.AlignCenter, "-")
                        continue
                    differs = bp < len(ref) and not bases_match(ref[bp], c)
                    style = self._base_style(differs)
                    if style == "colour":
                        bg_c, fg_c = self._colors.get(c.upper(), _FALLBACK)
                        p.fillRect(rect, bg_c)
                        p.setPen(fg_c)
                        if differs and self.hl_show == self.SHOW_DISAGREE:
                            p.setFont(bold)
                        p.drawText(rect, Qt.AlignmentFlag.AlignCenter, c)
                        p.setFont(font)
                    elif style == "dot":
                        # agrees: a dot, so the differences stand out
                        p.setPen(dot_color)
                        p.drawText(rect, Qt.AlignmentFlag.AlignCenter, "·")
                    else:
                        p.setPen(fg)
                        p.drawText(rect, Qt.AlignmentFlag.AlignCenter, c)
            if feats_on:
                self._paint_read_features(p, r, y + bh + 1, bp0, bp1)
            p.setPen(QPen(_INSERT_COLOR, 2))
            lo = bisect.bisect_left(r.ins_pos, bp0)
            hi = bisect.bisect_right(r.ins_pos, bp1)
            for k in range(lo, hi):
                x = self.x_of(r.ins_pos[k])
                p.drawLine(QPointF(x, y), QPointF(x, y + bh - 2))


def _feature_bar(p: QPainter, rect: QRectF, color: QColor, *, forward: bool, label: str,
                 point_size: int, left_edge: float, right_edge: float) -> None:
    """Directed bar with its label kept inside the visible part, so a long feature
    that starts off-screen still says what it is."""
    from editbrowser.widgets.common import _draw_directed_feature

    _draw_directed_feature(p, rect, color, forward=forward, label="")
    vis_l, vis_r = max(rect.left(), left_edge), min(rect.right(), right_edge)
    if not label or vis_r - vis_l < 28:
        return
    font = QFont(p.font())
    font.setPointSize(point_size)
    p.setFont(font)
    fm = QFontMetrics(font)
    head = min(rect.height() * 0.9, 10.0)
    text_rect = QRectF(vis_l + 4, rect.top(), vis_r - vis_l - 8 - head, rect.height())
    if text_rect.width() < 12:
        return
    p.setPen(QColor("#ffffff"))
    p.drawText(text_rect, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
               fm.elidedText(label, Qt.TextElideMode.ElideRight, int(text_rect.width())))


def _outside_label(p: QPainter, bar: QRectF, text: str, top: float, height: float,
                   color: QColor, *, left_edge: float, right_edge: float) -> None:
    """Annotation name above its bar, within the bar's visible width (left out when
    it does not fit)."""
    vis_l, vis_r = max(bar.left(), left_edge), min(bar.right(), right_edge)
    if not text or vis_r - vis_l < 24:
        return
    font = QFont(p.font())
    font.setPointSize(7)
    p.setFont(font)
    fm = QFontMetrics(font)
    shown = fm.elidedText(text, Qt.TextElideMode.ElideRight, int(vis_r - vis_l - 2))
    if shown != text and len(shown) < 6:
        return                       # too little room: leave the label out
    p.setPen(color)
    p.drawText(QRectF(vis_l + 1, top, vis_r - vis_l - 2, height),
               Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, shown)


def _paint_read_features_impl(canvas: "ContigCanvas", p: QPainter, r: "ReadView", y0: float,
                              bp0: int, bp1: int) -> None:
    m = canvas.model
    for fi, status, ndiff, _ident, _s, _e in r.data.get("lift", []):
        if not 0 <= fi < len(m.features) or status == mr.STATUS_NOT_COVERED:
            continue
        row = canvas._feat_row[fi] if fi < len(canvas._feat_row) else -1
        if row < 0:
            continue
        f = m.features[fi]
        s0, e0 = max(f.start - 1, r.start), min(f.end, r.end)
        if e0 <= s0 or e0 < bp0 or s0 > bp1:
            continue
        x0, x1 = canvas.x_of(s0), canvas.x_of(e0)
        rect = QRectF(x0, y0 + row * READ_FEAT_H, max(2.0, x1 - x0), READ_FEAT_H - 2)
        color = canvas.feature_color(f)
        if status == mr.STATUS_LOST:
            color = QColor("#c4c4c0")
        elif status == mr.STATUS_PARTIAL:
            color.setAlpha(120)
        label = f.name if status == mr.STATUS_INTACT else f"{f.name}, " + (
            f"{ndiff} diff" if status == mr.STATUS_CHANGED else status)
        if canvas.label_mode == canvas.LABELS_NONE:
            label = ""
        _feature_bar(p, rect, color, forward=f.is_forward(), label=label, point_size=6,
                     left_edge=canvas.label_w, right_edge=canvas.viewport().width())
        if status == mr.STATUS_PARTIAL:
            p.setPen(QPen(canvas.feature_color(f), 1, Qt.PenStyle.DashLine))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawRect(rect)


LEGEND_ITEMS = (
    ("dot", "matches reference"), ("T", "differs"), ("-", "deleted"),
    ("Y", "ambiguity code"), ("hatch", "no coverage"),
    ("fwd", "forward"), ("rev", "reverse"),
    ("partial", "feature partial"), ("lost", "feature lost"),
)
_AMBIGUOUS = set("RYSWKMBDHVNryswkmbdhvn")


def legend_items(model: "ContigModel | None", highlight: str = "",
                 target: str = "reference", show: str = "disagree") -> list[tuple[str, str]]:
    """The legend entries that apply to this result: e.g. no 'feature lost' without
    annotations, no 'reverse' when nothing was reversed. Wording follows the
    Highlighting settings (compared to the reference or the consensus)."""
    if model is None:
        return []
    reads = [r for r in model.reads if not r.hidden] or list(model.reads)
    keep = set()
    if show != ContigCanvas.SHOW_NONE:
        keep.add("T")
    if highlight in ("", ContigCanvas.HIGHLIGHT_DIFF) and show == ContigCanvas.SHOW_DISAGREE:
        keep.add("dot")
    if any(r.del_runs or r.data.get("deleted", 0) for r in reads):
        keep.add("-")
    if any(ch in _AMBIGUOUS for ch in (model.consensus or "")[:2_000_000]) or any(
            not _AMBIGUOUS.isdisjoint(str(r.data.get("row", ""))) for r in reads[:5000]):
        keep.add("Y")
    cov = np.asarray(model.coverage, dtype=float)
    if cov.size and float(cov.min()) <= 0:
        keep.add("hatch")
    if any(r.strand != "-" for r in reads):
        keep.add("fwd")
    if any(r.strand == "-" for r in reads):
        keep.add("rev")
    if model.features:
        statuses = {lf[1] for r in reads for lf in r.data.get("lift", [])}
        if "partial" in statuses:
            keep.add("partial")
        if "lost" in statuses:
            keep.add("lost")
    words = {
        "dot": f"matches {target}",
        "T": (f"agrees with {target}" if show == ContigCanvas.SHOW_AGREE else
              "base colour" if show == ContigCanvas.SHOW_ALL else f"differs from {target}"),
    }
    return [(k, words.get(k, t)) for k, t in LEGEND_ITEMS if k in keep]


_BAR_FWD, _BAR_REV = "#8fb3e6", "#a98bd6"


def _gradient(mode: str):
    """Colour stops of a Colour by scale (identity or mapping quality)."""
    from PySide6.QtGui import QLinearGradient

    g = QLinearGradient(0, 0, 1, 0)
    g.setCoordinateMode(QLinearGradient.CoordinateMode.ObjectBoundingMode)
    if mode == COLOR_IDENTITY:
        g.setColorAt(0, QColor(read_color_hex("+", 0.8, None, COLOR_IDENTITY)))
        g.setColorAt(1, QColor(read_color_hex("+", 1.0, None, COLOR_IDENTITY)))
    else:
        g.setColorAt(0, QColor(read_color_hex("+", 1.0, 0, COLOR_MAPQ)))
        g.setColorAt(1, QColor(read_color_hex("+", 1.0, 60, COLOR_MAPQ)))
    return g


def bar_colour_items(mode: str) -> list[tuple[str, str]]:
    """Legend rows for the bar colour of the current Colour by."""
    if mode == COLOR_IDENTITY:
        rows = [("grad_identity", "identity ≤ 80 % → 100 %")]
    elif mode == COLOR_MAPQ:
        rows = [("grad_mapq", "mapping quality 0 → 60"), ("bar_none", "no mapping quality")]
    else:
        return []          # Strand: the forward / reverse rows already show the colours
    return [("heading", "Bar colour, zoomed out")] + rows


class ContigLegend(QWidget):
    """The key to the view's marks, one entry per row; shown from the "?" button."""

    ROW_H = 22
    PAD = 10

    def __init__(self, items: list[tuple[str, str]], parent: QWidget | None = None, *,
                 strand_bars: bool = True) -> None:
        super().__init__(parent)
        self._items = list(items)
        self._strand_bars = strand_bars     # bars are coloured by strand (Colour by)
        f = QFont(self.font())
        fm = QFontMetrics(f)
        text_w = max((fm.horizontalAdvance(t) for _k, t in self._items), default=80)
        self.setFixedSize(self.PAD * 2 + 14 + 8 + text_w + 4,
                          self.PAD * 2 + self.ROW_H * max(1, len(self._items)))

    def paintEvent(self, event) -> None:  # noqa: N802
        from PySide6.QtGui import QBrush

        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        pal = self.palette()
        f = QFont(self.font())
        p.setFont(f)
        text_c = pal.color(pal.ColorRole.WindowText)
        mono = _mono(9)
        colors = _base_colors()
        sw = 14
        for i, (kind, text) in enumerate(self._items):
            y = self.PAD + i * self.ROW_H
            box = QRectF(self.PAD, y + (self.ROW_H - 12) / 2, sw, 12)
            if kind == "dot":
                p.setPen(QColor("#9a9a96"))
                p.setFont(mono)
                p.drawText(box.adjusted(-3, 0, 3, 0), Qt.AlignmentFlag.AlignCenter, "···")
            elif kind in ("T", "-"):
                bg_c = colors.get("T", _FALLBACK)[0] if kind == "T" else _DELETE_COLOR
                p.fillRect(box, bg_c)
                p.setPen(QColor("#ffffff") if kind == "-" else colors.get("T", _FALLBACK)[1])
                p.setFont(mono)
                p.drawText(box, Qt.AlignmentFlag.AlignCenter, kind)
            elif kind == "Y":
                p.fillRect(box, QColor("#fff4d6"))
                p.setPen(QPen(QColor("#a35f00"), 1, Qt.PenStyle.DashLine))
                p.drawRect(box.adjusted(0.5, 0.5, -0.5, -0.5))
            elif kind == "hatch":
                p.fillRect(box, QBrush(QColor("#9a9a96"), Qt.BrushStyle.BDiagPattern))
                p.setPen(QPen(QColor("#9a9a96"), 1))
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRect(box.adjusted(0.5, 0.5, -0.5, -0.5))
            elif kind in ("fwd", "rev"):
                # arrow (name column) over a bar in the strand colour (zoomed out)
                p.setPen(_ARROW_REV if kind == "rev" else _ARROW_FWD)
                p.drawText(box.adjusted(0, -3, 0, -3), Qt.AlignmentFlag.AlignCenter,
                           "←" if kind == "rev" else "→")
                if self._strand_bars:
                    p.fillRect(QRectF(box.left(), box.bottom() - 1, box.width(), 3),
                               QColor(_BAR_REV if kind == "rev" else _BAR_FWD))
            elif kind == "partial":
                c = QColor("#4caf50")
                c.setAlpha(120)
                p.fillRect(box.adjusted(0, 3, 0, -3), c)
                p.setPen(QPen(QColor("#4caf50"), 1, Qt.PenStyle.DashLine))
                p.drawRect(box.adjusted(0, 3, 0, -3))
            elif kind == "lost":
                p.fillRect(box.adjusted(0, 3, 0, -3), QColor("#c4c4c0"))
            elif kind == "heading":
                bold = QFont(f)
                bold.setBold(True)
                p.setFont(bold)
                p.setPen(text_c)
                p.drawText(QRectF(self.PAD, y, self.width(), self.ROW_H),
                           Qt.AlignmentFlag.AlignBottom | Qt.AlignmentFlag.AlignLeft, text)
                continue
            elif kind in ("bar_fwd", "bar_rev", "bar_none"):
                color = {"bar_fwd": _BAR_FWD, "bar_rev": _BAR_REV, "bar_none": "#cfcfcf"}[kind]
                p.fillRect(box.adjusted(0, 3, 0, -3), QColor(color))
            elif kind in ("grad_identity", "grad_mapq"):
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(_gradient(COLOR_IDENTITY if kind == "grad_identity" else COLOR_MAPQ))
                p.drawRect(box.adjusted(0, 3, 0, -3))
                p.setBrush(Qt.BrushStyle.NoBrush)
            p.setFont(f)
            p.setPen(text_c)
            p.drawText(QRectF(self.PAD + sw + 8, y, self.width(), self.ROW_H),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, text)
        p.end()


class _BandsReady(QObject):
    """Carries "the chromosome bands came" from the fetching thread to the window."""

    ready = Signal()

    def emit_ready(self) -> None:
        try:
            self.ready.emit()
        except RuntimeError:          # the overview is gone
            pass


class ContigOverview(QWidget):
    """Whole reference in one strip: coverage (amber where sequences differ) and a
    box for the part shown below. Click or drag to move the view."""

    HEIGHT = 30

    def __init__(self, canvas: ContigCanvas, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.canvas = canvas
        self.setFixedHeight(self.HEIGHT)
        self.setMouseTracking(True)
        self.setToolTip("Whole reference. Click or drag to move the view.")
        canvas.viewChanged.connect(self._view_moved)
        canvas.regionSelectionChanged.connect(self.update)
        # chromosome bands fetched in the background repaint the bar when they land
        self._bands_ready = _BandsReady(self)
        self._bands_ready.ready.connect(self.update)
        from editbrowser.backends import cytobands

        cytobands.on_fetched(self._bands_ready.emit_ready)


    def _view_moved(self) -> None:
        c = self.canvas
        if c.side_quiet():
            c.side_later(self.update)        # follows a GPU scroll ~15 times a second
            return
        self.update()

    def _x0(self) -> float:
        # where the view's data area starts (its label column ends)
        vp = self.canvas.viewport()
        return float(self.mapFromGlobal(vp.mapToGlobal(QPoint(self.canvas.label_w, 0))).x())

    def _track_w(self) -> float:
        # to the right edge of the view's frame below, so both boxes end on one line
        c = self.canvas
        right = self.mapFromGlobal(c.mapToGlobal(QPoint(c.width(), 0))).x()
        return max(1.0, min(float(self.width()), float(right)) - 1.0 - self._x0())

    def _scale(self) -> float:
        m = self.canvas.model
        return self._track_w() / max(1, m.length if m else 1)

    SLIM_HEIGHT = 26     # genome browser: just the sequence and where the view is

    def sync_height(self) -> None:
        m = self.canvas.model
        slim = (m.browser if m is not None
                else bool(getattr(self.canvas, "empty_text", "")))   # browser, no genome
        self.setFixedHeight(self.SLIM_HEIGHT if slim else self.HEIGHT)

    def _bands(self, m):
        """The chromosome bands of the sequence in view, or None (see cytobands)."""
        from editbrowser.backends import cytobands

        panel = self.parent()          # the panel holding the session (laid out inside)
        while panel is not None and not isinstance(getattr(panel, "_session", None), dict):
            panel = panel.parent()
        sess = getattr(panel, "_session", None)
        ref = sess.get("reference") if isinstance(sess, dict) else None
        if not ref:
            return None
        # kept a moment: for_reference reads files (and parses the name aliases) and
        # this runs on every paint of the strip, i.e. every scroll step (2026-12-15)
        import time as _time

        now = _time.monotonic()
        memo = getattr(self, "_bands_memo", None)
        if memo is not None and memo[0] == (str(ref), m.ref_id) and now - memo[1] < 2.0:
            return memo[2]
        try:
            bands, aliases = cytobands.for_reference(ref)
            got = cytobands.bands_of(bands, aliases, m.ref_id)
        except Exception:  # noqa: BLE001 - a plain bar instead
            got = None
        self._bands_memo = ((str(ref), m.ref_id), now, got)
        return got

    # ideogram look (qian 2026-12-13): stain -> (light page, dark page)
    BAND_INK = {
        "gneg": ("#ffffff", "#3a3f46"), "gpos25": ("#c9cdd2", "#555b63"),
        "gpos33": ("#b8bdc3", "#5f656d"), "gpos50": ("#9aa0a7", "#6f767e"),
        "gpos66": ("#80878f", "#80878f"), "gpos75": ("#6a7179", "#959ca4"),
        "gpos100": ("#4e555e", "#b3b9c0"), "gvar": ("#aeb3b9", "#62686f"),
        "stalk": ("#e3e6e9", "#474c53"),
    }

    def _paint_slim(self, p: QPainter, m) -> None:
        """Genome browser: the whole sequence as a rounded chromosome, with its bands
        and a pinched centromere when the genome has band data, a box for the part
        in view and the ruler selection in a lighter shade."""
        from PySide6.QtGui import QPainterPath

        from editbrowser.backends import cytobands

        pal = self.palette()
        h = self.SLIM_HEIGHT
        f = QFont(p.font())
        f.setPointSize(8)
        p.setFont(f)
        size = m.length
        text = f"{size / 1e6:,.2f} Mb" if size >= 1e6 else f"{size:,} bp"
        bands = self._bands(m)
        c = self.canvas
        vis0, vis1 = (c.visible_span() or (0, m.length)) if c.ppb > 0 else (0, m.length)
        blue = QColor(_ink("#1f6fd6", "#5ea2ff"))
        if not getattr(self.canvas, "labels_folded", False):    # folded: no clipped "ch"
            room = QRectF(6, 0, self.canvas.label_w - 10, h)
            band = cytobands.band_at(bands, (vis0 + vis1) / 2) if bands else ""
            if band:
                # the band in view (blue, as the box) and the sequence's length
                fm = QFontMetrics(f)
                chrom = m.ref_id[3:] if m.ref_id.lower().startswith("chr") else m.ref_id
                lead = f"{chrom}{band}"           # "20p12.2", as ideograms name a band
                lead = fm.elidedText(lead, Qt.TextElideMode.ElideMiddle,
                                     int(room.width() * 0.6))
                p.setPen(blue)
                p.drawText(room, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                           lead)
                p.setPen(pal.color(pal.ColorRole.PlaceholderText))
                p.drawText(room.adjusted(fm.horizontalAdvance(lead) + 6, 0, 0, 0),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, text)
            else:
                p.setPen(pal.color(pal.ColorRole.PlaceholderText))
                p.drawText(room, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                           f"{m.ref_id}: {text}")
        x0, sc = self._x0(), self._scale()
        full = m.length * sc
        bar_h = 14.0 if bands else 10.0
        bar = QRectF(x0 + 0.5, h / 2 - bar_h / 2, max(1.0, full - 1.0), bar_h)
        radius = min(bar_h / 2, bar.width() / 2)
        outline = QColor(_ink("#6b7179", "#8b9199"))
        shape = QPainterPath()
        shape.addRoundedRect(bar, radius, radius)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        if not bands:
            p.setPen(QPen(outline, 1.0))
            p.setBrush(QColor(_ink("#e3e7eb", "#41464e")))
            p.drawPath(shape)
        else:
            self._paint_bands(p, bands, bar, shape, x0, sc, outline)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, False)
        sel = getattr(c, "region_sel", None)
        if sel is not None:
            a, b = x0 + sel[0] * sc, x0 + sel[1] * sc
            p.fillRect(QRectF(a, h / 2 - bar_h / 2 - 2, max(2.0, b - a), bar_h + 4),
                       QColor(31, 95, 191, 60))
        if c.ppb > 0:
            left = x0 + vis0 * sc
            right = max(left + 3.0, x0 + vis1 * sc)
            left, right = max(x0, min(left, x0 + full - 3.0)), min(x0 + full, right)
            # just taller than the bar, blue as in a genome ideogram
            box = QRectF(left, h / 2 - bar_h / 2 - 3, right - left, bar_h + 6)
            fill = QColor(blue)
            fill.setAlpha(45)
            p.setBrush(fill)
            p.setPen(QPen(blue, 1.5))
            # antialiased, so the outline sits evenly on both sides of the box's edges
            # (without it Qt shifts the stroke down and right): centred on the bar
            p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
            p.drawRoundedRect(box, 2, 2)
            p.setRenderHint(QPainter.RenderHint.Antialiasing, False)

    def _paint_bands(self, p: QPainter, bands, bar: QRectF, shape, x0: float, sc: float,
                     outline: QColor) -> None:
        """The bands inside the rounded bar, their names where they fit, and the
        centromere (the "acen" bands) as two red triangles meeting in a point."""
        page = self.palette().color(self.palette().ColorRole.Window)
        red = QColor(_ink("#c8372d", "#e0574c"))
        f = QFont(p.font())
        f.setPointSize(7)
        fm = QFontMetrics(f)
        p.save()
        p.setClipPath(shape)
        acen = []
        for s, e, name, stain in bands:
            a, b = x0 + s * sc, x0 + e * sc
            r = QRectF(a, bar.top(), max(0.6, b - a), bar.height())
            if stain == "acen":
                acen.append((r, name))
                continue
            light, dark = self.BAND_INK.get(stain, self.BAND_INK["gneg"])
            ink = QColor(_ink(light, dark))
            if stain == "stalk":
                p.fillRect(r, page)
                p.fillRect(r.adjusted(0, bar.height() * 0.3, 0, -bar.height() * 0.3), ink)
                continue
            p.fillRect(r, ink)
        p.restore()
        # the outline, then the centromere over it (the bar is pinched there)
        p.setPen(QPen(outline, 1.0))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawPath(shape)
        if acen:
            lo = min(r.left() for r, _n in acen)
            hi = max(r.right() for r, _n in acen)
            p.fillRect(QRectF(lo, bar.top() - 1.5, hi - lo, bar.height() + 3), page)
            for r, name in acen:
                p_arm = name.lower().startswith("p")
                tip_x = r.right() if p_arm else r.left()
                base_x = r.left() if p_arm else r.right()
                tri = QPolygonF([QPointF(base_x, bar.top()), QPointF(tip_x, bar.center().y()),
                                 QPointF(base_x, bar.bottom())])
                p.setBrush(red)
                p.setPen(QPen(red.darker(130), 0.8))
                p.drawPolygon(tri)
        # band names where they fit, dark on light bands and light on dark ones
        p.setFont(f)
        last = -1e9
        for s, e, name, stain in bands:
            if not name or stain == "acen":
                continue
            a, b = x0 + s * sc, x0 + e * sc
            tw = fm.horizontalAdvance(name)
            if b - a < tw + 6 or a < last:
                continue
            light, dark = self.BAND_INK.get(stain, self.BAND_INK["gneg"])
            ink = QColor(_ink(light, dark))
            p.setPen(QColor("#ffffff") if ink.lightness() < 140 else QColor("#1d2025"))
            p.drawText(QRectF(a, bar.top(), b - a, bar.height()),
                       Qt.AlignmentFlag.AlignCenter, name)
            last = b

    def paintEvent(self, event) -> None:  # noqa: N802
        import math

        p = QPainter(self)
        pal = self.palette()
        p.fillRect(self.rect(), pal.color(pal.ColorRole.Window))
        m = self.canvas.model
        if m is None:
            return
        if m.browser:
            self._paint_slim(p, m)
            p.end()
            return
        p.setPen(pal.color(pal.ColorRole.Text))
        f = QFont(p.font())
        f.setPointSize(8)
        p.setFont(f)
        p.drawText(QRectF(6, 0, self.canvas.label_w - 10, self.HEIGHT),
                   Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                   f"Whole reference ({m.length:,} bp)")
        x0, sc = self._x0(), self._scale()
        track = QRectF(x0, 4, m.length * sc, self.HEIGHT - 8)
        # same background as the bars around it; a thin outline marks the track
        p.setPen(QPen(pal.color(pal.ColorRole.Mid), 0.6))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawRect(track)
        cov = np.asarray(m.coverage, dtype=float)
        if cov.size:
            top = math.log1p(max(4.0, float(cov.max())))
            n_px = max(1, int(track.width()))
            edges = np.linspace(0, m.length, n_px + 1).astype(np.int64)
            diff = m.diff_count if m.diff_count.size else None
            ok, amber = QColor("#9dbbe6"), QColor("#e0a020")
            for k in range(n_px):
                a, b = int(edges[k]), max(int(edges[k]) + 1, int(edges[k + 1]))
                ia, ib = a // max(1, m.bin_size), max(a // max(1, m.bin_size) + 1,
                                                       b // max(1, m.bin_size))
                v = float(cov[ia:ib].max(initial=0))
                if v <= 0:
                    continue
                hgt = max(2.0, math.log1p(v) / top * track.height())
                differs = diff is not None and \
                    float(diff[a:b].max(initial=0)) / v >= VARIABLE_SHARE
                p.fillRect(QRectF(x0 + k, track.bottom() - hgt, 1.0, hgt),
                           amber if differs else ok)
        # reference features as thin coloured bands along the foot of the strip
        for k, f in enumerate(m.features):
            if k < len(self.canvas._feat_row) and self.canvas._feat_row[k] < 0:
                continue
            fx0, fx1 = x0 + (f.start - 1) * sc, x0 + f.end * sc
            p.fillRect(QRectF(fx0, track.bottom() - 3, max(1.0, fx1 - fx0), 3),
                       self.canvas.feature_color(f))
        c = self.canvas
        if c.ppb > 0:
            vis0, vis1 = c.visible_span() or (0, m.length)
            # keep the 2 px outline inside the track at both ends
            left = max(x0 + 1.0, x0 + vis0 * sc)
            right = min(x0 + m.length * sc - 1.0, max(left + 4.0, x0 + vis1 * sc))
            box = QRectF(left, 2, right - left, self.HEIGHT - 4)
            p.setPen(QPen(_MARK_EDGE, 1.5))
            p.setBrush(QColor(31, 95, 191, 26))
            p.drawRect(box)
        p.end()

    def _jump(self, x: float) -> None:
        m = self.canvas.model
        if m is None:
            return
        bp = int((x - self._x0()) / self._scale())
        self.canvas.show_base(min(max(0, bp), m.length - 1))

    def contextMenuEvent(self, event) -> None:  # noqa: N802
        """Right-click on the overview bar or its label: Download this genome to this
        computer, for a genome read from the web (qian 2026-12-13)."""
        try:
            from editbrowser.widgets import online_tracks as _ot
            from editbrowser.widgets import web_open as _wo

            panel = self.parent()
            while panel is not None and not isinstance(getattr(panel, "_session", None),
                                                       dict):
                panel = panel.parent()
            if panel is None or not _ot.web_genome_url(panel):
                return
            menu = QMenu(self)
            menu.addAction("Download this genome to this computer…",
                           lambda: _wo.download_genome(panel))
            menu.exec(event.globalPos())
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass

    def mousePressEvent(self, event) -> None:  # noqa: N802
        if event.button() == Qt.MouseButton.LeftButton:     # right-click: the menu
            self._jump(event.position().x())

    def mouseMoveEvent(self, event) -> None:  # noqa: N802
        if event.buttons() & Qt.MouseButton.LeftButton:
            self._jump(event.position().x())


def pal_base(widget: QWidget) -> QColor:
    pal = widget.palette()
    return pal.color(pal.ColorRole.Base)


# --------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------


class _RowsModel(QAbstractTableModel):
    """Read-only table from Python rows, with optional colours and tooltips."""

    def __init__(self, headers: list[str], rows: list[list], *, colors=None, tips=None,
                 header_tips: list[str] | None = None, parent=None) -> None:
        super().__init__(parent)
        self._headers = headers
        self._rows = rows
        self._colors = colors
        self._tips = tips
        self._header_tips = header_tips or []

    def rowCount(self, parent=QModelIndex()) -> int:  # noqa: N802
        return 0 if parent.isValid() else len(self._rows)

    def columnCount(self, parent=QModelIndex()) -> int:  # noqa: N802
        return 0 if parent.isValid() else len(self._headers)

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid():
            return None
        value = self._rows[index.row()][index.column()]
        if role == Qt.ItemDataRole.DisplayRole:
            if isinstance(value, float):
                return f"{value:.1%}" if value <= 1.0 else f"{value:,.1f}"
            return "" if value is None else str(value)
        if role == Qt.ItemDataRole.UserRole:
            return value
        if role == Qt.ItemDataRole.BackgroundRole and self._colors is not None:
            c = self._colors(index.row(), index.column())
            return QColor(c) if c else None
        if role == Qt.ItemDataRole.ForegroundRole and self._colors is not None:
            if self._colors(index.row(), index.column()):
                return QColor("#1d1d1b")
        if role == Qt.ItemDataRole.ToolTipRole and self._tips is not None:
            return self._tips(index.row(), index.column())
        if role == Qt.ItemDataRole.TextAlignmentRole and isinstance(value, (int, float)):
            return int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        return None

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):  # noqa: N802
        if orientation == Qt.Orientation.Horizontal:
            if role == Qt.ItemDataRole.DisplayRole:
                return self._headers[section]
            if role == Qt.ItemDataRole.ToolTipRole and section < len(self._header_tips):
                return self._header_tips[section]
        return None

    def sort(self, column: int, order=Qt.SortOrder.AscendingOrder) -> None:
        self.layoutAboutToBeChanged.emit()
        key = lambda row: (row[column] is None, row[column] if not isinstance(row[column], str)  # noqa: E731
                           else row[column].lower())
        self._rows.sort(key=key, reverse=order == Qt.SortOrder.DescendingOrder)
        self.layoutChanged.emit()


def _even_columns(view: QTableView, first: int | None = None) -> None:
    """Spread the columns evenly over the width (optionally a fixed first column),
    so tables line up with the view above instead of ending in a ragged gap."""
    header = view.horizontalHeader()
    header.setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
    if first is not None:
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Interactive)
        view.setColumnWidth(0, first)


def _table(parent: QWidget) -> QTableView:
    view = QTableView(parent)
    view.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
    view.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
    view.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    view.verticalHeader().setVisible(False)
    view.verticalHeader().setDefaultSectionSize(20)
    view.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
    # last column takes the rest of the width: no ragged gap on the right
    view.horizontalHeader().setStretchLastSection(True)
    view.setSortingEnabled(True)
    view.setAlternatingRowColors(True)
    return view


# --------------------------------------------------------------------------
# Panel
# --------------------------------------------------------------------------


_SETTINGS = "contig_view"


class _NavFolder(QObject):
    """Folds the genome browser's top bar to the room it has: hides the zoom group's
    items from the right, then shortens the genome chip."""

    GENOME_MIN_W = 80
    CHROM_MIN_W = 64

    def __init__(self, panel, bar: QWidget) -> None:
        super().__init__(bar)
        self.panel = panel
        self.bar = bar
        self._busy = False
        bar.installEventFilter(self)

    def eventFilter(self, obj, event):  # noqa: N802
        from PySide6.QtCore import QEvent

        if obj is self.bar and event.type() in (QEvent.Type.Resize, QEvent.Type.Show):
            self.fold()
        return False

    def _items(self) -> list:
        p = self.panel
        return [getattr(p, n, None) for n in ("_web_btn", "_split_btn", "_dot_btn",
                                               "_image_btn",
                                               "_copy_pos_btn",
                                               "_mark_btn", "_nav_fit_btn", "_select_btn",
                                               "_zoom_slider", "_zoom_in_btn",
                                               "_zoom_out_btn")]

    def _need(self) -> int:
        # nested rows cache their size: refresh them before the bar's
        for w in (getattr(self.panel, "_nav_zoom", None), getattr(self.panel, "_crumbs", None)):
            if w is not None and w.layout() is not None:
                w.layout().invalidate()
                w.updateGeometry()
        lay = self.bar.layout()
        lay.invalidate()
        return lay.minimumSize().width()

    def fold(self) -> None:
        p = self.panel
        crumbs = getattr(p, "_crumbs", None)
        if self._busy or crumbs is None or not getattr(p, "_nav_mode", False):
            return
        self._busy = True
        try:
            items = [w for w in self._items() if w is not None]
            for w in items:
                w.setVisible(True)
            crumbs.set_genome_width(crumbs.GENOME_W)
            crumbs.set_chrom_width(crumbs.CHROM_W)
            for w in (crumbs.back, crumbs.forward):
                w.setVisible(True)
            room = self.bar.width()
            for w in items:                       # right to left
                if self._need() <= room:
                    break
                w.setVisible(False)
            over = self._need() - room
            if over > 0 and crumbs.genome.isVisible():
                crumbs.set_genome_width(max(self.GENOME_MIN_W, crumbs.GENOME_W - over))
                over = self._need() - room
            if over > 0:
                crumbs.set_chrom_width(max(self.CHROM_MIN_W, crumbs.CHROM_W - over))
                over = self._need() - room
            for w in (crumbs.forward, crumbs.back):   # then ‹ ›
                if over <= 0:
                    break
                w.setVisible(False)
                over = self._need() - room
        finally:
            self._busy = False


def _settings():
    from PySide6.QtCore import QSettings

    return QSettings()


def _read_bool(key: str, default: bool) -> bool:
    try:
        v = _settings().value(f"{_SETTINGS}/{key}", default)
    except Exception:  # noqa: BLE001 - settings are a convenience only
        return default
    if isinstance(v, str):
        return v.lower() in ("1", "true", "yes")
    return bool(v)


def _write(key: str, value) -> None:
    try:
        _settings().setValue(f"{_SETTINGS}/{key}", value)
    except Exception:  # noqa: BLE001
        pass


def _read_list(key: str) -> list[str]:
    try:
        v = _settings().value(f"{_SETTINGS}/{key}", [])
    except Exception:  # noqa: BLE001
        return []
    if v is None:
        return []
    if isinstance(v, str):
        return [v] if v else []
    return [str(x) for x in v]


def _read_text(key: str, default: str) -> str:
    try:
        v = _settings().value(f"{_SETTINGS}/{key}", default)
    except Exception:  # noqa: BLE001
        return default
    return str(v) if v not in (None, "") else default


def _read_json(key: str, default):
    import json

    raw = _read_text(key, "")
    if not raw:
        return default
    try:
        value = json.loads(raw)
    except ValueError:
        return default
    return value if isinstance(value, type(default)) else default


def _write_json(key: str, value) -> None:
    import json

    _write(key, json.dumps(value))


def _swatch_icon(color: str):
    """Rounded colour swatch for a tool button."""
    from PySide6.QtGui import QIcon, QPixmap

    icon = QIcon()
    for scale in (1, 2):
        pix = QPixmap(16 * scale, 12 * scale)
        pix.setDevicePixelRatio(scale)
        pix.fill(Qt.GlobalColor.transparent)
        pt = QPainter(pix)
        pt.setRenderHint(QPainter.RenderHint.Antialiasing)
        pt.setPen(QPen(QColor(0, 0, 0, 60), 1))
        pt.setBrush(QColor(color))
        pt.drawRoundedRect(QRectF(1.5, 1.5, 13, 9), 2, 2)
        pt.end()
        icon.addPixmap(pix)
    return icon


def _swatch(color: str):
    from PySide6.QtGui import QIcon, QPixmap

    pix = QPixmap(10, 10)
    pix.fill(QColor(color))
    return QIcon(pix)


def _sidebar_icon(widget: QWidget):
    """A window outline with its right column filled: the usual 'right panel' toggle."""
    from PySide6.QtGui import QIcon, QPixmap

    icon = QIcon()
    color = widget.palette().color(widget.palette().ColorRole.WindowText)
    for scale in (1, 2):
        pix = QPixmap(18 * scale, 14 * scale)
        pix.setDevicePixelRatio(scale)
        pix.fill(Qt.GlobalColor.transparent)
        p = QPainter(pix)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        frame = QRectF(1.5, 1.5, 15, 11)
        p.setPen(QPen(color, 1.2))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawRoundedRect(frame, 2, 2)
        fill = QColor(color)
        fill.setAlphaF(0.55)
        p.fillRect(QRectF(11, 2.2, 5, 9.6), fill)
        p.drawLine(QPointF(11, 1.5), QPointF(11, 12.5))
        p.end()
        icon.addPixmap(pix)
    return icon



class ContigViewPanel(QWidget):
    """A Map to Reference result (``.rvmap``), laid out like Geneious: document tabs along
    the top (Contig view and its tables), a thin navigation bar, the view, and the display
    options in collapsible sections on the right."""

    openRequested = Signal(object)     # Path of a result file to open (report, consensus…)
    fileWritten = Signal(object)       # Path of a file written from the view

    SIDE_W = 270

    def __init__(self, path: Path | None = None, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        from PySide6.QtWidgets import QCheckBox, QLineEdit
        # one background colour for the title, the tab bar, the toolbar and the strips
        self.setAutoFillBackground(True)
        self.setBackgroundRole(self.palette().ColorRole.Window)

        from editbrowser.widgets.combo_boxes import NoWheelComboBox
        from editbrowser.widgets.spin_boxes import NoWheelDoubleSpinBox, NoWheelSpinBox

        self._path: Path | None = None
        self._data: dict = {}
        self._contig_models: dict[str, ContigModel] = {}
        self._report_loaded: Path | None = None
        self._session: dict | None = None    # set for a genome browser session (.rvgb)
        self._fai: dict = {}
        self.canvas = ContigCanvas(self)
        self.overview = ContigOverview(self.canvas, self)
        # name column width: dragged by the user, remembered between sessions
        try:
            saved_w = int(_settings().value(f"{_SETTINGS}/label_width", LABEL_W))
        except (TypeError, ValueError):
            saved_w = LABEL_W
        self.canvas.label_w = max(LABEL_W_MIN, min(600, saved_w))
        self.canvas.labelWidthChanged.connect(lambda w: _write("label_width", int(w)))
        self.canvas.labelsFoldedChanged.connect(lambda on: _write("labels_folded", bool(on)))
        if _read_bool("labels_folded", False):
            self.canvas.fold_labels(True)
        self._title = QLabel(self)
        self._title.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)

        # ------------------------------------------------ navigation bar (thin)
        self._contig = NoWheelComboBox(self)
        self._contig.setMinimumWidth(180)
        self._contig.currentIndexChanged.connect(self._on_contig_changed)

        def tool(text: str, tip: str, slot) -> QToolButton:
            b = QToolButton(self)
            b.setText(text)
            b.setToolTip(tip)
            b.setAutoRaise(True)
            b.clicked.connect(slot)
            return b

        alt = "Option" if sys.platform == "darwin" else "Alt"
        zoom_tip = ("Zoom around the marked columns, or the middle of the view if none "
                    f"are marked.\nMouse wheel, trackpad pinch and Shift + scroll zoom "
                    f"around the pointer; {alt} + wheel moves along")
        zoom_out = tool("−", f"Zoom out\n{zoom_tip}",
                        lambda: self.canvas.zoom(0.66, self.canvas.view_middle_x()))
        zoom_in = tool("+", f"Zoom in\n{zoom_tip}",
                       lambda: self.canvas.zoom(1.5, self.canvas.view_middle_x()))
        fit = tool("Fit", "Show the whole reference (or double-click empty space in the view)",
                   self.canvas.fit)
        bases = tool("Zoom to bases", "Zoom in until every base is written as a letter, "
                     "centred on the middle of the view",
                     lambda: self.canvas.show_base(self.canvas.bp_at(
                         self.canvas.label_w + self.canvas._data_w() / 2), zoom_to_letters=True))
        self._prev_diff = tool("◀", "Previous difference", lambda: self._step_difference(-1))
        self._next_diff = tool("▶", "Next difference", lambda: self._step_difference(1))
        self._diff_label = QLabel(self)
        self._diff_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self._diff_label.setMinimumWidth(140)
        self._goto = QLineEdit(self)
        self._goto.setPlaceholderText("Go to, e.g. 90-130 or a feature name")
        self._goto.setMinimumWidth(120)
        self._goto.setClearButtonEnabled(True)
        self._goto.setToolTip("Go to a position or a range on the reference "
                              "(e.g. 103, 90-130, or CroSat2:90-130). Enter to go.")
        self._goto.returnPressed.connect(self._go_to)
        self._goto.editingFinished.connect(self._sync_locus)
        # Files ▾: the arrow is part of the label (Qt's own menu arrow sits low on macOS),
        # and the menu opens under the button.
        self._files_btn = QToolButton(self)
        self._files_btn.setText("Files ▾")
        self._files_btn.setAutoRaise(True)
        self._files_btn.setToolTip("Files written by this run: consensus, placed and "
                                   "unused sequences, aligner output, reference")
        self._files_menu = QMenu(self._files_btn)
        self._files_btn.clicked.connect(
            lambda: self._files_menu.exec(
                self._files_btn.mapToGlobal(self._files_btn.rect().bottomLeft())))
        # Tracks ▾: genome-browser tracks (annotation / alignment files) on the reference
        self._tracks_btn = QToolButton(self)
        self._tracks_btn.setText("Tracks ▾")
        self._tracks_btn.setAutoRaise(True)
        self._tracks_btn.setToolTip("Add annotation (GFF, GTF, BED, VCF) or alignment tracks "
                                    "(minimap2 PAF, SAM, BAM, BLAST tabular) to the reference")
        self._tracks_menu = QMenu(self._tracks_btn)
        self._tracks_btn.clicked.connect(self._show_tracks_menu)
        self._track_loader = None
        self.setAcceptDrops(True)          # track files dropped from the file panel
        self.canvas.trackContextMenu.connect(self._track_menu)
        self.canvas.tracksReordered.connect(self._remember_tracks)
        self.canvas.tracksRemoveRequested.connect(self._remove_tracks_undoable)
        self.canvas.trackItemClicked.connect(self._show_track_item)
        self.canvas.viewChanged.connect(self._sync_track_inspector)
        self.canvas.viewChanged.connect(self._sync_locus)
        # panel toggle: sidebar icon, highlighted while the options panel is open
        self._side_btn = QToolButton(self)
        self._side_btn.setCheckable(True)
        self._side_btn.setAutoRaise(True)
        self._side_btn.setIcon(_sidebar_icon(self))
        self._side_btn.setToolTip("Show or hide the options panel")
        self._side_btn.toggled.connect(self._set_side_visible)

        bar = QWidget(self)
        bar.setObjectName("contigNavBar")
        bar.setAutoFillBackground(True)
        bar.setBackgroundRole(bar.palette().ColorRole.Window)
        bl = QHBoxLayout(bar)
        bl.setContentsMargins(6, 3, 6, 3)
        bl.setSpacing(4)
        from editbrowser.widgets.genome_navigator import BreadcrumbBar

        # genome browser: ‹ › chromosome › range › gene (instead of the picker)
        self._crumbs = BreadcrumbBar(bar)
        self._crumbs.hide()
        bl.addWidget(self._crumbs)
        # genome browser: the Preview's − + and zoom slider, and Select (zoom to the
        # region dragged on the ruler)
        self._nav_zoom = self._make_nav_zoom(bar)
        self._nav_zoom.hide()
        bl.addWidget(self._nav_zoom)
        # a narrow side (small screen, split window): the bar's items go from the right
        # (Export image, Copy position, Mark, Fit, Select, slider, + −), then the
        # genome chip gets shorter; the bar
        # itself never sets the window's minimum width (that cut the right side off)
        from PySide6.QtWidgets import QSizePolicy as _SP

        bar.setSizePolicy(_SP.Policy.Ignored, bar.sizePolicy().verticalPolicy())
        self._nav_bar = bar
        self._nav_fold = _NavFolder(self, bar)
        # toolbar items the genome browser does without (its window menu bar has
        # Tracks and the files; the ruler double-click zooms to bases)
        self._old_zoom = (zoom_out, zoom_in, fit, bases)
        bl.addWidget(self._contig)
        self._span_label = QLabel(self)
        self._span_label.setToolTip("Width of the region in view")
        self._span_label.setMinimumWidth(56)
        self._span_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self._span_label.setEnabled(False)
        self._span_label.hide()
        bl.addWidget(self._span_label)
        for wdg in (zoom_out, zoom_in, fit, bases):
            bl.addWidget(wdg)
        bl.addStretch(1)
        for wdg in (self._prev_diff, self._diff_label, self._next_diff):
            bl.addWidget(wdg)
        bl.addStretch(1)
        # Go to · Files · panel toggle: over the options panel, Go to starting where
        # its section titles start (see _sync_nav_right)
        self._nav_right = QWidget(bar)
        nr = QHBoxLayout(self._nav_right)
        nr.setContentsMargins(0, 0, 0, 0)
        nr.setSpacing(4)
        nr.addWidget(self._goto, 1)
        nr.addSpacing(2)
        nr.addWidget(self._tracks_btn)
        nr.addWidget(self._files_btn)
        nr.addWidget(self._side_btn)
        # legend: the app's shared round "?"; click shows the key as a popup
        from editbrowser.widgets.help_button import make_help_popup_button

        self._legend_btn = make_help_popup_button(
            self, "Legend", "What the colours and marks mean", self._show_legend)
        nr.addSpacing(2)
        nr.addWidget(self._legend_btn)
        bl.addWidget(self._nav_right)
        self._nav_bar = bar

        # ------------------------------------------------ side panel controls
        self._layout_mode = NoWheelComboBox(self)
        self._layout_mode.addItem("One per row", True)
        self._layout_mode.addItem("Packed", False)
        self._layout_mode.currentIndexChanged.connect(self._on_layout_mode)
        self._sort = NoWheelComboBox(self)
        for text, k in (("Start", SORT_START), ("Strand", SORT_STRAND),
                        ("Identity", SORT_IDENTITY), ("Name", SORT_NAME)):
            self._sort.addItem(text, k)
        self._sort.setToolTip("Order of the sequences when shown one per row")
        self._sort.currentIndexChanged.connect(
            lambda _i: self.canvas.set_sort(str(self._sort.currentData())))
        self._color_by = NoWheelComboBox(self)
        for text, k in (("Strand", COLOR_STRAND), ("Identity", COLOR_IDENTITY),
                        ("Mapping quality", COLOR_MAPQ)):
            self._color_by.addItem(text, k)
        self._color_by.setToolTip("Colour of the sequence bars when zoomed out (the scale is in "
                                  "the ? legend): forward blue / "
                                  "reverse purple, identity red (80 %) to green (100 %), or "
                                  "mapping quality amber (0) to blue (60)")
        self._color_by.currentIndexChanged.connect(
            lambda _i: self.canvas.set_color_by(str(self._color_by.currentData())))

        self._threshold = NoWheelComboBox(self)
        for value, label in CONSENSUS_THRESHOLDS:
            self._threshold.addItem(label, value)
        self._threshold.setToolTip("Share of the sequences a base needs to be called; "
                                   "below it the consensus writes an ambiguity code")
        self._threshold.currentIndexChanged.connect(
            lambda _i: self._set_threshold(self._threshold.currentData()))
        self._threshold_value: float | None = None
        self._no_cov_value = "N"

        self._min_identity = NoWheelDoubleSpinBox(self)
        self._min_identity.setRange(0.0, 100.0)
        self._min_identity.setDecimals(0)
        self._min_identity.setSingleStep(5.0)
        self._min_identity.setSuffix(" %")
        self._min_identity.setToolTip("Hide sequences placed with a lower identity")
        self._min_mapq = NoWheelSpinBox(self)
        self._min_mapq.setRange(0, 60)
        self._min_mapq.setPrefix("≥ ")
        self._min_mapq.setToolTip("Hide placements with a lower mapping quality (MAPQ, "
                                  "0–60: how sure the mapper is that this is the only "
                                  "good place). Placements without one are kept.")
        self._hide_secondary = QCheckBox("Hide secondary placements", self)
        self._hide_secondary.setToolTip("Show only each sequence's primary placement")
        self._hidden_label = QLabel(self)
        self._hidden_label.setEnabled(False)
        for w_ in (self._min_identity, self._min_mapq):
            w_.valueChanged.connect(lambda _v: self._apply_filters())
        self._hide_secondary.toggled.connect(lambda _on: self._apply_filters())

        self._show_ann = QCheckBox("Show annotations", self)
        self._show_ann.setChecked(_read_bool("annotations_on", True))
        self._show_ann.toggled.connect(self._on_show_annotations)
        self._type_boxes: dict[str, QCheckBox] = {}
        self._types_host = QWidget(self)
        self._types_lay = QVBoxLayout(self._types_host)
        self._types_lay.setContentsMargins(18, 0, 0, 0)
        self._types_lay.setSpacing(2)
        self._per_seq = QCheckBox("In each sequence", self)
        self._per_seq.setToolTip("Draw the reference features under every sequence: intact, "
                                 "changed (\"n diff\"), partial (faded) or lost (grey)")
        self._per_seq.setChecked(_read_bool("read_features", False))
        self._per_seq.toggled.connect(self._on_read_features)
        self._no_ann = QLabel("The reference has no annotations", self)
        self._no_ann.setEnabled(False)
        self._hidden_types: set[str] = set(_read_list("hidden_types"))

        self._g_log = QCheckBox("Coverage on a log scale", self)
        self._g_log.setChecked(True)
        self._g_logo = QCheckBox("Sequence logo", self)
        self._g_logo.setToolTip("Drawn when the bases are written out")

        def threshold_row(text: str, value: int, tip: str):
            host = QWidget(self)
            row = QHBoxLayout(host)
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(6)
            box = QCheckBox(text, host)
            box.setToolTip(tip)
            spin = NoWheelSpinBox(host)
            spin.setRange(0, 1_000_000)
            spin.setValue(value)
            spin.setEnabled(False)
            spin.setFixedWidth(84)
            box.toggled.connect(spin.setEnabled)
            row.addWidget(box, 1)
            row.addWidget(spin)
            return box, spin, host

        self._g_low_box, self._g_low, low_row = threshold_row(
            "Coverage below", 5, "Mark positions covered by fewer sequences (red)")
        self._g_high_box, self._g_high, high_row = threshold_row(
            "Coverage above", 100, "Mark positions covered by more sequences (orange)")
        for box in (self._g_log, self._g_logo, self._g_low_box, self._g_high_box):
            box.toggled.connect(lambda _on: self._apply_graphs())
        for spin in (self._g_low, self._g_high):
            spin.valueChanged.connect(lambda _v: self._apply_graphs())

        # Highlighting (Geneious): what to colour, compared to what
        self._hl_show = NoWheelComboBox(self)
        for text, key in (("Disagreements", ContigCanvas.SHOW_DISAGREE),
                          ("Agreements", ContigCanvas.SHOW_AGREE),
                          ("All bases", ContigCanvas.SHOW_ALL),
                          ("Nothing", ContigCanvas.SHOW_NONE)):
            self._hl_show.addItem(text, key)
        self._hl_show.setToolTip("Bases to colour: those that differ, those that agree, "
                                 "every base, or none (plain letters)")
        self._hl_target = NoWheelComboBox(self)
        self._hl_target.addItem("Reference", ContigCanvas.TO_REFERENCE)
        self._hl_target.addItem("Consensus", ContigCanvas.TO_CONSENSUS)
        self._hl_target.setToolTip("Compare each sequence with the reference, or with the "
                                   "consensus of all sequences (shows which copies deviate "
                                   "from the family). ◀ ▶ in the toolbar steps through "
                                   "these differences.")
        self._hl_dots = QCheckBox("Dots where same", self)
        self._hl_dots.setChecked(True)
        self._hl_dots.setToolTip("Write a dot instead of the letter where a base agrees")
        self._hl_show.setCurrentIndex(max(0, self._hl_show.findData(
            _read_text("highlight_show", ContigCanvas.SHOW_DISAGREE))))
        self._hl_target.setCurrentIndex(max(0, self._hl_target.findData(
            _read_text("highlight_target", ContigCanvas.TO_REFERENCE))))
        self._hl_dots.setChecked(_read_bool("highlight_dots", True))
        for combo in (self._hl_show, self._hl_target):
            combo.currentIndexChanged.connect(lambda _i: self._on_highlight())
        self._hl_dots.toggled.connect(lambda _on: self._on_highlight())

        # Wrap contig (Display)
        self._wrap = QCheckBox("Wrap contig", self)
        self._wrap.setToolTip("When the bases are written out, continue the alignment on "
                              "the next block instead of scrolling sideways")
        self._wrap.setChecked(_read_bool("wrap", False))
        self._wrap.toggled.connect(self._on_wrap)

        # Annotation labels
        self._labels = NoWheelComboBox(self)
        for text, key in (("Inside", ContigCanvas.LABELS_INSIDE),
                          ("Outside", ContigCanvas.LABELS_OUTSIDE),
                          ("None", ContigCanvas.LABELS_NONE)):
            self._labels.addItem(text, key)
        self._labels.setToolTip("Names inside the bars, above them, or not at all. "
                                "Names that do not fit are left out.")
        self._labels.setCurrentIndex(max(0, self._labels.findData(
            _read_text("labels", ContigCanvas.LABELS_INSIDE))))
        self._labels.currentIndexChanged.connect(self._on_labels)
        self._type_colors: dict[str, str] = _read_json("type_colors", {})

        self._side = self._build_side(low_row, high_row)

        # ------------------------------------------------ view page
        view_area = QWidget(self)
        va = QVBoxLayout(view_area)
        va.setContentsMargins(0, 0, 0, 0)
        va.setSpacing(0)
        va.addWidget(self.overview)
        from editbrowser.widgets.gene_editor import GeneEditor

        # the gene editor: a section of the navigator rail, below Find
        self.genes = GeneEditor(self)
        va.addWidget(self.canvas, 1)
        self._view_split = QSplitter(Qt.Orientation.Horizontal, self)
        self._view_split.addWidget(view_area)
        self._view_split.addWidget(self._side)
        from editbrowser.widgets.genome_navigator import NavigatorRail

        # genome browser: chromosomes, bookmarks and recent places instead of options
        self._rail = NavigatorRail(self)
        self._rail.hide()
        # Display (how annotation tracks are drawn), then the gene editor, below Find
        from editbrowser.widgets.layout_panel import LayoutPanel

        self.canvas.set_ann_style(_read_json("ann_style", {}) or {})
        layout_sec = self._rail.add_section("Display")
        self.layout_panel = LayoutPanel(self.canvas.ann_style(), layout_sec.body)
        layout_sec.content.addWidget(self.layout_panel)
        layout_sec.holder.show()
        layout_sec.set_open(_read_bool("rail_layout", True))
        layout_sec.toggled.connect(lambda on: _write("rail_layout", bool(on)))
        self.layout_panel.styleChanged.connect(self._set_ann_style)
        from editbrowser.widgets.layout_panel import SCROLL_READS_DEFAULT
        from editbrowser.widgets.genome_tracks_view import DEFAULT_COVERAGE_SCALE

        try:
            pct = int(_read_text("scroll_reads_pct", str(SCROLL_READS_DEFAULT)))
        except ValueError:
            pct = SCROLL_READS_DEFAULT
        self.canvas.scroll_reads_pct = max(0, min(100, pct))
        self.layout_panel.set_scroll_reads(self.canvas.scroll_reads_pct)
        self.layout_panel.scrollReadsChanged.connect(self._set_scroll_reads)
        from editbrowser.widgets.layout_panel import MAX_READS_K_DEFAULT, READ_WINDOW_KB_DEFAULT

        try:
            win_kb = int(_read_text("read_window_kb", str(READ_WINDOW_KB_DEFAULT)))
            reads_k = int(_read_text("max_reads_k", str(MAX_READS_K_DEFAULT)))
        except ValueError:
            win_kb, reads_k = READ_WINDOW_KB_DEFAULT, MAX_READS_K_DEFAULT
        gt.set_read_limits(win_kb * 1000, reads_k * 1000)
        self.layout_panel.set_read_limits(gt.BAM_READ_WINDOW // 1000,
                                          gt.VIEW_READ_BUDGET // 1000)
        self.layout_panel.readLimitsChanged.connect(self._set_read_limits)
        self._apply_marks(_read_json("read_marks", {}) or {}, save=False)
        self.layout_panel.set_marks(self.canvas.read_marks)
        self.layout_panel.marksChanged.connect(self._apply_marks)
        cov_scale = str(_read_text("coverage_scale", DEFAULT_COVERAGE_SCALE) or DEFAULT_COVERAGE_SCALE)
        if cov_scale not in ("log", "linear"):
            cov_scale = DEFAULT_COVERAGE_SCALE
        self.canvas.coverage_scale_default = cov_scale
        self.layout_panel.set_coverage_scale(cov_scale)
        self.layout_panel.coverageScaleChanged.connect(self._set_coverage_scale)
        self.layout_panel.colorSchemeChanged.connect(self._set_color_scheme)
        self.genes.attach(self._rail.add_section("Genes"))
        from editbrowser.widgets.sessions_panel import SessionsPanel

        sessions_sec = self._rail.add_section("Sessions")
        self._sessions_sec = sessions_sec
        self.sessions_panel = SessionsPanel(sessions_sec.body)
        sessions_sec.content.addWidget(self.sessions_panel)
        sessions_sec.holder.show()            # its own tab, under Team (qian 2026-12-14)
        self.sessions_panel.loadRequested.connect(self._sessions_load)
        self.sessions_panel.storeRequested.connect(self._sessions_store)
        self.sessions_panel.openInRequested.connect(self._sessions_open_in)
        self.sessions_panel.newRequested.connect(self._sessions_new)
        self.sessions_panel.renamed.connect(self._sessions_renamed)
        team_sec = self._rail.add_section("Team")
        self.genes.attach_team(team_sec)
        # Curate in front: the gene editor and team panels catch up
        self._rail.pageChanged.connect(
            lambda key: self.genes.refresh() if key == "curate" else None)
        self._rail.foldedChanged.connect(self._rail_folded)
        self._rail.restore_page()
        team_sec.toggled.connect(lambda on: self.genes.refresh() if on else None)
        self._view_split.addWidget(self._rail)
        self._view_split.setStretchFactor(0, 1)
        self._view_split.setStretchFactor(1, 0)
        self._view_split.setStretchFactor(2, 0)
        self._view_split.setCollapsible(0, False)
        self._view_split.setChildrenCollapsible(False)
        self._view_split.splitterMoved.connect(self._queue_nav_sync)
        self._view_page = QWidget(self)
        self._view_page.setAutoFillBackground(True)
        self._view_page.setBackgroundRole(self._view_page.palette().ColorRole.Window)
        vp = QVBoxLayout(self._view_page)
        vp.setContentsMargins(0, 0, 0, 0)
        vp.setSpacing(0)
        vp.addWidget(bar)
        # genome browser: a thin line under the top bar, across the whole window
        from PySide6.QtWidgets import QFrame

        self._nav_rule = QFrame(self._view_page)
        self._nav_rule.setObjectName("navRule")
        self._nav_rule.setFixedHeight(1)
        self._nav_rule.setStyleSheet("QFrame#navRule { background: palette(midlight); border: none; }")
        self._nav_rule.hide()
        vp.addWidget(self._nav_rule)
        vp.addWidget(self._view_split, 1)

        # ------------------------------------------------ document tabs
        from editbrowser.widgets.common import ReportView

        self._tabs = QTabWidget(self)
        self._tabs.setDocumentMode(True)
        self._reads_view = _table(self)
        self._features_view = _table(self)
        self._features_page = self._build_features_page()
        self._variants_view = _table(self)
        self._unused_view = _table(self)
        self._stats_view = _table(self)
        self._stats_view.setSortingEnabled(False)   # fixed order, like a report
        self._report_view = ReportView(self)
        for page, text in ((self._view_page, "Contig view"), (self._reads_view, "Sequences"),
                           (self._features_page, "Features"), (self._variants_view, "Variants"),
                           (self._unused_view, "Not used"), (self._stats_view, "Statistics"),
                           (self._report_view, "Report")):
            self._tabs.addTab(page, text)
        self._tabs.setTabToolTip(1, "Click a row to show the sequence in the Contig view")
        self._tabs.setTabToolTip(2, "Click a cell to show the feature in that sequence")
        self._tabs.setTabToolTip(3, "Click a row to show the position in the Contig view")
        self._tabs.currentChanged.connect(self._on_tab_changed)
        self._reads_view.clicked.connect(self._on_read_row)
        self._features_view.clicked.connect(self._on_feature_cell)
        self._variants_view.clicked.connect(self._on_variant_row)
        self.canvas.readClicked.connect(self._select_read_row)
        self.canvas.readDoubleClicked.connect(self._open_read_in_rows)
        self.canvas.readContextMenu.connect(self._read_menu)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lay.addWidget(self._title)
        lay.addWidget(self._tabs, 1)
        self._title.setContentsMargins(8, 6, 8, 4)
        self._side_btn.setChecked(_read_bool("side_panel", True))
        self._set_side_visible(self._side_btn.isChecked())
        self.canvas.type_colors = dict(self._type_colors)
        self.canvas.set_label_mode(str(self._labels.currentData()))
        self.canvas.set_wrap(self._wrap.isChecked())
        self._on_highlight()
        self._apply_annotations()
        self._setup_navigator()
        if path is not None:
            self.load(path)

    # ---------------------------------------------------------------- side panel

    def _build_side(self, low_row: QWidget, high_row: QWidget) -> QWidget:
        from PySide6.QtWidgets import QFormLayout, QFrame, QScrollArea

        from editbrowser.widgets.common import _CollapsibleSection

        body = QWidget(self)
        col = QVBoxLayout(body)
        col.setContentsMargins(10, 8, 10, 8)
        col.setSpacing(12)
        self._sections: dict[str, QWidget] = {}

        def section(key: str, title: str, default: bool = True):
            s = _CollapsibleSection(title, body, expanded=_read_bool(f"section/{key}", default))
            s.expandedChanged.connect(lambda on, k=key: _write(f"section/{k}", bool(on)))
            self._sections[key] = s
            col.addWidget(s)
            return s

        def form(*rows) -> QFormLayout:
            f = QFormLayout()
            f.setContentsMargins(0, 0, 0, 0)
            f.setHorizontalSpacing(8)
            f.setVerticalSpacing(6)
            f.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
            for label, w in rows:
                lab = QLabel(label, body)
                labels.append(lab)
                f.addRow(lab, w)
            return f

        labels: list[QLabel] = []

        from editbrowser.widgets.track_inspector import TrackInspector

        self._track_inspector = TrackInspector(body)
        self._track_inspector.settingChanged.connect(self._set_track_setting)
        s = section("tracks", "Tracks")
        s.add_widget(self._track_inspector)
        labels.extend(self._track_inspector.label_widgets())
        s = section("display", "Display")
        s.add_layout(form(("Layout", self._layout_mode), ("Sort by", self._sort),
                          ("Colour by", self._color_by)))
        s.add_widget(self._wrap)
        s = section("highlighting", "Highlighting")
        s.add_layout(form(("Show", self._hl_show), ("Compared to", self._hl_target)))
        s.add_widget(self._hl_dots)
        s = section("consensus", "Consensus")
        s.add_layout(form(("Threshold", self._threshold)))
        s = section("filters", "Filters")
        self._filters_form = form(("Min identity", self._min_identity),
                                  ("Mapping quality", self._min_mapq))
        s.add_layout(self._filters_form)
        from editbrowser.widgets.help_button import field_with_help

        self._hide_secondary_row = field_with_help(
            self._hide_secondary, "Secondary placements",
            "A sequence can be placed in several spots when the Mapping run keeps more than "
            "one place (Mapping window, Minimap2 tab, <b>Secondaries: Up to 50 places</b>). "
            "Its best spot is the <b>primary</b> placement; the others are "
            "<b>secondary</b> and are shown with #2, #3… after the name.<br><br>"
            "Tick to keep only each sequence's primary placement.", parent=body)
        s.add_widget(self._hide_secondary_row)
        s.add_widget(self._hidden_label)
        s = section("annotations", "Annotations")
        s.add_widget(self._show_ann)
        self._labels_form = form(("Labels", self._labels))
        s.add_layout(self._labels_form)
        s.add_widget(self._types_host)
        s.add_widget(self._per_seq)
        s.add_widget(self._no_ann)
        s = section("graphs", "Graphs", default=False)
        for w in (self._g_log, low_row, high_row, self._g_logo):
            s.add_widget(w)
        col.addStretch(1)
        # column width from the everyday labels; the rare long one wraps onto two lines
        long_labels = [lab for lab in labels if lab.text() == "Mapping quality"]
        label_w = max(lab.sizeHint().width() for lab in labels if lab not in long_labels)
        for lab in long_labels:
            lab.setWordWrap(True)
        for combo in (self._layout_mode, self._sort, self._color_by, self._hl_show,
                      self._hl_target, self._threshold, self._labels):
            combo.setSizeAdjustPolicy(
                QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
            combo.setMinimumContentsLength(6)
        for spin in (self._min_identity, self._min_mapq):
            spin.setMinimumWidth(60)
        for lab in labels:                       # fields line up across sections
            lab.setFixedWidth(label_w)

        scroll = QScrollArea(self)
        scroll.setWidget(body)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setMinimumWidth(self.SIDE_W - 30)
        scroll.setMaximumWidth(self.SIDE_W + 120)
        return scroll

    SIDE_PAD = 10       # left margin of the options panel's sections

    def _show_legend(self) -> None:
        """Popup under the "?" with only the marks this result can show. A QMenu, so it
        has the app's menu look (rounded, theme.py) like every other popup."""
        from PySide6.QtWidgets import QWidgetAction

        c = self.canvas
        items = legend_items(c.model, str(c.highlight), target=c.hl_target, show=c.hl_show)
        if items:
            items = items + bar_colour_items(c.color_by)
        pop = QMenu(self)
        holder = QWidgetAction(pop)
        holder.setDefaultWidget(ContigLegend(items, pop, strand_bars=c.color_by == COLOR_STRAND)
                                if items else
                                QLabel("Open a result to see its legend", pop))
        pop.addAction(holder)
        btn = self._legend_btn
        size = pop.sizeHint()
        self._legend_popup = pop
        pop.popup(btn.mapToGlobal(QPoint(btn.width() - size.width(), btn.height() + 4)))

    ZOOM_STEPS = 100

    def _make_nav_zoom(self, parent: QWidget) -> QWidget:
        """− + and a zoom slider (as in the Preview panel: same size and style), then
        the icon buttons Select, Fit, Mark, Copy position and Export image. The slider
        runs from the whole sequence (left) to single bases."""
        from PySide6.QtWidgets import QSizePolicy

        from editbrowser.widgets.common import (
            ANNOTATION_ZOOM_SLIDER_WIDTH,
            OVERVIEW_SELECT_FIT_HEIGHT,
            ZOOM_SLIDER_HEIGHT,
            apply_annotation_zoom_slider_style,
            make_overview_zoom_button,
        )
        from editbrowser.widgets.spin_boxes import NoWheelSlider

        host = QWidget(parent)
        lay = QHBoxLayout(host)
        lay.setContentsMargins(6, 0, 0, 0)
        lay.setSpacing(6)
        zoom_tip = ("Around the marked columns, or the middle of the view if none are "
                    "marked")
        out_ = make_overview_zoom_button("−", host)
        out_.setToolTip(f"Zoom out\n{zoom_tip}")
        out_.clicked.connect(lambda: self.canvas.zoom(0.66, self.canvas.view_middle_x()))
        in_ = make_overview_zoom_button("+", host)
        in_.setToolTip(f"Zoom in\n{zoom_tip}")
        in_.clicked.connect(lambda: self.canvas.zoom(1.5, self.canvas.view_middle_x()))
        sl = NoWheelSlider(Qt.Orientation.Horizontal, host)
        sl.setObjectName("annotationZoomSlider")
        if sys.platform != "darwin":
            # as on macOS: a click on the slider does not take the keyboard, so the
            # arrow keys keep moving the view instead of zooming
            sl.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        sl.setRange(0, self.ZOOM_STEPS)
        sl.setFixedWidth(ANNOTATION_ZOOM_SLIDER_WIDTH)
        sl.setFixedHeight(ZOOM_SLIDER_HEIGHT)
        sl.setToolTip("Zoom: left shows the whole sequence, right single bases "
                      f"({zoom_tip.lower()})")
        apply_annotation_zoom_slider_style(sl)
        sl.valueChanged.connect(self._nav_zoom_slid)
        from editbrowser.widgets.toolbar_icons import make_icon_button

        h = OVERVIEW_SELECT_FIT_HEIGHT
        export_key = "⌘⇧E" if sys.platform == "darwin" else "Ctrl+Shift+E"
        # icon buttons in RepeatViewer's style (qian 2026-12-11); the name is the
        # bold first line of the hover card
        sel = make_icon_button(
            host, "select", "Zoom to the marked region (S)",
            "Drag on the ruler to mark a region first\n"
            "Ruler: double-click zooms to the bases there; right-click or "
            "Shift + click zooms out\n"
            "With S held: double-click the tracks zooms to bases; "
            "right-click goes back one view", h)
        sel.clicked.connect(self.canvas.go_to_selection)
        fit = make_icon_button(host, "fit", "Show the whole sequence", "", h)
        fit.clicked.connect(self.canvas.fit)
        mark = make_icon_button(host, "mark", "Bookmark this view (B)",
                                "Or the region marked on the ruler", h)
        mark.clicked.connect(lambda: self._add_bookmark(whole_view=True))
        copy_pos = make_icon_button(
            host, "copy_pos", "Copy position",
            "Copies the view (or the region marked on the ruler) as "
            "chr:start-end, to paste in another program or the position box", h)
        copy_pos.clicked.connect(self._copy_position)
        image = make_icon_button(host, "image", f"Export image ({export_key})",
                                 "Saves the view as PNG, PDF or SVG", h)
        image.clicked.connect(lambda: self.save_image())
        dot = make_icon_button(host, "dotplot", "Dot plot of the view",
                               "The selected region (or the view) against itself", h)
        dot.clicked.connect(self._open_dot_plot)
        # RepeatViewer's split icon: the genome again on a new side (qian 2026-12-16)
        split_key = "⌘\\" if sys.platform == "darwin" else "Ctrl+\\"
        split = make_icon_button(host, "split", f"Split ({split_key})",
                                 "This genome again on a new side, with its own place "
                                 "and zoom (up to 6); × on a side closes it", h)
        split.clicked.connect(self._split_view)
        # Open from the web (genome or tracks, public or your own server), qian
        # 2026-12-17: a small icon after Split
        web_key = "⇧⌘O" if sys.platform == "darwin" else "Ctrl+Shift+O"
        web = make_icon_button(host, "web", f"Open from the web ({web_key})",
                               "Genomes and tracks from a web address, or files on "
                               "your own server (ssh)", h)
        web.clicked.connect(self._open_from_web)
        for w in (out_, in_, sl):
            w.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
            lay.addWidget(w)
        for w in (sel, fit, mark, copy_pos, image, dot, split, web):
            lay.addWidget(w)
        self._web_btn = web
        self._split_btn = split
        self._dot_btn = dot
        self._copy_pos_btn = copy_pos
        self._copy_pos_tip = copy_pos.toolTip()
        self._image_btn = image
        self._zoom_out_btn = out_
        self._zoom_in_btn = in_
        self._zoom_slider = sl
        self._select_btn = sel
        self._nav_fit_btn = fit
        self._mark_btn = mark
        self.canvas.viewChanged.connect(self._nav_zoom_sync)
        return host

    def _sync_nav_control_heights(self) -> None:
        """The icon buttons and − +: under the locus chips, but not as short as the label."""
        from editbrowser.widgets.common import OVERVIEW_SELECT_FIT_HEIGHT
        from editbrowser.widgets.toolbar_icons import style_icon_button

        crumbs = getattr(self, "_crumbs", None)
        if crumbs is None or not getattr(self, "_nav_mode", False):
            return
        crumbs._match_chip_font()
        # Painted chip height (sizeHint can run taller than the box).
        chip = max(int(crumbs.range.height() or 0), int(crumbs.chrom.height() or 0))
        if chip <= 0:
            chip = OVERVIEW_SELECT_FIT_HEIGHT
        # ~80% of the left box: shorter than the chips, taller than a bare text row.
        h = max(18, min(chip - 1, round(chip * 0.8)))
        if h == self.__dict__.get("_nav_ctl_h"):
            return            # unchanged: setting the style sheets again cost ~1 ms a call
        self._nav_ctl_h = h
        for btn in (self._select_btn, self._nav_fit_btn, self._mark_btn,
                    self._copy_pos_btn, self._image_btn, self._dot_btn,
                    self._split_btn, getattr(self, "_web_btn", None)):
            if btn is None:
                continue
            style_icon_button(btn, h)
        for btn in (self._zoom_out_btn, self._zoom_in_btn):
            btn.setFixedSize(h, h)
        self._zoom_slider.setFixedHeight(h)

    def _open_from_web(self) -> None:
        """The top bar's globe: Open from the web, on the Tracks tab when a genome is
        open (web_open.py)."""
        try:
            from editbrowser.widgets import web_open

            web_open.open_from_web(self.window(), "", None)
        except Exception:  # noqa: BLE001 - a Qt slot must not raise
            import logging

            logging.getLogger(__name__).exception("Open from the web")

    def _zoom_range(self) -> tuple[float, float] | None:
        c, m = self.canvas, self.canvas.model
        if m is None:
            return None
        fit = max(1e-9, (c._data_w() - 12) / max(1, m.length))
        return fit, max(fit, MAX_PPB)

    def _nav_zoom_sync(self) -> None:
        c = self.canvas
        if c.side_quiet():
            c.side_later(self._nav_zoom_sync)
            return
        r = self._zoom_range()
        if r is None:
            return
        import math

        fit, top = r
        v = 0 if top <= fit else math.log(max(fit, self.canvas.ppb) / fit) / math.log(top / fit)
        self._zoom_slider.blockSignals(True)
        self._zoom_slider.setValue(round(v * self.ZOOM_STEPS))
        self._zoom_slider.blockSignals(False)

    def _nav_zoom_slid(self, value: int) -> None:
        r = self._zoom_range()
        if r is None:
            return
        fit, top = r
        target = fit * (top / fit) ** (value / self.ZOOM_STEPS)
        self.canvas.zoom(target / max(1e-12, self.canvas.ppb), self.canvas.view_middle_x())

    def position_text(self) -> str:
        """The region marked on the ruler, else the view, as chr:start-end (1-based)."""
        c = self.canvas
        m = c.model
        if m is None:
            return ""
        sel = c.region_sel
        if sel:
            a, b = int(sel[0]), int(sel[1])
        else:
            span = c.visible_span()
            if span is None:
                return ""
            a, b = int(span[0]), min(int(span[1]), m.length)
        a, b = max(0, min(a, b)), max(a, b)
        return f"{m.ref_id}:{a + 1}-{max(a + 1, b)}"

    def _split_view(self) -> None:
        """The top bar's split button: this genome again on a new side of its tab."""
        try:
            win = self.window()
            if not hasattr(win, "add_side"):
                return
            view = next((v for v in win._all_views() if v.panel is self), None)
            win.add_side(view)
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            import traceback

            traceback.print_exc()

    def _open_dot_plot(self) -> None:
        """The top bar's Dot plot button: Tools › Dot plot of the view, for this view."""
        from editbrowser.widgets.analysis_tools import open_dot_plot_for

        try:
            open_dot_plot_for(self)
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            import traceback

            traceback.print_exc()

    def _copy_position(self) -> None:
        """Copy position button: the text on the clipboard, a tick on the button for
        a moment."""
        from PySide6.QtCore import QTimer
        from PySide6.QtWidgets import QApplication

        from editbrowser.widgets.toolbar_icons import toolbar_glyph_icon

        try:
            text = self.position_text()
            if not text:
                return
            QApplication.clipboard().setText(text)
            btn = self._copy_pos_btn
            btn.setIcon(toolbar_glyph_icon("done"))
            btn.setToolTip(f"Copied {text}\nClick to copy the position again")

            def back() -> None:
                try:
                    btn.setIcon(toolbar_glyph_icon("copy_pos"))
                    btn.setToolTip(self._copy_pos_tip)
                except RuntimeError:          # the panel was closed meanwhile
                    pass

            QTimer.singleShot(1500, back)
        except Exception:  # noqa: BLE001 - a Qt handler must not raise
            pass

    def _nav_position_entered(self, text: str) -> None:
        """The position box: go to what was typed (a place, a region or a gene)."""
        if not text:
            return
        self._goto.setText(text)
        self._go_to()
        self._goto.clear()
        self.canvas.setFocus()

    def _place_locus_box(self, browser: bool) -> None:
        """Genome browser: the breadcrumb (‹ › chromosome › range › gene) shows where
        the view is, the search box on the right goes to a gene or a position, and the
        navigator rail replaces the options panel."""
        goto = self._goto
        self._nav_mode = browser
        self._crumbs.setVisible(browser)
        self._nav_rule.setVisible(browser)
        self._legend_btn.setVisible(not browser)    # no "?" legend in the browser
        self._nav_zoom.setVisible(browser)
        for wdg in self._old_zoom:
            wdg.setVisible(not browser)
        for wdg in (self._goto, self._tracks_btn, self._files_btn):
            wdg.setVisible(not browser)
        # a region dragged on the ruler stays marked; Select zooms there
        self.canvas.sel_chip_off = browser
        self._span_label.hide()
        if browser:
            from PySide6.QtCore import QTimer

            QTimer.singleShot(0, self._sync_nav_control_heights)
            QTimer.singleShot(0, self._nav_fold.fold)
        # the panel icon shows / hides the navigator rail in the browser
        self._side_btn.blockSignals(True)
        self._side_btn.setChecked(_read_bool("rail_panel", True) if browser
                                  else _read_bool("side_panel", True))
        self._side_btn.blockSignals(False)
        self._side_btn.setToolTip("Show or hide the options panel")
        # the browser's rail folds from its own tabs (click the one in front)
        self._side_btn.setVisible(not browser)
        self._rail.setVisible(browser)
        if browser:
            self._side.setVisible(False)
            goto.setFixedWidth(300)
            goto.setPlaceholderText("Go to gene or position…")
            goto.setToolTip("Type a gene or feature name, a position (1,204,800) or a region "
                            "(chr4:2,100,000-2,180,000) and press Enter.")
            sizes = self._view_split.sizes()
            if self._rail.folded:
                self._rail_folded(True)          # only the tabs, the tracks take the room
            elif len(sizes) == 3 and sizes[2] < 200:
                from editbrowser.widgets.genome_navigator import RAIL_W

                total = sum(sizes) or self.width()
                self._view_split.setSizes([max(0, total - RAIL_W), 0, RAIL_W])
            self._refresh_sessions_panel()
        else:
            goto.setMinimumWidth(80)
            goto.setMaximumWidth(16777215)
            goto.setPlaceholderText("Go to, e.g. 90-130 or a feature name")
            self._side.setVisible(self._side_btn.isChecked())
        self._contig.setVisible(not browser and self._contig.count() > 1)
        self._sync_locus()

    NAV_SYNC_MS = 100     # the top bar, sidebar box and history follow a moving view
                          # at most this often (the tracks themselves every frame)

    def _sync_locus(self, *_args) -> None:
        if getattr(self, "_nav_mode", False):
            self._nav_sync_soon()
            return
        if not getattr(self, "_locus_mode", False):
            return
        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is None or span is None:
            return
        a, b = span
        b = min(b, m.length)
        n = b - a
        self._span_label.setText(f"{n / 1e6:.2f} Mb" if n >= 1e6 else
                                 f"{n / 1e3:.1f} kb" if n >= 1e3 else f"{n} bp")
        if not self._goto.hasFocus():
            self._goto.setText(f"{m.ref_id}:{a + 1:,}-{b:,}")
            self._goto.setCursorPosition(0)

    def _sync_nav_right(self) -> None:
        """Line Go to up with the options panel (see _sync_nav_right_now). Called from
        timers: a window closing may have deleted its widgets by then."""
        try:
            self._sync_nav_right_now()
        except RuntimeError:          # a widget already deleted (window closing)
            pass

    def _sync_nav_right_now(self) -> None:
        """Line Go to up with the options panel: its left edge at the section titles,
        the group ending at the bar's right margin. Without the panel: natural size."""
        right = self._nav_right
        if getattr(self, "_nav_mode", False):
            right.setMinimumWidth(0)
            right.setMaximumWidth(16777215)
            return
        locus = getattr(self, "_locus_mode", False)     # the box is on the left then
        if not self._side.isVisible() or self._side.width() <= 0:
            right.setMinimumWidth(0)
            right.setMaximumWidth(16777215)
            if not locus:
                self._goto.setFixedWidth(190)
            return
        if not locus:
            self._goto.setMinimumWidth(80)
            self._goto.setMaximumWidth(16777215)
        bar = self._nav_bar
        start = bar.mapFromGlobal(self._side.mapToGlobal(QPoint(0, 0))).x() + self.SIDE_PAD
        end = bar.width() - bar.layout().contentsMargins().right()
        if end - start > 160:
            right.setFixedWidth(max(end - start, right.minimumSizeHint().width()))

    def _queue_nav_sync(self, *_args) -> None:
        from PySide6.QtCore import QTimer

        QTimer.singleShot(0, self._sync_nav_right)

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._queue_nav_sync()

    def showEvent(self, event) -> None:  # noqa: N802
        super().showEvent(event)
        self._queue_nav_sync()

    def _rail_folded(self, folded: bool) -> None:
        """Folded, the rail is only its tabs and the tracks take the room; opened
        again, it gets back the width it had."""
        from editbrowser.widgets.genome_navigator import RAIL_W

        sizes = self._view_split.sizes()
        if len(sizes) != 3:
            return
        total = sum(sizes) or self.width()
        if folded:
            if sizes[2] > self._rail.side_tabs.width():
                self._rail_open_w = sizes[2]
            w = self._rail.side_tabs.width()
            # no drag handle (its dots and its gap): the tabs sit against the tracks
            if not hasattr(self, "_split_handle_w"):
                self._split_handle_w = self._view_split.handleWidth()
            self._view_split.setHandleWidth(0)
        else:
            w = max(200, int(getattr(self, "_rail_open_w", RAIL_W) or RAIL_W))
            if hasattr(self, "_split_handle_w"):
                self._view_split.setHandleWidth(self._split_handle_w)
        self._view_split.setSizes([max(0, total - w), 0, w])

    def _set_side_visible(self, on: bool) -> None:
        if getattr(self, "_nav_mode", False):
            self._side.setVisible(False)       # the genome browser has the rail instead
            self._rail.setVisible(on)
            _write("rail_panel", bool(on))
            return
        self._side.setVisible(on)
        _write("side_panel", bool(on))
        if on:
            sizes = self._view_split.sizes()
            total = sum(sizes) or self.width()
            if len(sizes) == 2 and sizes[1] < self.SIDE_W - 30:
                self._view_split.setSizes([max(0, total - self.SIDE_W), self.SIDE_W])
        self._queue_nav_sync()

    # ---------------------------------------------------------------- loading

    def path(self) -> Path | None:
        return self._path

    def load(self, path: Path) -> None:
        self._path = Path(path)
        self._report_loaded = None
        self._session = None
        if gt.is_session_path(self._path):
            self._load_session(self._path)
            return
        try:
            self._data = mr.load_rvmap(self._path)
        except (OSError, ValueError, mr.MapReferenceError) as exc:
            self._data = {}
            self._title.setText(f"Cannot open {self._path.name}: {exc}")
            self.canvas.set_model(None)
            return
        d = self._data
        s = d.get("summary", {})
        engine = mr.ENGINE_NAMES.get(d.get("engine", ""), d.get("engine", ""))
        mean = s.get("mean_identity")
        # Only the title here; the numbers are in the Report and Statistics tabs.
        self._title.setText(f"<b>{d.get('title', self._path.name)}</b>")
        summary = (f"{s.get('n_placed', 0):,} of {s.get('n_sequences', 0):,} placed "
                   f"({s.get('n_reversed', 0):,} reversed, {s.get('n_unused', 0):,} not used)"
                   + (f"; mean identity {mean:.1%}" if mean is not None else "")
                   + f"; {engine} {d.get('engine_version', '')}")
        self._title.setToolTip("\n".join([summary.strip(), *d.get("warnings", [])]))
        self._contig_models.clear()
        self._fill_contig_box((f"{c['id']} ({c['n_reads']:,})", c["id"])
                              for c in d.get("contigs", []))
        self._contig.setVisible(self._contig.count() > 1)
        self._build_files_menu()
        self._fill_unused()
        report = self._report_path()
        self._set_browser_tabs(False)
        self._tabs.setTabEnabled(self._tabs.indexOf(self._report_view), report is not None)
        if self._tabs.currentWidget() is self._report_view:
            self._tabs.setCurrentWidget(self._view_page)
        self._restore_tracks()
        if self._contig.count():
            self._on_contig_changed(0)
        else:
            self.canvas.set_model(None)

    def _report_path(self) -> Path | None:
        if self._path is None:
            return None
        name = self._data.get("details", {}).get("report")
        if not name:
            return None
        target = self._path.parent / self._data.get("details_dir", "") / name
        return target if target.is_file() else None

    def _on_tab_changed(self, _index: int) -> None:
        if self._tabs.currentWidget() is not self._report_view:
            return
        report = self._report_path()
        if report is not None and report != self._report_loaded:
            self._report_loaded = report
            try:
                self._report_view.load_html_file(report)
            except Exception:  # noqa: BLE001 - the report stays in the details folder
                self._report_loaded = None

    def _show_view(self) -> None:
        if self._tabs.currentWidget() is not self._view_page:
            self._tabs.setCurrentWidget(self._view_page)
            QApplication.processEvents()

    def _entry(self, ref_id: str) -> dict | None:
        return next((c for c in self._data.get("contigs", []) if c["id"] == ref_id), None)

    def current_model(self) -> ContigModel | None:
        return self.canvas.model

    def _on_contig_changed(self, _index: int) -> None:
        ref_id = self._contig.currentData()
        entry = self._entry(ref_id) if ref_id else None
        if entry is None:
            return
        model = self._contig_models.get(ref_id)
        if model is None:
            if entry.get("browser"):
                model = self._browser_model(entry)
                self._contig_models.clear()     # one chromosome sequence in memory at a time
            else:
                model = ContigModel.from_json(entry)
            self._contig_models[ref_id] = model
        self.canvas.set_model(model)
        self.canvas.set_region_selection(None)
        self.overview.sync_height()
        self._apply_filters()
        self._layout_mode.blockSignals(True)
        self._layout_mode.setCurrentIndex(0 if self.canvas.one_per_row else 1)
        self._layout_mode.blockSignals(False)
        self._sort.setEnabled(self.canvas.one_per_row)
        self._sync_filter_rows(model)
        self._fill_reads(model)
        self._fill_features(model)
        self._fill_variants(model)
        self._build_annotation_types()
        self._fill_statistics()
        self._sync_difference_label()

    def _on_layout_mode(self, _index: int = 0) -> None:
        one = bool(self._layout_mode.currentData())
        self.canvas.set_one_per_row(one)
        self._sort.setEnabled(one)
        self._sort.setToolTip("Order of the sequences when shown one per row" if one else
                              "Sorting applies to One per row; Packed places sequences "
                              "by position")

    def _sync_filter_rows(self, m: "ContigModel") -> None:
        """Show Min mapping quality only when the run's placements differ in mapping
        quality, and Hide secondary only when there are secondary placements."""
        qualities = {int(r.data.get("mapq", -1)) for r in m.reads
                     if int(r.data.get("mapq", -1)) >= 0}
        varied = len(qualities) > 1
        self._filters_form.setRowVisible(self._min_mapq, varied)
        if not varied and self._min_mapq.value():
            self._min_mapq.setValue(0)
        secondary = any(str(r.data.get("kind", "")) != "primary"
                        or int(r.data.get("placement", 1) or 1) > 1 for r in m.reads)
        self._hide_secondary_row.setVisible(secondary)
        if not secondary and self._hide_secondary.isChecked():
            self._hide_secondary.setChecked(False)

    def _on_highlight(self, *_args) -> None:
        show = str(self._hl_show.currentData())
        target = str(self._hl_target.currentData())
        self._hl_dots.setEnabled(show == ContigCanvas.SHOW_DISAGREE)
        self.canvas.set_highlighting(show, target, self._hl_dots.isChecked())
        _write("highlight_show", show)
        _write("highlight_target", target)
        _write("highlight_dots", self._hl_dots.isChecked())
        self._sync_difference_label()

    def _on_wrap(self, on: bool) -> None:
        _write("wrap", bool(on))
        self.canvas.set_wrap(bool(on))

    def _on_labels(self, _index: int = 0) -> None:
        mode = str(self._labels.currentData())
        _write("labels", mode)
        self.canvas.set_label_mode(mode)

    # ---------------------------------------------------------------- tables

    def _fill_reads(self, m: ContigModel) -> None:
        rows = []
        for i, r in enumerate(m.reads):
            d = r.data
            rows.append([r.label, "−" if r.strand == "-" else "+", r.start + 1, r.end,
                         r.identity, d.get("mismatches", 0), d.get("deleted", 0),
                         d.get("inserted", 0), d.get("mapq") if d.get("mapq", -1) >= 0 else None,
                         d.get("kind", ""), i])
        headers = ["Sequence", "Strand", "Start", "End", "Identity", "Mismatches", "Deleted",
                   "Inserted", "Mapping quality", "Kind", "#"]
        self._reads_view.setModel(_RowsModel(headers, rows, parent=self))
        self._reads_view.setColumnHidden(len(headers) - 1, True)
        _even_columns(self._reads_view, first=220)

    def _fill_features(self, m: ContigModel) -> None:
        feats = m.features[:mr.MAX_FEATURE_COLUMNS]
        headers = ["Sequence"] + [f.name for f in feats] + ["#"]
        summary = m.feature_summary
        tips = [""] + [
            (f"{f.name} ({f.feature_type}) {f.start:,}–{f.end:,}\n"
             f"intact {s.get('intact', 0)}, changed {s.get('changed', 0)}, "
             f"partial {s.get('partial', 0)}, lost {s.get('lost', 0)}")
            if (s := (summary[k] if k < len(summary) else {})) else f.name
            for k, f in enumerate(feats)] + [""]
        rows, statuses, details = [], [], []
        for i, r in enumerate(m.reads):
            cells = [""] * len(feats)
            st = [""] * len(feats)
            det = [""] * len(feats)
            for fi, status, ndiff, ident, s_on, e_on in r.data.get("lift", []):
                if fi < len(feats):
                    cells[fi] = feature_cell_text(status, ndiff)
                    st[fi] = status
                    where = f", {s_on:,}–{e_on:,} on the sequence" if s_on else ""
                    det[fi] = f"{feats[fi].name}: {status}, identity {ident:.1%}{where}"
            rows.append([r.label, *cells, i])
            statuses.append(st)
            details.append(det)

        def colors(row: int, col: int):
            if 1 <= col <= len(feats):
                return STATUS_COLORS.get(rows_status(row, col - 1))
            return None

        def rows_status(row: int, k: int) -> str:
            idx = model._rows[row][-1]
            return statuses[idx][k]

        def tip(row: int, col: int):
            if 1 <= col <= len(feats):
                idx = model._rows[row][-1]
                return details[idx][col - 1] or "not covered"
            return None

        model = _RowsModel(headers, rows, colors=colors, tips=tip, header_tips=tips, parent=self)
        self._features_view.setModel(model)
        self._features_view.setColumnHidden(len(headers) - 1, True)
        self._features_view.setColumnWidth(0, 200)
        head_fm = self._features_view.horizontalHeader().fontMetrics()
        for c in range(1, len(headers) - 1):
            # wide enough for the feature name in the header (e.g. Subrepeat_1)
            self._features_view.setColumnWidth(
                c, max(70, head_fm.horizontalAdvance(headers[c]) + 22))
        self._tabs.setTabEnabled(self._tabs.indexOf(self._features_page), bool(feats))
        self._fill_annotation_list(m)

    def _build_features_page(self) -> QWidget:
        """Features tab: every annotation of the reference (filterable, click to show it)
        above the per-sequence table of how each feature came out."""
        from PySide6.QtCore import QSortFilterProxyModel
        from PySide6.QtWidgets import QLineEdit

        page = QWidget(self)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        bar = QWidget(page)
        bl = QHBoxLayout(bar)
        bl.setContentsMargins(6, 4, 6, 4)
        self._ann_filter = QLineEdit(bar)
        self._ann_filter.setPlaceholderText("Filter annotations by name or type")
        self._ann_filter.setClearButtonEnabled(True)
        self._ann_count = QLabel(bar)
        self._ann_count.setEnabled(False)
        bl.addWidget(self._ann_filter, 1)
        bl.addWidget(self._ann_count)
        self._ann_view = _table(page)
        self._ann_proxy = QSortFilterProxyModel(self)
        self._ann_proxy.setFilterCaseSensitivity(Qt.CaseSensitivity.CaseInsensitive)
        self._ann_proxy.setFilterKeyColumn(-1)
        self._ann_proxy.setSortRole(Qt.ItemDataRole.UserRole)
        self._ann_view.setModel(self._ann_proxy)
        self._ann_filter.textChanged.connect(self._on_ann_filter)
        self._ann_view.clicked.connect(self._on_annotation_row)
        split = QSplitter(Qt.Orientation.Vertical, page)
        top = QWidget(split)
        tl = QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.setSpacing(0)
        tl.addWidget(bar)
        tl.addWidget(self._ann_view, 1)
        split.addWidget(top)
        split.addWidget(self._features_view)
        split.setStretchFactor(0, 1)
        split.setStretchFactor(1, 2)
        lay.addWidget(split, 1)
        return page

    def _fill_annotation_list(self, m: ContigModel) -> None:
        rows = []
        for k, f in enumerate(m.features):
            summary = m.feature_summary[k] if k < len(m.feature_summary) else {}
            rows.append([f.name, str(f.feature_type or "other"), f.start, f.end,
                         f.end - f.start + 1, "+" if f.is_forward() else "−",
                         feature_status_text(summary) if summary else "", k])
        headers = ["Name", "Type", "Start", "End", "Length", "Strand", "In the sequences", "#"]
        self._ann_rows = _RowsModel(headers, rows, parent=self)
        self._ann_proxy.setSourceModel(self._ann_rows)
        self._ann_view.setColumnHidden(len(headers) - 1, True)
        _even_columns(self._ann_view, first=200)
        self._on_ann_filter(self._ann_filter.text())

    def _on_ann_filter(self, text: str) -> None:
        self._ann_proxy.setFilterFixedString(text.strip())
        total = self._ann_rows.rowCount() if hasattr(self, "_ann_rows") else 0
        shown = self._ann_proxy.rowCount()
        self._ann_count.setText(f"{shown:,} of {total:,}" if shown != total else f"{total:,}")

    def _on_annotation_row(self, index) -> None:
        m = self.canvas.model
        if m is None:
            return
        src = self._ann_proxy.mapToSource(index)
        k = self._ann_rows.index(src.row(), self._ann_rows.columnCount() - 1).data(
            Qt.ItemDataRole.UserRole)
        if k is None or not 0 <= int(k) < len(m.features):
            return
        f = m.features[int(k)]
        t = str(f.feature_type or "other")
        if t in self._hidden_types or not self._show_ann.isChecked():
            self._show_ann.setChecked(True)
            self._toggle_type(t, True)
        self._show_view()
        self.canvas.show_range(f.start - 1, f.end)

    def _fill_variants(self, m: ContigModel) -> None:
        rows = [[v[0], v[1], v[2], v[3], v[4], (v[3] / v[4]) if v[4] else 0.0, v[5], v[6]]
                for v in m.variants]
        headers = ["Position", "Ref", "Alt", "Count", "Depth", "Frequency", "Context", "In feature"]
        self._variants_view.setModel(_RowsModel(
            headers, rows, parent=self,
            header_tips=["Reference position", "Reference base",
                         "Base in the sequences; - deleted; +XY inserted before the position",
                         "Sequences with this state", "Sequences covering the position",
                         "", "Cytosine context of the reference position (CG / CHG), "
                         "where methylation-driven C→T changes are expected", ""]))
        _even_columns(self._variants_view)

    def _fill_unused(self) -> None:
        rows = [[n, r] for n, r in self._data.get("unused", [])]
        self._unused_view.setModel(_RowsModel(["Sequence", "Reason"], rows, parent=self))
        _even_columns(self._unused_view, first=240)

    # ---------------------------------------------------------------- interaction

    def _read_index_from(self, view: QTableView, index) -> int:
        model = view.model()
        return int(model.index(index.row(), model.columnCount() - 1).data(
            Qt.ItemDataRole.UserRole))

    def _on_read_row(self, index) -> None:
        read_idx = self._read_index_from(self._reads_view, index)
        self._show_view()
        self.canvas.selected = read_idx
        self.canvas.show_read(read_idx)

    def _on_feature_cell(self, index) -> None:
        m = self.canvas.model
        if m is None:
            return
        read_idx = self._read_index_from(self._features_view, index)
        self._show_view()
        col = index.column()
        self.canvas.selected = read_idx
        self.canvas.show_read(read_idx)
        if 1 <= col <= min(len(m.features), mr.MAX_FEATURE_COLUMNS):
            f = m.features[col - 1]
            self.canvas.show_base((f.start + f.end) // 2)

    def _on_variant_row(self, index) -> None:
        pos = self._variants_view.model().index(index.row(), 0).data(Qt.ItemDataRole.UserRole)
        if pos:
            self._show_view()
            self.canvas.show_base(int(pos) - 1, zoom_to_letters=True, mark=True)
            self._sync_difference_label()

    def _apply_filters(self) -> None:
        self.canvas.set_filters(min_identity=self._min_identity.value() / 100.0,
                                min_mapq=self._min_mapq.value(),
                                hide_secondary=self._hide_secondary.isChecked())
        n = self.canvas.hidden_count()
        self._hidden_label.setText(f"{n:,} hidden by the filters" if n else "")
        self._hidden_label.setVisible(bool(n))
        self.overview.update()
        if hasattr(self, "_stats_view"):
            self._fill_statistics()

    # ---------------------------------------------------------------- go to / reads

    def _go_to(self) -> None:
        from editbrowser.backends.features import parse_position

        text = self._goto.text().strip()
        parsed = parse_position(text)
        locus = gt.parse_locus(text)
        if parsed is None and locus is not None:
            parsed = locus
        if parsed is None and text and self.canvas.tracks:
            if self._go_to_feature(text):
                return
        if parsed is None:
            self._goto.setToolTip(f"\"{text}\" is not a position. Type e.g. 103 or 90-130.")
            self._goto.selectAll()
            return
        name, start, end = parsed
        if name:
            for i in range(self._contig.count()):
                if str(self._contig.itemData(i)) == name:
                    self._contig.setCurrentIndex(i)
                    break
        m = self.canvas.model
        if m is None:
            return
        if start > m.length:
            self._goto.setToolTip(f"The reference is {m.length:,} bp long.")
            self._goto.selectAll()
            return
        self._show_view()
        self.canvas.show_range(start - 1, min(end, m.length))
        if getattr(self, "_nav_mode", False):
            self._nav_arrived(text)
        elif getattr(self, "_locus_mode", False):
            self.canvas.setFocus()            # the box then shows the region in view
            self._sync_locus()
        self._sync_difference_label()

    def _open_read_in_rows(self, read_idx: int) -> None:
        """Double-click a read (packed view): show it in One sequence per row."""
        if not self.canvas.one_per_row:
            self._layout_mode.setCurrentIndex(0)       # One sequence per row
        self.canvas.selected = read_idx
        self.canvas.show_read(read_idx)
        self._select_read_row(read_idx)

    # ---------------------------------------------------------------- annotations

    def _all_types(self) -> list[tuple[str, int, str]]:
        m = self.canvas.model
        if m is None:
            return []
        return [(t, n, self._type_colors.get(t, c)) for t, n, c in feature_type_counts(m.features)]

    def _build_annotation_types(self) -> None:
        """One row per feature type: tick (show / hide), name and count, a colour
        swatch (click to change, remembered), and ◀ ▶ to jump to the previous / next
        annotation of that type."""
        from PySide6.QtWidgets import QCheckBox

        while self._types_lay.count():
            item = self._types_lay.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()
        self._type_boxes.clear()
        self._type_swatches: dict[str, QToolButton] = {}
        types = self._all_types()
        for name, n, color in types:
            row = QWidget(self._types_host)
            rl = QHBoxLayout(row)
            rl.setContentsMargins(0, 0, 0, 0)
            rl.setSpacing(2)
            box = QCheckBox(f"{name}  ({n:,})", row)
            box.setChecked(name not in self._hidden_types)
            box.toggled.connect(lambda on, t=name: self._toggle_type(t, on))
            self._type_boxes[name] = box
            swatch = QToolButton(row)
            swatch.setAutoRaise(True)
            swatch.setIcon(_swatch_icon(self._type_colors.get(name, color)))
            swatch.setToolTip(f"Colour of {name} annotations (click to change)")
            swatch.clicked.connect(lambda _c=False, t=name: self._pick_type_color(t))
            self._type_swatches[name] = swatch
            rl.addWidget(box, 1)
            rl.addWidget(swatch)
            for text, step in (("◀", -1), ("▶", 1)):
                jump = QToolButton(row)
                jump.setText(text)
                jump.setAutoRaise(True)
                jump.setToolTip(("Previous" if step < 0 else "Next") + f" {name}")
                jump.clicked.connect(lambda _c=False, t=name, d=step: self._jump_type(t, d))
                rl.addWidget(jump)
            self._types_lay.addWidget(row)
        has = bool(types)
        for w in (self._show_ann, self._types_host, self._per_seq):
            w.setVisible(has)
        self._labels_form.setRowVisible(self._labels, has)
        self._no_ann.setVisible(not has)
        self._apply_annotations()

    def _pick_type_color(self, name: str) -> None:
        from PySide6.QtWidgets import QColorDialog

        current = next((c for t, _n, c in self._all_types() if t == name), "#888888")
        chosen = QColorDialog.getColor(QColor(current), self, f"Colour for {name}")
        if not chosen.isValid():
            return
        self._type_colors[name] = chosen.name()
        _write_json("type_colors", self._type_colors)
        swatch = self._type_swatches.get(name)
        if swatch is not None:
            swatch.setIcon(_swatch_icon(chosen.name()))
        self.canvas.set_type_colors(self._type_colors)
        self.overview.update()

    def _jump_type(self, name: str, direction: int) -> None:
        """Show the previous / next annotation of one type, counted from the middle of
        the view, and switch the type on if it was hidden."""
        m = self.canvas.model
        if m is None:
            return
        feats = sorted((f for f in m.features if str(f.feature_type or "other") == name),
                       key=lambda f: (f.start, f.end))
        if not feats:
            return
        if name in self._hidden_types or not self._show_ann.isChecked():
            self._show_ann.setChecked(True)
            self._toggle_type(name, True)
        here = self.canvas.view_center_bp() or 0
        if direction > 0:
            nxt = next((f for f in feats if f.start - 1 > here), feats[0])
        else:
            nxt = next((f for f in reversed(feats) if f.end - 1 < here), feats[-1])
        self._show_view()
        self.canvas.show_range(nxt.start - 1, nxt.end)

    def _apply_annotations(self) -> None:
        on = self._show_ann.isChecked()
        names = {t for t, _n, _c in self._all_types()}
        hidden = set(names) if not on else (self._hidden_types & names)
        self._types_host.setEnabled(on)
        self._per_seq.setEnabled(on)
        self.canvas.set_hidden_types(hidden)
        self.canvas.set_show_read_features(on and self._per_seq.isChecked())
        self.overview.update()

    def _on_show_annotations(self, on: bool) -> None:
        _write("annotations_on", bool(on))
        self._apply_annotations()

    def _toggle_type(self, name: str, on: bool) -> None:
        (self._hidden_types.discard if on else self._hidden_types.add)(name)
        box = self._type_boxes.get(name)
        if box is not None and box.isChecked() != on:
            box.blockSignals(True)
            box.setChecked(on)
            box.blockSignals(False)
        _write("hidden_types", sorted(self._hidden_types))
        self._apply_annotations()

    def _set_all_types(self, on: bool) -> None:
        for name, _n, _c in self._all_types():
            self._toggle_type(name, on)

    def _on_read_features(self, on: bool) -> None:
        _write("read_features", bool(on))
        self._apply_annotations()

    # ---------------------------------------------------------------- graphs / consensus

    def _apply_graphs(self) -> None:
        self.canvas.set_graph_options(
            log_scale=self._g_log.isChecked(),
            low=self._g_low.value() if self._g_low_box.isChecked() else None,
            high=self._g_high.value() if self._g_high_box.isChecked() else None,
            single_strand=False,
            logo=self._g_logo.isChecked())

    def _set_threshold(self, value: float | None) -> None:
        self._threshold_value = value
        i = self._threshold.findData(value)
        if value is None:
            i = 0
        if i >= 0 and i != self._threshold.currentIndex():
            self._threshold.blockSignals(True)
            self._threshold.setCurrentIndex(i)
            self._threshold.blockSignals(False)
        self.canvas.set_consensus(value, self._no_cov_value)
        self._fill_statistics()

    def _fill_statistics(self) -> None:
        m = self.canvas.model
        rows = [[k, v] for k, v in contig_statistics(m)] if m is not None else []
        self._stats_view.setModel(_RowsModel(["Statistic", "Value"], rows, parent=self))
        self._stats_view.setColumnWidth(0, 220)
        self._stats_view.horizontalHeader().setStretchLastSection(True)

    # ---------------------------------------------------------------- differences

    def _step_difference(self, direction: int) -> None:
        positions = self.canvas.diff_positions()
        if not positions:
            return
        target = step_difference(positions, self.canvas.mark_bp, direction)
        if target is None:
            return
        self._show_view()
        self.canvas.show_base(target, zoom_to_letters=True, mark=True)
        self._sync_difference_label()
        self._select_variant_row(target + 1)

    def _sync_difference_label(self) -> None:
        positions = self.canvas.diff_positions() if self.canvas.model is not None else []
        n = len(positions)
        self._prev_diff.setEnabled(n > 0)
        self._next_diff.setEnabled(n > 0)
        to_cons = self.canvas.hl_target == ContigCanvas.TO_CONSENSUS
        what = "consensus" if to_cons else "reference"
        for b in (self._prev_diff, self._next_diff):
            b.setToolTip(("Previous" if b is self._prev_diff else "Next")
                         + f" difference to the {what}")
        mark = self.canvas.mark_bp
        if not n:
            self._diff_label.setText("No differences")
        elif mark is not None:
            k = bisect.bisect_left(positions, mark)
            if k < n and positions[k] == mark:
                self._diff_label.setText(f"Difference {k + 1} of {n:,}")
            else:
                self._diff_label.setText(f"{n:,} differences")
        else:
            self._diff_label.setText(f"{n:,} differences")
        self._diff_label.setToolTip(f"Positions where a shown sequence differs from the {what}")

    def _select_variant_row(self, pos1: int) -> None:
        model = self._variants_view.model()
        if model is None:
            return
        for row in range(model.rowCount()):
            if model.index(row, 0).data(Qt.ItemDataRole.UserRole) == pos1:
                self._variants_view.selectRow(row)
                self._variants_view.scrollTo(model.index(row, 0))
                break

    def _select_read_row(self, read_idx: int) -> None:
        model = self._reads_view.model()
        if model is None:
            return
        last = model.columnCount() - 1
        for row in range(model.rowCount()):
            if model.index(row, last).data(Qt.ItemDataRole.UserRole) == read_idx:
                self._reads_view.selectRow(row)
                self._reads_view.scrollTo(model.index(row, 0))
                break

    FILES_MENU_W = 260

    def _build_files_menu(self) -> None:
        """Files the run wrote: what each one is on the left, the end of its name on the
        right, full path in the tooltip; the same width whatever the run is called. Tables and the report are not listed: the tabs show them live."""
        import platform

        from editbrowser.ui.platform import reveal_in_file_manager

        menu = self._files_menu
        menu.clear()
        menu.setMinimumWidth(self.FILES_MENU_W)
        menu.setToolTipsVisible(True)
        if self._path is None:
            return
        fm = QFontMetrics(menu.font())
        name_w = fm.horizontalAdvance("x" * 16)           # same for every run

        def add(label: str, target: Path, tip: str) -> None:
            short = fm.elidedText(target.name, Qt.TextElideMode.ElideLeft, name_w)
            act = QAction(f"{label}\t{short}", menu)      # tab: name in the right column
            act.setToolTip(f"{tip}\n{target}")
            act.setEnabled(target.is_file())
            act.triggered.connect(lambda _c=False, t=target: self.openRequested.emit(t))
            menu.addAction(act)

        head = menu.addAction("Written by this run")
        head.setEnabled(False)
        details = self._path.parent / self._data.get("details_dir", "")
        for key, label, tip in (
                ("consensus", "Consensus", "Consensus sequence with the reference features"),
                ("mapped", "Placed sequences", "The placed sequences, on the reference strand"),
                ("unused", "Not used", "Sequences that could not be placed"),
                ("raw", "Aligner output", "The aligner's own output, for other tools")):
            name = self._data.get("details", {}).get(key)
            if name:
                add(label, details / name, tip)
        ref = Path(self._data.get("reference", ""))
        if ref.name:
            menu.addSeparator()
            add("Reference", ref, "The reference the sequences were mapped to")
        menu.addSeparator()
        menu.addAction("Copy consensus", self._copy_consensus)
        folder = details if details.is_dir() else self._path
        menu.addAction("Reveal in Finder" if platform.system() == "Darwin"
                       else "Show in File Manager",
                       lambda t=folder: reveal_in_file_manager(t))

    # ---------------------------------------------------------------- right-click on reads

    def _selected_reads(self) -> list[int]:
        c = self.canvas
        order = c.display_order()
        rank = {i: k for k, i in enumerate(order)}
        return sorted((i for i in c.selection if i in rank), key=lambda i: rank[i])

    def _read_menu(self, index: int, global_pos) -> None:
        """Geneious-style right-click on sequences: copy, extract, zoom, show, hide."""
        c = self.canvas
        m = c.model
        if m is None:
            return
        menu = QMenu(self)
        picked = self._selected_reads() if index >= 0 else []
        n = len(picked)
        if n:
            one = n == 1
            what = "sequence" if one else f"{n:,} sequences"
            menu.addAction("Copy name" if one else "Copy names", lambda: self._copy_names(picked))
            menu.addAction(f"Copy {what} (FASTA)", lambda: self._copy_fasta(picked))
            menu.addAction(f"Extract {what} to a file…", lambda: self._extract_reads(picked))
            menu.addSeparator()
            if one:
                menu.addAction("Zoom to this sequence", lambda: self._zoom_to_read(picked[0]))
                if not c.one_per_row:
                    menu.addAction("Show in One per row",
                                   lambda: self._open_read_in_rows(picked[0]))
                menu.addAction("Show in the Sequences table",
                               lambda: self._show_in_table(picked[0]))
            menu.addAction(f"Hide {what}", lambda: self._hide_reads(picked))
        hidden = c.user_hidden_count()
        if hidden:
            menu.addAction(f"Show hidden sequences ({hidden:,})", self._show_hidden)
        if n:
            menu.addSeparator()
        if not menu.actions():
            return
        menu.exec(global_pos)

    def _mapped_sequences(self) -> dict[str, str]:
        """Placed sequences as written by the run (_mapped.fa: whole sequences, turned to
        the reference strand), read once on first use."""
        cache = getattr(self, "_mapped_cache", None)
        if cache is not None and cache[0] == self._path:
            return cache[1]
        seqs: dict[str, str] = {}
        name = self._data.get("details", {}).get("mapped")
        if self._path is not None and name:
            target = self._path.parent / self._data.get("details_dir", "") / name
            try:
                with open(target, encoding="utf-8", errors="replace") as fh:
                    key, parts = None, []
                    for line in fh:
                        if line.startswith(">"):
                            if key is not None:
                                seqs.setdefault(key, "".join(parts))
                            key, parts = line[1:].split()[0] if line[1:].split() else "", []
                        else:
                            parts.append(line.strip())
                    if key is not None:
                        seqs.setdefault(key, "".join(parts))
            except OSError:
                seqs = {}
        self._mapped_cache = (self._path, seqs)
        return seqs

    def _read_fasta(self, indices: list[int]) -> str:
        """FASTA of the sequences: from _mapped.fa when the run wrote it, else the aligned
        part from the view (without insertions, which the title says)."""
        m = self.canvas.model
        whole = self._mapped_sequences()
        out = []
        for i in indices:
            r = m.reads[i]
            # same id as the run's _mapped.fa (map_reference.fasta_id)
            pl = int(r.data.get("placement", 1) or 1)
            rid = r.name + ("_reversed" if r.strand == "-" else "")
            rid = rid if pl == 1 else f"{rid}_p{pl}"
            seq = whole.get(rid)
            title = f"{rid} mapped to {m.ref_id}:{r.start + 1}-{r.end} ({r.strand})"
            if not seq:
                seq = str(r.data.get("row", "")).replace("-", "")
                title += " aligned part only, insertions not included"
            out.append(f">{title}\n" + "\n".join(seq[k:k + 70] for k in range(0, len(seq), 70)))
        return "\n".join(out) + "\n"

    def _copy_names(self, indices: list[int]) -> None:
        m = self.canvas.model
        QApplication.clipboard().setText("\n".join(m.reads[i].name for i in indices))

    def _copy_fasta(self, indices: list[int]) -> None:
        QApplication.clipboard().setText(self._read_fasta(indices))

    def _extract_reads(self, indices: list[int]) -> None:
        """Selected sequences into <result>_selected.fa next to the result, opened in
        Preview (file-exists question per the app's rule)."""
        from editbrowser.widgets.file_conflict import confirm_existing_file_path

        if self._path is None or not indices:
            return
        proposed = self._path.with_name(f"{self._path.stem}_selected.fa")
        target = confirm_existing_file_path(self, proposed, title="Extract sequences",
                                            required_suffix=".fa")
        if target is None:
            return
        try:
            target.write_text(self._read_fasta(indices), encoding="utf-8")
        except OSError as exc:
            from PySide6.QtWidgets import QMessageBox

            QMessageBox.warning(self, "Extract sequences",
                                f"Could not save {target.name}.\n\n{exc}")
            return
        self.fileWritten.emit(target)
        self.openRequested.emit(target)

    def _zoom_to_read(self, i: int) -> None:
        r = self.canvas.model.reads[i]
        self.canvas.show_range(r.start, r.end)
        self.canvas.selected = i
        self.canvas.show_read(i)

    def _show_in_table(self, i: int) -> None:
        self._tabs.setCurrentWidget(self._reads_view)
        self._select_read_row(i)

    def _hide_reads(self, indices: list[int]) -> None:
        self.canvas.hide_reads(indices)
        self._apply_filters()

    def _show_hidden(self) -> None:
        self.canvas.show_hidden_reads()
        self._apply_filters()

    def _copy_consensus(self) -> None:
        """The consensus as shown: at the threshold picked in the Consensus section."""
        m = self.canvas.model
        if m is None:
            return
        seq = self.canvas.consensus_seq() or m.consensus
        if not seq:
            return
        t = self._threshold_value
        tag = "" if t is None else ("_majority" if t == 0 else f"_{round(t * 100)}pct")
        QApplication.clipboard().setText(f">{m.ref_id}_consensus{tag}\n{seq}\n")

    # ---------------------------------------------------------------- genome browser

    def _reference_names(self) -> list[str]:
        return [str(c["id"]) for c in self._data.get("contigs", [])]

    def _reference_fasta(self) -> Path | None:
        ref = self._data.get("browser_reference") or self._data.get("reference")
        if not ref:
            return None
        p = Path(ref)
        if not p.is_absolute() and self._path is not None:
            p = self._path.parent / p
        return p if p.is_file() else None

    def _fill_contig_box(self, rows) -> None:
        """The sequence list, replaced in one step. ``rows``: (text, id) pairs.

        The rows go into a model that no widget shows yet and the box takes it whole.
        Adding them to the box one by one made it work on every row once its window
        was up, so a genome of 81,000 scaffolds opened as a second tab never finished
        (macOS; opened first, before the window showed, it took a moment)."""
        from PySide6.QtGui import QStandardItem, QStandardItemModel

        model = QStandardItemModel(self._contig)
        root = model.invisibleRootItem()
        items = []
        for text, key in rows:
            it = QStandardItem(text)
            it.setData(key, Qt.ItemDataRole.UserRole)
            items.append(it)
        if items:
            root.appendRows(items)
        self._contig.blockSignals(True)
        self._contig.setModel(model)      # the box deletes its old model (it was its parent)
        self._contig.blockSignals(False)

    def _load_session(self, path: Path) -> None:
        """A genome browser session (``.rvgb``): a reference FASTA plus tracks."""
        try:
            session = gt.read_session(path)
            ref = Path(session["reference"])
            index = gt.fasta_index(ref)
        except (gt.TrackError, OSError, ValueError) as exc:
            self._data = {}
            self._title.setText(f"Cannot open {path.name}: {exc}")
            self.canvas.set_model(None)
            return
        self._session = session
        self._fai = index
        self._data = {"title": ref.name, "browser_reference": str(ref),
                      "contigs": [{"id": e.name, "length": e.length, "n_reads": 0,
                                   "browser": True} for e in index.values()]}
        self._title.setText(f"<b>{ref.name}</b>, genome browser")
        self._title.setToolTip(f"{path}\nReference: {ref}")
        self._contig_models.clear()
        self._fill_contig_box((f"{e.name} ({e.length:,} bp)", e.name)
                              for e in index.values())
        self._contig.setVisible(self._contig.count() > 1)
        self._build_files_menu()
        self._fill_unused()
        self._set_browser_tabs(True)
        self._nav_load_session(session)
        if self._tabs.currentWidget() is not self._view_page:
            self._tabs.setCurrentWidget(self._view_page)
        self.canvas.set_tracks([])
        self._load_tracks([Path(t["path"]) for t in session.get("tracks", [])],
                          [t.get("settings", {}) for t in session.get("tracks", [])],
                          remember=False)
        if self._contig.count():
            locus = gt.parse_locus(session.get("locus", "") or "")
            # start on the saved place's sequence: the first one used to be read
            # (a whole chromosome from the FASTA, or a web genome's) and then left
            i = self._contig.findData(locus[0]) if locus else -1
            if i > 0:
                self._contig.blockSignals(True)
                self._contig.setCurrentIndex(i)
                self._contig.blockSignals(False)
            self._on_contig_changed(max(0, i))
            if locus:
                self._goto.setText(session["locus"])
                self._go_to()
        else:
            self.canvas.set_model(None)
        self._refresh_sessions_panel(path)

    # one chromosome is held in memory (a byte a base); longer ones are drawn without
    # bases. 1 Gb covers the long scaffolds of large plant genomes (saffron: 669 Mb).
    BROWSER_SEQ_LIMIT = 1_000_000_000

    def _browser_model(self, entry: dict) -> ContigModel:
        seq = ""
        ref = self._reference_fasta()
        fai = getattr(self, "_fai", {}) or {}
        e = fai.get(entry["id"])
        from editbrowser.widgets.web_open import web_sequence_later

        # a genome from the web: the bases come in the background (web_open.py)
        later = web_sequence_later(self, ref, e) if e is not None \
            and e.length <= self.BROWSER_SEQ_LIMIT else None
        if later is not None:
            seq = later
        elif ref is not None and e is not None and e.length <= self.BROWSER_SEQ_LIMIT:
            from editbrowser.ui.busy_cursor import busy_cursor
            QApplication.setOverrideCursor(busy_cursor())
            try:
                seq = gt.fetch_sequence(ref, e)
            except OSError:
                seq = ""
            finally:
                QApplication.restoreOverrideCursor()
        return ContigModel.for_reference(entry["id"], int(entry["length"]), seq)

    # tracks

    def _show_tracks_menu(self) -> None:
        self.fill_tracks_menu(self._tracks_menu)
        self._tracks_menu.exec(
            self._tracks_btn.mapToGlobal(self._tracks_btn.rect().bottomLeft()))

    def fill_tracks_menu(self, menu: QMenu) -> None:
        """Add track…, each track's menu, Remove all (the Tracks ▾ button, and the
        genome browser window's Tracks menu)."""
        menu.clear()
        menu.setToolTipsVisible(True)             # hover explanations of the items
        self.canvas.track_menu_bp = None          # sorts from here use the view middle
        menu.addAction("Add tracks…", self._add_track_dialog)
        from editbrowser.widgets.web_open import add_tracks_menu_action

        add_tracks_menu_action(self, menu)         # by web address (web_open.py)
        undo = self._track_undo_text()
        if undo:
            menu.addAction(undo, self._undo_track_removal)
        if self.canvas.tracks:
            menu.addSeparator()
            from editbrowser.widgets.common import menu_name

            menu.setToolTipsVisible(True)
            for i, t in enumerate(self.canvas.tracks):
                # long names shortened in the middle, full name on hover (qian 2026-12-14)
                sub = menu.addMenu(menu_name(menu, t.name))
                sub.menuAction().setToolTip(t.name)
                self._fill_track_menu(sub, i)
                sub.aboutToShow.connect(lambda k=i: self.canvas.set_menu_track(k))
                sub.aboutToHide.connect(lambda: self.canvas.set_menu_track(None))
            menu.addSeparator()
            menu.addAction("Remove all tracks", self._remove_all_tracks)
        # saving a session lives in File › Save Session… and the Sessions panel
        # (qian 2026-12-13: not in the Tracks menu)

    def _fill_track_menu(self, menu: QMenu, i: int) -> None:
        from editbrowser.widgets.genome_tracks_view import (
            MODE_COLLAPSED,
            MODE_EXPANDED,
            MODE_SQUISHED,
        )

        t = self.canvas.tracks[i]
        self.genes.fill_track_entries(menu, i)
        signal = t.kind == gt.KIND_SIGNAL
        mode = t.settings.get("mode", MODE_EXPANDED)
        modes = [("Expanded", MODE_EXPANDED), ("Squished", MODE_SQUISHED)]
        if t.kind not in (gt.KIND_ANNOTATION, gt.KIND_VARIANT):
            modes.append(("Collapsed", MODE_COLLAPSED))
        if signal:
            modes = []                      # bars, not rows
            self._fill_signal_menu(menu, i)
        if t.kind == gt.KIND_JUNCTION:
            modes = []
            signal = True                   # no read options either
            self._fill_junction_menu(menu, i)
        if t.kind == gt.KIND_COVERAGE:
            modes = []
            signal = True
            self._fill_coverage_menu(menu, i)
        if getattr(t, "format", "") == "peaks":
            from editbrowser.widgets import signal_extras

            signal_extras.fill_peak_menu(self, menu, i)

        maf = getattr(t, "format", "") == "maf"
        if maf:                             # MAF genome alignments
            from editbrowser.widgets import maf_view

            modes = modes[:2]               # Expanded, Squished
            maf_view.fill_menu(self, menu, i)

        menu.addSection("Display")
        for label, value in modes:
            act = menu.addAction(label, lambda v=value: self._set_track_mode(i, v))
            act.setCheckable(True)
            act.setChecked(mode == value)
        from editbrowser.backends import te_classes

        if te_classes.can_mark_te(t):
            # any GFF / BED of repeats counts as TEs, as a RepeatMasker .out does
            act = menu.addAction("Denote as TEs")
            act.setCheckable(True)
            act.setChecked(te_classes.is_te_track(t))
            act.setToolTip("Treat this track as transposable elements\n"
                           "Features coloured by TE class, with the TE colour key\n"
                           "Genes covered by these TEs are flagged (Overlaps TE)\n"
                           "Remembered for this file")
            act.toggled.connect(lambda on: self._set_te_track(i, bool(on)))
            menu.setToolTipsVisible(True)
        from editbrowser.backends import other_models

        if other_models.can_compare(t) and any(
                getattr(x, "doc", None) is not None for x in self.canvas.tracks):
            # its gene models weighed against the editing track's (qian 2026-12-05:
            # the user picks which GFF tracks are compared)
            act = menu.addAction("Compare with editing track")
            act.setCheckable(True)
            act.setChecked(other_models.is_compared(t))
            act.setToolTip("Weigh this track's gene models against the editing track's\n"
                           "A better supported model shows on the Curate card and in\n"
                           "the problem list (Better model in another track)\n"
                           "Remembered for this file")
            act.toggled.connect(lambda on: self._set_compare_track(i, bool(on)))
            menu.setToolTipsVisible(True)
        height = menu.addMenu("Track height")
        cur = t.settings.get("height")
        show_all = bool(t.settings.get("show_all"))
        act = height.addAction("Default", lambda: self._set_track_height(i, None))
        act.setCheckable(True)
        act.setChecked(cur is None and not show_all)
        if not signal:
            act = height.addAction("Show all rows",
                                   lambda: self._set_track_height(i, "all"))
            act.setCheckable(True)
            act.setChecked(show_all)
            act.setToolTip("As tall as every row of features, reads or samples needs")
        # Coverage: compact presets (≤100 px). Drag still allows any height.
        # Junctions: 40–150 px (default 80); drag is clamped to that range.
        if t.kind == gt.KIND_COVERAGE:
            height_presets = (35, 50, 75, 100)
        elif t.kind == gt.KIND_JUNCTION:
            height_presets = (40, 80, 120, 150)
        else:
            height_presets = (40, 80, 160, 320, 640)
        for px in height_presets:
            act = height.addAction(f"{px} px", lambda px=px: self._set_track_height(i, px))
            act.setCheckable(True)
            act.setChecked(cur is not None and int(cur) == px)
        height.addSeparator()
        hint = height.addAction("Or drag the track's bottom line; ⋯ marks rows "
                                "that do not fit" if not signal else
                                "Or drag the track's bottom line")
        hint.setEnabled(False)
        if isinstance(t, gt.BlastTrack):
            side = menu.addMenu("Reference is the BLAST")
            for label, value in (("Subject (sseqid)", "subject"), ("Query (qseqid)", "query")):
                act = side.addAction(label, lambda v=value: self._set_blast_side(i, v))
                act.setCheckable(True)
                act.setChecked(t.genome_side == value)
        if t.kind not in (gt.KIND_ANNOTATION, gt.KIND_VARIANT) and not signal and not maf:
            menu.addSection("Arrange reads")
            has_c = self._has_coverage_track(t)
            self._fill_color_menu(menu.addMenu("Colour by"), i)
            self._fill_group_menu(menu.addMenu("Group by"), i)
            bp = getattr(self.canvas, "track_menu_bp", None)
            if bp is None:
                # opened on the track's name (or from the Tracks menu): no base was
                # pointed at, so sorting is only offered from a right-click on reads
                menu.addAction("Sort reads (right-click on the reads)").setEnabled(False)
            else:
                sort = menu.addMenu(f"Sort reads at {bp + 1:,} by")
                self._fill_sort_menu(sort, i, bp)
            act = menu.addAction("View as pairs")
            act.setCheckable(True)
            act.setChecked(bool(t.settings.get("pairs", False)))
            act.toggled.connect(lambda on: self._set_track_setting(i, "pairs", bool(on)))
            self._fill_filter_menu(menu.addMenu("Hide reads"), i)

            menu.addSection("Linked tracks")
            act = menu.addAction("Show coverage")
            act.setCheckable(True)
            act.setChecked(has_c)
            act.toggled.connect(lambda on: self._toggle_coverage_track(i, bool(on)))
            has_j = any(x.kind == gt.KIND_JUNCTION and x.path == t.path
                        for x in self.canvas.tracks)
            act = menu.addAction("Show splice junctions")
            act.setCheckable(True)
            act.setChecked(has_j)
            act.toggled.connect(lambda on: self._toggle_junction_track(i, bool(on)))

            marks = menu.addMenu("Marks on reads")
            for label, key in (("Show mismatches", "show_mismatches"),
                               ("Show insertions", "show_insertions"),
                               ("Show base modifications (5mC…)", "show_mods"),
                               ("Highlight gap", "show_gaps"),
                               ("Shade MAPQ 0 reads", "shade_mapq"),
                               ("Shade secondary alignments", "shade_secondary"),
                               ("Fade low-quality bases", "shade_quality"),
                               ("Mark soft clips ≥ 20 bp", "flag_clips")):
                act = marks.addAction(label)
                act.setCheckable(True)
                act.setChecked(bool(t.settings.get(key, True)))
                # toggled carries the new state (addAction(text, slot) calls the slot
                # with no argument, so these never turned off)
                act.toggled.connect(
                    lambda on, k=key: self._set_track_setting(i, k, bool(on)))
            if self.canvas.model is not None and self.canvas.model.browser:
                menu.addSection("Tools")
                sel = getattr(self.canvas, "region_sel", None)
                act = menu.addAction("Extract insertion sequences…",
                                     lambda: self._extract_insertions(i))
                act.setEnabled(sel is not None)
                act.setToolTip("The inserted bases of this track's reads in the selected "
                               "region, as FASTA next to the BAM" if sel else
                               "Select a region first (drag on the ruler)")
                menu.setToolTipsVisible(True)

        menu.addSection("Order")
        n = len(self.canvas.tracks)
        targets = self._menu_targets(i)
        lo, hi = min(targets), max(targets)
        if len(targets) > 1:
            for label, slot, ok in (
                    ("Move up", lo - 1, lo > 0),
                    ("Move down", hi + 2, hi < n - 1),
                    ("Move to top", 0, lo > 0),
                    ("Move to bottom", n, hi < n - 1)):
                act = menu.addAction(
                    label, lambda a=slot, ts=list(targets): self.canvas.move_tracks_block(ts, a))
                act.setEnabled(ok)
        else:
            for label, dst, ok in (("Move up", i - 1, i > 0), ("Move down", i + 1, i < n - 1),
                                   ("Move to top", 0, i > 0),
                                   ("Move to bottom", n - 1, i < n - 1)):
                act = menu.addAction(label, lambda d=dst: self.canvas.move_track(i, d))
                act.setEnabled(ok)
        frozen = bool(t.settings.get("frozen"))
        act = menu.addAction("Freeze at top")      # ticked while the track is frozen
        act.setCheckable(True)
        act.setChecked(frozen)
        act.setToolTip("Keep this track under the ruler when you scroll; tracks below "
                       "pass beneath it")
        act.triggered.connect(lambda: self._set_track_setting(
            i, "frozen", None if frozen else True))

        menu.addSection("File")
        from editbrowser.ui.platform import reveal_in_file_manager
        import platform as _platform

        from editbrowser.widgets import web_open as _wo

        _u = _wo.track_url(t)
        if _u:      # an online track has no file here to show (qian 2026-12-10)
            menu.addAction("Copy web address",
                           lambda u=_u: QApplication.clipboard().setText(u))
        else:
            reveal = ("Reveal in Finder" if _platform.system() == "Darwin"
                      else "Show in Explorer" if _platform.system() == "Windows"
                      else "Show in File Manager")
            menu.addAction(reveal, lambda p=Path(t.path): reveal_in_file_manager(p))
            menu.addAction("Copy file path",
                           lambda p=str(t.path): QApplication.clipboard().setText(p))
        if _u and "api.genome.ucsc.edu/getData/" not in _u:   # a file on the web: keep a copy here
            act = menu.addAction("Download to this computer…",
                                 lambda: _wo.download_track(self, i))
            act.setToolTip("Save the whole file (and its index) to a folder; the track "
                           "then reads that copy")
        selected = self._menu_targets(i)
        if len(selected) > 1:
            menu.addAction(f"Remove {len(selected)} tracks",
                           lambda: self._remove_tracks_undoable(selected))
        else:
            menu.addAction("Remove track", lambda: self._remove_tracks_undoable([i]))
        for w in t.warnings:
            if w.startswith("Nothing on "):
                continue          # the track itself says so; a long line widened the menu
            # a long note is cut, so the menu keeps its usual width
            act = menu.addAction(w if len(w) <= 60 else w[:57].rstrip() + "…")
            act.setEnabled(False)

    def _extract_insertions(self, i: int) -> None:
        """The inserted sequences of one read track's reads in the selected region (the
        Display > Insertions size applies) into <bam>_<chrom>_<start>-<end>_insertions.fa
        beside the BAM; then where it went, with a button to show it."""
        from PySide6.QtWidgets import QMessageBox, QPushButton

        from editbrowser.ui.platform import reveal_in_file_manager
        from editbrowser.widgets.file_conflict import confirm_existing_file_path
        from editbrowser.widgets.genome_tracks_view import INDEL_OVER, insertions_fasta

        c = self.canvas
        m = c.model
        sel = getattr(c, "region_sel", None)
        if m is None or sel is None or not 0 <= i < len(c.tracks):
            return
        t = c.tracks[i]
        a, b = int(sel[0]), int(sel[1])
        title = "Extract insertion sequences"
        if not t.tile_complete(m.ref_id, a, b):
            QMessageBox.information(self, title, "The reads here are still loading.\n\n"
                                    "Try again in a moment.")
            return
        over = max(0, int(getattr(c, "ins_over", INDEL_OVER) or 0)) \
            if getattr(c, "show_insertions", True) else 0
        items = [it for it, _y in c._placed(t, a, b)]
        text, n = insertions_fasta(items, m.ref_id, a, b, over)
        size = f" longer than {over} bp" if over else ""
        if not n:
            QMessageBox.information(self, title, f"No insertions{size} in the reads of "
                                    f"{t.name} in {m.ref_id}:{a + 1:,}-{b:,}.")
            return
        src = Path(t.path)
        safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in m.ref_id)
        proposed = src.with_name(f"{src.stem}_{safe}_{a + 1}-{b}_insertions.fa")
        target = confirm_existing_file_path(self, proposed, title=title,
                                            required_suffix=".fa")
        if target is None:
            return
        try:
            target.write_text(text, encoding="utf-8")
        except OSError as exc:
            QMessageBox.warning(self, title, f"Could not save {target.name}.\n\n{exc}")
            return
        self.fileWritten.emit(target)
        box = QMessageBox(self)
        box.setWindowTitle(title)          # (a title given to the constructor is lost on macOS)
        box.setText(f"Saved {n:,} insertion{'s' if n != 1 else ''}{size}.\n\n{target}")
        box.setStandardButtons(QMessageBox.StandardButton.Ok)
        import platform as _platform

        reveal = QPushButton("Reveal in Finder" if _platform.system() == "Darwin"
                             else "Show in folder")
        box.addButton(reveal, QMessageBox.ButtonRole.ActionRole)
        box.exec()
        if box.clickedButton() is reveal:
            reveal_in_file_manager(target)

    def _fill_color_menu(self, menu: QMenu, i: int) -> None:
        from PySide6.QtGui import QActionGroup

        from editbrowser.backends import alignment_style as style

        t = self.canvas.tracks[i]
        current = t.settings.get("color_by", style.COLOR_STRAND)
        group = QActionGroup(menu)
        by_rg = {style.COLOR_READ_GROUP, style.COLOR_SAMPLE, style.COLOR_LIBRARY}
        for value, label in style.COLOR_MODES:
            if value in (style.COLOR_FIRST_STRAND, style.COLOR_MAPQ, style.COLOR_READ_GROUP,
                         style.COLOR_TAG):
                menu.addSeparator()
            if value == style.COLOR_TAG:
                tag_name = t.settings.get("color_tag", "")
                label = f"Tag ({tag_name})…" if tag_name else "Tag…"
                act = menu.addAction(label, lambda: self._ask_color_tag(i))
            else:
                act = menu.addAction(label,
                                     lambda v=value: self._set_track_setting(i, "color_by", v))
            act.setCheckable(True)
            act.setChecked(current == value)
            group.addAction(act)
            if value in by_rg and not getattr(t, "read_groups", None):
                act.setToolTip("The file header has no read groups (@RG)")
        menu.setToolTipsVisible(True)

    def _fill_filter_menu(self, menu: QMenu, i: int) -> None:
        from editbrowser.backends import alignment_style as style

        t = self.canvas.tracks[i]
        for label, key in (("Duplicates", "hide_duplicates"), ("QC-failed", "hide_qcfail"),
                           ("Secondary", "hide_secondary"),
                           ("Supplementary", "hide_supplementary")):
            act = menu.addAction(label)
            act.setCheckable(True)
            act.setChecked(bool(t.settings.get(key, style.FILTER_DEFAULTS[key])))
            act.toggled.connect(lambda on, k=key: self._set_track_setting(i, k, bool(on)))
        menu.addSeparator()
        mq = int(t.settings.get("min_mapq", 0) or 0)
        menu.addAction(f"Below MAPQ {mq}…" if mq else "Below a MAPQ…",
                       lambda: self._ask_min_mapq(i))

    def _ask_min_mapq(self, i: int) -> None:
        from PySide6.QtWidgets import QInputDialog

        t = self.canvas.tracks[i]
        value, ok = QInputDialog.getInt(self, "Hide reads", "Hide reads with MAPQ below:",
                                        int(t.settings.get("min_mapq", 0) or 0), 0, 255)
        if ok:
            self._set_track_setting(i, "min_mapq", value)

    def _view_centre(self) -> int:
        span = self.canvas.visible_span()
        return (span[0] + span[1]) // 2 if span else 0

    def _fill_group_menu(self, menu: QMenu, i: int) -> None:
        from PySide6.QtGui import QActionGroup

        from editbrowser.backends import alignment_style as style

        t = self.canvas.tracks[i]
        current = t.settings.get("group_by", style.GROUP_NONE)
        group = QActionGroup(menu)
        for value, label in style.GROUP_MODES:
            if value in (style.COLOR_STRAND, style.COLOR_MAPQ, style.COLOR_TAG):
                menu.addSeparator()
            if value == style.COLOR_TAG:
                name = t.settings.get("group_tag", "")
                label = f"Tag ({name})…" if name else "Tag…"
                act = menu.addAction(label, lambda: self._ask_tag(i, "group_tag", "group_by"))
            else:
                act = menu.addAction(label,
                                     lambda v=value: self._set_track_setting(i, "group_by", v))
            act.setCheckable(True)
            act.setChecked(current == value)
            group.addAction(act)

    def _fill_sort_menu(self, menu: QMenu, i: int, bp: int) -> None:
        from editbrowser.backends import alignment_style as style

        t = self.canvas.tracks[i]
        for value, label in style.SORT_MODES:
            if value == style.COLOR_TAG:
                menu.addAction(label, lambda: self._ask_sort_tag(i, bp))
            else:
                menu.addAction(label, lambda v=value: self.sort_track(i, v, bp))
        if t.settings.get("sort"):
            menu.addSeparator()
            menu.addAction("Clear the sort", lambda: self._set_track_setting(i, "sort", None))

    def sort_track(self, i: int, by: str, bp: int | None = None, tag_name: str = "") -> None:
        """Sort the rows of track i (and any other selected tracks) by the reads over
        reference position bp (IGV's "Sort alignments by"); bp defaults to the middle
        of the view."""
        m = self.canvas.model
        if m is None:
            return
        spec = {"by": by, "pos": int(self._view_centre() if bp is None else bp),
                "ref": m.ref_id}
        if tag_name:
            spec["tag"] = tag_name
        for j in self._menu_targets(i):
            if self.canvas.tracks[j].kind != gt.KIND_ALIGNMENT:
                continue
            self.canvas.tracks[j].settings["sort"] = dict(spec)
        self.canvas._tracks_changed()
        self._remember_tracks()

    def _ask_sort_tag(self, i: int, bp: int) -> None:
        name = self._ask_tag_name("Sort by tag",
                                  self.canvas.tracks[i].settings.get("color_tag", "HP"))
        if name:
            self.sort_track(i, "tag", bp, name)

    def _ask_tag_name(self, title: str, default: str) -> str:
        from PySide6.QtWidgets import QInputDialog

        name, ok = QInputDialog.getText(self, title, "Two-letter SAM tag (e.g. HP, CB, XS):",
                                        text=default)
        name = name.strip()
        return name if ok and len(name) == 2 else ""

    def _menu_targets(self, i: int) -> list[int]:
        """Tracks a context-menu action should change: every selected track when the
        right-clicked one is in a multi-selection (same idea as Remove N tracks),
        otherwise just ``i``."""
        n = len(self.canvas.tracks)
        selected = [k for k in self.canvas.selected_tracks if 0 <= k < n]
        if len(selected) > 1 and i in selected:
            return list(selected)
        return [i] if 0 <= i < n else []

    def _ask_tag(self, i: int, tag_key: str, mode_key: str) -> None:
        t = self.canvas.tracks[i]
        name = self._ask_tag_name("Group by tag" if mode_key == "group_by" else "Colour by tag",
                                  t.settings.get(tag_key, "HP"))
        if name:
            for j in self._menu_targets(i):
                self.canvas.tracks[j].settings[tag_key] = name
            self._set_track_setting(i, mode_key, "tag")

    def _ask_color_tag(self, i: int) -> None:
        self._ask_tag(i, "color_tag", "color_by")

    def _set_track_setting(self, i: int, key: str, value) -> None:
        targets = self._menu_targets(i)
        if not targets:
            return
        if key == "sort_by":                # from the side panel: sort at the view middle
            if value:
                self.sort_track(i, value, tag_name=self.canvas.tracks[i].settings.get(
                    "color_tag", "") if value == "tag" else "")
            else:
                self._set_track_setting(i, "sort", None)
            return
        for j in targets:
            if value is None:
                self.canvas.tracks[j].settings.pop(key, None)
            else:
                self.canvas.tracks[j].settings[key] = value
        self.canvas._tracks_changed()
        self._remember_tracks()

    def _set_te_track(self, i: int, on: bool) -> None:
        """Track right-click › Transposable elements, on this track (or the selected
        ones): colours, colour key and the TE overlap check follow."""
        from editbrowser.backends import te_classes

        for j in self._menu_targets(i) or [i]:
            if 0 <= j < len(self.canvas.tracks) and \
                    te_classes.can_mark_te(self.canvas.tracks[j]):
                te_classes.set_te_track(self.canvas.tracks[j], on)
        self.canvas._tracks_changed()
        self._remember_tracks()

    def _set_compare_track(self, i: int, on: bool) -> None:
        """Track right-click › Compare with editing track, on this track (or the
        selected ones): the Curate card and the problem list follow."""
        from editbrowser.backends import other_models

        for j in self._menu_targets(i) or [i]:
            if 0 <= j < len(self.canvas.tracks) and \
                    other_models.can_compare(self.canvas.tracks[j]):
                other_models.set_compared(self.canvas.tracks[j], on)
        self._remember_tracks()
        genes = getattr(self, "genes", None)
        if genes is not None:
            try:
                genes.recheck()
                genes.refresh()
            except Exception:             # noqa: BLE001 - a Qt handler must not raise
                pass

    def _sync_track_inspector(self) -> None:
        insp = getattr(self, "_track_inspector", None)
        if insp is None:
            return
        insp.set_tracks(self.canvas.tracks)
        m = self.canvas.model
        browser = bool(m is not None and m.browser)
        self._sections["tracks"].setVisible(browser or bool(self.canvas.tracks))

    def _show_track_item(self, i: int, item, global_pos) -> None:
        from editbrowser.widgets.track_item_popup import TrackItemPopup

        # click details replace the hover card (both used the same figure-1 layout)
        self.canvas._hide_track_hover()
        t = self.canvas.tracks[i]
        m = self.canvas.model
        popup = TrackItemPopup(item, track_name=t.name, chrom=m.ref_id if m else "",
                               fetch=self._reference_fetcher(), parent=self)
        popup.show_at(global_pos)
        self._item_popup = popup

    def _reference_fetcher(self):
        """fetch(start, end) -> bases of the shown reference, or None when there are
        none (from the loaded sequence, else from the FASTA through its .fai)."""
        m = self.canvas.model
        if m is None:
            return None
        ref = m.reference or ""
        if len(ref) >= m.length > 0:
            return lambda s, e: ref[max(0, s):max(0, e)]
        entry = (getattr(self, "_fai", {}) or {}).get(m.ref_id)
        path = self._reference_fasta()
        if entry is None or path is None:
            return None
        return lambda s, e: gt.fetch_sequence(path, entry, max(0, s), max(0, e))

    # drag files from the file panel (or Finder) onto the view to add them as tracks

    def _primary_track_paths(self) -> set[Path]:
        """Paths that already have their main track. Splice-junction overlays share the
        BAM path but must not block adding the reads again after the BAM was removed."""
        return {Path(t.path) for t in self.canvas.tracks if t.kind != gt.KIND_JUNCTION}

    def _partition_new_tracks(self, paths: list[Path]) -> tuple[list[Path], list[Path]]:
        """Split into (not yet in the view, already present as a primary track)."""
        have = self._primary_track_paths()
        resolved = {}
        for h in have:
            try:
                resolved[h.resolve()] = h
            except OSError:
                resolved[h] = h
        fresh, dup = [], []
        seen: set[Path] = set()
        for raw in paths:
            p = Path(raw)
            if not p.is_file() or gt.track_kind_for(p) is None:
                continue
            try:
                key = p.resolve()
            except OSError:
                key = p
            if key in seen:
                continue
            seen.add(key)
            if p in have or key in resolved:
                dup.append(p)
            else:
                fresh.append(p)
        return fresh, dup

    def _warn_tracks_already_added(self, paths: list[Path]) -> None:
        if not paths:
            return
        from PySide6.QtWidgets import QMessageBox

        names = "\n".join(f"• {p.name}" for p in paths)
        one = len(paths) == 1
        QMessageBox.warning(
            self, "Add tracks",
            f"{'This file is' if one else 'These files are'} already open.\n\n{names}")

    def _drop_candidate_paths(self, mime) -> list[Path]:
        if not mime.hasUrls() or self.canvas.model is None or not self._data.get("contigs"):
            return []
        return [Path(u.toLocalFile()) for u in mime.urls()
                if u.isLocalFile() and Path(u.toLocalFile()).is_file()
                and gt.track_kind_for(Path(u.toLocalFile())) is not None]

    def _dropped_tracks(self, mime) -> list[Path]:
        """New track files from a drop (duplicates left out). Kept for callers/tests."""
        fresh, _dup = self._partition_new_tracks(self._drop_candidate_paths(mime))
        return fresh

    def dragEnterEvent(self, event) -> None:  # noqa: N802
        if self._drop_candidate_paths(event.mimeData()):
            event.acceptProposedAction()
        else:
            super().dragEnterEvent(event)

    def dragMoveEvent(self, event) -> None:  # noqa: N802
        if self._drop_candidate_paths(event.mimeData()):
            event.acceptProposedAction()
        else:
            super().dragMoveEvent(event)

    def dropEvent(self, event) -> None:  # noqa: N802
        paths = self._drop_candidate_paths(event.mimeData())
        if not paths:
            super().dropEvent(event)
            return
        event.acceptProposedAction()
        fresh, dup = self._partition_new_tracks(paths)
        if dup:
            self._warn_tracks_already_added(dup)
        if fresh:
            self.genes.add_files(fresh)

    def _track_menu(self, i: int, global_pos) -> None:
        # right-click outside the selection: that track alone; inside: keep the set
        if i not in self.canvas.selected_tracks:
            self.canvas.set_selected_track(i)
        menu = QMenu(self)
        if not self.genes.fill_context_menu(menu, i):
            self._fill_track_menu(menu, i)
        # the track the menu is for stays highlighted while it is open
        self.canvas.set_menu_track(i)
        try:
            menu.exec(global_pos)
        finally:
            self.canvas.set_menu_track(None)

    def _add_track_dialog(self) -> None:
        from PySide6.QtWidgets import QFileDialog

        start = str(self._path.parent) if self._path else ""
        files, _f = QFileDialog.getOpenFileNames(
            self, "Add tracks", start,
            "Track files (*.gff *.gff3 *.gtf *.bed *.vcf *.gz *.paf *.sam *.bam *.cram "
            "*.bw *.bigwig *.bb *.bigbed *.bigGenePred *.bigNarrowPeak "
            "*.gb *.gbk *.gbff *.genbank "
            "*.bedgraph *.bdg *.narrowPeak *.broadPeak *.gappedPeak *.bedmethyl *.cov "
            "*.maf *.out *.tabular *.outfmt6 *.m8 *.blast *.blastn *.tsv *.txt *.tab);;"
            "bigBed, bigGenePred, bigNarrowPeak (*.bb *.bigbed *.bigGenePred "
            "*.bigNarrowPeak);;GenBank (*.gb *.gbk *.gbff *.genbank *.gz);;"
            "RepeatMasker (*.out *.out.gz *.tabular);;All files (*)")
        if files:
            self.genes.add_files([Path(f) for f in files])

    def _load_tracks(self, paths: list[Path], settings: list[dict] | None = None, *,
                     remember: bool = True, offer_coverage: bool | None = None) -> None:
        """Read track files off the UI thread (a large PAF / SAM takes seconds).

        ``offer_coverage`` is kept for callers; nothing is asked any more: "Show
        coverage" builds the coverage bigWig (and junction BED) when it is needed.

        BAM/SAM without an index: ask to sort·index (with a progress dialog), then
        open the track.
        """
        if not paths:
            return
        settings = settings or [{} for _ in paths]
        ask_cov = remember if offer_coverage is None else offer_coverage
        paths = [Path(p) for p in paths]
        from editbrowser.backends import samtools_cli as st

        can_prep = bool(gt.pysam_available() or st.windows_samtools())
        need_i = [i for i, p in enumerate(paths)
                  if can_prep and st.needs_index_prep(p)]
        if need_i:
            if ask_cov:
                # user added files: confirm before writing .sorted.bam / .bai
                if not self._ask_index_alignments([paths[i] for i in need_i]):
                    from PySide6.QtWidgets import QMessageBox

                    QMessageBox.information(
                        self, "Add tracks",
                        "The alignments were not added.\n\nEditBrowser needs sorted, "
                        "indexed BAM files. Convert them with Tools › samtools, or add "
                        "them again and choose Convert.")
                    # still load any files that do not need prep
                    keep = [i for i in range(len(paths)) if i not in set(need_i)]
                    if not keep:
                        return
                    paths = [paths[i] for i in keep]
                    settings = [settings[i] for i in keep]
                else:
                    self._index_then_load(paths, settings, need_i,
                                         remember=remember, offer_coverage=ask_cov)
                    return
            else:
                # session restore: prepare quietly with the same progress UI
                self._index_then_load(paths, settings, need_i,
                                     remember=remember, offer_coverage=False)
                return
        self._open_track_files(paths, settings, remember=remember, offer_coverage=ask_cov)

    def _ask_index_alignments(self, paths: list[Path]) -> bool:
        """Ask whether to convert / sort / index BAMs or SAMs that lack an index."""
        from PySide6.QtWidgets import QMessageBox

        if len(paths) == 1:
            listed = paths[0].name
            who = "this alignment"
        else:
            listed = "\n".join(p.name for p in paths[:8])
            if len(paths) > 8:
                listed += f"\nand {len(paths) - 8} more"
            who = f"{len(paths)} alignments"
        from editbrowser.backends import samtools_cli as st

        convert = any(st.needs_conversion(p) for p in paths)
        box = QMessageBox(self)
        if convert:
            box.setWindowTitle("Convert to BAM")
            box.setText(f"Convert {who} to BAM before opening?")
            extra = (
                "A BAM file scrolls and zooms much faster than SAM or CRAM, even at "
                "very high depth.\n\n"
                f"{listed}\n\n"
                "Each file is converted once, to a sorted, indexed <name>.sorted.bam "
                "beside it. The original file is not changed.")
            label = "Convert to BAM"
        else:
            box.setWindowTitle("Sort and index")
            box.setText(f"Sort and index {who} before opening?")
            extra = (
                "EditBrowser needs coordinate-sorted, indexed BAM files.\n\n"
                f"{listed}\n\n"
                "An unsorted file is saved as <name>.sorted.bam beside the original. "
                "A sorted file only gets its index.")
            label = "Sort and index"
        box.setInformativeText(extra)
        yes = box.addButton(label, QMessageBox.ButtonRole.AcceptRole)
        box.addButton("Cancel", QMessageBox.ButtonRole.RejectRole)
        box.exec()
        return box.clickedButton() is yes

    def _index_progress_dialog(self) -> QDialog:
        """Same look as coverage indexing: fixed width, file + status + bar."""
        return self._status_progress_dialog(
            "Sort and index", "Sorting and indexing alignments")

    def _track_load_progress_dialog(self) -> QDialog:
        return self._status_progress_dialog(
            "Loading tracks", "Opening track files")

    def _index_then_load(self, paths: list[Path], settings: list[dict],
                        need_i: list[int], *, remember: bool,
                        offer_coverage: bool) -> None:
        """Run convert/sort/index with progress, then open the tracks."""
        from PySide6.QtCore import QThread

        from editbrowser.backends import samtools_cli as st

        paths = list(paths)
        settings = list(settings)
        jobs = [(i, paths[i]) for i in need_i]
        reference = self._reference_fasta()      # a CRAM is decoded against it
        n_jobs = len(jobs)
        dlg = self._index_progress_dialog()
        dlg.show()

        class _Idx(QThread):
            done = Signal(object, object)   # list[Path|None] aligned to jobs, errors
            tick = Signal(str, str, float)  # file, status, overall 0..1

            def __init__(self_inner) -> None:
                super().__init__()
                self_inner._cancel = False

            def cancel(self_inner) -> None:
                self_inner._cancel = True

            def run(self_inner) -> None:
                out: list = []
                errors: list[str] = []
                for k, (_i, src) in enumerate(jobs):
                    if self_inner._cancel:
                        out.append(None)
                        errors.append("Cancelled.")
                        break
                    base = k / max(1, n_jobs)
                    span = 1.0 / max(1, n_jobs)
                    name = Path(src).name
                    self_inner.tick.emit(name, "Starting…", base)

                    def on_prog(msg: str, b=base, s=span, fname=name) -> None:
                        step = 0.35
                        if msg.lower().startswith("sort"):
                            step = 0.7
                        elif msg.lower().startswith("index"):
                            step = 0.95
                        self_inner.tick.emit(fname, msg, b + s * step)

                    try:
                        out.append(st.ensure_indexed_bam(src, progress=on_prog,
                                                         reference_fasta=reference))
                        self_inner.tick.emit(name, "Done", base + span)
                    except Exception as exc:  # noqa: BLE001 - run() must not raise (a cancel too)
                        out.append(None)
                        errors.append(f"{name}: {exc}")
                        if self_inner._cancel:
                            break
                self_inner.done.emit(out, errors)

        job = _Idx()
        self._index_job = job

        def on_tick(fname: str, status: str, frac: float) -> None:
            if dlg._canceled:  # noqa: SLF001
                job.cancel()
                return
            if fname:
                dlg._file_lbl.setText(fname)  # noqa: SLF001
            dlg._chrom_lbl.setText(status)  # noqa: SLF001
            pct = max(0, min(100, int(round(frac * 100))))
            dlg._pct_lbl.setText(f"{pct}%")  # noqa: SLF001
            dlg._bar.setValue(max(0, min(1000, int(round(frac * 1000)))))  # noqa: SLF001

        def finished(results: list, errors: list) -> None:
            dlg.close()
            dlg.deleteLater()
            for (i, _src), got in zip(jobs, results):
                if got is not None:
                    paths[i] = Path(got)
            failed = {i for (i, _), r in zip(jobs, results) if r is None}
            keep = [i for i in range(len(paths)) if i not in failed]
            if errors:
                from PySide6.QtWidgets import QMessageBox

                QMessageBox.warning(self, "Sort and index", "\n\n".join(errors))
            if not keep:
                return
            self._open_track_files([paths[i] for i in keep],
                                  [settings[i] for i in keep],
                                  remember=remember, offer_coverage=offer_coverage)

        job.tick.connect(on_tick)
        job.done.connect(finished)
        dlg._cancel_btn.clicked.connect(job.cancel)  # noqa: SLF001
        job.finished.connect(job.deleteLater)
        job.start()

    def _open_track_files(self, paths: list[Path], settings: list[dict], *,
                          remember: bool, offer_coverage: bool) -> None:
        """Background ``open_track`` for paths that are ready to display."""
        from PySide6.QtCore import QThread

        names = self._reference_names()
        ref = self._reference_fasta()
        n_files = max(1, len(paths))
        dlg = self._track_load_progress_dialog()
        dlg.show()

        class _Loader(QThread):
            done = Signal(list, list)
            tick = Signal(str, str, float)  # file, status, overall 0..1

            def __init__(self_inner, parent=None) -> None:
                super().__init__(parent)
                self_inner._cancel = False

            def cancel(self_inner) -> None:
                self_inner._cancel = True

            def run(self_inner) -> None:
                ok, errors = [], []
                for i, (pth, st) in enumerate(zip(paths, settings)):
                    if self_inner._cancel:
                        errors.append(f"{Path(pth).name}: Cancelled.")
                        break
                    base = i / n_files
                    span = 1.0 / n_files
                    name = Path(pth).name
                    self_inner.tick.emit(name, "Opening…", base)

                    def on_prog(status: str, frac: float, b=base, s=span,
                                fname=name) -> None:
                        self_inner.tick.emit(fname, status, b + s * max(0.0, min(1.0, frac)))

                    try:
                        got = gt.open_track(
                            pth, reference_names=names, reference_fasta=ref,
                            settings=st, progress=on_prog,
                            cancel=lambda: self_inner._cancel)
                        ok.append(got)
                        # a methylation file added by hand: a track per context
                        more = getattr(got, "more_tracks", None)
                        if more is not None and "context" not in (st or {}):
                            ok.extend(more())
                        self_inner.tick.emit(name, "Done", base + span)
                    except Exception as exc:  # noqa: BLE001 - run() must not raise (a cancel too)
                        if str(exc) == "Cancelled." or self_inner._cancel:
                            errors.append(f"{name}: Cancelled.")
                            break
                        errors.append(f"{name}: {exc}")
                self_inner.done.emit(ok, errors)

        loader = _Loader(self)
        self._track_loader = loader
        self._tracks_btn.setText("Loading…")
        self._tracks_btn.setEnabled(False)

        def on_tick(fname: str, status: str, frac: float) -> None:
            if dlg._canceled:  # noqa: SLF001
                loader.cancel()
                return
            if fname:
                dlg._file_lbl.setText(fname)  # noqa: SLF001
            dlg._chrom_lbl.setText(status)  # noqa: SLF001
            pct = max(0, min(100, int(round(frac * 100))))
            dlg._pct_lbl.setText(f"{pct}%")  # noqa: SLF001
            dlg._bar.setValue(max(0, min(1000, int(round(frac * 1000)))))  # noqa: SLF001

        def finished(ok: list, errors: list) -> None:
            self._tracks_btn.setText("Tracks ▾")
            self._tracks_btn.setEnabled(True)
            # the tracks go in together: one redraw and one side panel update, not
            # one per track (each remade the Tracks list and asked every track for
            # the gene in the middle)
            self.canvas.blockSignals(True)
            try:
                self._add_loaded_tracks(ok, remember)
            finally:
                self.canvas.blockSignals(False)
            if ok or not remember:
                self.canvas._tracks_changed()
            if remember:
                self._remember_tracks()
            self.genes.refresh()
            # cancel is expected; only show real open failures
            real_errors = [e for e in errors if not e.endswith(": Cancelled.")]
            if real_errors:
                dlg.close()
                dlg.deleteLater()
                from PySide6.QtWidgets import QMessageBox

                QMessageBox.warning(self, "Add tracks", "\n\n".join(real_errors))
                return
            self._show_feature_reading(dlg)

        loader.tick.connect(on_tick)
        loader.done.connect(finished)
        dlg._cancel_btn.clicked.connect(loader.cancel)  # noqa: SLF001
        loader.finished.connect(loader.deleteLater)
        loader.start()

    def _show_feature_reading(self, dlg) -> None:
        """After the files open, online feature tracks still read the sequence in
        view on worker threads (a big RepeatMasker track takes seconds). The same
        progress window stays up, its bar moving, until they are in, so a start
        never looks stuck; Close only hides it (the reading goes on)."""
        from PySide6.QtCore import QTimer

        def reading() -> list:
            m = self.canvas.model
            if m is None:
                return []
            out = []
            for t in list(self.canvas.tracks):
                fn = getattr(t, "reading", None)
                try:
                    if callable(fn) and fn(m.ref_id):
                        out.append(t)
                except Exception:  # noqa: BLE001 - a track that cannot say is not waited for
                    pass
            return out

        def close() -> None:
            timer = getattr(dlg, "_reading_timer", None)
            if timer is not None:
                timer.stop()
            dlg.close()
            dlg.deleteLater()

        try:
            left = reading()
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            left = []
        if not left:
            close()
            return
        total = [len(left)]
        dlg._canceled = False  # noqa: SLF001
        dlg._cancel_btn.setText("Close")  # noqa: SLF001
        dlg._cancel_btn.setEnabled(True)  # noqa: SLF001
        dlg._bar.setRange(0, 0)  # noqa: SLF001 - moving: how long a track takes is unknown

        def tick() -> None:
            try:
                now = [] if dlg._canceled else reading()  # noqa: SLF001
                if not now:
                    close()
                    return
                total[0] = max(total[0], len(now))
                m = self.canvas.model
                name = now[0].name
                more = f" and {len(now) - 1} more" if len(now) > 1 else ""
                dlg._file_lbl.setText(name + more)  # noqa: SLF001
                dlg._file_lbl.show()  # noqa: SLF001
                dlg._chrom_lbl.setText(  # noqa: SLF001
                    f"Reading features on {m.ref_id}" if m is not None
                    else "Reading features")
                dlg._pct_lbl.setText(  # noqa: SLF001
                    f"{total[0] - len(now)} of {total[0]} tracks")
            except Exception:  # noqa: BLE001 - Qt handlers must not raise
                close()

        timer = QTimer(dlg)
        timer.setInterval(150)
        timer.timeout.connect(tick)
        dlg._reading_timer = timer  # noqa: SLF001
        tick()
        timer.start()

    def _add_loaded_tracks(self, ok: list, remember: bool) -> None:
        """Opened tracks into the view (and older sessions' coverage tracks)."""
        for t in ok:
            self.canvas.add_track(t, above_reads=remember)
            # New BAM/SAM from the UI: coverage is its own track by default.
            # Session restore already lists coverage entries — do not double-add.
            if (remember and _is_reads_track(t)
                    and t.settings.get("show_coverage", True)
                    and not self._has_coverage_track(t)):
                self._insert_coverage_track(t)
            # an online feature track reads its sequences in the background: the
            # sequence names say whether it has anything here
            custom = t.kind in (gt.KIND_SIGNAL, gt.KIND_VARIANT, gt.KIND_JUNCTION,
                                gt.KIND_COVERAGE) or callable(getattr(t, "reading", None))
            if self.canvas.model is not None and t.chrom_names() and (
                    t.resolve(self.canvas.model.ref_id) is None if custom
                    else not t.count(self.canvas.model.ref_id)):
                t.warnings.append(f"Nothing on {self.canvas.model.ref_id} (the file names: "
                                  + ", ".join(t.chrom_names()[:5]) + ")")
        # Older sessions: BAMs without a coverage track get one (default on),
        # unless the user turned coverage off (show_coverage: false).
        # A grey coverage track of an indexed BAM saved earlier becomes its
        # coverage bigWig (when built; else it goes: "Show coverage" builds it).
        if not remember:
            for t in list(self.canvas.tracks):
                if (_is_reads_track(t)
                        and t.settings.get("show_coverage", True)
                        and (not self._has_coverage_track(t)
                             or (isinstance(t, gt.IndexedBamTrack)
                                 and self._coverage_bw_track(t) is None))):
                    self._insert_coverage_track(t)

    def _set_track_mode(self, i: int, mode: str) -> None:
        from editbrowser.widgets.genome_tracks_view import MODE_COLLAPSED

        for j in self._menu_targets(i):
            t = self.canvas.tracks[j]
            if mode == MODE_COLLAPSED and t.kind in (
                    gt.KIND_ANNOTATION, gt.KIND_VARIANT, gt.KIND_SIGNAL, gt.KIND_JUNCTION):
                continue
            t.settings["mode"] = mode
        self.canvas._tracks_changed()
        self._remember_tracks()

    def _set_track_rows(self, i: int, n: int) -> None:
        for j in self._menu_targets(i):
            self.canvas.tracks[j].settings["max_rows"] = n
        self.canvas._tracks_changed()
        self._remember_tracks()

    def save_image(self, path: str | Path | None = None) -> Path | None:
        """File > Export Image…: the browser view as PNG, PDF or SVG."""
        from editbrowser.widgets.image_export import ask_image_path

        c = self.canvas
        if c.model is None:
            return None
        if path is None:
            span = c.visible_span() or (0, 0)
            path = ask_image_path(self, f"{c.model.ref_id}_{span[0] + 1}-{span[1]}")
            if path is None:
                return None
        try:
            return c.save_image(Path(path))
        except OSError as exc:
            from PySide6.QtWidgets import QMessageBox

            QMessageBox.warning(self, "Export image", str(exc))
            return None

    def _fill_junction_menu(self, menu: QMenu, i: int) -> None:
        t = self.canvas.tracks[i]
        least = menu.addMenu("Junctions with at least")
        cur = int(t.settings.get("min_junction", 1))
        for n in (1, 2, 5, 10, 20, 50):
            act = least.addAction(f"{n} read{'s' if n > 1 else ''}",
                                  lambda n=n: self._set_track_setting(i, "min_junction", n))
            act.setCheckable(True)
            act.setChecked(cur == n)
        menu.addSeparator()

    def _toggle_junction_track(self, i: int, on: bool) -> None:
        """Add (just above each alignment track) or remove its splice junction track."""
        targets = [j for j in self._menu_targets(i)
                   if self.canvas.tracks[j].kind == gt.KIND_ALIGNMENT]
        if not targets:
            return
        if on:
            for j in sorted(targets, reverse=True):
                t = self.canvas.tracks[j]
                if any(x.kind == gt.KIND_JUNCTION and x.path == t.path
                       for x in self.canvas.tracks):
                    continue
                self.canvas.tracks.insert(j, gt.JunctionTrack(t.path, source=t))
            self.canvas._tracks_changed()
        else:
            paths = {self.canvas.tracks[j].path for j in targets}
            for k in reversed(range(len(self.canvas.tracks))):
                x = self.canvas.tracks[k]
                if x.kind == gt.KIND_JUNCTION and x.path in paths:
                    del self.canvas.tracks[k]
            self.canvas._tracks_changed()
        self._remember_tracks()

    def _coverage_bw_track(self, t):
        """The bigWig track showing indexed BAM ``t``'s coverage (``<name>_rv.bw``)."""
        names = {gt.bam_bigwig_path(t.path), Path(t.path).with_name(Path(t.path).name + ".bw")}
        return next((x for x in self.canvas.tracks
                     if x.kind == gt.KIND_SIGNAL and Path(x.path) in names), None)

    def _has_coverage_track(self, t) -> bool:
        return (self._coverage_bw_track(t) is not None
                or any(x.kind == gt.KIND_COVERAGE and x.path == t.path
                       for x in self.canvas.tracks))

    def _insert_coverage_track(self, t) -> bool:
        """Show alignment track ``t``'s coverage just above it. An indexed BAM shows
        its coverage bigWig (``<name>_rv.bw``) as a bigWig track, the height of the
        old grey coverage track, linear or log; False when that file is not built
        yet (the caller builds it). A SAM / unindexed BAM keeps the grey track
        drawn from its reads."""
        from editbrowser.widgets.genome_tracks_view import COVERAGE_H, DEFAULT_COVERAGE_SCALE

        if t.kind != gt.KIND_ALIGNMENT:
            return False
        scale = t.settings.get(
            "coverage_scale",
            getattr(self.canvas, "coverage_scale_default", DEFAULT_COVERAGE_SCALE))
        if isinstance(t, gt.IndexedBamTrack):
            for k in reversed(range(len(self.canvas.tracks))):   # no grey track
                x = self.canvas.tracks[k]
                if x.kind == gt.KIND_COVERAGE and x.path == t.path:
                    del self.canvas.tracks[k]
            if self._coverage_bw_track(t) is not None:
                t.settings["show_coverage"] = True
                return True
            cov = getattr(t, "_cov_cache", None)
            src = getattr(cov, "source", None)
            if src is None:
                return False
            try:
                bw = gt.open_track(Path(src))
            except gt.TrackError:
                return False
            bw.settings["height"] = COVERAGE_H
            bw.settings["coverage_scale"] = scale
            t.settings["show_coverage"] = True
            at = next((i for i, x in enumerate(self.canvas.tracks) if x is t),
                      len(self.canvas.tracks))
            self.canvas.tracks.insert(at, bw)
            return True
        if any(x.kind == gt.KIND_COVERAGE and x.path == t.path for x in self.canvas.tracks):
            return True
        cov = gt.CoverageTrack(t.path, source=t)
        cov.settings["coverage_scale"] = scale
        t.settings["show_coverage"] = True
        at = next((i for i, x in enumerate(self.canvas.tracks) if x is t),
                  len(self.canvas.tracks))
        self.canvas.tracks.insert(at, cov)
        return True

    def _coverage_off_for_paths(self, paths: set) -> None:
        """Remember that coverage was removed for these BAMs (no strip, no auto-add)."""
        for x in self.canvas.tracks:
            if x.kind == gt.KIND_ALIGNMENT and x.path in paths:
                x.settings["show_coverage"] = False

    def _toggle_coverage_track(self, i: int, on: bool) -> None:
        """Add (just above each BAM) or remove its standalone coverage track."""
        targets = [j for j in self._menu_targets(i)
                   if self.canvas.tracks[j].kind == gt.KIND_ALIGNMENT]
        if not targets:
            return
        if on:
            # the coverage bigWig is loaded; not built yet: built now (progress
            # dialog), and its track appears when it is done
            need = []
            for t in [self.canvas.tracks[j] for j in targets]:
                if not self._insert_coverage_track(t):
                    t.settings["show_coverage"] = True
                    need.append(t)
            self.canvas._tracks_changed()
            if need:
                self._build_coverage_indices(
                    [k for k, x in enumerate(self.canvas.tracks) if x in need])
        else:
            paths = {self.canvas.tracks[j].path for j in targets}
            bws = {id(self._coverage_bw_track(self.canvas.tracks[j])) for j in targets}
            for k in reversed(range(len(self.canvas.tracks))):
                x = self.canvas.tracks[k]
                if (x.kind == gt.KIND_COVERAGE and x.path in paths) or id(x) in bws:
                    del self.canvas.tracks[k]
            self._coverage_off_for_paths(paths)
            self.canvas._tracks_changed()
        self._remember_tracks()

    def _fill_coverage_menu(self, menu: QMenu, i: int) -> None:
        """Standalone coverage track: log/linear scale (same as Display > Coverage)."""
        from editbrowser.widgets.genome_tracks_view import DEFAULT_COVERAGE_SCALE

        t = self.canvas.tracks[i]
        cov_scale = menu.addMenu("Coverage scale")
        cur = t.settings.get("coverage_scale", DEFAULT_COVERAGE_SCALE)
        for label, value in (("Linear (real depth)", "linear"), ("Log", "log")):
            act = cov_scale.addAction(
                label, lambda v=value: self._set_track_setting(i, "coverage_scale", v))
            act.setCheckable(True)
            act.setChecked(cur == value)
        menu.addSeparator()

    def _fill_signal_menu(self, menu: QMenu, i: int) -> None:
        """bigWig / bedGraph: the data range (fitted to the view, or fixed) and colour."""
        from editbrowser.widgets import signal_extras

        t = self.canvas.tracks[i]
        rng = menu.addMenu("Data range")
        # own autoscale, shared with other signal tracks (ChIP vs input), or fixed
        signal_extras.fill_range_menu(self, rng, i)
        scale = menu.addMenu("Scale")
        cur = t.settings.get("coverage_scale", "linear")
        for label, value in (("Linear", "linear"), ("Log", "log")):
            act = scale.addAction(
                label, lambda v=value: self._set_track_setting(i, "coverage_scale", v))
            act.setCheckable(True)
            act.setChecked(cur == value)
        if isinstance(t, gt.BigWigTrack):
            # a zoomed-out pixel covers many values: the highest keeps peaks (coverage,
            # ChIP), the mean suits values along the sequence (GC percent)
            how = menu.addMenu("Zoomed out, each pixel shows")
            cur = t.summary()
            for label, value in (("Highest value", "max"), ("Mean", "mean")):
                act = how.addAction(
                    label, lambda v=value: self._set_track_setting(i, "summary", v))
                act.setCheckable(True)
                act.setChecked(cur == value)
        signal_extras.fill_overlay_menu(self, menu, i)
        self._fill_shares_menu(menu, i)

    def _fill_shares_menu(self, menu: QMenu, i: int) -> None:
        """A BAM's coverage track: colour the bars by the share of reads that differ
        from the reference, or of 5mC calls that are methylated (qian 2026-12-14).
        Any other bigWig holds one number per base, so the item is grey there."""
        from editbrowser.backends import read_shares as rsh

        t = self.canvas.tracks[i]
        if not isinstance(t, gt.BigWigTrack):
            return
        menu.setToolTipsVisible(True)
        bam = rsh.bam_for_coverage(t.path) if gt.is_bam_coverage_bigwig(t) else None
        if bam is None:
            act = menu.addAction("Colour the coverage by")
            act.setEnabled(False)
            act.setToolTip("Only for the coverage of a BAM file (Show coverage on a "
                           "read track), with the BAM beside it: a bigWig alone holds "
                           "one number per base")
            return
        sub = menu.addMenu("Colour the coverage by")
        sub.setToolTipsVisible(True)
        cur = str(t.settings.get("shares") or "")
        m = self.canvas.model
        sh = rsh.get(bam, m.ref_id, build=False) if m is not None else None
        for label, value in (("Depth only", ""), ("Mismatches", rsh.MISMATCH),
                             ("Methylated C (5mC)", rsh.METHYL)):
            act = sub.addAction(label, lambda v=value: self._set_track_setting(
                i, "shares", v or None))
            act.setCheckable(True)
            act.setChecked(cur == value)
            if value == rsh.MISMATCH:
                act.setToolTip("At each base, the share of reads that differ from the "
                               "genome, coloured by the base they show (bases where "
                               f"{rsh.MIN_SHARE:.0%} or more of the reads differ). "
                               "Counted once per sequence and kept beside the BAM")
            elif value == rsh.METHYL:
                if sh is not None and not sh.mod_reads:
                    act.setEnabled(cur == value)
                    act.setToolTip("These reads have no base modification tags "
                                   "(MM and ML), so there are no 5mC calls")
                else:
                    act.setToolTip("At each C, the share of 5mC calls in the reads "
                                   "(MM and ML tags) that say methylated (50% or more): "
                                   "red part methylated, blue part not")
        menu.addAction("Colour…", lambda: self._ask_signal_color(i))
        menu.addSeparator()

    def _set_signal_range(self, i: int, rng: tuple[float, float] | None) -> None:
        t = self.canvas.tracks[i]
        if rng is None:
            t.settings.pop("range_min", None)
            t.settings.pop("range_max", None)
            t.settings.pop("scale_group", None)
        else:
            t.settings["range_min"], t.settings["range_max"] = float(rng[0]), float(rng[1])
        self.canvas._tracks_changed()
        self._remember_tracks()

    def _ask_signal_range(self, i: int) -> None:
        from PySide6.QtWidgets import QInputDialog

        t = self.canvas.tracks[i]
        lo, hi = getattr(self.canvas, "_signal_range", {}).get(id(t), (0.0, 1.0))
        hi, ok = QInputDialog.getDouble(self, "Data range", f"{t.name}: highest value",
                                        float(t.settings.get("range_max", hi)),
                                        -1e12, 1e12, 3)
        if not ok:
            return
        lo, ok = QInputDialog.getDouble(self, "Data range", f"{t.name}: lowest value",
                                        float(t.settings.get("range_min", min(0.0, lo))),
                                        -1e12, 1e12, 3)
        if ok and hi > lo:
            self._set_signal_range(i, (lo, hi))

    def _ask_signal_color(self, i: int) -> None:
        from PySide6.QtGui import QColor
        from PySide6.QtWidgets import QColorDialog

        from editbrowser.widgets.genome_tracks_view import SIGNAL_COLOR

        t = self.canvas.tracks[i]
        c = QColorDialog.getColor(QColor(t.settings.get("color", SIGNAL_COLOR)), self,
                                  f"Colour of {t.name}")
        if c.isValid():
            self._set_track_setting(i, "color", c.name())

    def _set_track_height(self, i: int, px: int | str | None) -> None:
        for j in self._menu_targets(i):
            self.canvas.set_track_height(j, px)
        self._remember_tracks()

    def _set_blast_side(self, i: int, side: str) -> None:
        old = self.canvas.tracks[i]
        try:
            new = gt.BlastTrack(old.path, genome_side=side)
        except gt.TrackError as exc:
            from editbrowser.widgets.track_item_popup import show_tooltip_card

            show_tooltip_card(self, self.mapToGlobal(self.rect().center()), str(exc))
            return
        new.settings = dict(old.settings, genome_side=side)
        self.canvas.tracks[i] = new
        self.canvas._tracks_changed()
        self._remember_tracks()

    def _remove_track(self, i: int) -> None:
        self._remove_tracks([i])

    def _remove_tracks(self, indices) -> None:
        """Remove one or more tracks (selection, Delete, or the track menu)."""
        idxs = sorted({int(i) for i in indices if 0 <= int(i) < len(self.canvas.tracks)})
        if not idxs:
            return
        # Removing only the coverage track: keep BAM, remember coverage is off
        # (do not bring the old embedded strip back onto the reads).
        cov_only = {self.canvas.tracks[i].path for i in idxs
                    if self.canvas.tracks[i].kind == gt.KIND_COVERAGE}
        gone = {id(self.canvas.tracks[i]) for i in idxs}
        cov_only |= {x.path for x in self.canvas.tracks if x.kind == gt.KIND_ALIGNMENT
                     and id(self._coverage_bw_track(x)) in gone}
        bam_also = {self.canvas.tracks[i].path for i in idxs
                    if self.canvas.tracks[i].kind == gt.KIND_ALIGNMENT}
        cov_only -= bam_also
        for i in idxs:
            self.genes.save_track(self.canvas.tracks[i])
        if cov_only:
            self._coverage_off_for_paths(cov_only)
        self.canvas.remove_tracks(idxs)
        self._remember_tracks()
        self.genes.refresh()

    def _remove_all_tracks(self) -> None:
        """Tracks › Remove all tracks: asked first, and undone with Undo (the notice
        under the tracks, or the Tracks menu) (qian 2026-11-30)."""
        from PySide6.QtWidgets import QMessageBox

        n = len(self.canvas.tracks)
        if not n:
            return
        box = QMessageBox(self)
        box.setWindowTitle("Remove all tracks")
        box.setText(f"Remove all {n} tracks from this view?" if n > 1
                    else "Remove the track from this view?")
        box.setInformativeText("The files are not changed. You can bring the tracks "
                               "back with Undo right after.")
        yes = box.addButton("Remove all", QMessageBox.ButtonRole.AcceptRole)
        box.addButton("Cancel", QMessageBox.ButtonRole.RejectRole)
        box.exec()
        if box.clickedButton() is not yes:
            return
        before = self._track_undo_state()
        self.genes.save_all()
        self.canvas.set_tracks([])
        self.canvas.selected_tracks = []
        self._remember_tracks()
        self.genes.refresh()
        self._offer_track_undo(before)

    # Undo a removal: the removed tracks (the same open objects) go back where they
    # were, with the settings a removal changed (coverage off). Kept until the next
    # removal or another genome.

    def _remove_tracks_undoable(self, indices) -> None:
        """A removal the user asked for (Delete, the track menu): it can be undone."""
        before = self._track_undo_state()
        self._remove_tracks(indices)
        self._offer_track_undo(before)

    def _track_undo_state(self):
        m = self.canvas.model
        return (list(self.canvas.tracks), {id(t): dict(t.settings) for t in self.canvas.tracks},
                m.ref_id if m is not None else None, self._path)

    def _offer_track_undo(self, before) -> None:
        tracks, settings, _ref, path = before
        now = {id(t) for t in self.canvas.tracks}
        gone = [(i, t) for i, t in enumerate(tracks) if id(t) not in now]
        if not gone:
            return
        self._track_undo = (gone, settings, path)
        n = len(gone)
        what = f'"{gone[0][1].name}"' if n == 1 else f"{n} tracks"
        self._show_undo_notice(f"Removed {what}")

    def _track_undo_text(self) -> str:
        got = getattr(self, "_track_undo", None)
        if not got or got[2] != self._path:
            return ""
        n = len(got[0])
        return "Undo remove track" if n == 1 else f"Undo remove {n} tracks"

    def _undo_track_removal(self) -> None:
        got = getattr(self, "_track_undo", None)
        self._track_undo = None
        self._hide_undo_notice()
        if not got or got[2] != self._path:
            return
        gone, settings, _path = got
        tracks = list(self.canvas.tracks)
        have = {id(t) for t in tracks}
        for i, t in gone:                         # in order: each goes back to its place
            if id(t) in have:
                continue
            t.settings.clear()
            t.settings.update(settings.get(id(t), {}))
            tracks.insert(min(i, len(tracks)), t)
        for t in tracks:                          # the coverage a removal turned off
            old = settings.get(id(t))
            if old is not None and "show_coverage" in old:
                t.settings["show_coverage"] = old["show_coverage"]
        self.canvas.set_tracks(tracks)
        self.canvas.selected_tracks = []
        self._remember_tracks()
        self.genes.refresh()

    def _show_undo_notice(self, text: str) -> None:
        """A short notice at the bottom of the tracks with an Undo button; it goes
        after 12 seconds (Undo stays in the Tracks menu)."""
        from PySide6.QtCore import QTimer
        from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QPushButton

        from editbrowser.widgets.genome_navigator import rail_button_qss

        bar = getattr(self, "_undo_bar", None)
        if bar is None:
            bar = self._undo_bar = QFrame(self.canvas)
            bar.setObjectName("trackUndoBar")
            lay = QHBoxLayout(bar)
            lay.setContentsMargins(12, 6, 8, 6)
            lay.setSpacing(10)
            bar._label = QLabel(bar)
            lay.addWidget(bar._label)
            btn = QPushButton("Undo", bar)
            btn.setObjectName("trackUndoBtn")
            btn.setCursor(Qt.CursorShape.PointingHandCursor)
            btn.clicked.connect(self._undo_track_removal)
            lay.addWidget(btn)
            bar._btn = btn
            bar._timer = QTimer(bar)
            bar._timer.setSingleShot(True)
            bar._timer.timeout.connect(self._hide_undo_notice)
        pal = self.palette()
        edge = pal.color(pal.ColorRole.Mid).name()
        bar.setStyleSheet(
            f"QFrame#trackUndoBar {{ background: palette(window); border: 1px solid {edge};"
            " border-radius: 8px; }" + rail_button_qss("trackUndoBtn", "QPushButton"))
        bar._label.setText(text)
        bar.adjustSize()
        vp = self.canvas.viewport().geometry()
        bar.move(vp.x() + (vp.width() - bar.width()) // 2,
                 vp.y() + vp.height() - bar.height() - 16)
        bar.show()
        bar.raise_()
        bar._timer.start(12_000)

    def _hide_undo_notice(self) -> None:
        bar = getattr(self, "_undo_bar", None)
        if bar is not None:
            bar._timer.stop()
            bar.hide()

    def _coverage_progress_dialog(self) -> QDialog:
        return self._status_progress_dialog(
            "Coverage and junctions", "Computing coverage and junctions")

    def _status_progress_dialog(self, title: str, heading: str) -> QDialog:
        """The progress window in the app's dialog look (widgets/dialogs.py)."""
        from editbrowser.widgets.dialogs import ProgressDialog

        return ProgressDialog(self, title, heading)

    def _build_coverage_indices(self, indices: list[int]) -> None:
        """Build the coverage bigWig (and, for RNA-seq, the junction BED) for the given
        track indices with a progress dialog."""
        from PySide6.QtCore import QThread

        targets = [j for j in indices
                   if 0 <= j < len(self.canvas.tracks)
                   and isinstance(self.canvas.tracks[j], gt.IndexedBamTrack)]
        if not targets:
            return

        ref = self._reference_fasta()
        jobs = [(j, self.canvas.tracks[j].path) for j in targets]
        n_jobs = len(jobs)
        dlg = self._coverage_progress_dialog()
        dlg.show()

        class _Cov(QThread):
            done = Signal(int, str)
            tick = Signal(str, str, float)   # file, chrom, overall 0..1

            def __init__(self_inner, items: list, reference) -> None:
                super().__init__()
                self_inner.items = items
                self_inner.reference = reference
                self_inner._cancel = False

            def cancel(self_inner) -> None:
                self_inner._cancel = True

            def run(self_inner) -> None:
                for k, (index, path) in enumerate(self_inner.items):
                    if self_inner._cancel:
                        self_inner.done.emit(index, "Cancelled.")
                        return
                    base = k / max(1, n_jobs)
                    span = 1.0 / max(1, n_jobs)
                    name = Path(path).name

                    def on_prog(chrom: str, frac: float, b=base, s=span,
                                fname=name) -> None:
                        self_inner.tick.emit(fname, chrom, b + s * frac)

                    try:
                        gt.build_bam_coverage(
                            path, progress=on_prog,
                            cancel=lambda: self_inner._cancel,
                            reference_fasta=self_inner.reference)
                        self_inner.done.emit(index, "")
                    except Exception as exc:  # noqa: BLE001 - run() must not raise (a cancel too)
                        self_inner.done.emit(index, str(exc))
                        if self_inner._cancel or str(exc) == "Cancelled.":
                            return
                self_inner.tick.emit("", "Done", 1.0)

        self._cov_jobs = getattr(self, "_cov_jobs", [])
        finished_n = {"n": 0}
        job = _Cov(jobs, ref)

        def on_tick(fname: str, chrom: str, frac: float) -> None:
            if dlg._canceled:  # noqa: SLF001
                job.cancel()
                return
            if fname:
                dlg._file_lbl.setText(fname)  # noqa: SLF001
            dlg._chrom_lbl.setText(chrom)  # noqa: SLF001
            pct = max(0, min(100, int(round(frac * 100))))
            dlg._pct_lbl.setText(f"{pct}%")  # noqa: SLF001
            dlg._bar.setValue(max(0, min(1000, int(round(frac * 1000)))))  # noqa: SLF001

        def close_dlg() -> None:
            dlg.close()
            dlg.deleteLater()

        path_of = dict(jobs)

        def finished(index: int, err: str) -> None:
            finished_n["n"] += 1
            # by file: a coverage track put in meanwhile moves the indices
            t = next((x for x in self.canvas.tracks if x.kind == gt.KIND_ALIGNMENT
                      and x.path == path_of.get(index)), None)
            if t is None:
                if finished_n["n"] >= n_jobs:
                    close_dlg()
                return
            t.warnings[:] = [w for w in t.warnings if not w.startswith("Computing")
                             and not w.startswith("No splice junctions")
                             and not w.startswith("Coverage ready")]
            if err and err != "Cancelled.":
                t.warnings.append(f"Coverage failed: {err}")
            elif not err:
                for x in self.canvas.tracks:
                    if isinstance(x, gt.IndexedBamTrack):
                        x.reload_coverage()
                if isinstance(t, gt.IndexedBamTrack):
                    n = getattr(t, "_junc_count", None) or 0
                    if t.has_spliced_reads():
                        t.warnings.append(
                            f"Coverage ready; {n:,} splice junction read"
                            f"{'' if n == 1 else 's'}")
                    else:
                        t.warnings.append(
                            "No splice junctions in this BAM (unspliced / DNA)")
                    if t.settings.get("show_coverage") and self._insert_coverage_track(t):
                        self.canvas._tracks_changed()
                        self._remember_tracks()
            self.canvas.viewport().update()
            if finished_n["n"] >= n_jobs or err == "Cancelled.":
                close_dlg()

        for j, _p in jobs:
            self.canvas.tracks[j].warnings.append("Computing coverage and junctions…")
        self.canvas.viewport().update()

        self._cov_jobs.append(job)
        job.tick.connect(on_tick)
        job.done.connect(finished)
        dlg._cancel_btn.clicked.connect(job.cancel)  # noqa: SLF001
        job.finished.connect(job.deleteLater)
        job.start()

    # a second view of a genome open in another tab (a split side): it reads the
    # session but never writes it, so the two never overwrite each other's place
    session_readonly = False

    def _remember_tracks(self) -> None:
        """Tracks of an .rvmap are remembered per file; a session file is rewritten."""
        if self._path is None or self.session_readonly:
            return
        tracks = [t.to_json() for t in self.canvas.tracks]
        if self._session is not None:
            try:
                gt.write_session(self._path, Path(self._session["reference"]), tracks,
                                 self._current_locus())
            except OSError:
                pass
            return
        saved = _read_json("tracks_by_file", {})
        if not isinstance(saved, dict):
            saved = {}
        key = str(self._path)
        if tracks:
            saved[key] = tracks
        else:
            saved.pop(key, None)
        _write_json("tracks_by_file", saved)

    def _restore_tracks(self) -> None:
        self.canvas.set_tracks([])
        saved = _read_json("tracks_by_file", {})
        entries = saved.get(str(self._path), []) if isinstance(saved, dict) else []
        paths = [Path(e["path"]) for e in entries if Path(e.get("path", "")).is_file()]
        if paths:
            self._load_tracks(paths, [e.get("settings", {}) for e in entries
                                      if Path(e.get("path", "")).is_file()], remember=False)

    def _set_read_limits(self, window_kb: int, max_reads_k: int) -> None:
        """Display > Reads up to / Max reads: every BAM track, at once."""
        gt.set_read_limits(int(window_kb) * 1000, int(max_reads_k) * 1000)
        _write("read_window_kb", str(gt.BAM_READ_WINDOW // 1000))
        _write("max_reads_k", str(gt.VIEW_READ_BUDGET // 1000))
        self.canvas._tracks_changed()

    def _apply_marks(self, marks: dict, save: bool = True) -> None:
        """Display > Marks on reads: size thresholds only. On/off is each BAM
        track's right-click menu."""
        from editbrowser.widgets.layout_panel import READ_MARKS_DEFAULT

        d = READ_MARKS_DEFAULT
        m = {**d, **(marks if isinstance(marks, dict) else {})}

        def num(key: str, hi: int) -> int:
            try:
                return max(0, min(hi, int(m[key])))
            except (TypeError, ValueError):
                return d[key]

        # thresholds from Display; on/off always allowed here (track menu gates draw)
        m = {"mismatches": True, "window_kb": num("window_kb", 1000),
             "insertions": True, "ins_over": num("ins_over", 10_000),
             "gaps": True, "gap_over": num("gap_over", 100_000)}
        c = self.canvas
        c.read_marks = m
        c.mismatch_window_bp = m["window_kb"] * 1000
        c.show_mismatches = True
        c.show_insertions = True
        c.show_gaps = True
        c.gap_over = m["gap_over"]
        c.ins_over = m["ins_over"]
        if save:
            _write_json("read_marks", m)
            c._tracks_changed()

    def _set_scroll_reads(self, pct: int) -> None:
        self.canvas.scroll_reads_pct = max(0, min(100, int(pct)))
        _write("scroll_reads_pct", str(self.canvas.scroll_reads_pct))

    def _set_coverage_scale(self, scale: str) -> None:
        """Display > Coverage: apply log/linear to every BAM/CRAM track and every BAM
        coverage bigWig (each can still be changed on its own from its menu)."""
        from editbrowser.widgets.genome_tracks_view import DEFAULT_COVERAGE_SCALE

        scale = scale if scale in ("log", "linear") else DEFAULT_COVERAGE_SCALE
        self.canvas.coverage_scale_default = scale
        _write("coverage_scale", scale)
        self.layout_panel.set_coverage_scale(scale)
        for t in self.canvas.tracks:
            # BAM tracks and the BAM coverage bigWigs (<name>_rv.bw) Show coverage adds
            if t.kind in (gt.KIND_ALIGNMENT, gt.KIND_COVERAGE) or gt.is_bam_coverage_bigwig(t):
                t.settings["coverage_scale"] = scale
        self.canvas._tracks_changed()
        self._remember_tracks()

    def _set_color_scheme(self, name: str) -> None:
        """Display > Colours: switch every open view to the scheme (saved for the next
        start). Strand colours stay; bookmarks keep their slot in the list."""
        from editbrowser.ui import palette

        old = palette.apply(name, save=True)
        new = palette.current()
        for panel in [w for w in QApplication.allWidgets() if isinstance(w, ContigViewPanel)]:
            panel._color_scheme_applied(old, new)

    def _color_scheme_applied(self, old: str, new: str) -> None:
        from editbrowser.ui import palette

        try:
            self.canvas.style_scrollbars()        # light / dark track and pill
        except Exception:  # noqa: BLE001 - a slot must not raise
            pass
        if hasattr(self, "layout_panel"):
            self.layout_panel.set_color_scheme(new)
        moved = False
        for b in getattr(self, "_bookmarks", None) or []:
            c = palette.map_bookmark_color(b.color, old, new)
            if c != b.color:
                b.color, moved = c, True
        if moved:
            self._nav_bookmarks_changed()
        self.canvas._colors = _base_colors()
        self.canvas._tracks_changed()
        self.canvas.viewport().update()
        genes = getattr(self, "genes", None)
        if genes is not None:
            try:
                genes.panel._update_legend()
                genes.panel.list.fill(force=True)
                genes.refresh()
            except Exception:  # noqa: BLE001 - a panel not built yet: next refresh
                pass

    def _set_ann_style(self, style: dict) -> None:
        self.canvas.set_ann_style(style)
        _write_json("ann_style", style)
        if not bool(style.get("hover_info", True)):
            self.canvas._hide_track_hover()

    def _current_locus(self) -> str:
        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is None or span is None:
            return ""
        return f"{m.ref_id}:{span[0] + 1}-{span[1]}"

    def _save_session_as(self) -> None:
        from PySide6.QtWidgets import QFileDialog

        ref = self._reference_fasta()
        if ref is None:
            from PySide6.QtWidgets import QMessageBox

            QMessageBox.information(self, "Genome browser session",
                                    "Can't find the genome (FASTA) of this result.")
            return
        formats = gt.session_save_formats(ref, self.canvas.tracks)
        from editbrowser.widgets.session_format import ask_save_path

        got = ask_save_path(self, formats, gt.session_path_for(ref))   # app's own window
        if got is None:
            return
        target = str(gt.with_session_suffix(got, "", formats))
        gt.write_session(Path(target), ref, self.canvas.tracks, self._current_locus())
        self.fileWritten.emit(Path(target))
        self._refresh_sessions_panel(Path(target))

    def _sessions_open_in(self, path, where: str) -> None:
        """Sessions rail, a recent .rvgb: in place of this genome, in a new tab, or in
        a new window (a browser window with tabs); else it is loaded here."""
        win = self.window()
        if hasattr(win, "open_genome_in"):
            win.open_genome_in(Path(path), where)
            return
        self._sessions_load(path)

    def _sessions_new(self) -> None:
        """Sessions rail, New: a blank genome tab where the genome is chosen (qian
        2026-11-25: no genome picker window); a window without tabs asks for one."""
        win = self.window()
        if hasattr(win, "add_blank") and hasattr(win, "active_pane"):
            win.add_blank(win.active_pane)
            return
        if hasattr(win, "_new_tab_in") and hasattr(win, "active_pane"):
            win._new_tab_in(win.active_pane)
            return
        if hasattr(win, "genomeRequested"):
            win.genomeRequested.emit(None)

    def _sessions_renamed(self, old, new) -> None:
        """A session file was renamed from the Sessions list: follow it if it is ours."""
        if self._path and Path(self._path) == Path(old):
            self._path = Path(new)

    def _sessions_load(self, path=None) -> None:
        """Sessions rail: Load… or a recent .rvgb row."""
        win = self.window()
        if path is not None and hasattr(win, "open_genome_in"):
            win.open_genome_in(Path(path), "replace")
            return
        if hasattr(win, "open_session_file"):
            win.open_session_file(str(path) if path else None)
            self._refresh_sessions_panel()
            return
        from PySide6.QtWidgets import QFileDialog, QMessageBox

        if path is None:
            start = str(Path(self._path).parent) if self._path else ""
            chosen, _f = QFileDialog.getOpenFileName(
                self, "Open Session", start,
                gt.OPEN_FILTER)
            if not chosen:
                return
            path = Path(chosen)
        else:
            path = Path(path)
        if not path.is_file():
            QMessageBox.warning(self, "Open Session", f"{path.name} was not found.")
            return
        self._path = path
        self._load_session(path)
        self._refresh_sessions_panel(path)

    def _sessions_store(self, path=None) -> None:
        """Sessions rail: Store current…"""
        win = self.window()
        if hasattr(win, "save_session_as"):
            out = win.save_session_as(str(path) if path else None)
            if out is not None:
                self._refresh_sessions_panel(Path(out))
            return
        self._save_session_as()

    def _refresh_sessions_panel(self, current: Path | None = None) -> None:
        panel = getattr(self, "sessions_panel", None)
        if panel is None:
            return
        cur = current or (Path(self._path) if self._session is not None and self._path else None)
        panel.refresh(cur)

    def _go_to_feature(self, text: str) -> bool:
        """Jump to the first track feature whose name contains ``text``."""
        for t in self.canvas.tracks:
            for chrom, it in t.find(text, limit=1):
                for i in range(self._contig.count()):
                    if gt.match_chrom([chrom], str(self._contig.itemData(i))) == chrom:
                        self._contig.setCurrentIndex(i)
                        break
                m = self.canvas.model
                if m is None:
                    return False
                self._show_view()
                pad = max(20, (it.end - it.start) // 10)
                self.canvas.show_range(max(0, it.start - pad), min(m.length, it.end + pad))
                self._goto.setToolTip(f"{it.name}: {chrom}:{it.start + 1:,}-{it.end:,}")
                if getattr(self, "_nav_mode", False):
                    self._nav_arrived(it.name or text)
                elif getattr(self, "_locus_mode", False):
                    self.canvas.setFocus()
                    self._sync_locus()
                return True
        self._goto.setToolTip(f"No position or feature named \"{text}\".")
        self._goto.selectAll()
        return True

    # ---------------------------------------------------------------- genome browser navigation

    def _setup_navigator(self) -> None:
        from PySide6.QtCore import QTimer
        from PySide6.QtGui import QKeySequence, QShortcut

        from editbrowser.widgets.genome_navigator import History

        self._nav_history = History()
        self._nav_applying = False
        self._bookmarks: list = []
        self._bm_groups: list = []          # bookmark groups, empty ones too
        self._bm_shown = None               # the group shown: None all, "" no group
        self._recent: list = []
        self._nav_density_key = None
        # the view has to rest a moment before it is a stop for Back
        self._nav_timer = QTimer(self)
        self._nav_timer.setSingleShot(True)
        self._nav_timer.setInterval(700)
        self._nav_timer.timeout.connect(self._nav_record)
        c = self._crumbs
        c.backRequested.connect(self._nav_back)
        c.forwardRequested.connect(self._nav_forward)
        c.chromRequested.connect(lambda chrom: self._nav_go(chrom, 0, 0, chrom))
        c.rangeClicked.connect(self._nav_edit_range)
        c.positionEntered.connect(self._nav_position_entered)
        c.geneClicked.connect(self._nav_zoom_gene)
        r = self._rail
        r.goRequested.connect(self._nav_go)
        r.addBookmarkRequested.connect(self._add_bookmark)
        r.editBookmarkRequested.connect(self._edit_bookmark)
        r.deleteBookmarkRequested.connect(self._delete_bookmark)
        r.importBookmarksRequested.connect(self._import_bookmarks)
        r.exportBookmarksRequested.connect(self._export_bookmarks)
        r.deleteBookmarksRequested.connect(self._delete_bookmarks)
        r.moveBookmarksRequested.connect(self._move_bookmarks)
        r.bookmarkGroupShown.connect(lambda g: self.show_bookmark_group(g, rail=False))
        r.newBookmarkGroupRequested.connect(self._new_bookmark_group)
        r.renameBookmarkGroupRequested.connect(self._rename_bookmark_group)
        r.deleteBookmarkGroupRequested.connect(self._delete_bookmark_group)
        r.manageBookmarksRequested.connect(self._manage_bookmarks)
        r.densityTrackChanged.connect(self._set_density_track)
        r.sectionToggled.connect(lambda key, on: _write(f"rail_{key}", bool(on)))
        r.genome.set_open(_read_bool("rail_genome", True))
        r.tracks_section.set_open(_read_bool("rail_tracks", True))
        r.tracksShown.connect(self._show_tracks)
        r.trackMoved.connect(self._move_track)
        r.trackMenuRequested.connect(self._track_menu)
        r.bm_section.set_open(_read_bool("rail_bookmarks", True))
        r.find_section.set_open(_read_bool("rail_find", True))
        r.set_sort(_read_text("rail_sort", "file"))
        r.sortChanged.connect(lambda key: _write("rail_sort", key))
        r.findRequested.connect(self._nav_find)
        r.findSaveRequested.connect(self._nav_save_sequence_hits)
        self._density_track = None             # None: the first annotation track
        self.canvas.bookmarkRequested.connect(self._add_bookmark)
        self.canvas.sequenceContextMenu.connect(self._sequence_menu)
        self.canvas.seq_revcomp = _read_bool("seq_revcomp", False)
        frames = _read_text("seq_frames", "off")
        self.canvas.seq_frames = frames if frames in ("off", "forward", "reverse", "all") \
            else "off"
        # Back / Forward keys (⌘[ / ⌘], the platform's Back / Forward): the window's
        # View › Back / Forward own them (menu_bar.make_actions), for the view in front

    def _sequence_menu(self, bp: int, global_pos) -> None:
        """Right-click on the reference: its reverse complement and translation rows,
        and copying the bases in view (or of the selected region)."""
        c = self.canvas
        m = c.model
        if m is None:
            return
        menu = QMenu(self)
        rc = menu.addAction("Show reverse complement")
        rc.setCheckable(True)
        rc.setChecked(c.seq_revcomp)
        # toggled always carries the new state (a slot given to addAction may be
        # called without it, and then nothing happened)
        rc.toggled.connect(lambda on: self._set_sequence_rows(revcomp=bool(on)))
        tr = menu.addMenu("Show translation")
        for label, key in (("Off", "off"), ("Forward frames (+1, +2, +3)", "forward"),
                           ("Reverse frames (−1, −2, −3)", "reverse"),
                           ("All six frames", "all")):
            act = tr.addAction(label, lambda k=key: self._set_sequence_rows(frames=k))
            act.setCheckable(True)
            act.setChecked(c.seq_frames == key)
        menu.addSeparator()
        try:
            from editbrowser.widgets import online_tracks as _ot
            from editbrowser.widgets import web_open as _wo

            if _ot.web_genome_url(self):
                # a genome read from the web: keep a copy here (qian 2026-12-09)
                menu.addAction("Download this genome to this computer…",
                               lambda: _wo.download_genome(self))
                menu.addSeparator()
        except Exception:  # noqa: BLE001 - the menu works without it
            pass
        sel = c.region_sel
        span = c.visible_span()
        if sel:
            a, b, what = int(sel[0]), int(sel[1]), "selected region"
        elif span is not None:
            a, b, what = span[0], min(span[1], m.length), "view"
        else:
            a = b = 0
            what = ""
        ref = m.reference or ""
        if ref and b > a and not getattr(ref, "is_known", lambda *_: True)(a, b):
            ref = ""            # a genome from the web: those bases are not here yet
        if ref and b > a:
            where = f"{m.ref_id}:{a + 1}-{b}"
            menu.addAction(f"Copy sequence of the {what} ({b - a:,} bp)",
                           lambda: QApplication.clipboard().setText(
                               f">{where}\n{ref[a:b]}\n"))
            from editbrowser.backends.alignment_style import reverse_complement

            menu.addAction(f"Copy reverse complement of the {what}",
                           lambda: QApplication.clipboard().setText(
                               f">{where}(-)\n{reverse_complement(ref[a:b])}\n"))
        fasta = self._reference_fasta()
        if fasta is not None:
            # the genome's FASTA in the file browser, like a track's File section
            from editbrowser.ui.platform import reveal_in_file_manager
            import platform as _platform

            menu.addSeparator()
            reveal = ("Reveal in Finder" if _platform.system() == "Darwin"
                      else "Show in Explorer" if _platform.system() == "Windows"
                      else "Show in File Manager")
            menu.addAction(reveal, lambda p=Path(fasta): reveal_in_file_manager(p))
        if bp >= 0:
            menu.addSeparator()
            act = menu.addAction(f"Position {bp + 1:,}")
            act.setEnabled(False)
        menu.exec(global_pos)

    def _set_sequence_rows(self, revcomp: bool | None = None, frames: str | None = None) -> None:
        self.canvas.set_sequence_rows(revcomp=revcomp, frames=frames)
        if revcomp is not None:
            _write("seq_revcomp", bool(revcomp))
        if frames is not None:
            _write("seq_frames", frames)

    def _nav_mode_on(self) -> bool:
        return bool(getattr(self, "_nav_mode", False))

    def _nav_chroms(self) -> list[tuple[str, int]]:
        out = []
        for i in range(self._contig.count()):
            name = str(self._contig.itemData(i))
            e = (self._fai or {}).get(name)
            out.append((name, int(e.length) if e is not None else 0))
        return out

    def _nav_load_session(self, session: dict) -> None:
        from editbrowser.widgets.genome_navigator import (
            Bookmark,
            History,
            Place,
            bookmark_group_names,
        )

        self._bookmarks = [b for b in (Bookmark.from_json(d) for d in
                                       session.get("bookmarks", []) or []) if b is not None]
        groups = session.get("bookmark_groups")
        self._bm_groups = bookmark_group_names(
            self._bookmarks, [g for g in groups if isinstance(g, str)]
            if isinstance(groups, list) else [])
        shown = session.get("bookmark_shown")
        self._bm_shown = shown if isinstance(shown, str) and (
            shown in self._bm_groups or (shown == "" and self._bm_groups)) else None
        from editbrowser.widgets.genome_navigator import dedupe_bookmarks

        n_before = len(self._bookmarks)
        self._bookmarks = dedupe_bookmarks(self._bookmarks)     # repeats merged
        self._bm_merged = n_before - len(self._bookmarks)
        self._recent = [p_ for p_ in (Place.from_json(d) for d in
                                      session.get("recent", []) or []) if p_ is not None]
        self._nav_history = History()
        self._nav_density_key = None
        dt = session.get("density_track")
        self._density_track = dt if isinstance(dt, str) else None
        chroms = self._nav_chroms()
        self._rail.set_chroms(chroms)
        self._rail.set_density({})
        self._crumbs.set_chroms(chroms)
        self._rail.set_bookmarks(self._bookmarks, self._bm_groups, self._bm_shown)
        self._rail.set_recent(self._recent)
        self._nav_flags()

    def _nav_select_chrom(self, chrom: str) -> bool:
        if self.canvas.model is not None and self.canvas.model.ref_id == chrom:
            return True
        for i in range(self._contig.count()):
            if str(self._contig.itemData(i)) == chrom:
                self._contig.setCurrentIndex(i)
                return True
        return False

    def _nav_go(self, chrom: str, a: int, b: int, label: str = "") -> None:
        """Go to chrom:[a, b) (b <= a: the whole sequence) and list it under Recent."""
        if not self._nav_select_chrom(chrom):
            return
        m = self.canvas.model
        if m is None:
            return
        if b <= a:
            a, b = 0, m.length
        self._show_view()
        self.canvas.show_range(max(0, a), min(m.length, b))
        self._nav_arrived(label)

    def _nav_arrived(self, label: str = "") -> None:
        """After a deliberate jump: the box empties, the place goes to Recent and is a
        stop for Back straight away."""
        from editbrowser.widgets.genome_navigator import MAX_RECENT, Place

        self.canvas.setFocus()
        self._goto.clear()
        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is not None and span is not None:
            a, b = span[0], min(span[1], m.length)
            label = (label or "").strip() or f"{m.ref_id}:{(a + b) // 2 + 1:,}"
            self._recent = [Place(label, m.ref_id, a, b)] + [
                p_ for p_ in self._recent if p_.label != label][:MAX_RECENT - 1]
            self._rail.set_recent(self._recent)
            self._save_nav()
        self._nav_record()
        self._nav_sync()

    def _nav_record(self) -> None:
        self._nav_timer.stop()
        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is None or span is None or self._nav_applying:
            return
        self._nav_history.record(m.ref_id, span[0], min(span[1], m.length))
        h = self._nav_history
        self._crumbs.set_history(h.can_back(), h.can_forward())

    def _nav_apply(self, stop) -> None:
        if stop is None:
            return
        chrom, a, b = stop
        self._nav_applying = True
        try:
            if self._nav_select_chrom(chrom) and self.canvas.model is not None:
                self.canvas.show_range(a, b)
        finally:
            self._nav_applying = False
        self._nav_timer.stop()
        h = self._nav_history
        self._crumbs.set_history(h.can_back(), h.can_forward())
        self._nav_sync(record=False)

    def _nav_back(self) -> None:
        if self._nav_timer.isActive():
            self._nav_record()          # the place in view now is where Forward returns
        self._nav_apply(self._nav_history.back())

    def _nav_forward(self) -> None:
        self._nav_apply(self._nav_history.forward())

    def _gene_at_centre(self):
        """(name, start, end) of the named feature in the middle of the view (genes
        before transcripts before anything else), or None."""
        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is None or span is None:
            return None
        c = (span[0] + min(span[1], m.length)) // 2
        best = None
        rank = {"gene": 0, "mrna": 1, "transcript": 1}
        for t in self.canvas.tracks:
            if t.kind != gt.KIND_ANNOTATION:
                continue
            try:
                hits = t.fetch(m.ref_id, c, c + 1)
            except (gt.TrackError, OSError, ValueError, KeyError):
                hits = []           # a track that cannot answer has no gene here
            for it, _row in hits:
                if not it.name or not (it.start <= c < it.end):
                    continue
                r = rank.get((it.kind or "").lower(), 2)
                if best is None or r < best[0]:
                    best = (r, it.name, it.start, it.end)
        return None if best is None else best[1:]

    def _nav_sync_soon(self) -> None:
        """While the view moves (a drag, a trackpad swipe) the position box, the
        sidebar's box and the history are brought up to date ten times a second
        and once when it stops, instead of on every frame."""
        import time

        from PySide6.QtCore import QTimer

        timer = getattr(self, "_nav_sync_timer", None)
        if timer is None:
            timer = self._nav_sync_timer = QTimer(self)
            timer.setSingleShot(True)
            timer.timeout.connect(self._nav_sync_due)
            self._nav_sync_at = 0.0
        now = time.monotonic()
        moving = now - getattr(self.canvas, "_interactive_at", 0.0) < 0.25
        if not moving:
            timer.stop()
            self._nav_sync_at = now
            self._nav_sync()
        elif now - self._nav_sync_at >= self.NAV_SYNC_MS / 1000 and not timer.isActive():
            self._nav_sync_at = now
            self._nav_sync()
        elif not timer.isActive():
            timer.start(self.NAV_SYNC_MS)

    def _nav_sync_due(self) -> None:
        import time

        self._nav_sync_at = time.monotonic()
        self._nav_sync()

    def _nav_sync(self, record: bool = True) -> None:
        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is None or span is None:
            self._crumbs.set_where("", 0, 0, "")
            return
        a, b = span[0], min(span[1], m.length)
        gene = self._gene_at_centre()
        self._crumbs.set_where(m.ref_id, a, b, gene[0] if gene else "")
        self._sync_nav_control_heights()
        self._rail.set_view(m.ref_id, a, b)
        self._nav_flags()
        self._nav_density()
        # the track list (and the Online tab's ticks) only when the tracks changed:
        # remade on every scroll step it was a tenth of a sideways scroll's frame
        sig = (id(m), str((getattr(self, "_data", None) or {}).get("browser_reference", "")),
               tuple((id(t), t.name, bool(t.settings.get("hidden")), str(t.path))
                     for t in self.canvas.tracks))
        if sig != getattr(self, "_nav_tracks_sig", None):
            self._nav_tracks_sig = sig
            self._nav_tracks()
        if record and not self._nav_applying:
            self._nav_timer.start()

    def _nav_edit_range(self) -> None:
        self._goto.setText(self._current_locus())
        self._goto.setFocus()
        self._goto.selectAll()

    def _nav_zoom_gene(self) -> None:
        gene = self._gene_at_centre()
        m = self.canvas.model
        if gene is None or m is None:
            return
        name, a, b = gene
        pad = max(20, (b - a) // 10)
        self._nav_go(m.ref_id, max(0, a - pad), min(m.length, b + pad), name)

    def _density_tracks(self) -> list:
        """Tracks the Genome list can shade by: features (count) and signal files
        (bigWig / bedGraph values). Not mappings."""
        kinds = (gt.KIND_ANNOTATION, gt.KIND_SIGNAL)
        return [t for t in self.canvas.tracks if t.kind in kinds]

    def _density_row(self, t, chrom: str, n: int, bins: int) -> list[float] | None:
        """One sequence's shading values (``bins`` of them), or None when the track
        has nothing there. Features: how many start in each bin; signal: the highest
        value."""
        if t.resolve(chrom) is None:
            return None
        if t.kind == gt.KIND_ANNOTATION:
            # feature starts from the index: packing the whole sequence into rows
            # (fetch) took minutes for a genome-wide gene set such as hg38 knownGene
            ix = t.index(chrom)
            if ix is None or not len(ix.starts):
                return [0.0] * bins
            b = np.minimum(bins - 1, (np.asarray(ix.starts, dtype=np.float64)
                                      * bins / n).astype(np.int64))
            return np.bincount(b, minlength=bins)[:bins].astype(float).tolist()
        vals = t.signal(chrom, 0, n, bins)
        if vals is None:
            return None
        return [max(0.0, float(v)) for v in np.nan_to_num(vals, nan=0.0)]

    def _nav_tracks(self) -> None:
        """The side panel's Tracks list: every track in drawing order, ticked when
        shown."""
        # name + file path for the delayed figure-3 hover card (no "drag" tip text)
        self._rail.set_tracks([(t.name, not t.settings.get("hidden"), str(t.path))
                               for t in self.canvas.tracks])
        from editbrowser.widgets import online_tracks

        online_tracks.sync(self)          # the Online tab: only for a web genome

    def _show_track(self, i: int, shown: bool) -> None:
        """Tick / untick one track in the side panel."""
        self._show_tracks([(i, shown)])

    def _show_tracks(self, changes: list) -> None:
        """Tick / untick tracks (one click, or a Shift-click range): drawn or left
        out (kept loaded, and saved with the session)."""
        n = len(self.canvas.tracks)
        changed = False
        for i, shown in changes:
            if not 0 <= i < n:
                continue
            t = self.canvas.tracks[i]
            was_hidden = bool(t.settings.get("hidden"))
            if shown:
                if was_hidden:
                    t.settings.pop("hidden", None)
                    changed = True
            elif not was_hidden:
                t.settings["hidden"] = True
                changed = True
        if not changed:
            return
        self.canvas._tracks_changed()
        self._remember_tracks()
        self._nav_tracks()

    def _move_track(self, src: int, dst: int) -> None:
        """A name dragged in the side panel's Tracks list: the track moves there
        (and is saved, as when its name is dragged in the view). Multi-selection
        moves as one block (``dst`` is an insertion slot 0..n)."""
        selected = [k for k in self.canvas.selected_tracks
                    if 0 <= k < len(self.canvas.tracks)]
        if len(selected) > 1 and src in selected:
            self.canvas.move_tracks_block(selected, dst)
        else:
            self.canvas.move_track(src, dst - 1 if dst > src else dst)
        self._nav_tracks()

    def _set_density_track(self, path: str) -> None:
        self._density_track = path            # "" : no shading
        self._nav_density_key = None
        self._nav_density()
        if self._session is not None and self._path is not None:
            try:
                gt.update_session_extras(self._path, {"density_track": path})
            except OSError:
                pass

    def _nav_density(self) -> None:
        """Feature density of the chosen annotation track (the first one unless
        another is picked) along every sequence, for the Genome list."""
        tracks = self._density_tracks()
        choice = self._density_track
        if choice is None:
            # by default the first feature track; not a web track (shading every
            # sequence would fetch all of it at once): chosen by hand, it is read
            local = [t for t in tracks if getattr(t, "web", None) is None]
            src = ([t for t in local if t.kind == gt.KIND_ANNOTATION]
                   or [t for t in local if t.kind == gt.KIND_SIGNAL])[:1]
        else:
            src = [t for t in tracks if str(t.path) == choice]
        key = (tuple(str(t.path) for t in tracks), tuple(id(t) for t in src))
        if key == self._nav_density_key:
            return
        self._nav_density_key = key
        what = {gt.KIND_SIGNAL: " (signal)"}
        self._rail.set_density_tracks([(str(t.path), t.name + what.get(t.kind, ""))
                                       for t in tracks], str(src[0].path) if src else "")
        self._rail.set_find_tracks([(str(t.path), t.name) for t in tracks
                                    if t.kind == gt.KIND_ANNOTATION],
                                   sequence=getattr(self, "_fai", None) is not None)
        chroms = self._nav_chroms()
        if not src or len(chroms) > 5000:
            self._rail.set_density({})
            return
        t = src[0]
        bins = 60
        counts: dict[str, list[float]] = {}
        for chrom, n in chroms:
            if n <= 0:
                continue
            try:
                row = self._density_row(t, chrom, n, bins)
            except (gt.TrackError, OSError, ValueError, KeyError):
                row = None
            if row is None:
                continue
            if any(row):
                counts[chrom] = row
        if counts:
            # scale to the 99th percentile, not the single highest bin, so one
            # outlier (a gene cluster, a spike in a bigWig) does not pale the rest
            vals = np.array([v for row in counts.values() for v in row if v > 0])
            top = float(np.percentile(vals, 99, method="higher")) if len(vals) else 0.0
            if top > 0:
                counts = {c: [min(1.0, v / top) for v in row] for c, row in counts.items()}
        self._rail.set_density(counts)

    def _nav_find(self, path: str, text: str) -> None:
        """Find in the rail: features of one annotation track (or all) whose name,
        type or attributes hold ``text``; listed with the reference's sequence names."""
        from editbrowser.widgets.genome_navigator import FIND_LIMIT, FIND_SEQUENCE

        self._stop_sequence_find()
        if path == FIND_SEQUENCE:
            self._nav_find_sequence(text)
            return
        tracks = [t for t in self.canvas.tracks if t.kind == gt.KIND_ANNOTATION
                  and (not path or str(t.path) == path)]
        to_ref: dict[str, str] = {}
        for chrom, _n in self._nav_chroms():
            for t in tracks:
                own = t.resolve(chrom)
                if own is not None:
                    to_ref.setdefault(own, chrom)
        hits, total = [], 0
        for t in tracks:
            found, n = t.search(text, FIND_LIMIT)
            total += n
            for chrom, it in found:
                ref = to_ref.get(chrom)
                if ref is None:
                    total -= 1          # on a sequence this genome does not have
                    continue
                detail = it.kind or ""
                if len(tracks) > 1:
                    detail = f"{detail}; {t.name}" if detail else t.name
                hits.append((it.name or it.kind or "feature", ref, it.start, it.end, detail))
        self._rail.set_find_results(hits[:FIND_LIMIT], max(total, len(hits[:FIND_LIMIT])))

    # find: the bases of the sequence in view (a motif, a primer, a monomer)

    def _stop_sequence_find(self) -> None:
        job = getattr(self, "_seq_find_job", None)
        if job is not None:
            job.stop = True
            self._seq_find_job = None

    def _nav_find_sequence(self, text: str) -> None:
        """Search the loaded sequence for ``text`` on a worker thread; the hits are
        listed in the rail (a click goes there) and can be saved as BED."""
        from PySide6.QtCore import QThread

        from editbrowser.backends import seq_search as ss
        from editbrowser.widgets.genome_navigator import FIND_LIMIT

        rail = self._rail
        self._seq_hits = None
        m = self.canvas.model
        seq = getattr(m, "reference", "") if m is not None else ""
        if not seq:
            rail.set_find_message("The bases of this sequence are not loaded, so they "
                                  "cannot be searched.")
            return
        try:
            query = ss.clean_query(text)
        except ss.QueryError as exc:
            rail.set_find_message(str(exc))
            return
        allowed = ss.max_mismatches(query)
        mismatches = min(int(rail.find_mismatches.value()), allowed)
        both = bool(rail.find_both.isChecked())
        ref_id = m.ref_id

        class _Job(QThread):
            tick = Signal(int)
            found = Signal(object, bool)

            def __init__(self_inner, parent) -> None:
                super().__init__(parent)
                self_inner.stop = False

            def run(self_inner) -> None:
                last = [-1]

                def on_progress(done: int, total: int) -> None:
                    pct = int(100 * done / max(1, total))
                    if pct != last[0]:
                        last[0] = pct
                        self_inner.tick.emit(pct)

                try:
                    hits, cut = ss.find_all(seq, query, mismatches=mismatches,
                                            both_strands=both, limit=FIND_LIMIT,
                                            progress=on_progress,
                                            cancel=lambda: self_inner.stop)
                except Exception:  # noqa: BLE001 - run() must not raise (a stop too)
                    return
                if not self_inner.stop:
                    self_inner.found.emit(hits, cut)

        # no parent: the thread outlives a panel closed while it runs (it is kept
        # in _SEQ_FIND_JOBS until it ends, a few megabases after it is told to stop)
        job = _Job(None)
        _SEQ_FIND_JOBS.add(job)

        def on_tick(pct: int) -> None:
            try:
                if self._seq_find_job is job:
                    rail.set_find_status(f"Searching {ref_id}… {pct} %")
            except RuntimeError:                     # the panel is gone
                job.stop = True

        def on_found(hits: list, cut: bool) -> None:
            try:
                show_found(hits, cut)
            except RuntimeError:                     # the panel is gone
                pass

        def show_found(hits: list, cut: bool) -> None:
            if self._seq_find_job is not job:
                return                               # a newer search took over
            self._seq_find_job = None
            self._seq_hits = (ref_id, query, hits)
            rows = []
            for h in hits:
                here = seq[h.start:h.end]
                shown = here if len(here) <= 36 else here[:33] + "…"
                detail = "forward" if h.strand == "+" else "reverse"
                if h.mismatches:
                    detail += f" · {h.mismatches} mismatch" + ("es" if h.mismatches > 1 else "")
                rows.append((shown, ref_id, h.start, h.end, detail))
            rail.set_find_results(rows, len(rows), more=cut)
            if not rows:
                note = "Not found on this sequence"
                if mismatches < allowed:
                    note += f" with {mismatches} mismatch" + ("" if mismatches == 1 else "es")
                rail.find_note.setText(note + ".")

        job.tick.connect(on_tick)
        job.found.connect(on_found)
        job.finished.connect(lambda: _SEQ_FIND_JOBS.discard(job))
        self._seq_find_job = job
        rail.set_find_status(f"Searching {ref_id}…")
        job.start()

    def _nav_save_sequence_hits(self) -> None:
        """Save BED… in the Find page: the places the bases were found."""
        from PySide6.QtWidgets import QFileDialog, QMessageBox

        from editbrowser.backends import seq_search as ss

        got = getattr(self, "_seq_hits", None)
        if not got or not got[2]:
            return
        ref_id, query, hits = got
        start = str(self._path.parent / f"{ref_id}_{query[:16]}.bed") if self._path else ""
        path, _ = QFileDialog.getSaveFileName(self, "Save the places found", start,
                                              "BED (*.bed);;All files (*)")
        if not path:
            return
        try:
            Path(path).write_text(ss.hits_as_bed(hits, ref_id, query), encoding="utf-8")
        except OSError as exc:
            QMessageBox.warning(self, "Save BED", f"Could not write {path}:\n{exc}")

    # bookmarks

    def _nav_flags(self) -> None:
        m = self.canvas.model
        flags = [
            (b.start, b.end, b.name or b.locus(), b.color)
            for b in self.shown_bookmarks() if m is not None and b.chrom == m.ref_id]
        # Called on every move of the view: draw again only when the flags changed.
        # A full redraw here undid the sideways pixel shift on every frame.
        if flags == getattr(self.canvas, "bookmark_flags", None):
            return
        self.canvas.bookmark_flags = flags
        self.canvas.viewport().update()

    def _add_bookmark(self, whole_view: bool = False) -> None:
        """B: bookmark the region marked on the ruler, else the centre of the view.
        Mark (``whole_view``): the marked region, else the whole view."""
        from editbrowser.widgets.genome_navigator import (
            BOOKMARK_COLORS,
            Bookmark,
            BookmarkDialog,
        )

        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is None or span is None or not self._nav_mode_on():
            return
        sel = self.canvas.region_sel
        if sel:
            a, b = int(sel[0]), int(sel[1])
        elif whole_view:
            a, b = max(0, int(span[0])), min(m.length, int(span[1]))
        else:
            a = (span[0] + min(span[1], m.length)) // 2
            b = a + 1
        gene = self._gene_at_centre()
        color = BOOKMARK_COLORS[len(self._bookmarks) % len(BOOKMARK_COLORS)]
        bm = Bookmark(name=gene[0] if gene else "", chrom=m.ref_id, start=a, end=b,
                      color=color, group=self._bm_shown or "")   # into the group shown
        if not bm.name:
            bm.name = bm.locus()
        dlg = BookmarkDialog(bm, self, "Add bookmark", groups=list(self._bm_groups))
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return
        new = dlg.result_bookmark()
        from editbrowser.widgets.genome_navigator import same_bookmark_key

        key = same_bookmark_key(new)
        there = next((k for k, b in enumerate(self._bookmarks)
                      if same_bookmark_key(b) == key), None)
        if there is not None:
            # the same name and place in the same group: not a second one; the one
            # there is shown and picked in the list instead
            self.canvas.set_region_selection(None)
            if self._bm_shown is not None and (new.group or "") != self._bm_shown:
                self.show_bookmark_group(new.group or None)
            self._rail.show_section(self._rail.bm_section)
            self._rail.select_bookmark(there)
            return
        self._bookmarks.append(new)
        if self._bm_shown is not None and (new.group or "") != self._bm_shown:
            self._bm_shown = new.group or None      # show where the new one went
        self.canvas.set_region_selection(None)
        self._nav_bookmarks_changed()

    def _edit_bookmark(self, i: int) -> None:
        from editbrowser.widgets.genome_navigator import BookmarkDialog

        if not 0 <= i < len(self._bookmarks):
            return
        dlg = BookmarkDialog(self._bookmarks[i], self, "Edit bookmark",
                             groups=list(self._bm_groups))
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return
        self._bookmarks[i] = dlg.result_bookmark()
        self._nav_bookmarks_changed()

    def _delete_bookmark(self, i: int) -> None:
        if 0 <= i < len(self._bookmarks):
            del self._bookmarks[i]
            self._nav_bookmarks_changed()

    # bookmark groups

    def shown_bookmarks(self) -> list:
        """The bookmarks the Bookmarks tab shows: all, or the group picked there."""
        from editbrowser.widgets.genome_navigator import bookmarks_in_group

        return bookmarks_in_group(self._bookmarks, self._bm_shown)

    def show_bookmark_group(self, group, rail: bool = True) -> None:
        """Show one group of bookmarks (None: all, "": those without a group): the
        list, the dots on the overview and the flags over the tracks."""
        self._bm_shown = group
        if rail:
            self._rail.set_bookmarks(self._bookmarks, self._bm_groups, group)
            self._bm_shown = self._rail.bm_shown
        self._nav_flags()
        self._save_nav()

    def _manage_bookmarks(self) -> None:
        """Bookmarks › Manage bookmarks…: every group in one window."""
        from editbrowser.widgets.bookmark_manager import manage_bookmarks

        if self._nav_mode_on():
            manage_bookmarks(self)

    def _ask_group_name(self, title: str, text: str = "") -> str:
        from editbrowser.widgets import dialogs

        name, ok = dialogs.ask_text(self, title, "Name of the group", text)
        return " ".join(name.split()) if ok else ""

    def _new_bookmark_group(self, indices: list | None = None) -> None:
        """A new group; the bookmarks given go into it, else it is shown (empty)."""
        name = self._ask_group_name("New bookmark group")
        if not name:
            return
        if name not in self._bm_groups:
            self._bm_groups.append(name)
        if indices:
            self._move_bookmarks(list(indices), name)
            return
        self._bm_shown = name
        self._nav_bookmarks_changed()

    def _move_bookmarks(self, indices: list, group: str) -> None:
        group = " ".join(str(group or "").split())
        if group and group not in self._bm_groups:
            self._bm_groups.append(group)
        for i in indices:
            if 0 <= i < len(self._bookmarks):
                self._bookmarks[i].group = group
        self._nav_bookmarks_changed()

    def _rename_bookmark_group(self, old: str) -> None:
        if not old or old not in self._bm_groups:
            return
        name = self._ask_group_name("Rename bookmark group", old)
        if not name or name == old:
            return
        for b in self._bookmarks:
            if b.group == old:
                b.group = name
        if name in self._bm_groups:          # the name of another group: joined
            self._bm_groups.remove(old)
        else:
            self._bm_groups[self._bm_groups.index(old)] = name
        if self._bm_shown == old:
            self._bm_shown = name
        self._nav_bookmarks_changed()

    def _delete_bookmark_group(self, name: str) -> None:
        """Delete a group: its bookmarks are kept without a group, or deleted too."""
        from PySide6.QtWidgets import QMessageBox

        if not name or name not in self._bm_groups:
            return
        n = sum(1 for b in self._bookmarks if b.group == name)
        drop = False
        if n:
            box = QMessageBox(self)
            box.setIcon(QMessageBox.Icon.Question)
            box.setWindowTitle("Delete bookmark group")
            word = "bookmark" if n == 1 else "bookmarks"
            box.setText(f'Delete the group "{name}"?\n\nIts {n:,} {word} can stay '
                        "(without a group) or be deleted with it.")
            keep = box.addButton("Keep bookmarks", QMessageBox.ButtonRole.AcceptRole)
            gone = box.addButton(f"Delete {n:,} {word}", QMessageBox.ButtonRole.DestructiveRole)
            box.addButton(QMessageBox.StandardButton.Cancel)
            box.setDefaultButton(keep)
            box.exec()
            if box.clickedButton() not in (keep, gone):
                return
            drop = box.clickedButton() is gone
        if drop:
            self._bookmarks = [b for b in self._bookmarks if b.group != name]
        else:
            for b in self._bookmarks:
                if b.group == name:
                    b.group = ""
        self._bm_groups.remove(name)
        if self._bm_shown == name:
            self._bm_shown = None
        self._nav_bookmarks_changed()

    def _delete_bookmarks(self, indices: list) -> None:
        """Delete the bookmarks picked in the list (asks first when there are several)."""
        from PySide6.QtWidgets import QMessageBox

        idx = sorted({i for i in indices if 0 <= i < len(self._bookmarks)}, reverse=True)
        if not idx:
            return
        if len(idx) > 1 and QMessageBox.question(
                self, "Delete bookmarks", f"Delete {len(idx):,} bookmarks?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No) != QMessageBox.StandardButton.Yes:
            return
        for i in idx:
            del self._bookmarks[i]
        self._nav_bookmarks_changed()

    def _import_bookmarks(self, path: str | None = None, group: str | None = None,
                          ask: bool | None = None) -> None:
        """Bookmarks from a BED file: chrom / start / end, the name, itemRgb as the
        colour and a description column as the note (see ``bookmarks_from_bed``)."""
        import gzip

        from PySide6.QtWidgets import QFileDialog, QMessageBox

        from editbrowser.widgets.genome_navigator import (
            BookmarkImportDialog,
            bookmarks_from_bed,
            group_name_from_path,
        )

        if ask is None:
            ask = not path and group is None     # a file picked here: ask for the group
        if not path:
            path, _f = QFileDialog.getOpenFileName(
                self, "Import bookmarks from BED", "",
                "BED files (*.bed *.bed.gz *.bed3 *.bed6 *.bed12 *.txt *.tsv);;All files (*)")
        if not path:
            return
        try:
            if path.endswith(".gz"):
                with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                    text = fh.read()
            else:
                with open(path, encoding="utf-8", errors="replace") as fh:
                    text = fh.read()
        except OSError as exc:
            QMessageBox.warning(self, "Import bookmarks", f"Could not read the file.\n\n{exc}")
            return
        chroms = dict(self._nav_chroms())
        new, skipped = bookmarks_from_bed(text, chroms or None,
                                          first_color=len(self._bookmarks))
        if group is None:
            group = group_name_from_path(path)   # each BED file a group of its own
        if ask and new:
            dlg = BookmarkImportDialog(self, os.path.basename(path), len(new),
                                       list(self._bm_groups), len(skipped))
            if dlg.exec() != QDialog.DialogCode.Accepted:
                return
            group = dlg.group()
        group = " ".join(str(group or "").split())
        for b in new:
            b.group = group
        from editbrowser.widgets.genome_navigator import dedupe_bookmarks

        new = dedupe_bookmarks(new)             # repeats inside the file: once
        have = {(b.chrom, b.start, b.end, b.name, b.group) for b in self._bookmarks}
        added = [b for b in new if (b.chrom, b.start, b.end, b.name, b.group) not in have]
        dup = len(new) - len(added)
        self._bookmarks.extend(added)
        if added:
            if group and group not in self._bm_groups:
                self._bm_groups.append(group)
            if self._bm_shown is not None:
                self._bm_shown = group          # one group shown: show where they went
            self._rail.show_section(self._rail.bm_section)
            self._nav_bookmarks_changed()
        if ask and added and not dup and not skipped:
            return                              # the window said it all: no second one
        where = f' to the group "{group}"' if group else ""
        msg = f"Added {len(added):,} bookmark{'s' if len(added) != 1 else ''}{where}."
        if dup:
            msg += f"\n{dup:,} already in the list."
        if skipped:
            msg += f"\n{len(skipped):,} line{'s' if len(skipped) != 1 else ''} skipped:\n  "
            msg += "\n  ".join(skipped[:8]) + ("\n  …" if len(skipped) > 8 else "")
        QMessageBox.information(self, "Import bookmarks", msg)

    _NO_CHOICE = object()

    def _export_bookmarks(self, path: str | None = None, everything: bool = False,
                          group=_NO_CHOICE, ask: bool | None = None) -> None:
        """Bookmarks as BED: ``group`` None (all), "" (no group) or a group's name;
        by default the group shown on the Bookmarks tab (``everything``: all). With
        no ``path`` and groups there, a window asks which group first."""
        import re

        from PySide6.QtWidgets import QFileDialog, QMessageBox

        from editbrowser.widgets.genome_navigator import (
            BookmarkExportDialog,
            bookmarks_in_group,
            bookmarks_to_bed,
        )

        if not self._bookmarks:
            return
        chosen = group is not self._NO_CHOICE
        if not chosen:
            group = None if everything else self._bm_shown
        if ask is None:
            ask = not path and not chosen and not everything and bool(self._bm_groups)
        if ask:
            dlg = BookmarkExportDialog(self, self._bookmarks, list(self._bm_groups),
                                       group)
            if dlg.exec() != QDialog.DialogCode.Accepted:
                return
            group = dlg.group()
        rows = bookmarks_in_group(self._bookmarks, group)
        if not rows:
            return
        group = group or ""
        if not path:
            stem = re.sub(r'[\\/:*?"<>|]+', "_", group).strip(" .") or "bookmarks"
            path, _f = QFileDialog.getSaveFileName(
                self, "Export bookmarks as BED", f"{stem}.bed", "BED files (*.bed)")
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(bookmarks_to_bed(rows, group or "Bookmarks"))
        except OSError as exc:
            QMessageBox.warning(self, "Export bookmarks", f"Could not save the file.\n\n{exc}")

    def _nav_bookmarks_changed(self) -> None:
        from editbrowser.widgets.genome_navigator import dedupe_bookmarks

        # an edit or a move can make two the same (name, place, group): one is kept
        self._bookmarks = dedupe_bookmarks(self._bookmarks)
        self._rail.set_bookmarks(self._bookmarks, self._bm_groups, self._bm_shown)
        self._bm_groups = list(self._rail.bm_groups)
        self._bm_shown = self._rail.bm_shown
        self._nav_flags()
        self._save_nav()

    def _save_nav(self) -> None:
        if self._session is None or self._path is None or self.session_readonly:
            return
        try:
            gt.update_session_extras(self._path, {
                "bookmarks": [b.to_json() for b in self._bookmarks],
                "bookmark_groups": list(self._bm_groups),
                "bookmark_shown": self._bm_shown,
                "recent": [p_.to_json() for p_ in self._recent]})
        except OSError:
            pass

    def _set_browser_tabs(self, browser: bool) -> None:
        """A reference opened on its own has no placed sequences: only its view is shown."""
        # no title line or tab bar (only one page): the browser starts at its toolbar
        self._title.setVisible(not browser)
        self._tabs.tabBar().setVisible(not browser)
        self._place_locus_box(browser)
        # the options for placed sequences do nothing there; the track options stay
        for key, sec in getattr(self, "_sections", {}).items():
            if key != "tracks":
                sec.setVisible(not browser)
        self._sync_track_inspector()
        for page in (self._reads_view, self._features_page, self._variants_view,
                     self._unused_view, self._stats_view, self._report_view):
            self._tabs.setTabVisible(self._tabs.indexOf(page), not browser)
        self._prev_diff.setVisible(not browser)
        self._next_diff.setVisible(not browser)
        self._diff_label.setVisible(not browser)


def apply_gpu_reads(on: bool) -> None:
    """GPU acceleration on or off (Settings > Graphics, the one switch; the Display
    page's box is gone, qian 2026-12-22): saved for the next start, and an open
    Settings window shows it. Open views keep their drawing: switching a wide, deep
    view live froze the window on qian's Mac (2026-12-16), and qian prefers a
    restart with a note."""
    from PySide6.QtCore import QSettings

    from editbrowser.ui import gpu_canvas

    QSettings().setValue(gpu_canvas.SETTING, bool(on))

    def _settings() -> None:
        try:
            from editbrowser.widgets import settings_window as sw

            for win in list(sw._OPEN):  # noqa: SLF001
                win.sync_gpu()
        except Exception:  # noqa: BLE001, S110 - called from slots: must not raise
            pass

    _settings()
