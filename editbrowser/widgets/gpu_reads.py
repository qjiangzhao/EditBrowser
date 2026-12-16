"""Read tracks drawn on the GPU (see ``editbrowser/ui/gpu_canvas.py``), the way ggv
draws them (qian 2026-12-15).

The reads of a track are cut into chunks of the genome (a BAM tile, 25 kb). A chunk's
reads become GPU instances once, in bases across and pixels down; after that a frame
only tells the GPU where the chunk starts on screen and how many pixels a base is.
So a zoom or a scroll redraws no read on the CPU: the reads are at the new zoom in
the very next frame, never a stretched picture waiting for new tiles.

Kept the same as the CPU drawing in ``_paint_alignment_rows``: colours (Colour by,
faint secondary / MAPQ 0 reads), pointed read ends, gaps (highlighted deletions and
splices, faint short ones, short deletions cut open once a pixel wide, collapsed
blocks), mate lines, soft-clip caps, mismatches faded by base quality, base
modifications, insertion ticks. Base letters, deletion / insertion lengths and the
teal clip caps at a selected exon's edge are drawn with QPainter over the reads,
from small per-chunk lists, only where they show.
"""

from __future__ import annotations

import time

import numpy as np
from PySide6.QtCore import QPointF, QRect, QRectF, Qt
from PySide6.QtGui import QColor, QFont

from editbrowser.backends import alignment_style as style
from editbrowser.backends import genome_tracks as gt
from editbrowser.ui import gpu_canvas as gc
from editbrowser.ui import palette as _pal
from editbrowser.widgets import genome_tracks_view as gtv

CHUNK_BP = 25_000            # non-indexed tracks (indexed BAM: its own tile)
BUILD_BUDGET_S = 0.030       # CPU time per frame for turning reads into GPU chunks
RETRY_MS = 60                # reads still loading: look again this soon
# chunks built from one compiled call's flat arrays (EDITBROWSER_GPU_FAST_BUILD=0: the
# read-by-read path, for comparing)
FAST_BUILD = __import__("os").environ.get("EDITBROWSER_GPU_FAST_BUILD") != "0"


# ------------------------------------------------------------------------- the frame


def active(view, p) -> bool:
    """This paint is a GPU frame (not an export, not the wrapped view)."""
    return (bool(getattr(view, "_gpu_frame", False))
            and getattr(view, "_wrap_origin", None) is None
            and not getattr(view, "_exporting", False))


def begin_frame(view) -> None:
    view._gpu_build_until = time.perf_counter() + BUILD_BUDGET_S
    view._gpu_deferred = False
    view._gpu_loading = False
    view._gpu_labels = {}
    view._gpu_missing = 0        # chunks in view not built at this zoom (for timing)


def end_frame(view) -> None:
    """Chunks left unbuilt this frame: build them in the next one. Reads still
    loading: draw again shortly (they may arrive while no frame asks for them)."""
    from PySide6.QtCore import QTimer

    view._gpu_labels = None
    if getattr(view, "_gpu_deferred", False):
        QTimer.singleShot(0, view.viewport().update)
    elif getattr(view, "_gpu_loading", False):
        QTimer.singleShot(RETRY_MS, view.viewport().update)


# --------------------------------------------------------------------- chunk keys


def chunk_bp(t) -> int:
    return int(getattr(t, "TILE", CHUNK_BP)) if isinstance(t, gt.IndexedBamTrack) \
        else CHUNK_BP


def _max_len(t, ref_id: str) -> int:
    """Longest read on this sequence (how far left a chunk's reads may reach)."""
    if isinstance(t, gt.IndexedBamTrack):
        r = t._region
        return int(r.max_len) if r is not None else 0
    ix = t.index(ref_id) if hasattr(t, "index") else None
    if ix is None or not len(ix):
        return 0
    memo = getattr(t, "_gpu_maxlen", None)
    if memo is None or memo[0] is not ix:
        memo = t._gpu_maxlen = (ix, int((ix.ends - ix.starts).max()))
    return memo[1]


def _loaded(t, c: int) -> bool:
    """Every read starting in chunk ``c`` is loaded (an indexed BAM loads tiles)."""
    if isinstance(t, gt.IndexedBamTrack):
        r = t._region
        return r is not None and r.lo <= c < r.hi
    return True


def _chunk_version(t, ref_id: str, c0: int, c1: int):
    """What the rows of a chunk's reads hang on (a BAM region keeps its rows while it
    grows; a tile added changes only the chunks it reaches)."""
    fn = getattr(t, "layout_version", None)
    if isinstance(t, gt.IndexedBamTrack):
        r = t._region
        if r is None or r.key != t.resolve(ref_id):
            return None
    if fn is None:
        return 0
    try:
        return fn(ref_id, c0, c1)
    except Exception:  # noqa: BLE001
        return None


def _track_key(view, t, ref_id: str):
    """Everything besides the chunk that the instances depend on (once per frame)."""
    s = t.settings
    return (id(t), ref_id, view._mode(t), view._row_h(t), view._shown_rows(t),
            repr(view._layout(t)[0]), _sort_key(view, t),
            t.pairs, getattr(t, "_group_key", None), getattr(t, "_filter_key", None),
            s.get("color_by"), s.get("color_tag"), bool(s.get("shade_mapq", True)),
            bool(s.get("shade_secondary", True)),
            bool(s.get("flag_clips", True)), int(s.get("clip_min", gtv.DEFAULT_CLIP_MIN)),
            bool(s.get("show_gaps", True)), int(getattr(view, "gap_over", gtv.INDEL_OVER)
                                                or 0),
            bool(s.get("show_insertions", True)),
            int(getattr(view, "ins_over", gtv.INDEL_OVER) or 0),
            getattr(view, "_tiles_epoch", 0), _pal.current(), _pal.is_dark(),
            tuple(sorted((k, v[0].name()) for k, v in view._colors.items())))


def _mark_key(view, t):
    """What a chunk's marks (mismatches, base modifications) depend on as well."""
    s = t.settings
    return (bool(s.get("shade_quality", True)), bool(s.get("show_mods", True)),
            id(view.model.reference) if view.model is not None else 0)


def _sort_key(view, t):
    """The sort order of the rows (None: not sorted)."""
    if not view._sort_perm(t):
        return None
    got = getattr(t, "_sort_cache", None)
    return got[0] if got is not None else repr(t.settings.get("sort"))


def _placed_in(view, t, c0: int, c1: int, shown_only: bool):
    """``view._placed`` for one chunk, from the reads already loaded (asking the file
    about a chunk must never move or reset an indexed BAM's region)."""
    return view._placed(t, c0, c1, shown_only=shown_only,
                        loaded_only=isinstance(t, gt.IndexedBamTrack))


def _chunk_reads(view, t, c0: int, c1: int) -> list:
    """[(read, row y)] of the shown reads that start in [c0, c1). A chunk's bars and
    its marks are built in the same frame: the second asks for the same list, so it
    is kept for the rest of that frame (making the read objects again cost as much
    as a third of a wide view's build)."""
    token = (getattr(view, "_gpu_build_until", None), id(t), c0, c1)
    got = getattr(view, "_gpu_chunk_reads", None)
    if got is not None and got[0] == token:
        return got[1]
    placed = [(it, y) for it, y in _placed_in(view, t, c0, c1, True)
              if y is not None and c0 <= it.start < c1]
    view._gpu_chunk_reads = (token, placed)
    return placed


def _record_marks(placed, ref: str, gap_over, by_quality: bool):
    """Bars, gaps, mismatches, insertions and clips of all ``placed`` reads in one
    compiled call, as flat arrays with per-read offsets; None when a read is not one
    of the compiled reader's records (the per-read path handles those)."""
    marks = getattr(gt._RS, "read_marks", None)
    if marks is None or not placed:
        return None
    try:
        # anything but the compiled reader's records (pysam reads, other items) is
        # refused by the call itself: no per-read type check here
        segs = [it.seg for it, _y in placed]
        return marks(segs, gt._reference_codes(ref) if ref else None,
                     -1 if gap_over is None else int(gap_over), bool(by_quality))
    except (AttributeError, TypeError):
        return None


def _row_ys(placed, d) -> np.ndarray:
    """The row y of each placed read (kept with ``d``: bars and marks both ask)."""
    ys = d.get("_ys") if d is not None else None
    if ys is None or len(ys) != len(placed):
        ys = np.fromiter((float(y) for _it, y in placed), dtype=np.float64,
                         count=len(placed))
        if d is not None:
            d["_ys"] = ys
    return ys


# ------------------------------------------------------------------- building chunks


def _rgba(c: QColor) -> tuple:
    return (c.redF(), c.greenF(), c.blueF(), c.alphaF())


class _Chunk(gc.GpuChunk):
    __slots__ = ("clips", "labels", "letters", "lo", "hi", "marks_key")


def _rows(n: int, x, w, y, h, minw, xoff, shape, rl, rgba) -> np.ndarray:
    """``n`` instances as a (n, FIELDS) float32 array (scalars broadcast)."""
    out = np.empty((n, gc.FIELDS), np.float32)
    out[:, 0] = x
    out[:, 1] = w
    out[:, 2] = y
    out[:, 3] = h
    out[:, 4] = minw
    out[:, 5] = xoff
    out[:, 6] = shape
    out[:, 7] = rl
    out[:, 8:12] = rgba
    return out


def _geometry(view, t):
    rh = view._row_h(t)
    collapsed = view._mode(t) == gtv.MODE_COLLAPSED
    squished = view._mode(t) == gtv.MODE_SQUISHED or collapsed
    body = rh if collapsed else rh - (2 if not squished else 1)
    return rh, collapsed, squished, body


def _build(view, t, c: int, base_key) -> _Chunk:
    """Instances of the reads that start in chunk ``c``: lines first (under the bars),
    then bars, then the open cuts and clip caps over them."""
    m = view.model
    C = chunk_bp(t)
    c0, c1 = c * C, (c + 1) * C
    _rh, collapsed, squished, body = _geometry(view, t)
    st = t.settings
    color_of = view._read_colorer(t)
    shade = bool(st.get("shade_mapq", True))
    shade_sec = bool(st.get("shade_secondary", True))
    clip_min = int(st.get("clip_min", gtv.DEFAULT_CLIP_MIN)) if st.get("flag_clips", True) \
        else 0
    show_gaps = collapsed or bool(st.get("show_gaps", True))
    gap_over = 0 if collapsed else (
        max(0, int(getattr(view, "gap_over", gtv.INDEL_OVER) or 0)) if show_gaps else None)
    pairs = t.pairs and not squished and not collapsed
    chrom = t.resolve(m.ref_id)
    placed = _chunk_reads(view, t, c0, c1)
    d = None
    if FAST_BUILD:
        # the marks of this chunk come from the same compiled call when they show
        # (mismatches and insertions do not depend on gap_over): one call, not two
        ref = (m.reference or "") if _marks_shown(view, t)[0] else ""
        by_quality = bool(st.get("shade_quality", True)) if ref else False
        d = _record_marks(placed, ref, gap_over, by_quality)
        view._gpu_marks_d = (placed, ref, by_quality, d) if ref and d is not None else None
    if d is not None:
        return _build_fast(view, t, c0, placed, d, color_of, shade, shade_sec,
                           clip_min, gap_over, pairs, chrom, collapsed, squished, body,
                           st.get("color_by", style.COLOR_STRAND) == style.COLOR_STRAND)
    gtv._prime_marks([it for it, _y in placed], "", gap_over, False)
    fills: dict = {}
    key_ix: dict = {}
    mate: list = []            # (x0, x1, y)
    bar_s, bar_e, read_y, read_k, read_rev, read_len, read_pt = [], [], [], [], [], [], []
    gap_arrays, gap_ys = [], []
    clips: list = []
    lo = hi = c0
    for it, yoff in placed:
        s, e = it.start, it.end
        hi = max(hi, e)
        y = float(yoff)
        faint = (shade_sec and it.secondary) or (
            shade and it.mapq is not None and it.mapq == 0)
        key = (color_of(it), faint)
        ki = key_ix.get(key)
        if ki is None:
            q = QColor(key[0])
            if faint:
                q.setAlpha(gtv._SECONDARY_ALPHA)
            fills[key] = _rgba(q)
            ki = key_ix[key] = len(key_ix)
        if pairs:
            span = gt._pair_span(it, chrom)
            if span is not None:
                x0 = e if span[1] >= s else span[1]
                x1 = max(span[1], s)
                if x1 > x0:
                    mate.append((x0, x1, y))
                    lo = min(lo, x0)
                    hi = max(hi, x1)
        (bs_, be_), gaps = gtv._bar_arrays(it, gap_over)
        if gaps is not None:
            gap_arrays.append(gaps)
            gap_ys.append(y)
        bar_s.append(bs_)
        bar_e.append(be_)
        read_y.append(y)
        read_k.append(ki)
        read_rev.append(it.strand == "-")
        read_len.append(float(e - s))
        read_pt.append(not squished and not collapsed)
        if clip_min:
            left, right = style.clips(it)
            if left >= clip_min:
                clips.append((s, y))
            if right >= clip_min:
                clips.append((e, y))
    gk = gs = ge = gy = None
    if gap_arrays:
        gs = np.concatenate([g[0] for g in gap_arrays]).astype(np.float64)
        ge = np.concatenate([g[1] for g in gap_arrays]).astype(np.float64)
        gk = np.concatenate([g[2] for g in gap_arrays])
        gy = np.repeat(np.asarray(gap_ys, np.float64), [len(g[0]) for g in gap_arrays])
    bars = None
    if bar_s:
        nb = np.fromiter((len(v) for v in bar_s), dtype=np.int64, count=len(bar_s))
        bars = (nb, np.concatenate(bar_s).astype(np.float64),
                np.concatenate(bar_e).astype(np.float64), np.asarray(read_y, np.float64),
                np.asarray(read_k, np.int64), np.asarray(read_len, np.float64),
                np.asarray(read_pt, bool), np.asarray(read_rev, bool))
    return _assemble(view, c0, collapsed, squished, body, mate, (gk, gs, ge, gy), bars,
                     fills, np.asarray(clips, np.float64).reshape(-1, 2), lo, hi)


def _build_fast(view, t, c0, placed, d, color_of, shade, shade_sec, clip_min, gap_over,
                pairs, chrom, collapsed, squished, body,
                strand_colors: bool = False) -> "_Chunk":
    """``_build`` from the flat arrays of ``_record_marks``: the per-read Python is
    only the colour, shade, strand and mate (and the mates only for pairs)."""
    n = len(placed)
    items = [it for it, _y in placed]
    ys = _row_ys(placed, d)
    starts = np.fromiter((it.start for it in items), dtype=np.int64, count=n)
    ends = np.fromiter((it.end for it in items), dtype=np.int64, count=n)
    fills: dict = {}
    key_ix: dict = {}

    def fill_ix(key) -> int:
        ki = key_ix.get(key)
        if ki is None:
            q = QColor(key[0])
            if key[1]:
                q.setAlpha(gtv._SECONDARY_ALPHA)
            fills[key] = _rgba(q)
            ki = key_ix[key] = len(key_ix)
        return ki

    flag = d.get("flag")
    if flag is not None and len(flag) == n:
        # the compiled reader gave FLAG and MAPQ: strand, faint reads and (colour by
        # strand) the colours for all reads at once (API 6)
        flag = np.asarray(flag)
        rev = (flag & 16) != 0
        faint = np.zeros(n, bool)
        if shade_sec:
            faint |= (flag & 0x900) != 0
        if shade:
            faint |= np.asarray(d["mapq"]) == 0
        if strand_colors:
            kis = (rev.astype(np.int64) * 2 + faint)
            used = np.unique(kis)
            remap = np.zeros(4, np.int64)
            for k in used.tolist():
                remap[k] = fill_ix((style.REV if k >= 2 else style.FWD, bool(k & 1)))
            kis = remap[kis]
        else:
            kis = np.fromiter((fill_ix((color_of(it), bool(f))) for it, f in
                               zip(items, faint.tolist())), dtype=np.int64, count=n)
    else:
        kis = np.empty(n, np.int64)
        rev = np.empty(n, bool)
        for i, it in enumerate(items):
            faint = (shade_sec and it.secondary) or (
                shade and it.mapq is not None and it.mapq == 0)
            kis[i] = fill_ix((color_of(it), faint))
            rev[i] = it.strand == "-"
    lo = c0
    hi = max(c0, int(ends.max())) if n else c0
    mate: list = []
    if pairs:
        for it, y in placed:
            span = gt._pair_span(it, chrom)
            if span is not None:
                s, e = it.start, it.end
                x0 = e if span[1] >= s else span[1]
                x1 = max(span[1], s)
                if x1 > x0:
                    mate.append((x0, x1, float(y)))
                    lo = min(lo, x0)
                    hi = max(hi, x1)
    go = np.asarray(d["gap_off"], np.int64)
    gk = gs = ge = gy = None
    if go[-1] > 0:
        gs = np.asarray(d["gs"][:go[-1]]).astype(np.float64)
        ge = np.asarray(d["ge"][:go[-1]]).astype(np.float64)
        gk = np.asarray(d["gk"][:go[-1]])
        gy = np.repeat(ys, np.diff(go))
    bo = np.asarray(d["bar_off"], np.int64)
    nb = np.diff(bo)
    bars = (nb, np.asarray(d["bs"][:bo[-1]]).astype(np.float64),
            np.asarray(d["be"][:bo[-1]]).astype(np.float64), ys, kis,
            (ends - starts).astype(np.float64),
            np.full(n, not squished and not collapsed), rev)
    clips = np.zeros((0, 2), np.float64)
    if clip_min:
        cl = np.asarray(d["clip_l"]) >= clip_min
        cr = np.asarray(d["clip_r"]) >= clip_min
        both = np.empty((n, 2, 2), np.float64)      # read by read: its left, then right
        both[:, 0, 0], both[:, 1, 0] = starts, ends
        both[:, 0, 1] = both[:, 1, 1] = ys
        clips = both[np.stack([cl, cr], axis=1)].reshape(-1, 2)
    return _assemble(view, c0, collapsed, squished, body, mate, (gk, gs, ge, gy), bars,
                     fills, clips, lo, hi)


def _assemble(view, c0, collapsed, squished, body, mate, gaps, bars_in, fills, clips,
              lo, hi) -> "_Chunk":
    """A chunk's instance buffer from its reads' arrays (see ``_build``)."""
    gk, gs, ge, gy = gaps
    parts: list = []
    mid = body / 2.0
    if mate:
        a = np.asarray(mate, np.float64)
        parts.append(_rows(len(a), a[:, 0] - c0, a[:, 1] - a[:, 0], a[:, 2] + mid - 0.5,
                           1.0, 0.0, 0.0, gc.SHAPE_RECT, 0.0, _rgba(gtv._MATE_LINE)))
    if gk is not None:
        sel = gk == 2                      # short splices: a thin light line
        if sel.any():
            parts.append(_rows(int(sel.sum()), gs[sel] - c0, ge[sel] - gs[sel],
                               gy[sel] + mid - 0.5, 1.0, 0.0, 0.0, gc.SHAPE_RECT, 0.0,
                               _rgba(gtv._GAP_FAINT)))
        sel = (gk == 0) | (gk == 1)
        if sel.any() and not collapsed:    # highlighted gaps: a dark line
            lw = 2.0 if body >= 6 else 1.0
            parts.append(_rows(int(sel.sum()), gs[sel] - c0, ge[sel] - gs[sel],
                               gy[sel] + mid - lw / 2, lw, 0.0, 0.0, gc.SHAPE_RECT, 0.0,
                               _rgba(gtv._DEL_LINE)))
    if bars_in is not None:
        nb, bS, bE, read_y, read_k, read_len, read_pt, rv = bars_in
        by = np.repeat(read_y, nb)
        bk = np.repeat(read_k, nb)
        rl = np.repeat(read_len, nb)
        shape = np.zeros(len(bS), np.float32)
        pt = read_pt & (nb > 0)
        if pt.any():
            first = np.cumsum(nb) - nb
            endi = np.where(rv, first, first + nb - 1)[pt]
            shape[endi] = np.where(rv[pt], gc.SHAPE_TIP_LEFT, gc.SHAPE_TIP_RIGHT)
        cols = np.asarray(list(fills.values()) or [(0, 0, 0, 0)], np.float32)
        bars = _rows(len(bS), bS - c0, bE - bS, by, float(body), 1.0, 0.0, 0.0, rl,
                     cols[bk])
        bars[:, 6] = shape
        if collapsed and gk is not None:
            sel = (gk == 0) | (gk == 1)    # collapsed: every gap a full-height block
            if sel.any():
                parts.append(_rows(int(sel.sum()), gs[sel] - c0, ge[sel] - gs[sel],
                                   gy[sel], float(body), 0.0, 0.0, gc.SHAPE_RECT, 0.0,
                                   _rgba(gtv._INTRON_FILL)))
        parts.append(bars)
    if gk is not None and not collapsed:
        sel = (gk == 3) & (ge > gs)        # short deletions: cut open once a pixel wide
        if sel.any():
            n = int(sel.sum())
            pal = view.viewport().palette()
            parts.append(_rows(n, gs[sel] - c0, ge[sel] - gs[sel], gy[sel], float(body),
                               0.0, 0.0, gc.SHAPE_OPEN, 0.0,
                               _rgba(pal.color(pal.ColorRole.Base))))
            parts.append(_rows(n, gs[sel] - c0, ge[sel] - gs[sel], gy[sel] + mid - 0.5,
                               1.0, 0.0, 0.0, gc.SHAPE_OPEN_LINE, 0.0,
                               _rgba(gtv._GAP_FAINT)))
    if len(clips):
        a = clips
        parts.append(_rows(len(a), a[:, 0] - c0, 0.0, a[:, 1] - 0.5, body + 1.0, 0.0, 0.0,
                           gc.SHAPE_CLIP, 0.0, _rgba(gtv._CLIP)))
    data = np.concatenate(parts) if parts else np.zeros((0, gc.FIELDS), np.float32)
    ch = _Chunk(data)
    ch.clips = clips
    ch.letters = None
    ch.marks_key = None
    ch.lo, ch.hi = lo, hi
    # deletion lengths for the labels drawn over the reads (as tiles keep them)
    ch.labels = None
    if gk is not None and not squished:
        sel = ((gk == 0) | (gk == 1)) & ((ge - gs) >= 2)
        if sel.any():
            ch.labels = {"i": None, "d": (gs[sel], ge[sel], gy[sel]), "body": body,
                         "dmax": int((ge[sel] - gs[sel]).max())}
    return ch


def _build_marks(view, t, ch: _Chunk, c: int) -> None:
    """Mismatch boxes, base modifications and insertion ticks of a chunk's reads (a
    second buffer, shown only at the zooms where the CPU view shows them), and the
    base letters and insertion lengths for the labels over them."""
    m = view.model
    ref = m.reference or ""
    C = chunk_bp(t)
    c0, c1 = c * C, (c + 1) * C
    _rh, _collapsed, squished, body = _geometry(view, t)
    st = t.settings
    by_quality = bool(st.get("shade_quality", True))
    show_ins = bool(st.get("show_insertions", True))
    show_mods = bool(st.get("show_mods", True))
    ins_min = max(0, int(getattr(view, "ins_over", gtv.INDEL_OVER) or 0)) + 1
    placed = _chunk_reads(view, t, c0, c1)
    got = getattr(view, "_gpu_marks_d", None)
    if FAST_BUILD and got is not None and got[0] is placed and got[1] is ref \
            and got[2] == by_quality:
        d = got[3]                        # made with the bars of this chunk
    else:
        d = _record_marks(placed, ref, None, by_quality) if FAST_BUILD else None
    view._gpu_marks_d = None
    if d is None:
        gtv._prime_marks([it for it, _y in placed], ref, None, by_quality)
    colors = view._colors
    mis_pos, mis_code, mis_step, mis_y = [], [], [], []
    ins_pos, ins_len, ins_y = [], [], []
    mods = []
    if d is not None:
        ys = _row_ys(placed, d)
        mo = np.asarray(d["mm_off"], np.int64)
        if ref and mo[-1] > 0:
            mis_pos.append(np.asarray(d["mp"][:mo[-1]]))
            mis_code.append(np.asarray(d["mc"][:mo[-1]]))
            mis_step.append(np.asarray(d["ms"][:mo[-1]]))
            mis_y.append(np.repeat(ys, np.diff(mo)))
        io_ = np.asarray(d["ins_off"], np.int64)
        if show_ins and io_[-1] > 0:
            ins_pos.append(np.asarray(d["ip"][:io_[-1]]))
            ins_len.append(np.asarray(d["il"][:io_[-1]]))
            ins_y.append(np.repeat(ys, np.diff(io_)))
        if show_mods:
            # most files carry no MM tags: asking the record first skips the per-read
            # work (_mod_arrays's own import alone was a third of a wide view's build)
            hm = d.get("has_mm")
            pick = (np.flatnonzero(np.asarray(hm)).tolist()
                    if hm is not None and len(hm) == len(placed) else None)
            for i_ in (pick if pick is not None else range(len(placed))):
                it, yoff = placed[i_]
                if pick is None:
                    seg = it.seg
                    if not (seg.has_tag("MM") or seg.has_tag("Mm")) and \
                            getattr(it, "_mod", None) is None:
                        continue
                arr = gtv._mod_arrays(it)
                if arr is not None and len(arr[0]):
                    mods.append((*arr, float(yoff)))
    for it, yoff in (placed if d is None else ()):
        y = float(yoff)
        if ref:
            arr = gtv._mismatch_arrays(it, ref, by_quality)
            if arr is not None and len(arr[0]):
                mis_pos.append(arr[0])
                mis_code.append(arr[1])
                mis_step.append(arr[2])
                mis_y.append(np.full(len(arr[0]), y))
        if show_ins:
            arr = gtv._insertion_arrays(it)
            if arr is not None and len(arr[0]):
                ins_pos.append(arr[0])
                ins_len.append(arr[1])
                ins_y.append(np.full(len(arr[0]), y))
        if show_mods:
            arr = gtv._mod_arrays(it)
            if arr is not None and len(arr[0]):
                mods.append((*arr, y))
    parts: list = []
    if mods:
        from editbrowser.backends import modbases as mb

        for pos, code, prob, codes, y in mods:
            prob = prob.astype(np.float64)
            on = prob >= 128
            alpha = np.where(on, 0.3 + 0.7 * (prob - 128) / 127.0,
                             0.3 + 0.7 * (127 - prob) / 127.0)
            rgba = np.empty((len(pos), 4), np.float32)
            off = QColor(mb.UNMODIFIED_COLOR)
            rgba[:] = (off.redF(), off.greenF(), off.blueF(), 1.0)
            for k, name in enumerate(codes):
                q = QColor(mb.MOD_COLORS.get(name, mb.OTHER_COLOR))
                rgba[on & (code == k)] = (q.redF(), q.greenF(), q.blueF(), 1.0)
            rgba[:, 3] = alpha
            parts.append(_rows(len(pos), np.asarray(pos, np.float64) - c0, 1.0, y,
                               float(body), 1.0, 0.0, gc.SHAPE_MISMATCH, 0.0, rgba))
    letters = None
    if mis_pos:
        pos = np.concatenate(mis_pos).astype(np.float64)
        code = np.concatenate(mis_code).astype(np.int64)
        step = np.concatenate(mis_step).astype(np.int64)
        ys = np.concatenate(mis_y)
        table = np.zeros((6 * 9, 4), np.float32)
        for c_ in range(6):
            base = gtv._MARK_BASES[c_] if c_ < 5 else "?"
            q = QColor(colors.get(base, (QColor("#888888"), None))[0])
            for s_ in range(9):
                a = s_ / 8 if s_ < 8 else 1.0
                table[c_ * 9 + s_] = (q.redF(), q.greenF(), q.blueF(), a * q.alphaF())
        idx = np.clip(code, 0, 5) * 9 + np.clip(step, 0, 8)
        parts.append(_rows(len(pos), pos - c0, 1.0, ys, float(body), 1.0, 0.0,
                           gc.SHAPE_MISMATCH, 0.0, table[idx]))
        if not squished:
            order = np.argsort(pos, kind="stable")
            letters = (pos[order].astype(np.int64), code[order], ys[order])
    ins_label = None
    if ins_pos:
        ip = np.concatenate(ins_pos).astype(np.float64)
        il = np.concatenate(ins_len).astype(np.float64)
        iy = np.concatenate(ins_y)
        keep = il >= ins_min
        ip, il, iy = ip[keep], il[keep], iy[keep]
        if len(ip):
            widths = gtv._ins_tick_widths(il)
            ins = _rows(len(ip), ip - c0, 0.0, iy, float(body), 0.0, 0.0,
                        gc.SHAPE_MARKER, 0.0, _rgba(gtv._INS))
            ins[:, 4] = widths
            parts.append(ins)
            big = il > 1
            if big.any() and not squished:
                ins_label = (ip[big], iy[big], il[big])
    before = ch.nbytes
    ch.set_mismatches(np.concatenate(parts) if parts
                      else np.zeros((0, gc.FIELDS), np.float32))
    ch.letters = letters
    if ins_label is not None:
        lab = dict(ch.labels) if ch.labels else {"d": None, "dmax": 0, "body": body}
        lab["i"] = ins_label
        lab["body"] = body
        ch.labels = lab
    ch.marks_key = _mark_key(view, t)
    view._gpu_vp.chunks.grew(ch, before)


# --------------------------------------------------------------------- painting


def _job_geometry(view, p, rect: QRectF):
    """(rect in viewport pixels, scissor in device pixels) of ``rect`` (painter
    coordinates) within the painter's clip, or None when nothing of it shows."""
    tr = p.transform()
    r = tr.mapRect(rect)
    struct = getattr(view, "_gpu_struct", None)
    if struct is not None:
        # a partial frame: the painter is clipped to the part painted again, but
        # the GPU draws every read in view
        r = r.intersected(struct)
    elif p.hasClipping():
        r = r.intersected(tr.mapRect(p.clipBoundingRect()))
    vp = view.viewport()
    r = r.intersected(QRectF(0, 0, vp.width(), vp.height()))
    if r.isEmpty():
        return None
    dpr = vp.devicePixelRatioF()
    x0, y0 = int(np.floor(r.left() * dpr)), int(np.floor(r.top() * dpr))
    x1, y1 = int(np.ceil(r.right() * dpr)), int(np.ceil(r.bottom() * dpr))
    return r, QRect(x0, y0, x1 - x0, y1 - y0)


def _chunks_for(view, t, a: int, b: int, build: bool):
    """[(chunk index, chunk)] covering [a, b] (built under the frame budget)."""
    m = view.model
    vp = view._gpu_vp
    base = _track_key(view, t, m.ref_id)
    C = chunk_bp(t)
    first = max(0, (a - _max_len(t, m.ref_id)) // C)
    out = []
    for c in range(first, b // C + 1):
        version = _chunk_version(t, m.ref_id, c * C, (c + 1) * C)
        if version is None:
            view._gpu_missing = getattr(view, "_gpu_missing", 0) + 1
            continue
        key = (*base, version, c)
        ch = vp.chunks.get(key)
        if ch is None and build and _loaded(t, c):
            if time.perf_counter() > view._gpu_build_until:
                view._gpu_deferred = True
            else:
                ch = _build(view, t, c, base)
                vp.chunks.put(key, ch)
        if ch is None:
            view._gpu_missing = getattr(view, "_gpu_missing", 0) + 1
            # not built yet at these rows: the one from before (the rows of a growing
            # region stay where they were) rather than a gap
            ch = _last_of(vp, t, m.ref_id, c)
        else:
            _remember(vp, t, m.ref_id, c, ch)
        if ch is not None and len(ch.data) and ch.hi > a and ch.lo <= b:
            out.append((c, ch))
    return out


def _remember(vp, t, ref_id, c, ch) -> None:
    last = getattr(vp, "_last_chunks", None)
    if last is None:
        last = vp._last_chunks = {}
    last[(id(t), ref_id, c)] = ch


def _last_of(vp, t, ref_id, c):
    last = getattr(vp, "_last_chunks", None)
    if not last:
        return None
    ch = last.get((id(t), ref_id, c))
    return ch if ch is not None and ch.buf is not None or (ch is not None
                                                            and not ch.uploaded) else None


def _marks_shown(view, t) -> tuple[bool, bool]:
    """(mismatches / modifications / insertions drawn now, close zoom)."""
    _rh, _collapsed, squished, _body = _geometry(view, t)
    close = view.ppb >= gtv.MISMATCH_MIN_PPB and not squished
    marks = close or view._mismatches_wide()
    mism_off = int(getattr(view, "mismatch_window_bp", gtv.MISMATCH_WINDOW_BP) or 0) <= 0
    st = t.settings
    any_marks = marks and ((not mism_off and bool(st.get("show_mismatches", True)))
                           or bool(st.get("show_mods", True)))
    # insertion ticks show whenever reads do (orange tick at any zoom)
    return any_marks or bool(st.get("show_insertions", True)), close


def paint_reads(view, p, t, top: int, body_h: int, a: int, b: int, *,
                build: bool = True) -> bool:
    """Reads of ``t`` in [a, b]: hand them to the GPU, and make the overlay
    transparent where they show. False when nothing was there to draw."""
    w = view.viewport().width()
    cut = view._more_cut(t)
    bottom = top + view._content_tile_h(t, body_h)
    rect = QRectF(view.label_w, top, w - view.label_w, max(0, bottom - top))
    geo = _job_geometry(view, p, rect)
    if geo is None:
        return True
    r, scissor = geo
    tr = p.transform()
    pal = view.palette()
    job = gc.ReadJob(r, scissor, tr.map(QPointF(0, top)).y(),
                     pal.color(pal.ColorRole.Base))
    ppb = float(view.ppb)
    marks, close = _marks_shown(view, t)
    C = chunk_bp(t)
    dx = tr.dx()
    chunks = _chunks_for(view, t, a, b, build)
    if not chunks and not build:
        return False
    mk = _mark_key(view, t)
    labels = []
    for c, ch in chunks:
        if marks and ch.marks_key != mk and build:
            if time.perf_counter() > view._gpu_build_until and ch.mism is not None:
                view._gpu_deferred = True          # the old marks meanwhile
            elif time.perf_counter() > view._gpu_build_until:
                view._gpu_deferred = True
            else:
                _build_marks(view, t, ch, c)
        if ch.labels:
            labels.append(ch.labels)
        job.draws.append((ch, float(view.x_of(c * C) + dx), ppb, 1.0,
                          marks and ch.mism is not None))
    gc.GpuViewport.punch(p, rect)
    view._gpu_vp.jobs.append(job)
    if view._gpu_labels is not None:
        view._gpu_labels[id(t)] = labels
    if close and ppb >= 7.0:
        _paint_letters(view, p, t, top, a, b, chunks)
    _paint_green_clips(view, p, t, top, a, b, chunks)
    return True


def _paint_letters(view, p, t, top, a, b, chunks) -> None:
    """Base letters on the mismatches (zoomed in close)."""
    ppb = view.ppb
    x_base = view.x_of(0)
    _rh, _c, squished, body = _geometry(view, t)
    if squished:
        return
    font = QFont(p.font())
    font.setPointSize(7)
    p.setFont(font)
    w = max(1.0, ppb)
    colors = view._colors
    for _c, ch in chunks:
        if ch.letters is None:
            continue
        pos, code, ys = ch.letters
        i, j = np.searchsorted(pos, [a, b + 1])
        for q, k, y in zip(pos[i:j].tolist(), code[i:j].tolist(), ys[i:j].tolist()):
            base = gtv._MARK_BASES[k] if k < 5 else "?"
            p.setPen(colors.get(base, (None, QColor("#000000")))[1])
            p.drawText(QRectF(x_base + q * ppb, top + y, w, body),
                       Qt.AlignmentFlag.AlignCenter, base)


def _paint_green_clips(view, p, t, top, a, b, chunks) -> None:
    """Clips at a canonical splice edge of the selected transcript are teal, like
    that edge (the GPU drew every clip grey)."""
    span = view.visible_span()
    if span is None or span[1] - span[0] > gtv.MATCH_SPAN:
        return
    good = [e for e, ok in view.edge_verdicts(*span).items() if ok]
    if not good:
        return
    xs = np.asarray([view.x_of(e) for e in good])
    x_base = view.x_of(0)
    ppb = view.ppb
    _rh, _c, _s, body = _geometry(view, t)
    from PySide6.QtCore import QLineF
    from PySide6.QtGui import QPen

    lines = []
    for _c, ch in chunks:
        cl = ch.clips
        if cl is None or not len(cl):
            continue
        x = x_base + cl[:, 0] * ppb
        near = np.abs(x[:, None] - xs[None, :]).min(axis=1) <= 1.5
        for xi, y in zip(x[near].tolist(), cl[near, 1].tolist()):
            yy = top + y
            lines.append(QLineF(xi, yy - 0.5, xi, yy + body + 0.5))
    if lines:
        p.setPen(QPen(gtv.GENE_MATCH, 1.0))
        p.drawLines(lines)


def paint_aln_track(view, p, t, top, h, bp0, bp1, w, mid) -> bool:
    """GPU version of ``_paint_aln_track`` for views where reads are shown. False:
    not handled here (wide views, nothing to show), the CPU path draws it."""
    if not view._aln_reads_here(t):
        return False
    span = view._reads_span(t, bp0, bp1, w)
    body_h = h - gtv.TRACK_GAP
    if not t.grouped and (isinstance(span, tuple) or (
            isinstance(span, str) and span.startswith("Loading"))):
        # a sideways scroll shifts the overlay here (labels move with the reads)
        view._blit_rects.append((top, body_h - view._more_cut(t)))
    if isinstance(span, tuple):
        a, b = span
        paint_reads(view, p, t, top, body_h, a, b)
        view._paint_read_labels(p, t, top, body_h)
        if t.grouped:
            view._paint_group_heads(p, t, top, h, w)
        return True
    if isinstance(span, str) and span.startswith("Loading"):
        view._gpu_loading = True
        view._gpu_missing = getattr(view, "_gpu_missing", 0) + 1
        # a new place still loading: whatever reads are already on the GPU stay
        a = max(0, view.bp_at(max(view.label_w, view.x_of(bp0))))
        b = max(a + 1, view.bp_at(min(w, view.x_of(bp1))))
        if not paint_reads(view, p, t, top, body_h, a, b, build=False):
            p.setPen(view._note_pen(span, mid))
            p.drawText(QRectF(view.label_w + 6, top + 2, w - view.label_w - 12, gtv.NOTE_H),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, span)
        return True
    return False
