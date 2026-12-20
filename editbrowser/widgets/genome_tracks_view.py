"""Drawing of genome-browser tracks (annotations, PAF / BLAST / SAM / BAM) in the
contig view. ``GenomeTracksMixin`` is mixed into ``ContigCanvas``: it only uses
the canvas geometry (``x_of``, ``bp_at``, ``ppb``, ``label_w``) and its model.

Data come from ``backends/genome_tracks.py``; nothing here reads files.
"""

from __future__ import annotations

import os
import threading
from pathlib import Path

import numpy as np
from PySide6.QtCore import QLineF, QPointF, QRectF, Qt, QTimer
from PySide6.QtGui import (
    QColor,
    QCursor,
    QFont,
    QFontMetrics,
    QLinearGradient,
    QImage,
    QPainter,
    QPainterPath,
    QPen,
    QPolygonF,
)
from PySide6.QtWidgets import QWidget

from editbrowser.backends import alignment_style as style
from editbrowser.ui import palette as _pal
from editbrowser.backends import genome_tracks as gt

ANN_ROW_H = 14
ANN_SQUISH_H = 6
ALN_COV_H = 26
DEFAULT_COVERAGE_SCALE = "log"   # BAM coverage strip: log depth by default
ALN_ROW_H = 10
ALN_SQUISH_H = 4
ALN_COLLAPSE_H = 2          # collapsed: 2 px lines, no gap, a density picture
NOTE_H = 14
TRACK_GAP = 6
OVERLAY_H = 16              # a band under a track's rows for spans laid over it (blocks)
MISSING_SEQ_NOTE = "No reads:"   # a BAM with no sequence by the name in view
ROWS_AIR = 2                # at most this under the last read row, in every display mode
DEFAULT_ANN_ROWS = 8
DEFAULT_ALN_ROWS = 20       # rows of an alignment track in the old row-count setting
SIGNAL_H = 60               # a bigWig / bedGraph track's default height
SIGNAL_COLOR = "#3a6ea5"
VAR_SITE_H = 24             # a VCF track's variant band (allele frequency bars)
VAR_ROW_H = 10              # one sample's genotype row (Squished: VAR_SQUISH_H)
VAR_SQUISH_H = 4
DEFAULT_VAR_ROWS = 30       # samples shown by default (Show all / a drag: more)
JUNCTION_H = 80             # a splice junction track's default height (room for labels)
JUNCTION_MIN_H = 40         # Track height menu / drag floor
JUNCTION_MAX_H = 150        # Track height menu / drag ceiling
COVERAGE_H = 35             # standalone BAM coverage track default height
JUNCTION_COLORS = ("#d9a21b", "#3f7fbf", "#8a6aa8")    # + strand gold, − blue, unknown
JUNCTION_LABEL_H = 12       # px: read-count / support-% label row
JUNCTION_LABEL_GAP = 2      # px between stacked label layers
DEFAULT_ALN_TRACK_H = 320   # a BAM / SAM track is at most this tall unless resized
SHOW_ALL_MAX_H = 12_000     # Track height > Show all: as tall as the rows need, up to this
MIN_ROWS_H = 12           # a track dragged shorter still keeps one row
RESIZE_GRAB = 4           # px either side of a track's bottom line that resize it
TRACK_DRAG_THRESH = 6     # px before a name-column press shows the reorder drop line
MAX_DRAWN = 30_000        # above this, paint only the rows on screen (not every read)
MISMATCH_MIN_PPB = 0.5    # draw mismatches from 2 bp per pixel
MISMATCH_WINDOW_BP = 200_000  # and in views up to this wide (Display > Mismatches)
INDEL_OVER = 5            # insertions / deletions drawn when longer than this (Display)
# past BAM_READ_WINDOW: coverage graph + note (no empty read-row stack)
WIDE_ALN_H = ALN_COV_H + 2 + NOTE_H
WIDE_JUNCTION_H = NOTE_H + 8

GROUP_HEAD_H = 14         # band with a group's name, above its rows

MODE_EXPANDED = "expanded"
MODE_SQUISHED = "squished"
MODE_COLLAPSED = "collapsed"      # reads as thin touching lines (alignment tracks)

_SECONDARY_ALPHA = 90
_COV_FILL = QColor("#a9a9a9")
_INS = QColor("#f07800")      # orange: apart from every base colour (C is violet; qian)
# Zoomed-out insertion ticks by length class (px). >3 kb is half the old max (~9 → 4.5);
# shorter classes step down from that so a 30 bp and a 2 kb insert stay distinct.
INS_TICK_MIN = 1.5
INS_TICK_MAX = 4.5
INS_TICK_CLASSES = (          # (upper bound exclusive, width); last bound is open
    (50, 1.5),                # 0–50
    (100, 2.0),               # 50–100
    (500, 2.5),               # 100–500
    (1000, 3.2),              # 500–1000
    (3000, 3.8),              # 1000–3000
    (None, 4.5),              # > 3000
)
_CLIP = QColor("#8f949b")   # mid grey end cap (qian: not black), apart from the insertion I-bar and red
_MATE_LINE = QColor("#9aa0a8")
_DEL_LINE = QColor(34, 34, 34)              # deletion (D) gaps: a dark, thicker line
_GAP_FAINT = QColor(150, 155, 165, 150)     # a gap not highlighted: a thin light line
_INTRON_FILL = QColor(40, 110, 215, 190)    # collapsed reads: splice gaps, deeper than any read colour
INTRON_MIN_GAP = 20         # a gap this long between aligned blocks is a splice, not a deletion
_SEL_FILL = QColor(31, 95, 191, 22)
_SEL_EDGE = QColor("#1f5fbf")
DEFAULT_CLIP_MIN = 20     # mark soft clips of at least this many bases
GENE_FORWARD = QColor("#d9a21b")    # a curated track: strands in two colours
GENE_REVERSE = QColor("#3f7fbf")
GENE_SELECTED = QColor("#000000")   # neutral black frame: red means "problem" (qian)
GENE_EDGE_GRAB = 12       # px either side of an exon edge that drag it
GENE_MARKS_SPAN = 2_000_000     # wider views: splice sites are not checked
# While the camera moves over a chromosome-scale view, missing tiles use IGV
# bounds bars. Settled tiles (and the editing track) always draw real transcripts;
# pan then only blits those pictures — that is why the editor feels smooth.
ANN_DETAIL_PX = 3
ANN_BAR_GENE_BP = 2000          # overview LOD when this many bp are still < ANN_DETAIL_PX
ANN_BATCH_FEATURES = 120        # overview LOD only when at least this many features
# the Display section: how annotation tracks are drawn (one setting for all of them)
ANN_STYLE_DEFAULT = {
    "label": "below",         # on the gene, below it (default), or off
    "model_h": 11,            # px: gene / feature bar height
    "gap": 3,                 # px between rows
    "label_pt": 7,            # label font size
    "forward": "#d9a21b",     # the editing track's + and - strand colours
    "reverse": "#3f7fbf",
    "arrows": True,           # strand chevrons along features
    "hover_info": True,       # details hover card on annotation tracks
}
GENE_SNAP_PX = 8          # a dragged edge this near an evidence edge snaps to it
GENE_MATCH = QColor("#00a6a6")    # allowed splice edge / RNA-supported intron or drag:
                                  # teal, apart from red for colour-blind viewers
GENE_EVIDENCE = QColor("#c77700")  # drag snapped to annotation / isoform (no reads, no step)
GENE_PROBLEM = QColor("#d7191c")   # a failing check: wrong splice site, intron no read spans
GENE_MINOR = QColor("#5b2a86")     # GC-AG / AT-AC: alternative splice sites (violet, not red)
# (all of these are rebound by editbrowser.ui.palette.apply: Display > Colours)
PREVIEW_GREY = QColor("#a3a3a3")    # predicted isoforms, not added yet
MATCH_SPAN = 100_000      # the green edge-match marks show in views up to this wide
COVERAGE_EDGE_SPAN = 100_000    # coverage steps count as edges in views up to this wide
COVERAGE_EDGE_MIN = 5           # ... where the mean depth on the high side is at least this
COVERAGE_EDGE_W = 10            # ... over this many bases on each side


def _splice_starts(it) -> frozenset:
    """Reference positions where the read's splice gaps start (CIGAR N, or cs ``~``
    after ``cs_details``); other gaps are deletions. Reads with neither CIGAR nor a
    resolved cs tag: gaps of INTRON_MIN_GAP or more."""
    got = getattr(it, "_nst", None)
    if got is not None:
        return got
    # PAF / cs: split blocks and mark ~ introns before falling back to size
    if getattr(it, "cs", None):
        gt.cs_details(it)
        got = getattr(it, "_nst", None)
        if got is not None:
            return got
    seg = getattr(it, "seg", None)
    cig = getattr(seg, "cigartuples", None) if seg is not None else None
    if cig is None:
        parts = it.ref_blocks
        got = frozenset(e0 for (_s0, e0, _q), (s1, _e, _q1) in zip(parts, parts[1:])
                        if s1 - e0 >= INTRON_MIN_GAP)
    else:
        pos, starts = it.start, []
        for op, n in cig:
            if op == 3:                  # N
                starts.append(pos)
            if op in (0, 2, 3, 7, 8):    # M D N = X move along the reference
                pos += n
        got = frozenset(starts)
    try:
        it._nst = got
    except AttributeError:
        pass
    return got


_MARK_BASES = "ACGTN"    # mismatch base codes 0-4; 5 = any other letter


def _keep_on(it, name: str, value) -> None:
    try:
        setattr(it, name, value)
    except AttributeError:
        pass


def _new_label_sink(top) -> dict:
    return {"top": top, "i": [], "d": [], "body": 0}


def _pack_label_sink(sink):
    """A baked tile's read labels as arrays in bases (y from the track top), or None."""
    if not sink["i"] and not sink["d"]:
        return None

    def cat(parts, n):
        if not parts:
            return None
        return tuple(np.concatenate([q[j] for q in parts]) for j in range(n))

    d = cat(sink["d"], 3)
    return {"i": cat(sink["i"], 3), "d": d, "body": sink["body"],
            "dmax": int((d[1] - d[0]).max()) if d is not None else 0}


def _gap_plan(it, gap_over):
    """(bars, gaps) of a read for Display > Gaps, worked out once per read and size:
    bars are its aligned blocks with short deletions joined in (fewer bars to draw:
    long reads hold hundreds of small deletions); gaps are arrays (start, end, kind):
    0 deletion and 1 splice highlighted, 2 a short splice, 3 a short deletion inside
    the joined bar. Short ones are drawn open with a thin light line where they are a
    pixel wide or more (see _paint_alignment_rows). ``gap_over`` None: none
    highlighted. Scrolling redraws the same reads in tile after tile."""
    got = getattr(it, "_gp", None)
    parts = it.ref_blocks
    if got is not None and got[0] == gap_over and got[4] is parts:
        return got[1], got[2]
    if len(parts) < 2:
        plan = (parts, None)
    else:
        splices = _splice_starts(it)
        joined = [list(parts[0])]
        gs: list = []
        ge: list = []
        gk: list = []
        for (_s0, e0, _q0), (s1, e1, q1) in zip(parts, parts[1:]):
            if s1 <= e0:
                joined.append([s1, e1, q1])
                continue
            big = gap_over is not None and s1 - e0 > gap_over
            if e0 in splices:
                kind = 1 if big else 2
                joined.append([s1, e1, q1])
            elif big:
                kind = 0
                joined.append([s1, e1, q1])
            else:
                kind = 3
                joined[-1][1] = e1
            gs.append(e0)
            ge.append(s1)
            gk.append(kind)
        bars = tuple(tuple(j) for j in joined) if len(joined) != len(parts) else parts
        gaps = (np.asarray(gs, dtype=np.int64), np.asarray(ge, dtype=np.int64),
                np.asarray(gk, dtype=np.int8)) if gs else None
        plan = (bars, gaps)
    _keep_on(it, "_gp", (gap_over, plan[0], plan[1], None, parts))
    return plan


def _bar_arrays(it, gap_over):
    """A read's bars (see _gap_plan) as arrays (starts, ends) plus its gap arrays,
    kept on the read: a tile draws every bar of its reads in one go."""
    got = getattr(it, "_gp", None)
    if got is not None and got[4] is _FROM_RECORD and got[0] == gap_over:
        return got[3], got[2]            # worked out by ``_prime_marks``
    parts = it.ref_blocks
    if got is not None and got[0] == gap_over and got[3] is not None and (
            got[4] is parts or (len(parts) == 1 and got[4] == parts)):
        return got[3], got[2]
    if len(parts) > 1:
        bars, gaps = _gap_plan(it, gap_over)
    else:
        bars, gaps = parts, None
    if bars:
        arr = np.asarray(bars, dtype=np.int64)[:, :2]
        bs, be = np.ascontiguousarray(arr[:, 0]), np.ascontiguousarray(arr[:, 1])
    else:
        bs = be = np.zeros(0, dtype=np.int64)
    _keep_on(it, "_gp", (gap_over, bars, gaps, (bs, be), parts))
    return (bs, be), gaps


def _in_clip_pieces(p: QPainter, rect: QRectF, draw) -> None:
    """Call ``draw()`` once for each piece of the painter's clip inside ``rect``, with
    that piece alone as the clip. A paint during a sideways scroll is clipped to an
    uneven region (the strip that came into view, the names, the ruler), and Qt draws
    through such a region about four times slower than through one rectangle; the
    pixels come out the same."""
    if not p.hasClipping():
        draw()
        return
    from PySide6.QtCore import QRect

    r = QRect(int(rect.x()) - 1, int(rect.y()) - 1, int(rect.width()) + 3,
              int(rect.height()) + 3)
    part = p.clipRegion().intersected(r)
    if part.isEmpty():
        return
    if part.rectCount() == 1 and part.boundingRect() == r:
        draw()                     # all of it is inside the clip: as it is
        return
    for piece in part:
        p.save()
        p.setClipRect(piece, Qt.ClipOperation.ReplaceClip)
        draw()
        p.restore()


def _wrap_note(note: str, width_of, fm, most: int) -> list[str]:
    """A track note on lines no wider than ``width_of(line number)``, broken after
    "; " or ", " (a word longer than a line stays whole, and is shortened when
    drawn), at most ``most`` lines: what is left joins the last one."""
    import re

    parts = re.split(r"(?<=[;,]) ", note)
    lines: list[str] = []
    cur = ""
    for part in parts:
        cand = f"{cur} {part}" if cur else part
        if cur and fm.horizontalAdvance(cand) > width_of(len(lines)) \
                and len(lines) + 1 < most:
            lines.append(cur)
            cur = part
        else:
            cur = cand
    lines.append(cur)
    return lines


def _bars_as_image(p: QPainter, x0: float, zero_y: float, ys, has, color) -> bool:
    """A signal track's bars (column i from ``zero_y`` to ``ys[i]`` where ``has``),
    made with NumPy as one image and drawn in one call: pixel for pixel what the
    step outlines drawn with QPolygonF give (no antialiasing, opaque colour; Qt puts
    corners on 1/64 of a device pixel and fills a pixel whose centre lies below the
    top edge and on or above the bottom one). Each QPointF made in Python lets go of
    the interpreter lock, so with files loading behind, the outlines took 20 ms a
    frame. False when it cannot be used here (the caller draws the outlines)."""
    try:
        n = len(ys)
        if not n or not has.any() or color.alpha() != 255 \
                or p.renderHints() & QPainter.RenderHint.Antialiasing:
            return False
        T = p.deviceTransform()
        if T.m12() or T.m21() or T.m11() != T.m22() or T.m11() <= 0:
            return False
        dpr = float(T.m11())
        dx, dy = T.dx(), T.dy()
        if dx != int(dx) or dy != int(dy) or x0 * dpr != int(x0 * dpr) \
                or dpr != int(dpr):
            return False
        d = int(dpr)
        ys = np.asarray(ys, dtype=np.float64)
        y_dev = np.round((ys * dpr + dy) * 64) / 64
        z_dev = round((float(zero_y) * dpr + dy) * 64) / 64
        lo = np.where(has, np.minimum(y_dev, z_dev), np.inf)
        hi = np.where(has, np.maximum(y_dev, z_dev), -np.inf)
        r0 = int(np.floor(lo[has].min())) - 1
        r1 = int(np.ceil(hi[has].max())) + 1
        H = r1 - r0
        if H <= 0 or H * n * d > 40_000_000:
            return False
        centre = (np.arange(r0, r1, dtype=np.float64) + 0.5)[:, None]
        m = (centre > lo[None, :]) & (centre <= hi[None, :])
        if d > 1:
            m = np.repeat(m, d, axis=1)
        px = np.uint32(0xFF000000 | (color.red() << 16) | (color.green() << 8) | color.blue())
        buf = np.ascontiguousarray(np.where(m, px, np.uint32(0)), dtype=np.uint32)
        from PySide6.QtGui import QImage

        W = n * d
        img = QImage(buf.data, W, H, W * 4, QImage.Format.Format_ARGB32_Premultiplied)
        img.setDevicePixelRatio(dpr)
        p.save()
        p.resetTransform()
        # what is left is the screen's scale and any offset of a grab of a parent
        B = p.deviceTransform()
        if B.m12() or B.m21() or B.m11() != dpr or B.m22() != dpr:
            p.restore()
            return False
        p.drawImage(QPointF((x0 * dpr + dx - B.dx()) / dpr, (r0 - B.dy()) / dpr), img)
        p.restore()
        return True
    except Exception:  # noqa: BLE001 - draw the outlines instead
        return False


def _painter_x_span(p) -> tuple[float, float] | None:
    """The x range (painter coordinates) that ``p`` can draw in, or None when unsure."""
    try:
        T = p.worldTransform()
        if T.m12() or T.m21() or T.m11() <= 0:
            return None
        dev = p.device()
        inv, ok = T.inverted()
        if not ok or dev is None:
            return None
        lo, hi = inv.map(QPointF(0, 0)).x(), inv.map(QPointF(dev.width(), 0)).x()
        if p.hasClipping():
            r = p.clipBoundingRect()
            if not r.isEmpty():
                lo, hi = max(lo, r.left()), min(hi, r.right())
        return lo, hi
    except Exception:  # noqa: BLE001 - draw them all
        return None


_SIG_POOL = None
_SIG_PENDING: set = set()


def _signal_tile_later(store: dict, t, ref_id: str, key: tuple, k: int, T: int,
                       ppb: float, length: int) -> None:
    """Work out signal tile ``k`` of track ``t`` on a worker thread and keep it in
    ``store`` under ``key`` (nothing is drawn from here; the next paint finds it)."""
    global _SIG_POOL
    if key in _SIG_PENDING or len(_SIG_PENDING) > 32:
        return
    ta = int(k * T / ppb)
    tb = min(length, max(ta + 1, int((k + 1) * T / ppb)))
    if tb <= ta:
        return
    if _SIG_POOL is None:
        from concurrent.futures import ThreadPoolExecutor

        _SIG_POOL = ThreadPoolExecutor(max_workers=1, thread_name_prefix="signal-tiles")
    _SIG_PENDING.add(key)

    def run() -> None:
        try:
            got = t.signal(ref_id, ta, tb, T)
            if got is not None and len(got) == T and key not in store:
                if len(store) > 512:
                    store.clear()
                store[key] = np.asarray(got, dtype=np.float32)
        except Exception:  # noqa: BLE001 - made on the window thread when drawn
            pass
        finally:
            _SIG_PENDING.discard(key)

    try:
        _SIG_POOL.submit(run)
    except RuntimeError:            # shutting down
        _SIG_PENDING.discard(key)


def _settings_key(t) -> tuple:
    """A track's settings as a hashable key (what it reads may depend on them)."""
    try:
        return tuple(sorted((str(k), repr(v)) for k, v in t.settings.items()))
    except Exception:  # noqa: BLE001
        return ()


def _blit(p: QPainter, x: float, y: float, pm) -> None:
    """``p.drawPixmap(QPointF(x, y), pm)``, only where the clip lets it draw."""
    d = max(pm.devicePixelRatioF(), 1e-9)
    if x == int(x) and y == int(y):
        # the int form: PySide lets go of the interpreter lock for the QPointF one,
        # and getting it back waited for a loading thread on every tile
        ix, iy = int(x), int(y)
        draw = lambda: p.drawPixmap(ix, iy, pm)  # noqa: E731
    else:
        draw = lambda: p.drawPixmap(QPointF(x, y), pm)  # noqa: E731
    _in_clip_pieces(p, QRectF(x, y, pm.width() / d, pm.height() / d), draw)


class _TileStrip:
    """A zoom snapshot kept as its tiles: put together into one pixmap on first use."""

    __slots__ = ("_parts", "_w", "_h", "_dpr", "_pm")

    def __init__(self, parts, w: int, h: int, dpr: float) -> None:
        self._parts, self._w, self._h, self._dpr, self._pm = parts, w, h, dpr, None

    def isNull(self) -> bool:  # noqa: N802 - like QPixmap
        return False

    def pixmap(self):
        if self._pm is None:
            from PySide6.QtGui import QPixmap

            pm = QPixmap(int(self._w * self._dpr), int(self._h * self._dpr))
            pm.setDevicePixelRatio(self._dpr)
            pm.fill(Qt.GlobalColor.transparent)
            tp = QPainter(pm)
            for dx, tile in self._parts:
                tp.drawPixmap(QPointF(dx, 0), tile)
            tp.end()
            self._pm, self._parts = pm, ()
        return self._pm


_FROM_RECORD = object()     # ``_gp`` of a read whose marks came from ``_prime_marks``


def _prime_marks(items, ref: str, gap_over, by_quality: bool) -> None:
    """Bars, gaps, mismatches, insertions and clips of many BAM reads in one compiled
    call (worked out read by read in Python, a first draw of a long-read tile took
    over 100 ms). Same arrays as ``_bar_arrays``, ``_mismatch_arrays``,
    ``_insertion_arrays`` and ``alignment_style.clips``, kept on each read."""
    marks = getattr(gt._RS, "read_marks", None)
    if marks is None:
        return
    rec_type = gt._RS.Record
    todo = []
    for it in items:
        if type(it) is not gt.BamItem or type(it.seg) is not rec_type:
            continue
        gp, mk = getattr(it, "_gp", None), getattr(it, "_mk", None)
        if (gp is None or gp[4] is not _FROM_RECORD or gp[0] != gap_over
                or (ref and (mk is None or mk[0] is not ref or mk[1] != by_quality))):
            todo.append(it)
    if not todo:
        return
    d = marks([it.seg for it in todo], gt._reference_codes(ref) if ref else None,
              -1 if gap_over is None else int(gap_over), bool(by_quality))
    bo, bs, be = d["bar_off"].tolist(), d["bs"], d["be"]
    go, gs, ge, gk = d["gap_off"].tolist(), d["gs"], d["ge"], d["gk"]
    mo, mp, mc, ms = d["mm_off"].tolist(), d["mp"], d["mc"], d["ms"]
    io, ip, il = d["ins_off"].tolist(), d["ip"], d["il"]
    cl, cr = d["clip_l"].tolist(), d["clip_r"].tolist()
    for i, it in enumerate(todo):
        g0, g1 = go[i], go[i + 1]
        gaps = (gs[g0:g1], ge[g0:g1], gk[g0:g1]) if g1 > g0 else None
        it._gp = (gap_over, None, gaps, (bs[bo[i]:bo[i + 1]], be[bo[i]:bo[i + 1]]),
                  _FROM_RECORD)
        if ref:
            m0, m1 = mo[i], mo[i + 1]
            it._mk = (ref, by_quality, (mp[m0:m1], mc[m0:m1], ms[m0:m1]) if m1 > m0
                      else None)
        if getattr(it, "_ia", None) is None:
            i0, i1 = io[i], io[i + 1]
            it._ia = ((ip[i0:i1], il[i0:i1]) if i1 > i0 else None,)
        if getattr(it, "_clip", None) is None:
            it._clip = (cl[i], cr[i])


def _fill_rects_fast(p, x, y, w, h, colors) -> bool:
    """Fill rectangles (float arrays in the painter's coordinates; ``colors`` 0xAARRGGBB
    per rectangle, in drawing order) with the compiled filler into a layer that is then
    put on the image in one call. Pixel for pixel what ``drawRects`` with no pen and
    no antialiasing gives. False when it cannot be used here (the caller draws them)."""
    fill = getattr(gt._RS, "fill_rects", None)
    if fill is None or not len(x):
        return False
    from PySide6.QtGui import QImage, QPixmap

    dev = p.device()
    if not isinstance(dev, (QImage, QPixmap)) or p.hasClipping() or p.renderHints() & \
            QPainter.RenderHint.Antialiasing:
        return False
    T = p.deviceTransform()
    if T.m12() or T.m21() or T.isRotating() or T.m11() <= 0 or T.m22() <= 0:
        return False
    sx, sy, dx, dy = T.m11(), T.m22(), T.dx(), T.dy()
    W, H = dev.width(), dev.height()
    # only the part the rectangles reach (rounded out to whole device pixels)
    x0 = max(0, int(np.floor((x.min()) * sx + dx)))
    y0 = max(0, int(np.floor((y.min()) * sy + dy)))
    x1 = min(W, int(np.ceil((x + w).max() * sx + dx)) + 1)
    y1 = min(H, int(np.ceil((y + h).max() * sy + dy)) + 1)
    if x1 <= x0 or y1 <= y0:
        return True
    lay = QImage(x1 - x0, y1 - y0, QImage.Format.Format_ARGB32_Premultiplied)
    lay.fill(0)
    buf = np.frombuffer(lay.bits(), np.uint32)
    fill(buf, x1 - x0, y1 - y0, lay.bytesPerLine() // 4, x0, y0, (0, 0, W - 1, H - 1),
         sx, sy, dx, dy,
         np.ascontiguousarray(x, dtype=np.float64), np.ascontiguousarray(y, dtype=np.float64),
         np.ascontiguousarray(w, dtype=np.float64), np.ascontiguousarray(h, dtype=np.float64),
         np.ascontiguousarray(colors, dtype=np.uint32))
    dpr = dev.devicePixelRatio() or 1.0
    lay.setDevicePixelRatio(dpr)
    p.save()
    p.resetTransform()
    p.drawImage(QPointF(x0 / dpr, y0 / dpr), lay)
    p.restore()
    return True


def _mismatch_arrays(it, ref: str, by_quality: bool):
    """A read's mismatches as arrays (position, base code, opacity step 0-8), worked
    out once per read and reference; None when it has none."""
    got = getattr(it, "_mk", None)
    if got is not None and got[0] is ref and got[1] == by_quality:
        return got[2]
    mm = gt.mismatches_against(it, ref, 0, 1 << 60, offsets=True)
    arr = None
    if mm:
        pos = np.fromiter((m[0] for m in mm), dtype=np.int64, count=len(mm))
        code = np.fromiter((_MARK_BASES.find(m[1]) % 6 if m[1] in _MARK_BASES else 5
                            for m in mm), dtype=np.int8, count=len(mm))
        step = np.full(len(mm), 8, dtype=np.int8)
        quals = style.qualities(it) if by_quality else None
        if quals is not None and len(quals):
            ks = np.fromiter((m[2] for m in mm), dtype=np.int64, count=len(mm))
            ok = (ks >= 0) & (ks < len(quals))
            if ok.any():
                qa = np.frombuffer(bytes(quals), dtype=np.uint8) \
                    if isinstance(quals, (bytes, bytearray, memoryview)) else np.asarray(quals)
                q = qa[ks[ok]].astype(np.float64)
                alpha = np.where(q >= 20, 1.0,
                                 np.where(q < 5, 0.15, 0.15 + 0.85 * (q - 5) / 15.0))
                step[ok] = np.rint(alpha * 8).astype(np.int8)
        arr = (pos, code, step)
    _keep_on(it, "_mk", (ref, by_quality, arr))
    return arr


def _mod_arrays(it):
    """A read's base modifications (MM / ML tags) on the reference: (positions,
    index into codes, probability 0-255, codes), worked out once per read; None
    when it has none."""
    got = getattr(it, "_mod", None)
    if got is not None:
        return got[0]
    arr = None
    seg = getattr(it, "seg", None)
    if seg is not None and hasattr(it, "_lay"):
        from editbrowser.backends import modbases as mb

        try:
            # the tags first: laying out the read's CIGAR (in Python) for every read
            # of a file without them was most of a long-read tile's drawing time
            if mb.read_tags(seg)[0]:
                arr = mb.read_marks(seg, it._lay()[0])
        except (ValueError, TypeError, AttributeError):
            arr = None
    _keep_on(it, "_mod", (arr,))
    return arr


def _ins_tick_width(n: float) -> float:
    """Screen width of an insertion mark when zoomed out, by length class.

    Classes: 0–50, 50–100, 100–500, 500–1000, 1000–3000, >3000 bp. The largest
    class is ``INS_TICK_MAX`` (half the old continuous-scale max); smaller classes
    step down from it."""
    n = max(float(n), 0.0)
    for hi, w in INS_TICK_CLASSES:
        if hi is None or n < hi:
            return float(w)
    return float(INS_TICK_MAX)


_TICK_BOUNDS = np.asarray([hi for hi, _w in INS_TICK_CLASSES if hi is not None], dtype=np.float64)
_TICK_WIDTHS = np.asarray([w for _hi, w in INS_TICK_CLASSES]
                          + ([] if INS_TICK_CLASSES[-1][0] is None else [INS_TICK_MAX]),
                          dtype=np.float64)


def _ins_tick_widths(lengths) -> np.ndarray:
    """``_ins_tick_width`` of every length at once."""
    n = np.maximum(np.asarray(lengths, dtype=np.float64), 0.0)
    return _TICK_WIDTHS[np.searchsorted(_TICK_BOUNDS, n, side="right")]


def _collapse_overlapping_ins(ip, il, iy, ix, widths, pad: float = 1.0):
    """On each read row, when insertion marks would touch or overlap on screen, keep
    only the longer insertion (its position and width). Two small neighbours must
    never paint as one fat bar whose width looks like the sum of both."""
    n = len(ip)
    if n <= 1:
        return ip, il, iy, ix, widths
    order = np.lexsort((ix, iy))
    ip, il, iy, ix, widths = (a[order] for a in (ip, il, iy, ix, widths))
    fast = getattr(gt._RS, "collapse_ins", None)
    if fast is not None:
        keep = fast(np.ascontiguousarray(ix, dtype=np.float64),
                    np.ascontiguousarray(iy, dtype=np.float64),
                    np.ascontiguousarray(il, dtype=np.int64),
                    np.ascontiguousarray(widths, dtype=np.float64), float(pad))
        return ip[keep], il[keep], iy[keep], ix[keep], widths[keep]
    keep = np.ones(n, dtype=bool)
    max_w = float(np.max(widths)) if n else 0.0
    for i in range(n):
        if not keep[i]:
            continue
        for j in range(i + 1, n):
            if iy[j] != iy[i]:
                break
            if not keep[j]:
                continue
            # edges within ``pad`` px → would read as one merged block
            if abs(float(ix[j]) - float(ix[i])) < 0.5 * (float(widths[i]) + float(widths[j])) + pad:
                if int(il[j]) > int(il[i]):
                    keep[i] = False
                    break
                keep[j] = False
            elif float(ix[j]) - float(ix[i]) >= 0.5 * (float(widths[i]) + max_w) + pad:
                break                   # further along the row cannot overlap i
    return ip[keep], il[keep], iy[keep], ix[keep], widths[keep]


def _insertion_arrays(it):
    """A read's insertions as arrays (position, length), once per read; or None."""
    got = getattr(it, "_ia", None)
    if got is not None:
        return got[0]
    ins = style.insertions(it)
    arr = (np.fromiter((i[0] for i in ins), dtype=np.int64, count=len(ins)),
           np.fromiter((i[1] for i in ins), dtype=np.int64, count=len(ins))) \
        if ins else None
    _keep_on(it, "_ia", (arr,))
    return arr


def inserted_sequences(it, a: int, b: int, over: int = 0) -> list[tuple[int, str]]:
    """(reference position, inserted bases) of a read's insertions at positions in
    [a, b] longer than ``over`` bases, read from its CIGAR and sequence."""
    seg = getattr(it, "seg", None)
    cig = getattr(seg, "cigartuples", None) if seg is not None else None
    seq = getattr(seg, "query_sequence", None) if seg is not None else None
    if not cig or not seq:
        return []
    out = []
    r, q = int(it.start), 0
    for op, n in cig:
        if op in (0, 7, 8):          # M = X: both move on
            r += n
            q += n
        elif op == 1:                # I: bases in the read only
            if n > over and a <= r <= b:
                out.append((r, seq[q:q + n]))
            q += n
        elif op in (2, 3):           # D N: the genome only
            r += n
        elif op == 4:                # S
            q += n
        if r > b and op != 1:
            break
    return out


def insertions_fasta(items, chrom: str, a: int, b: int, over: int = 0) -> tuple[str, int]:
    """FASTA of the insertions of these reads in [a, b] (longer than ``over``): each
    headed by read, position, length and strand. (text, how many)."""
    out = []
    for it in items:
        for pos, bases in inserted_sequences(it, a, b, over):
            name = getattr(it, "name", "") or "read"
            out.append(f">{name} {chrom}:{pos} length={len(bases)} strand={it.strand}\n"
                       + "\n".join(bases[k:k + 70] for k in range(0, len(bases), 70)))
    return ("\n".join(out) + "\n") if out else "", len(out)


class _no_ctx:
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _pointed_bar(x0: float, x1: float, y: float, h: float, rev: bool,
                 tip: float | None = None) -> QPolygonF:
    """A bar from x0 to x1 whose strand end is an arrow point, kept inside x0..x1 so
    it never reaches into the next item on the row."""
    d = tip if tip is not None else min(max(3.0, h * 0.5), (x1 - x0) * 0.5)
    m = y + h / 2
    if rev:
        pts = [(x0, m), (x0 + d, y), (x1, y), (x1, y + h), (x0 + d, y + h)]
    else:
        pts = [(x0, y), (x1 - d, y), (x1, m), (x1 - d, y + h), (x0, y + h)]
    return QPolygonF([QPointF(a, b) for a, b in pts])


def _clear_of_chevrons(left: float, right: float, first: float,
                       step: float = 14) -> tuple[float, float]:
    """Widen a label patch so its edges fall between strand chevrons (drawn every
    ``step`` px from ``first``), never through one."""
    xc = first + step * round((left - first) / step)
    if xc - 3.5 < left < xc + 3.5:
        left = xc - 3.5
    xc = first + step * round((right - first) / step)
    if xc - 3.5 < right < xc + 3.5:
        right = xc + 3.5
    return left, right


def _edge_color(fill: QColor) -> QColor:
    """Outline of a read bar: the fill, darker and a little more saturated."""
    h, s_, v, _a = fill.getHsvF()
    return QColor.fromHsvF(max(0.0, h), min(1.0, s_ * 1.5 + 0.1), v * 0.72)


NAME_MAX_LINES = 3      # a track name wraps over at most this many lines
NAME_LINE_H = 14        # from one line of a wrapped name to the next
# the track being edited: a warm edge and a light tint on its name cell, a pencil
# before its bold name (shape and weight too, so it never rests on colour alone)
EDIT_ACCENT = "#d9932b"
EDIT_TINT_ALPHA = 30
EDIT_PENCIL_W = 15      # room the pencil takes before the name


def _paint_pencil(p: QPainter, x: float, y: float, color: QColor) -> None:
    """A small pencil, 11 px across, pointing down-left, its box at (x, y)."""
    p.save()
    p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    p.translate(x + 5.5, y + 5.5)
    p.rotate(-45)
    body = QPainterPath()
    body.addRect(QRectF(-2.5, -1.9, 7.0, 3.8))     # the shaft
    tip = QPainterPath(QPointF(-2.5, -1.9))
    tip.lineTo(QPointF(-6.0, 0.0))
    tip.lineTo(QPointF(-2.5, 1.9))
    tip.closeSubpath()
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(color)
    p.drawPath(body)
    p.drawRect(QRectF(5.3, -1.9, 1.4, 3.8))        # the eraser end
    p.setPen(QPen(color, 0.9))
    p.setBrush(Qt.BrushStyle.NoBrush)
    p.drawPath(tip)
    p.restore()


def wrap_track_name(fm: QFontMetrics, name: str, width: int, max_lines: int) -> list[str]:
    """A track name over at most ``max_lines`` lines of ``width`` px: breaks after
    "_", ".", "-" or a space where it can (anywhere if it must); what is left over
    on the last line gives way to "…" in its middle."""
    width = max(10, int(width))
    if max_lines <= 1 or fm.horizontalAdvance(name) <= width:
        return [fm.elidedText(name, Qt.TextElideMode.ElideMiddle, width)]
    lines: list[str] = []
    rest = name
    while rest and len(lines) < max_lines - 1:
        if fm.horizontalAdvance(rest) <= width:
            break
        n = 1
        while n < len(rest) and fm.horizontalAdvance(rest[:n + 1]) <= width:
            n += 1
        cut = max((rest.rfind(c, 0, n) for c in "_.- "), default=-1) + 1
        if cut < n // 2:            # no break near the end: cut where it is full
            cut = n
        lines.append(rest[:cut].rstrip())
        rest = rest[cut:].lstrip()
    if rest:
        lines.append(fm.elidedText(rest, Qt.TextElideMode.ElideMiddle, width))
    return lines


from editbrowser.widgets import signal_extras as _sx  # noqa: E402 (ChIP-seq extras)


from editbrowser.widgets import maf_view as _maf  # noqa: E402 (MAF alignments)


def _is_maf(t) -> bool:
    return getattr(t, "kind", None) == _maf.KIND_MAF


def _is_signal(t) -> bool:
    return getattr(t, "kind", None) == gt.KIND_SIGNAL


def _is_variant(t) -> bool:
    return getattr(t, "kind", None) == gt.KIND_VARIANT


def _is_junction(t) -> bool:
    return getattr(t, "kind", None) == gt.KIND_JUNCTION


def _is_coverage(t) -> bool:
    return getattr(t, "kind", None) == gt.KIND_COVERAGE


def _tid_of(t, it) -> str:
    """The transcript an item stands for: itself, or a gene's first transcript."""
    tid = it.info.get("_tid")
    if tid is None:
        g = t.doc.genes.get(it.info.get("_gid", ""))
        tid = g.transcripts[0].id if g and g.transcripts else None
    return tid


_GENE_KINDS = {"gene", "pseudogene", "ncrna_gene", "transposable_element_gene"}
_TRANSCRIPT_KINDS = {"mrna", "transcript", "ncrna", "lnc_rna", "lncrna", "mirna", "snrna",
                     "snorna", "trna", "rrna", "primary_transcript", "pseudogenic_transcript"}


def _status_name(it, confirmed, names=None) -> str:
    """A model's name with its status: "… · Confirmed" for a confirmed gene's
    approved transcript (the item says "… · Approved"), then the team name the gene
    shows, if any ("… · Anna", "… · Two versions: Anna, Bob"; qian 2026-11-26)."""
    name = it.name
    parent = it.info.get("Parent")
    if confirmed and parent in confirmed:
        for tag in (", Approved", ", Finished"):
            if name.endswith(tag):
                name = name[:-len(tag)] + ", Confirmed"
                break
    tid = it.info.get("_tid")
    if names and tid and tid in names:
        # one transcript of a Sync conflict shown as two: whose version it is
        name += ", " + names[tid]
    elif names and parent in names:
        name += ", " + names[parent]
    return name


def _is_gene_model(it) -> bool:
    """A gene or one of its transcripts (not a repeat, a region, a BED interval)."""
    kind = (it.kind or "").lower()
    return kind in _GENE_KINDS or kind in _TRANSCRIPT_KINDS or bool(it.blocks and it.thick)


def _is_gene_edit(t) -> bool:
    return bool(getattr(t, "editable", False))


def _same_strand(item_strand: str, want: str | None) -> bool:
    """True when ``item_strand`` may count as evidence for a transcript on ``want``.
    Opposite-strand features are excluded; unknown (``.`` / empty) still matches."""
    if want not in ("+", "-"):
        return True
    s = item_strand if item_strand in ("+", "-") else ""
    return not s or s == want


def _sum_junctions(parts, want: str | None) -> dict:
    """{(intron start, end): reads} summed over junction rows (start, end, plus,
    minus, unknown) of several tracks; ``want`` ``+`` / ``-`` counts that strand
    plus unstranded. Done on arrays: a Python loop over the rows of a wide view
    took 2+ ms, three times a frame (one per strand) while scrolling."""
    rows = [np.asarray(r, dtype=np.int64) for r in parts if r is not None and len(r)]
    if not rows:
        return {}
    r = rows[0] if len(rows) == 1 else np.concatenate(rows)
    if want == "+":
        n = r[:, 2] + r[:, 4]
    elif want == "-":
        n = r[:, 3] + r[:, 4]
    else:
        n = r[:, 2] + r[:, 3] + r[:, 4]
    keep = n != 0
    if not keep.all():
        r, n = r[keep], n[keep]
    if not len(n):
        return {}
    s, e = r[:, 0], r[:, 1]
    if len(rows) > 1 or len(n) > 1:
        # the same intron from several tracks (or rows) is one key, its reads summed
        code = s * (1 << 32) + e if (s.min() >= 0 and e.min() >= 0
                                     and e.max() < (1 << 32)) else None
        if code is not None:
            u, inv = np.unique(code, return_inverse=True)
            if len(u) != len(code):
                tot = np.bincount(inv.ravel(), weights=n, minlength=len(u)).astype(np.int64)
                return dict(zip(zip((u >> 32).tolist(), (u & 0xFFFFFFFF).tolist()),
                                tot.tolist()))
        else:
            out: dict = {}
            for k0, k1, v in zip(s.tolist(), e.tolist(), n.tolist()):
                out[(k0, k1)] = out.get((k0, k1), 0) + v
            return out
    return dict(zip(zip(s.tolist(), e.tolist()), n.tolist()))


def _strand_want(strand: str | None) -> str | None:
    """``+`` / ``-`` unchanged; anything else means no strand filter."""
    return strand if strand in ("+", "-") else None


def _edit_modifier(mods) -> bool:
    """Alt / Option or Ctrl / Cmd: the keys held to drag an exon edge. (Control on a Mac
    arrives as Meta, and makes a click a right-click, so it is not one of them.)"""
    return bool(mods & (Qt.KeyboardModifier.AltModifier
                        | Qt.KeyboardModifier.ControlModifier))


# while zooming, tiles at the new zoom are made once the nearest tiles in the cache
# are this far off (factor 1.2) or more: the picture shown meanwhile is the
# nearest tiles stretched, and a big stretch made the read arrows long and then
# short again (qian 2026-12-13). Queued tiles a zoom has left 1.35x behind are skipped.
ZOOM_BAKE_APART = 0.18          # ln(1.2)
ZOOM_BAKE_STALE = 0.3           # ln(1.35)


def _name_drop(st: dict) -> int:
    """How far below a model its name starts (px). Two more than the line under the
    model, so a selected transcript's dashed frame (body + 2 px) never runs over
    the tops of its name's letters (qian 2026-12-13); taken from the gap between
    rows, never more than it holds."""
    return 1 + min(2, max(0, int(st.get("gap", 3)) - 1))


def _zoom_apart(a: float, b: float) -> float:
    """How far apart two zooms are: |ln(a / b)| (0 when the same)."""
    import math

    return abs(math.log(max(float(a), 1e-12) / max(float(b), 1e-12)))


_NAMES_LIVE = "names-live"     # tile key mark: a plain GFF tile baked without names


def _names_in_tile(t, key) -> bool:
    """Whether a tile of track ``t`` has the gene names baked in (plain GFF), or
    they are drawn over the tiles as the view moves (editing track, or a plain GFF
    tile made under the _NAMES_LIVE key)."""
    if t.kind != gt.KIND_ANNOTATION or _is_gene_edit(t):
        return False
    return not (key is not None and len(key) > 1 and key[-2] == _NAMES_LIVE)


def _is_custom(t) -> bool:
    """Tracks drawn by their own code (no read rows, no embedded coverage band)."""
    return getattr(t, "kind", None) in (gt.KIND_SIGNAL, gt.KIND_VARIANT,
                                        gt.KIND_JUNCTION, gt.KIND_COVERAGE,
                                        _maf.KIND_MAF)


# genotype colours (index = GT_* code), light and dark
_GT_COLORS = {False: ["#00000000", "#eceef1", "#c9cdd3", "#2c5fd3", "#1fb3c8"],
              True: ["#00000000", "#2c3035", "#4b525b", "#5b8cf0", "#2fc6da"]}


def _fmt_value(v: float) -> str:
    """A signal value, short: 12, 3.5, 0.042, 1.2e+06."""
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e5 or a < 1e-3:
        return f"{v:.2g}"
    if a >= 100:
        return f"{v:,.0f}"
    return f"{v:.3g}"


_SHADES: dict = {}
_TEXT_W: dict = {}


def _text_widths(font: QFont, fm: QFontMetrics) -> dict:
    """Name -> width in this font, kept between draws (a gene track measured every
    name on every frame)."""
    key = font.key()
    got = _TEXT_W.get(key)
    if got is None:
        if len(_TEXT_W) > 16:
            _TEXT_W.clear()
        got = _TEXT_W[key] = {}
    return got


def _shade(color: QColor, how: str, factor: int) -> QColor:
    """``color.darker(factor)`` / ``color.lighter(factor)``, made once per colour: a
    zoomed-out gene track asked for them hundreds of thousands of times a second."""
    key = (color.rgba(), how, factor)
    got = _SHADES.get(key)
    if got is None:
        if len(_SHADES) > 4096:
            _SHADES.clear()
        got = _SHADES[key] = color.darker(factor) if how == "d" else color.lighter(factor)
    return got


def _type_color(kind: str, custom: dict[str, str]) -> QColor:
    # _pal.visible: a colour too dark for the dark page is drawn lighter there
    if kind in custom:
        return _pal.visible(custom[kind])
    if kind == "peak":                  # ChIP / ATAC peaks: the colour scheme's peak colour
        from editbrowser.widgets.signal_extras import peak_color

        return _pal.visible(peak_color())
    from editbrowser.backends.gff_features import _feature_color

    return _pal.visible(_feature_color(kind or "feature"))



# hover text stays narrow: long attribute values (Dbxref, GO lists…) are cut with "…"
# and wrapped; the click popup still shows them in full
TIP_LINE_CHARS = 80
TIP_VALUE_CHARS = 48
TIP_INFO_LINES = 3


def _short(text: str, n: int) -> str:
    return text if len(text) <= n else text[:n - 1].rstrip(" ,;") + "…"


def _wrap(text: str) -> list[str]:
    import textwrap

    if not text:
        return []
    rows = textwrap.wrap(text, TIP_LINE_CHARS, break_long_words=True)
    if len(rows) > TIP_INFO_LINES:
        rows = rows[:TIP_INFO_LINES]
        rows[-1] = rows[-1][:TIP_LINE_CHARS - 2].rstrip(" ,;") + " …"
    return rows

_DRAW_STATE = threading.local()

# (thread id, id(view)) -> the zoom a tile worker draws at. Tiles are also made
# while a zoom is going on (so the picture shown is never stretched far), and the
# zoom moves on while one is drawn; the view's ppb reads this first. Usually empty.
PPB_PINS: dict = {}


_UNSET = object()


def _per_thread(name: str, default=_UNSET):
    """A drawing field (visible x span, coverage peak) kept per thread, so tile
    workers and the window can draw at the same time without sharing a lock. With a
    ``default``, an unset field reads as it (raising instead sends the lookup through
    the Qt widget's slow attribute search, about 5 us, on every frame)."""

    def get(self):
        try:
            return getattr(_DRAW_STATE, name)[id(self)]
        except (AttributeError, KeyError):
            if default is not _UNSET:
                return default
            raise AttributeError(name) from None

    def set_(self, value):
        d = getattr(_DRAW_STATE, name, None)
        if d is None:
            d = {}
            setattr(_DRAW_STATE, name, d)
        d[id(self)] = value

    return property(get, set_)


class GenomeTracksMixin:
    """Extra tracks stacked under the reference, above the placed sequences."""

    _label_blocks = None     # id(track) -> (spec key, name-column picture)
    _frame_hidden = None     # id(track) -> hidden rows, while one frame is drawn
    _exporting = False

    # set while a tile or the view is drawn; each thread has its own
    _cx0 = _per_thread("cx0")
    _cx1 = _per_thread("cx1")
    _tile_peak = _per_thread("tile_peak")
    # a tile worker draws at the scroll position the tile was asked for: the scrollbar
    # moves on while it draws, and the reads came out shifted against their coverage
    _hval_pin = _per_thread("hval_pin", None)
    # a tile being baked: the read labels it would draw (insertion lengths, deletion
    # lengths), kept in bases and drawn over the tiles at screen size instead (see
    # _paint_read_labels), so zooming never stretches their text
    _label_sink = _per_thread("label_sink")

    def _init_tracks(self) -> None:
        self.tracks: list[gt.Track] = []
        self._extra_spans: list[tuple[int, int]] = []
        self._ruler_drag: tuple[float, float] | None = None   # (x0, x1) while selecting
        self._body_press: tuple[float, int, bool] | None = None  # (x, scroll, moved)
        self.region_sel: tuple[int, int] | None = None   # ruler selection [a, b) in bp
        self._sel_chip = None
        self._track_drag: int | None = None                   # track being moved
        self._track_drag_mods = Qt.KeyboardModifier.NoModifier
        self._track_drag_origin: QPointF | None = None        # press point; drop line after thresh
        self._track_resize: tuple[int, float, int] | None = None  # (track, y0, rows_h0)
        self._resize_hover: int | None = None                 # latched height-line track
        self._split_v_override = False                       # an app override cursor is up
        self._override_shape = None                          # SplitV (height) or SizeHor/SplitH (exon)
        self._track_drop: int | None = None                   # where it would land
        self._gene_drag: dict | None = None                   # exon edge being moved
        self._gene_support: tuple | None = None               # (key, introns with reads)
        self.selected_tracks: list[int] = []                  # name-column selection (last = primary)

    # ---------------------------------------------------------------- tracks

    def set_tracks(self, tracks: list) -> None:
        self.tracks = list(tracks)
        self.selected_tracks = [i for i in self.selected_tracks
                                if i == self.SEQUENCE_ROWS or 0 <= i < len(self.tracks)]
        self._tracks_changed()

    def add_track(self, track, above_reads: bool = False) -> None:
        """Adds a track last; with ``above_reads`` (a file the user adds) an annotation
        track goes above the read tracks, as in IGV, so it never has to be dragged past
        a tall alignment track. Sessions load with their saved order."""
        at = len(self.tracks)
        upper = (gt.KIND_ANNOTATION, gt.KIND_SIGNAL, gt.KIND_VARIANT,
                 gt.KIND_JUNCTION, gt.KIND_COVERAGE, _maf.KIND_MAF)
        if above_reads and track.kind in upper:
            at = next((i for i, t in enumerate(self.tracks) if t.kind not in upper), at)
        # Display > Coverage default when the track has no saved scale of its own.
        if ((track.kind in (gt.KIND_ALIGNMENT, gt.KIND_COVERAGE)
             or gt.is_bam_coverage_bigwig(track))
                and "coverage_scale" not in track.settings
                and getattr(self, "coverage_scale_default", None)):
            track.settings["coverage_scale"] = self.coverage_scale_default
        self.tracks.insert(at, track)
        self._tracks_changed()

    def remove_track(self, index: int) -> None:
        self.remove_tracks([index])

    def remove_tracks(self, indices) -> None:
        """Drop one or more tracks by index; selection is cleared. Removing an
        alignment track also drops its splice-junction overlay (same file path)."""
        keep = {int(i) for i in indices if 0 <= int(i) < len(self.tracks)}
        if not keep:
            return
        # junctions / coverage are views of a BAM/SAM: they must not outlive the reads
        bam_paths = {self.tracks[i].path for i in keep
                     if self.tracks[i].kind == gt.KIND_ALIGNMENT}
        if bam_paths:
            keep |= {i for i, t in enumerate(self.tracks)
                     if t.kind in (gt.KIND_JUNCTION, gt.KIND_COVERAGE)
                     and t.path in bam_paths}
        self.tracks = [t for i, t in enumerate(self.tracks) if i not in keep]
        self.selected_tracks = []
        self._tracks_changed()

    def set_track_mode(self, index: int, mode: str) -> None:
        if 0 <= index < len(self.tracks):
            self.tracks[index].settings["mode"] = mode
            self._tracks_changed()

    def move_track(self, src: int, dst: int) -> None:
        """Move track ``src`` so it ends up at position ``dst`` (0 = top)."""
        n = len(self.tracks)
        if not (0 <= src < n) or src == dst:
            return
        t = self.tracks.pop(src)
        self.tracks.insert(max(0, min(dst, n - 1)), t)
        self.selected_tracks = [max(0, min(dst, n - 1))]
        self._tracks_changed()
        self.tracksReordered.emit()

    def move_tracks_block(self, indices: list[int], insert_at: int) -> None:
        """Move tracks at ``indices`` (top-to-bottom order kept) to insertion slot
        ``insert_at`` (0 = before first, ``len(tracks)`` = after last)."""
        n = len(self.tracks)
        idxs = sorted({int(i) for i in indices if 0 <= int(i) < n})
        if not idxs:
            return
        moving = [self.tracks[i] for i in idxs]
        remaining = [t for i, t in enumerate(self.tracks) if i not in set(idxs)]
        # Slots counted before removal: subtract how many removed sit above the slot.
        adj = int(insert_at) - sum(1 for i in idxs if i < insert_at)
        adj = max(0, min(len(remaining), adj))
        # No-op when the block already sits there.
        if remaining[:adj] + moving + remaining[adj:] == self.tracks:
            return
        self.tracks = remaining[:adj] + moving + remaining[adj:]
        self.selected_tracks = list(range(adj, adj + len(moving)))
        self._tracks_changed()
        self.tracksReordered.emit()

    @property
    def selected_track(self) -> int | None:
        """The primary selected track (last clicked), or None."""
        return self.selected_tracks[-1] if self.selected_tracks else None

    @selected_track.setter
    def selected_track(self, index: int | None) -> None:
        self.selected_tracks = [] if index is None else [int(index)]

    def _tracks_changed(self) -> None:
        self._tiles_epoch = getattr(self, "_tiles_epoch", 0) + 1
        pending = getattr(self, "_tile_bake_pending", None)
        if pending is not None:
            pending.clear()
        if getattr(self, "_tile_cache", None):
            self._tile_cache.clear()
        if getattr(self, "_tile_labels", None):
            self._tile_labels.clear()
        if getattr(self, "_tile_vers", None):
            self._tile_vers.clear()
        if getattr(self, "_wide_map_cache", None):
            self._wide_map_cache.clear()
        # Vertical layout changed: old strips must not be stretched to a new height
        # (that was the "more rows" drip — coverage / reads smeared down the page).
        if getattr(self, "_zoom_snaps", None):
            self._zoom_snaps.clear()
        self._update_scrollbars()
        self.viewport().update()
        self.viewChanged.emit()

    def _reference_parts_changed(self, spans) -> None:
        """Bases of the reference came for ``spans`` ([start, end) pairs; a web
        genome's parts). Only the tiles over those stretches of tracks that draw
        against the bases (reads, the editing track, anything not a plain gene or
        signal track) are made again; dropping every tile made each landing part
        re-bake the whole page while scrolling."""
        cache = getattr(self, "_tile_cache", None)
        tw = float(self.TILE_PX)
        keep = {id(t) for t in self.tracks
                if (t.kind == gt.KIND_ANNOTATION and not _is_gene_edit(t)
                    and not _is_custom(t)) or _is_signal(t)}
        spans = [(int(a), int(b)) for a, b in spans if b > a]

        def touched(key) -> bool:
            try:
                if key[0] in keep:
                    return False
                ppb, k = float(key[2]), int(key[-1])
                t0, t1 = k * tw / ppb, (k + 1) * tw / ppb
            except (TypeError, ValueError, IndexError, ZeroDivisionError):
                return True
            # a little either side: reads drawn in a tile reach past its edges
            return any(a - 2 * (t1 - t0) < t1 and t0 < b + 2 * (t1 - t0) for a, b in spans)

        if cache:
            drop = [key for key in cache if touched(key)]
            for key in drop:
                cache.pop(key, None)
        pending = getattr(self, "_tile_bake_pending", None)
        if pending:
            # tiles being made from the old bases: not kept when they come
            void = self.__dict__.setdefault("_bake_void", set())
            for key in [k for k in pending if touched(k)]:
                pending.discard(key)
                void.add(key)
        self.viewport().update()

    # ---------------------------------------------------------------- geometry

    @staticmethod
    def _mode(t) -> str:
        return t.settings.get("mode", MODE_EXPANDED)

    def _row_h(self, t) -> int:
        squished = self._mode(t) == MODE_SQUISHED
        if _is_maf(t):
            return _maf.row_h(self, t)
        if _is_variant(t):
            return VAR_SQUISH_H if squished else VAR_ROW_H
        if t.kind == gt.KIND_ANNOTATION:
            if squished:
                return ANN_SQUISH_H
            st = self.ann_style()
            below = st["label_pt"] + 5 if st["label"] == "below" else 0
            return int(st["model_h"]) + int(st["gap"]) + below
        if self._mode(t) == MODE_COLLAPSED:
            return ALN_COLLAPSE_H
        return ALN_SQUISH_H if squished else ALN_ROW_H

    def ann_style(self) -> dict:
        """The Display settings, with the defaults for anything not set."""
        return {**ANN_STYLE_DEFAULT, **(getattr(self, "_ann_style", None) or {})}

    OLD_STYLE_DEFAULTS = {"reverse": ("#d4708e",)}   # earlier defaults, not choices

    def set_ann_style(self, style: dict) -> None:
        # a colour saved while it was still the default follows the new default
        self._ann_style = {k: v for k, v in style.items() if k in ANN_STYLE_DEFAULT
                           and v not in self.OLD_STYLE_DEFAULTS.get(k, ())}
        # read and junction colours are fixed (alignment_style; qian 2026-11-20)
        self._tracks_changed()

    def junction_colors(self) -> tuple[str, str, str]:
        """Junction arcs on the + and − strand, and of unknown strand: fixed, as the
        reads (editbrowser.ui.palette sets the unknown one per scheme)."""
        return tuple(JUNCTION_COLORS)

    def rows_height(self, t) -> int:
        """The most room in pixels a track's rows may take (under an alignment
        track's coverage): the "height" the user set or dragged the track to, or the
        default. A track is only as tall as what it shows needs, up to this. After a
        click on its "more rows" mark, every row of that place, until the view moves on."""
        h = self._defined_rows_height(t)
        if self._expansion_holds(t):
            rows = t.__dict__.get("_expanded_rows", 0)
            return max(h, min(SHOW_ALL_MAX_H, rows * self._row_h(t)))
        return h

    def _expansion_holds(self, t) -> bool:
        """Whether the view is still (mostly) where the "more rows" mark was clicked."""
        got = t.__dict__.get("_expanded")
        if not got:
            return False
        m = self.model
        span = self.visible_span() if m is not None else None
        ref, a, b = got
        if m is None or span is None or m.ref_id != ref:
            t._expanded = None
            return False
        lo, hi = max(a, span[0]), min(b, span[1])
        width = max(1, b - a)
        if hi - lo < 0.5 * width or (span[1] - span[0]) > 1.5 * width:
            t._expanded = None              # moved or zoomed out: the defined height again
            return False
        return True

    def expand_here(self, i: int) -> None:
        """Every row of the place in view, for now (the "more rows" mark's click)."""
        t = self.tracks[i]
        span = self.visible_span()
        if span is None or self.model is None:
            return
        t._expanded = None
        if t.grouped:
            # each group keeps the rows it needs here (equal split left the reverse
            # group short when it held most of the hidden rows)
            need = self._group_rows_in_view(t)
            t._expanded_rows = sum(need.values()) + max(1, len(need))
        else:
            t._expanded_rows = self._rows_in_view(t)
        t._expanded = (self.model.ref_id, int(span[0]), int(span[1]))
        self._expand_layout_changed(i)

    def _expand_layout_changed(self, i: int) -> None:
        """Grow one track for "more rows" without wiping every BAM tile.

        ``_tracks_changed`` cleared the whole tile cache and then stretched old
        zoom snapshots into the new page height — mapping tracks below the
        expanded one looked like long drips of pink/blue until tiles rebuilt.
        Other tracks' tiles are still valid; only this track's row count / height
        changed, and stretch snaps are unsafe after any vertical layout shift.
        """
        if getattr(self, "_zoom_snaps", None):
            self._zoom_snaps.clear()
        cache = getattr(self, "_tile_cache", None)
        if cache and 0 <= i < len(self.tracks):
            tid = id(self.tracks[i])
            for key in [k for k in cache if k[0] == tid]:
                del cache[key]
        if getattr(self, "_wide_map_cache", None):
            self._wide_map_cache.clear()
        self._update_scrollbars()
        self.viewport().update()
        self.viewChanged.emit()

    def _clamp_rows_height(self, t, rows_h: int) -> int:
        """Floor/ceiling for a track's row height (junctions: 40–150 px)."""
        h = max(MIN_ROWS_H, int(rows_h))
        if _is_junction(t):
            return max(JUNCTION_MIN_H, min(JUNCTION_MAX_H, h))
        return h

    def _defined_rows_height(self, t) -> int:
        h = t.settings.get("height")
        if h is not None:
            return self._clamp_rows_height(t, int(h))
        if _is_signal(t):
            return SIGNAL_H
        if _is_junction(t):
            return JUNCTION_H
        if _is_coverage(t):
            return COVERAGE_H
        if _is_maf(t):
            return min(SHOW_ALL_MAX_H, _maf.default_height(self, t))
        if _is_variant(t):
            n = len(t.samples)
            if not t.settings.get("show_all"):
                n = min(n, int(t.settings.get("max_rows", DEFAULT_VAR_ROWS)))
            return min(SHOW_ALL_MAX_H, VAR_SITE_H + (2 + n * self._row_h(t) if n else 0))
        if t.settings.get("show_all"):
            # every row (fitted to the rows used, as the default is), within a bound
            # that keeps the drawn tiles a sane size for a very deep BAM
            return SHOW_ALL_MAX_H
        # default: an annotation track gets a set number of rows (Squished makes it
        # shorter); a mapping track up to DEFAULT_ALN_TRACK_H with its coverage
        if t.kind == gt.KIND_ANNOTATION:
            return int(t.settings.get("max_rows", DEFAULT_ANN_ROWS)) * self._row_h(t)
        if "max_rows" in t.settings:
            return int(t.settings["max_rows"]) * self._row_h(t)
        return DEFAULT_ALN_TRACK_H - ALN_COV_H - 2 - TRACK_GAP

    def _max_rows(self, t) -> int:
        """Rows that fit in the track's height: thinner rows (Squished, Collapsed) fit
        more; the rows below are not laid out or drawn at all."""
        return max(1, self.rows_height(t) // max(1, self._row_h(t)))

    def _shown_rows(self, t) -> int:
        m = self.model
        if m is None:
            return 1
        if not t.settings.get("show_all"):
            # a fixed height: the rows that fit (a mark tells when more are hidden)
            return self._max_rows(t)
        # Show all: as many rows as the features or reads in view use
        if t.kind == gt.KIND_ANNOTATION:
            return max(1, min(self._max_rows(t), self._rows_in_view(t)))
        known = getattr(t, "rows_known", None)
        if known is not None and not known(m.ref_id):
            # a BAM whose reads for this sequence are not loaded (yet, or zoomed out
            # too far): keep the height it had, so the track does not jump when they
            # arrive; the full default height the first time
            return min(getattr(t, "_view_rows", None) or self._max_rows(t),
                       self._max_rows(t))
        n = max(1, min(self._max_rows(t), t.row_count(m.ref_id)))
        if known is not None:
            t._view_rows = n
        return n

    def set_track_height(self, i: int, rows_h: int | str | None, *,
                         live: bool = False) -> None:
        """The height of track ``i``'s rows in pixels (None: back to the default;
        "all": as tall as every row needs).

        ``live=True`` (bottom-edge drag): keep existing tiles and repaint. The
        resized track is drawn at real row size; other tracks are copied. The
        cache is not cleared when the drag ends.
        """
        if not 0 <= i < len(self.tracks):
            return
        t = self.tracks[i]
        t.settings.pop("show_all", None)
        if rows_h == "all":
            t.settings.pop("height", None)
            t.settings["show_all"] = True
        elif rows_h is None:
            t.settings.pop("height", None)
        else:
            t.settings["height"] = self._clamp_rows_height(t, int(rows_h))
        t.settings.pop("max_rows", None)
        if live:
            if hasattr(self, "_update_scrollbars"):
                self._update_scrollbars()
            self.viewport().update()
            return
        self._tracks_changed()

    def _rows_area_h(self, t) -> int:
        """The height the track's rows take now (what a bottom-edge drag starts from)."""
        h = self._extra_track_h(t) - TRACK_GAP
        if t.kind != gt.KIND_ANNOTATION and not _is_custom(t):
            h -= self._aln_cov_band(t)
        return max(MIN_ROWS_H, h)

    def _aln_has_coverage_track(self, t) -> bool:
        """Whether this BAM already has a standalone coverage track (same file)."""
        return any(_is_coverage(x) and x.path == t.path for x in self.tracks)

    def _aln_cov_band(self, t) -> int:
        """Pixels for an embedded coverage strip on a BAM track.

        Always 0: coverage is only drawn as its own ``CoverageTrack``. Removing that
        track must not bring the old strip back onto the reads.
        """
        return 0

    def _link_coverage(self, t) -> None:
        """Coverage track uses the open alignment track of the same file when present."""
        src = t.source
        if src is not None and any(x is src for x in self.tracks):
            return
        t.source = next((x for x in self.tracks if x.path == t.path
                         and x.kind == gt.KIND_ALIGNMENT), src)
        t._src()

    def resize_edge_at(self, pos: QPointF) -> int:
        """Index of the track whose bottom line is under ``pos``, or -1.

        The hit is only a few pixels either side of the painted rule. A wide
        latch used to leave the up-down cursor on in the empty band between tracks.

        ``pos`` is viewport-local (same space as mouse events). The test uses the
        Y where the rule is drawn on screen, including vertical scroll and frozen
        tracks stuck under the ruler.
        """
        if not self.tracks or self.wrap_active() or not self.in_header(pos):
            return -1
        # spans are filled by _track_y(); keep them current even if no paint ran yet
        if hasattr(self, "_track_y"):
            self._track_y()
        y = float(pos.y())
        hit = self._resize_line_at_viewport(y, RESIZE_GRAB)
        if hit >= 0:
            self._resize_hover = hit
            return hit
        self._resize_hover = None
        return -1

    def _resize_rule_viewport_y(self, i: int) -> float | None:
        """Viewport Y of track ``i``'s bottom rule, or None if that track has no rule."""
        if not 0 <= i < len(self._extra_spans):
            return None
        top, h = self._extra_spans[i]
        if h <= 0:
            return None
        # last track: still resizable at its bottom (no painted neighbour rule)
        rule_page = top + h - 2
        m = self.model
        if m is not None and m.browser and self._wrap_origin is None:
            v = self.verticalScrollBar().value()
            if v > 0:
                for si, _top, sh, vy in self.stuck_frozen_tracks(v):
                    if si == i:
                        return float(vy + sh - 2)
                return float(rule_page - v)
        return float(rule_page)

    def _resize_line_at_viewport(self, viewport_y: float, grab: float) -> int:
        """Track index whose on-screen bottom rule is within ``grab`` px, or -1."""
        best_i, best_d = -1, grab + 1.0
        for i in range(len(self._extra_spans)):
            ry = self._resize_rule_viewport_y(i)
            if ry is None:
                continue
            d = abs(viewport_y - ry)
            if d <= grab and d < best_d:
                best_i, best_d = i, d
        return best_i

    def _apply_resize_cursor(self, on) -> None:
        """Resize cursor via the app override so a tooltip cannot steal it.

        Setting the cursor only on the viewport flashed: Leave from QToolTip put
        the arrow back while the pointer was still on a track's bottom line or on
        an exon edge. ``True`` is the up-down height cursor; a cursor shape (the
        left-right exon edge) is used as given; ``False`` drops the override.
        """
        from PySide6.QtWidgets import QApplication

        app = QApplication.instance()
        if app is None:
            return
        shape = Qt.CursorShape.SplitVCursor if on is True else (on or None)
        if shape is not None:
            if not self._split_v_override:
                app.setOverrideCursor(shape)
                self._split_v_override = True
            elif self._override_shape != shape:
                app.changeOverrideCursor(shape)
            self._override_shape = shape
            return
        if self._split_v_override:
            app.restoreOverrideCursor()
            self._split_v_override = False
            self._override_shape = None

    def _rows_in_view(self, t) -> int:
        """Rows the features in view use (their rows are fixed per sequence, so
        this is the lowest one in view plus one)."""
        m = self.model
        span = self.visible_span() if m is not None else None
        if span is None:
            return t.row_count(m.ref_id) if m is not None else 1
        a, b = int(span[0]), int(span[1]) + 1
        key = (m.ref_id, a, b, t.layout_version(m.ref_id, a, b))
        memo = t.__dict__.get("_view_rows_memo")
        if memo is not None and memo[0] == key:
            return memo[1]
        known = getattr(t, "rows_known", None)
        if known is not None and not known(m.ref_id):
            # BAM not loaded for this chrom yet: do not sync-fetch just for height.
            return max(1, getattr(t, "_view_rows", None) or 1)
        # A new place (nothing loaded near it): ask for its reads and keep the old
        # height. max_row_in here decoded every tile of the new place on this thread
        # (the freeze when zooming from coverage into reads). Next to what is loaded
        # (scrolling), max_row_in adds the next tile: the reads come in with the
        # scroll instead of leaving blank columns.
        near = getattr(t, "loaded_near", None)
        if near is not None and not near(m.ref_id, a, b):
            req = getattr(t, "request_reads", None)
            if req is not None and t.reads_visible(a, b):
                req(m.ref_id, a, b)
            return max(1, getattr(t, "_view_rows", None) or 1)
        if hasattr(t, "max_row_in"):
            n = t.max_row_in(m.ref_id, a, b) + 1     # reads: counted in numpy
        elif t.count_in(m.ref_id, a, b) > 20_000:
            n = t.row_count(m.ref_id)          # very many: the rows of the sequence
        else:
            n = max((r for _it, r in t.fetch(m.ref_id, a, b)), default=-1) + 1
        t._view_rows_memo = (key, n)
        return n

    def _group_rows_in_view(self, t) -> dict:
        """Group label → rows that group's reads in the visible span need."""
        m = self.model
        span = self.visible_span() if m is not None else None
        if m is None or span is None or not t.grouped:
            return {}
        a, b = int(span[0]), int(span[1]) + 1
        key = (m.ref_id, a, b, t.layout_version(m.ref_id, a, b), "groups")
        memo = t.__dict__.get("_view_group_rows_memo")
        if memo is not None and memo[0] == key:
            return memo[1]
        loaded = getattr(t, "fetch_groups_loaded", None)
        if loaded is not None:
            near = getattr(t, "loaded_near", None)
            if near is not None and not near(m.ref_id, a, b):
                req = getattr(t, "request_reads", None)
                if req is not None and t.reads_visible(a, b):
                    req(m.ref_id, a, b)
            groups = loaded(m.ref_id, a, b)
        else:
            groups = t.fetch_groups(m.ref_id, a, b)
        need: dict = {}
        for _it, g, row in groups:
            need[g] = max(need.get(g, 0), row + 1)
        t._view_group_rows_memo = (key, need)
        return need

    def _note_view_chrom(self, t) -> None:
        fn = getattr(t, "set_view_chrom", None)
        if fn is not None and self.model is not None:
            fn(self.model.ref_id)

    @staticmethod
    def _overlay_h(t) -> int:
        """Extra room for ``t.overlay_spans``: none, the band uses the track's top
        row (the track leaves that row free while it has spans)."""
        return 0

    def _paint_overlay_spans(self, p, t, top, bp0, bp1) -> None:
        """``t.overlay_spans`` {seqid: [(start, end, colour, mark, label)]} as a band
        in the track's top row: one bar per span in its colour, ``mark`` (a small
        round QPixmap: whose it is) at its right end, and ``label`` under the bar."""
        spans = getattr(t, "overlay_spans", None)
        if not spans:
            return
        ref = self.model.ref_id
        got = spans.get(ref)
        if got is None and hasattr(t, "resolve"):
            got = spans.get(t.resolve(ref))
        if not got:
            return
        rh = self._row_h(t)
        y = top + 5           # room above for the round mark
        bar_h = 6
        font = QFont(self.font())
        font.setPointSizeF(max(7.0, font.pointSizeF() - 2))
        fm = QFontMetrics(font)
        need_h = 5 + bar_h + 3 + fm.height() + 2
        # thin rows (on a Mac about 21 px): the band takes two rows, so its label fits;
        # in Squished it stays one row with no label
        rows = 1 if rh >= need_h or self._mode(t) == MODE_SQUISHED else \
            min(3, -(-need_h // max(1, rh)))
        if t.__dict__.get("overlay_rows", 1) != rows:
            t.overlay_rows = rows
            t.revision = getattr(t, "revision", 0) + 1     # genes move: redraw tiles
            from PySide6.QtCore import QTimer

            QTimer.singleShot(0, self._tracks_changed)      # not inside this paint
            QTimer.singleShot(0, self.viewport().update)
        with_text = rows * rh >= need_h
        p.save()
        p.setFont(font)
        view_x0, view_x1 = self.x_of(bp0), self.x_of(bp1 + 1)
        for span in got:
            start, end, color, mark = span[:4]
            label = span[4] if len(span) > 4 else ""
            if end < bp0 or start > bp1 + 1:
                continue
            x0, x1 = self.x_of(max(start, bp0)), self.x_of(min(end, bp1 + 1))
            if x1 - x0 < 1:
                continue
            # a 2 px gap where one block meets the next, so neighbours stay apart
            gap = 2 if x1 - x0 > 6 else 0
            p.fillRect(QRectF(x0, y, x1 - x0 - gap, bar_h), QColor(color))
            side = 14
            room_mark = mark is not None and end <= bp1 + 1 and x1 - x0 > side + 6
            if room_mark:
                p.drawPixmap(QRectF(x1 - side - 3, y + bar_h / 2 - side / 2, side, side),
                             mark, QRectF(mark.rect()))
            if with_text and label:
                # under the bar, from the block's left edge (or the view's), kept in it
                lx0 = max(x0, view_x0) + 2
                lx1 = min(x1, view_x1) - 4
                if lx1 - lx0 > 24:
                    text = fm.elidedText(label, Qt.TextElideMode.ElideRight, int(lx1 - lx0))
                    p.setPen(QColor(color).darker(150))
                    p.drawText(QPointF(lx0, y + bar_h + 3 + fm.ascent()), text)
        p.restore()

    def _aln_reads_here(self, t) -> bool:
        """Whether this alignment/junction track draws reads in the current view
        (False past BAM_READ_WINDOW: coverage / note only)."""
        span = self.visible_span()
        if span is None:
            return True
        self._note_view_chrom(t)
        return bool(t.reads_visible(span[0], span[1]))

    def _extra_track_h(self, t) -> int:
        if t.settings.get("hidden"):
            return 0                     # unticked in the side panel's Tracks list
        if _is_custom(t):
            # past BAM_READ_WINDOW: short "zoom in" note (same idea as reads), no arcs
            if _is_junction(t) and not self._aln_reads_here(t):
                return WIDE_JUNCTION_H + TRACK_GAP
            return self.rows_height(t) + TRACK_GAP
        if t.kind == gt.KIND_ANNOTATION:
            if t.settings.get("show_all"):
                return self._shown_rows(t) * self._row_h(t) + TRACK_GAP + self._overlay_h(t)
            return self.rows_height(t) + TRACK_GAP + self._overlay_h(t)
        # zoomed out past the read window: no empty row stack under coverage
        if not self._aln_reads_here(t):
            band = self._aln_cov_band(t)
            if band:
                return WIDE_ALN_H + TRACK_GAP
            return NOTE_H + TRACK_GAP
        return self._aln_cov_band(t) + self._layout(t)[1] + TRACK_GAP

    # ---------------------------------------------------------------- groups and sorting

    def _sync_grouping(self, t) -> None:
        """Apply the track's filter, "View as pairs" and "Group by" settings to its rows."""
        if t.kind != gt.KIND_ANNOTATION:
            t.set_filter(*style.read_filter(t.settings))
            t.set_pairs(bool(t.settings.get("pairs", False)))
        mode = t.settings.get("group_by", style.GROUP_NONE)
        tag_name = t.settings.get("group_tag", "")
        chrom = self.model.ref_id if self.model is not None else ""
        fn = style.group_function(mode, tag_name=tag_name, chrom=chrom,
                                  read_groups=getattr(t, "read_groups", {}))
        t.set_grouping((mode, tag_name, chrom), fn)

    def _layout(self, t):
        """(groups as [(label, top, rows shown)], height of the rows) of an alignment
        track; one unnamed group when the reads are not grouped."""
        rh = self._row_h(t)
        if _is_custom(t):
            return [], self.rows_height(t)
        if t.kind == gt.KIND_ANNOTATION or self.model is None:
            return [], self._shown_rows(t) * rh
        self._sync_grouping(t)
        if not t.grouped:
            n = self._shown_rows(t)
            if t.settings.get("show_all"):
                return [(None, 0, n)], n * rh
            # a fixed height, trimmed to whole rows: the space under the last row is
            # the same small gap in Expanded, Squished and Collapsed
            return [(None, 0, n)], min(self.rows_height(t), n * rh + ROWS_AIR)
        counts = t.group_rows(self.model.ref_id)
        labels = sorted(counts, key=lambda g: (g.startswith(("no ", "unpaired")), g))
        if not labels:
            return [], rh
        expanded = self._expansion_holds(t)
        if expanded:
            # the "more rows" click: every group shows the rows it needs in this place
            # (not an equal split of the height, which left reverse short)
            need = self._group_rows_in_view(t)
            groups, y = [], 0
            for g in labels:
                shown = int(need.get(g, 0))
                groups.append((g, y, shown))
                y += GROUP_HEAD_H + shown * rh
            return groups, y
        cap = max(3, self._max_rows(t) // len(labels))
        fixed = not t.settings.get("show_all")      # the groups share the height
        groups, y = [], 0
        for g in labels:
            shown = cap if fixed else max(1, min(cap, counts[g]))
            groups.append((g, y, shown))
            y += GROUP_HEAD_H + shown * rh
        return groups, y

    def _placed(self, t, a: int, b: int, shown_only: bool = False,
                loaded_only: bool = False):
        """(item, y offset under the coverage or None when its row is not shown) of the
        alignments in [a, b], in groups and sorted as the track settings say.
        ``shown_only``: the reads in hidden rows may be left out."""
        m = self.model
        rh = self._row_h(t)
        groups, _h = self._layout(t)
        perm = self._sort_perm(t)
        if not t.grouped:
            shown = groups[0][2] if groups else 0
            if loaded_only and hasattr(t, "fetch_loaded"):
                got = t.fetch_loaded(m.ref_id, a, b, shown if shown_only else None)
                return [(it, row * rh if row < shown else None) for it, row in got]
            if shown_only and not perm and hasattr(t, "fetch_shown"):
                # a deep place: only the reads of the rows shown become Python objects
                return [(it, row * rh) for it, row in t.fetch_shown(m.ref_id, a, b, shown)]
            out = []
            for it, row in t.fetch(m.ref_id, a, b):
                row = perm.get((None, row), row) if perm else row
                out.append((it, row * rh if row < shown else None))
            return out
        where = {g: (top + GROUP_HEAD_H, shown) for g, top, shown in groups}
        out = []
        groups_fetch = (t.fetch_groups_loaded if loaded_only and hasattr(t, "fetch_groups_loaded")
                        else t.fetch_groups)
        for it, g, row in groups_fetch(m.ref_id, a, b):
            if perm:
                row = perm.get((g, row), row)
            top, shown = where.get(g, (0, 0))
            out.append((it, top + row * rh if row < shown else None))
        return out

    def _paint_group_heads(self, p: QPainter, t, rows_top: float, h: int, w: int) -> None:
        """Name band of each group (kept at the left edge of the data area), and a
        relayout when reading the file brought new groups."""
        groups, rows_h = self._layout(t)
        if self._aln_cov_band(t) + rows_h + TRACK_GAP != h:
            from PySide6.QtCore import QTimer

            def relayout():
                self._update_scrollbars()
                self.viewport().update()
            QTimer.singleShot(0, relayout)
        pal = self.palette()
        band = QColor(pal.color(pal.ColorRole.AlternateBase))
        text = pal.color(pal.ColorRole.Text)
        font = QFont(p.font())
        font.setPointSize(8)
        font.setBold(True)
        fm = QFontMetrics(font)
        p.setFont(font)
        for g, top, _shown in groups:
            y = rows_top + top
            p.fillRect(QRectF(self.label_w, y, w - self.label_w, GROUP_HEAD_H - 2), band)
            label = str(g)          # just the group's name (forward, reverse, a sample…)
            p.setPen(text)
            p.drawText(QRectF(self.label_w + 6, y, fm.horizontalAdvance(label) + 8,
                              GROUP_HEAD_H - 2),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, label)

    def _sort_perm(self, t) -> dict:
        """(group, row) -> shown row: rows whose read covers the sort position come
        first, in the order of the sort key (the rest keep their order below)."""
        spec = t.settings.get("sort")
        m = self.model
        if not spec or m is None or spec.get("ref") != m.ref_id:
            return {}
        pos = int(spec.get("pos", 0))
        region = None
        if isinstance(t, gt.IndexedBamTrack):
            # only the loaded reads: asking the file for pos could move the region
            region = t._region
            if region is None or region.key != t.resolve(m.ref_id) or \
                    not region.lo * region.tile <= pos < region.hi * region.tile:
                return {}
        key = (m.ref_id, str(spec), region.serial if region is not None else 0,
               getattr(t, "_group_key", None))
        cache = getattr(t, "_sort_cache", None)
        if cache is not None and cache[0] == key:
            return cache[1]
        if t.grouped:
            hits = region.query_groups(pos, pos + 1) if region is not None else \
                t.fetch_groups(m.ref_id, pos, pos + 1)
            counts = t.group_rows(m.ref_id)
        else:
            hits = [(it, None, r) for it, r in (region.query(pos, pos + 1) if region is not None
                                                else t.fetch(m.ref_id, pos, pos + 1))]
            counts = {None: len(region.last_end) if region is not None
                      else t.row_count(m.ref_id)}
        hits = [h for h in hits if h[0].start <= pos < h[0].end]
        keyfn = style.sort_key_function(
            spec.get("by", "base"), pos, [h[0] for h in hits], reference=m.reference or "",
            tag_name=spec.get("tag", ""), read_groups=getattr(t, "read_groups", {}))
        perm: dict = {}
        by_group: dict = {}
        for it, g, r in hits:
            by_group.setdefault(g, []).append((keyfn(it), r))
        for g, rows in by_group.items():
            rows.sort(key=lambda kr: kr[0])
            first = [r for _k, r in rows]
            taken = set(first)
            rest = [r for r in range(max(counts.get(g, 0), max(taken) + 1)) if r not in taken]
            for new, old in enumerate(first + rest):
                if new != old:
                    perm[(g, old)] = new
        t._sort_cache = (key, perm)
        return perm

    def extra_tracks_h(self) -> int:
        return sum(self._extra_track_h(t) for t in self.tracks)

    def track_at_y(self, y: float) -> int:
        """Index of the extra track at header y (unwrapped coordinates), or -1."""
        for i, (top, h) in enumerate(self._extra_spans):
            if top <= y < top + h:
                return i
        return -1

    def _header_y(self, pos: QPointF) -> float | None:
        if self.wrap_active():
            loc = self._wrap_locate(pos)
            return None if loc is None else loc[1]
        if self.model is not None and self.model.browser:
            v = self.verticalScrollBar().value()
            if v > 0 and pos.y() < self.browser_pinned_h():
                # frozen tracks stuck under the ruler: map viewport y → page y
                stuck = self.stuck_frozen_tracks(v) if hasattr(self, "stuck_frozen_tracks") \
                    else []
                for _i, top, h, vy in stuck:
                    if vy <= pos.y() < vy + h:
                        return top + (pos.y() - vy)
                return pos.y()              # the pinned ruler / sequence rows
            return pos.y() + v
        return pos.y()

    def in_header(self, pos: QPointF) -> bool:
        if self.wrap_active() or (self.model is not None and self.model.browser):
            return True
        return pos.y() < self.header_h()

    # ---------------------------------------------------------------- painting

    def _track_rule_color(self) -> QColor:
        """The line between two tracks: one clear grey line across the names and the
        data (darker than the palette's light rule, which was hard to see)."""
        dark = self.palette().color(self.palette().ColorRole.Base).lightness() < 128
        return QColor("#5c636c" if dark else "#a9b1bb")

    def _paint_extra_tracks(self, p: QPainter, bp0: int, bp1: int, w: int) -> None:
        # the hidden rows of a track are asked for twice a frame (the shifted area
        # and the "more rows" mark): worked out once, and the two always agree
        self._frame_hidden = {}
        try:
            self._paint_extra_tracks_body(p, bp0, bp1, w)
        finally:
            self._frame_hidden = None

    def _hidden_rows_now(self, t) -> int:
        memo = self._frame_hidden
        if memo is None:
            return self._hidden_rows(t)
        n = memo.get(id(t))
        if n is None:
            n = memo[id(t)] = self._hidden_rows(t)
        return n

    def _paint_extra_tracks_body(self, p: QPainter, bp0: int, bp1: int, w: int) -> None:
        m = self.model
        only = getattr(self, "_frozen_pin_i", None)
        if m is None or (getattr(self, "_pinned_pass", False) and only is None):
            return
        pal = self.palette()
        mid = pal.color(pal.ColorRole.Mid)
        last = len(self._extra_spans) - 1
        # read tracks whose pixels a sideways scroll may shift (see _on_hscroll)
        if only is None:
            self._blit_rects = []
            self._cov_blit = []
            # one frame budget shared by every track (game loop: never stall on all tiles)
            self._tile_builds = 0
            self._tiles_deferred = False
        # browser: the page scrolls; tracks wholly above or below the view are skipped
        vis = None
        exporting = getattr(self, "_exporting", False)
        stuck: set[int] = set()
        if m.browser and self._wrap_origin is None and not exporting and only is None:
            v = self.verticalScrollBar().value()
            vis = (v - 4, v + self.viewport().height() + 4)
            if v > 0 and hasattr(self, "stuck_frozen_tracks"):
                stuck = {i for i, *_rest in self.stuck_frozen_tracks(v)}
        # One short BAM wait for the whole frame (not PAINT_WAIT × every track).
        # Jumping from a coverage-only view into reads used to stack those waits
        # and freeze the UI until each track's first tile arrived.
        import time as _time
        # While scrolling sideways there is no wait at all: reads that are not in yet
        # repaint the view when they come, and the frame stays smooth.
        panning = bool(getattr(self, "_view_live", False)) \
            and not bool(getattr(self, "_zoom_live", False))
        bam_deadline = None if exporting else (_time.monotonic() + (
            0.0 if panning else float(getattr(gt.IndexedBamTrack, "PAINT_WAIT", 0.015))))
        lead = getattr(self, "_pan_dir", 0) if panning else 0
        for t in self.tracks:
            if hasattr(t, "read_lead"):
                t.read_lead = lead
        for k, (t, (top, h)) in enumerate(zip(self.tracks, self._extra_spans)):
            if only is not None and k != only:
                continue
            if h <= 0 or (vis is not None and (top + h < vis[0] or top > vis[1])):
                continue
            if k in stuck:
                continue                      # drawn in the pinned overlay instead
            if k < last:     # the last one sits on the header line: no second rule
                p.setPen(QPen(self._track_rule_color(), 1))
                p.drawLine(QPointF(self.label_w, top + h - 2), QPointF(w, top + h - 2))
            try:
                if _is_signal(t):
                    # bars stand on the track's bottom rule: no gap under a coverage track
                    self._paint_signal_track(p, t, top, h - 1, bp0, bp1, w)
                elif _is_variant(t):
                    self._paint_variant_track(p, t, top, h - TRACK_GAP, bp0, bp1, w)
                elif _is_maf(t):
                    _maf.paint(self, p, t, top, h - TRACK_GAP, bp0, bp1, w)
                elif _is_junction(t):
                    # past the read window: no arcs (even with .rvcov), note only
                    if self._aln_reads_here(t):
                        self._link_junctions(t)
                        t.source.on_tile_ready = self._tile_ready_soon
                        draw = t.drawing(deadline=bam_deadline) if not exporting else _no_ctx()
                        with draw:
                            self._paint_junction_track(p, t, top, h - TRACK_GAP, bp0, bp1, w)
                    else:
                        self._paint_junction_track(p, t, top, h - TRACK_GAP, bp0, bp1, w)
                elif _is_coverage(t):
                    self._link_coverage(t)
                    src = t._src()
                    drawing = getattr(src, "drawing", None) if not exporting else None
                    if drawing is not None:
                        src.on_tile_ready = self._tile_ready_soon
                        draw_ctx = drawing(deadline=bam_deadline)
                    else:
                        draw_ctx = _no_ctx()
                    with draw_ctx:
                        self._paint_coverage_track(p, t, top, h - 1, bp0, bp1, w)
                elif t.kind == gt.KIND_ANNOTATION:
                    self._paint_body(p, t, top, h - TRACK_GAP, bp0, bp1)
                else:
                    # reads hidden here: do not enter BAM drawing/prefetch at all
                    if not self._aln_reads_here(t):
                        self._paint_aln_track(p, t, top, h, bp0, bp1, w, mid)
                    else:
                        # tiles not decoded yet are read in the background
                        drawing = getattr(t, "drawing", None) if not exporting else None
                        if drawing is not None:
                            t.on_tile_ready = self._tile_ready_soon
                            draw_ctx = drawing(deadline=bam_deadline)
                        else:
                            draw_ctx = _no_ctx()
                        with draw_ctx:
                            self._paint_aln_track(p, t, top, h, bp0, bp1, w, mid)
                # counting the rows that do not fit reads the BAM too: within the
                # frame's short wait, never until a tile is decoded (that froze a frame)
                drawing = getattr(t, "drawing", None) if not exporting else None
                with (drawing(deadline=bam_deadline) if drawing is not None else _no_ctx()):
                    self._paint_more_mark(p, t, top, h, w)
            except Exception as exc:  # noqa: BLE001 - a bad file must not break the view
                p.setPen(mid)
                p.drawText(QRectF(self.label_w + 6, top, w, NOTE_H),
                           Qt.AlignmentFlag.AlignVCenter, f"Cannot draw: {exc}")
        # still missing full-quality tiles: continue next frame (like a game refine pass)
        if self._tiles_deferred and not self._view_busy():
            self._queue_tile_refine()

    def _signal_scale(self, t, vals: np.ndarray) -> tuple[float, float]:
        """(lowest, highest) of the drawn range: fixed in the track's settings, or
        fitted to the values in view (always including zero)."""
        fixed = t.settings.get("range_max")
        if fixed is not None:
            return float(t.settings.get("range_min", 0.0)), float(fixed)
        finite = vals[np.isfinite(vals)] if vals is not None else np.zeros(0)
        hi = float(finite.max()) if finite.size else 1.0
        lo = float(finite.min()) if finite.size else 0.0
        hi, lo = max(hi, 0.0), min(lo, 0.0)
        # a nice number on each side (like the coverage scale), so ticks read well
        hi = self._round_coverage_peak(hi) if hi > 0 else 0.0
        lo = -self._round_coverage_peak(-lo) if lo < 0 else 0.0
        if hi == lo:
            hi = lo + 1.0
        return lo, hi

    @staticmethod
    def _signal_fold(v, scale: str):
        """Values to bar heights: as they are, or log (log1p of the size, sign kept)."""
        if scale == "log":
            v = np.asarray(v, dtype=np.float64)
            return np.sign(v) * np.log1p(np.abs(v))
        return np.asarray(v, dtype=np.float64)

    @staticmethod
    def _signal_unfold(f: float, scale: str) -> float:
        if scale == "log":
            return float(np.sign(f) * np.expm1(abs(f)))
        return float(f)

    def _fmt_signal_tick(self, value: float) -> str:
        """Axis numbers as on the coverage strip: 150,000 / 75,000 / 0 (and 0.25)."""
        if value < 0:
            return "-" + self._fmt_signal_tick(-value)
        if value >= 100:
            return f"{value:,.0f}"
        return self._fmt_cov_tick(value)

    def _paint_signal_track(self, p, t, top, h, bp0, bp1, w) -> None:
        """bigWig / bedGraph: one bar per pixel column, the highest value under it,
        from the zero line (up for positive values, down for negative)."""
        m = self.model
        x0 = max(float(self.label_w), self.x_of(bp0))
        x1 = min(float(w), self.x_of(bp1))
        n = int(x1 - x0)
        if n <= 0 or h <= 4:
            return
        a, b = self.bp_at(x0), max(self.bp_at(x0) + 1, self.bp_at(x1))
        # read in fixed pixel tiles of the whole sequence (kept): a sideways scroll
        # asks only for the new columns; whole views read again took most of every
        # frame (a web bigWig: 50-100 ms a frame)
        self._sig_grid = self._signal_grid(x0, a, b, n)
        try:
            vals = self._signal_values(t, m.ref_id, a, b, n)
            # shared autoscale and the overlaid control count in the range
            lo, hi = self._signal_scale(t, _sx.scale_values(self, t, vals, a, b, n))
            self._paint_signal_body(p, t, top, h, x0, x1, a, b, n, vals, lo, hi)
        finally:
            self._sig_grid = None

    _sig_grid = None
    SIGNAL_TILE = 512          # pixel columns per kept tile of a signal track

    def _signal_grid(self, x0, a: int, b: int, n: int):
        """(a, b, n, first column in sequence pixels) when the columns sit on whole
        pixels of the sequence (the usual view), else None (read as one window)."""
        if self._wrap_origin is not None or self.wrap_active() or self._exporting:
            return None
        g0 = x0 - self.label_w + self._hval()
        if g0 != int(g0) or self.ppb <= 0:
            return None
        return (a, b, n, int(g0))

    def _signal_values(self, t, ref_id: str, a: int, b: int, n: int):
        """``t.signal(ref_id, a, b, n)`` for the columns being drawn, put together
        from kept tiles of SIGNAL_TILE columns when the window is the one being
        drawn. A tile not read yet (a web file still loading) is left empty; the
        others draw."""
        grid = self._sig_grid
        if grid is None or grid[:3] != (a, b, n):
            return t.signal(ref_id, a, b, n)
        g0 = grid[3]
        T = self.SIGNAL_TILE
        m = self.model
        length = m.length if m is not None else b
        ppb = float(self.ppb)
        store = self.__dict__.setdefault("_sig_tiles", {})
        sig = (id(t), str(t.path), ref_id, ppb, _settings_key(t),
               getattr(t, "revision", 0))
        k0, k1 = g0 // T, (g0 + n - 1) // T
        parts, missing = [], False
        for k in range(k0, k1 + 1):
            key = (*sig, k)
            got = store.get(key)
            if got is None:
                ta = int(k * T / ppb)
                tb = min(length, max(ta + 1, int((k + 1) * T / ppb)))
                got = t.signal(ref_id, ta, tb, T) if tb > ta else None
                if got is None or len(got) != T:
                    missing = True
                    got = np.full(T, np.nan, dtype=np.float32)
                else:
                    got = np.asarray(got, dtype=np.float32)
                    if len(store) > 512:
                        store.clear()
                    store[key] = got
            parts.append(got)
        if isinstance(t, gt.BigWigTrack):
            # the tiles just off screen are worked out on a worker, so a scroll
            # finds them made (a bigWig reader may be read from any thread); a web
            # bigWig then need not read its whole neighbouring views ahead as well
            t.tiles_read_ahead = True
            last = max(0, (length - 1)) * ppb // T
            for k in (k1 + 1, k0 - 1, k1 + 2, k0 - 2):
                if 0 <= k <= last and (*sig, k) not in store:
                    _signal_tile_later(store, t, ref_id, (*sig, k), k, T, ppb, length)
        out = np.concatenate(parts)[g0 - k0 * T:g0 - k0 * T + n]
        if missing and not np.isfinite(out).any():
            return None
        return out

    def _paint_signal_body(self, p, t, top, h, x0, x1, a, b, n, vals, lo, hi) -> None:
        self._signal_range = getattr(self, "_signal_range", {})
        self._signal_range[id(t)] = (lo, hi)
        scale = str(t.settings.get("coverage_scale", "linear"))
        flo, fhi = (float(x) for x in self._signal_fold([lo, hi], scale))
        if fhi <= flo:
            fhi = flo + 1.0
        pal = self.palette()
        top_y, bot_y = top + 2, top + h - 1
        zero_y = bot_y - (0 - flo) / (fhi - flo) * (bot_y - top_y)
        p.setPen(QPen(pal.color(pal.ColorRole.Mid), 1))
        p.drawLine(QPointF(x0, zero_y), QPointF(x1, zero_y))
        self._paint_signal_ticks(p, x0, top, h, lo, hi, flo, fhi, scale)
        if vals is None or not len(vals):
            return
        v = self._signal_fold(np.clip(np.nan_to_num(vals, nan=0.0), lo, hi), scale)
        ys = bot_y - (v - flo) / (fhi - flo) * (bot_y - top_y)
        has = np.isfinite(vals) & (vals != 0)
        color = _pal.visible(t.settings.get("color", SIGNAL_COLOR))
        if t.settings.get("shares") and gt.is_bam_coverage_bigwig(t):
            # coloured by mismatches / methylation: plain grey bars, so the base and
            # methylation colours stand out (as IGV's coverage)
            color = QColor(_pal.pick("#d3d6da", "#34383e"))
        if getattr(t, "zero_is_data", False):
            # methylation: a measured 0 % is not "no data". Every measured column
            # gets a mark on the zero line, so an unmethylated stretch shows as a
            # thin line and an uncovered one as nothing.
            covered = np.isfinite(vals)
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(color)
            edge = np.flatnonzero(np.diff(np.concatenate(([0], covered.view(np.int8), [0]))))
            for r0, r1 in zip(edge[::2].tolist(), edge[1::2].tolist()):
                p.drawRect(QRectF(x0 + r0, zero_y - 1.5, r1 - r0, 1.5))
        # columns with data in runs, each run one filled step outline
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(color)
        if _bars_as_image(p, x0, zero_y, ys, has, color):
            idx = np.zeros(0, dtype=np.int64)
        else:
            idx = np.flatnonzero(np.diff(np.concatenate(([0], has.view(np.int8), [0]))))
        for r0, r1 in zip(idx[::2].tolist(), idx[1::2].tolist()):
            pts = [QPointF(x0 + r0, zero_y)]
            for i, y in enumerate(ys[r0:r1].tolist(), start=r0):
                pts.append(QPointF(x0 + i, y))
                pts.append(QPointF(x0 + i + 1, y))
            pts.append(QPointF(x0 + r1, zero_y))
            p.drawPolygon(QPolygonF(pts))
        p.setBrush(Qt.BrushStyle.NoBrush)
        if t.settings.get("shares") and gt.is_bam_coverage_bigwig(t):
            self._paint_read_shares(p, t, top, h, x0, a, b, n, ys, zero_y, has)
        # a control (input) track as a line over the bars, on the same axis
        _sx.paint_overlay(self, p, t, x0, a, b, n, lambda u: bot_y - (
            self._signal_fold(np.clip(u, lo, hi), scale) - flo) / (fhi - flo) * (bot_y - top_y))
        # the numbers again, over the bars (as the coverage strip draws them)
        self._paint_signal_ticks(p, x0, top, h, lo, hi, flo, fhi, scale)

    def _read_shares_of(self, t, build: bool = True):
        """(bam, shares or None, status) for a BAM coverage track (read_shares)."""
        from editbrowser.backends import read_shares as rsh

        m = self.model
        bam = getattr(t, "_shares_bam", False)
        if bam is False:
            bam = t._shares_bam = rsh.bam_for_coverage(t.path)
        if bam is None or m is None:
            return None, None, "none"
        sh = rsh.get(bam, m.ref_id, m.reference if build else None, build=build)
        return bam, sh, rsh.status(bam, m.ref_id)[0]

    def _read_shares_hover(self, t, a: int, b: int) -> list[str]:
        """Hover lines of the shares on a BAM coverage track (none when off)."""
        from editbrowser.backends import read_shares as rsh

        kind = str(t.settings.get("shares") or "")
        if not kind:
            return []
        _bam, sh, _state = self._read_shares_of(t, build=False)
        if sh is None:
            return []
        got = sh.at(kind, a, max(a + 1, b))
        if kind == rsh.MISMATCH:
            if not got:
                return ["Mismatches: under 5%"]
            names = list(rsh.BASES) + ["deleted"]
            parts = ", ".join(f"{nm} {v:.0%}" for nm, v in zip(names, got["parts"])
                              if v > 0)
            where = "" if b - a <= 1 else f" (at {got['pos'] + 1:,}, the highest here)"
            return [f"Mismatches: {got['share']:.0%}{where}",
                    f"Reads show {parts}; genome {got['ref']}"]
        if not got:
            return ["Methylated C: no 5mC calls here"]
        return [f"Methylated C: {got['share']:.0%} of {got['calls']:,} calls",
                f"C bases with calls: {got['sites']:,}"]

    def _paint_read_shares(self, p, t, top, h, x0, a, b, n, ys, zero_y, has) -> None:
        """Over a BAM's coverage bars: the share of reads differing from the genome
        (by base, from the bottom of the bar) or of 5mC calls methylated (red part,
        blue for the rest), qian 2026-12-14. Counted on workers the first time."""
        from editbrowser.backends import modbases as mb
        from editbrowser.backends import read_shares as rsh

        kind = str(t.settings.get("shares"))
        bam, sh, state = self._read_shares_of(t)
        if sh is None:
            if bam is None:
                return
            if state == "building":
                frac = rsh.status(bam, self.model.ref_id)[1]
                what = "mismatches" if kind == rsh.MISMATCH else "methylated C"
                text = f"Counting {what} in the reads of this sequence, {frac:.0%}"
                QTimer.singleShot(400, self.viewport().update)
            elif state.startswith("failed"):
                text = "Could not count: " + state[len("failed: "):]
            else:
                QTimer.singleShot(400, self.viewport().update)
                return
            p.save()
            p.setPen(QColor(_pal.pick("#5b6068", "#b8bec6")))
            f = p.font()
            f.setPointSizeF(max(7.0, f.pointSizeF() - 1))
            p.setFont(f)
            p.drawText(QRectF(x0 + 6, top + 2, 600, 14),
                       Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, text)
            p.restore()
            return
        hgt = np.where(has, np.maximum(0.0, zero_y - np.asarray(ys, dtype=np.float64)),
                       0.0)
        if self.ppb > 0 and self._wrap_origin is None:
            # the exact bases under the columns (a, b are whole bases): zoomed in, a
            # base's colour then sits on the base
            a = (x0 - self.label_w + self._hval()) / self.ppb
            b = a + n / self.ppb
        if kind == rsh.MISMATCH:
            share, parts = sh.mismatch_columns(a, b, n)
            bases = _pal.get("bases")
            inks = [QColor(bases[x]) for x in rsh.BASES] + [
                QColor(_pal.pick("#222222", "#e6e6e6"))]
            frac = parts                                     # n x 5, from the bottom
        elif kind == rsh.METHYL:
            share, calls = sh.methyl_columns(a, b, n)
            got = calls > 0
            frac = np.zeros((n, 2), dtype=np.float32)
            frac[got, 0] = share[got]
            frac[got, 1] = 1.0 - share[got]
            inks = [QColor(mb.MOD_COLORS["m"]), QColor(mb.UNMODIFIED_COLOR)]
        else:
            return
        if not frac.any():
            return
        y_top = float(top + 1)
        rows = int(np.ceil(zero_y - y_top)) + 1
        if rows <= 0:
            return
        centre = zero_y - (np.arange(rows, dtype=np.float64) + 0.5)    # bottom up
        lift = centre[::-1][:, None]                     # image row 0 = top
        buf = np.zeros((rows, n), dtype=np.uint32)
        lo = np.full(n, float(zero_y))
        for k, ink in enumerate(inks):
            seg = frac[:, k] * hgt
            hi = lo - seg
            on = (lift <= lo[None, :]) & (lift > hi[None, :]) & (seg[None, :] > 0)
            px = np.uint32(0xFF000000 | (ink.red() << 16) | (ink.green() << 8) | ink.blue())
            buf[on] = px
            lo = hi
        from PySide6.QtGui import QImage

        buf = np.ascontiguousarray(buf)
        img = QImage(buf.data, n, rows, n * 4, QImage.Format.Format_ARGB32_Premultiplied)
        p.save()
        p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, False)
        p.drawImage(QRectF(x0, zero_y - rows, n, rows), img)
        p.restore()

    def _paint_signal_ticks(self, p, x0, top, h, lo, hi, flo, fhi, scale) -> None:
        """Top, middle and bottom values of a bigWig / bedGraph track, in the same
        style as the coverage strip's depth ticks (150,000 / 75,000 / 0)."""
        if h < 16:
            return
        mid = self._signal_unfold((flo + fhi) / 2, scale)
        if lo < 0 < hi:
            mid = 0.0
        ticks = ((self._fmt_signal_tick(hi), top + 1),
                 (self._fmt_signal_tick(mid), top + (h - 10) * 0.5),
                 (self._fmt_signal_tick(lo), top + h - 11))
        font = QFont(p.font())
        font.setPointSize(7)
        font.setBold(True)
        p.setFont(font)
        fm = QFontMetrics(font)
        bg = self.palette().color(self.palette().ColorRole.Base)
        bg.setAlpha(200)
        p.setPen(QColor(_pal.pick("#3a4450", "#c3cad3")))
        for text, y in ticks:
            box = QRectF(float(x0) + 4, y, fm.horizontalAdvance(text) + 6, 10)
            p.fillRect(box, bg)
            p.drawText(box, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, text)

    def _link_junctions(self, t) -> None:
        """A junction track uses the reads of the alignment track of the same file
        (no second copy of the reads), when that track is open."""
        src = t.source
        if src is not None and any(x is src for x in self.tracks):
            return
        t.source = next((x for x in self.tracks if x.path == t.path
                         and x.kind == gt.KIND_ALIGNMENT), src)
        t._src()

    def _junction_arcs(self, t, bp0, bp1, w):
        """(junction rows, their arcs as (x0, x1, height, strand, depth)) in view, or
        the reason (text) nothing is drawn."""
        m = self.model
        a = max(0, self.bp_at(self.label_w))
        b = max(a + 1, self.bp_at(w))
        # Same window as reads: past BAM_READ_WINDOW never draw arcs (cache or live).
        if not t.reads_visible(a, b):
            return self._zoom_note(t, "junctions")
        j = t.junctions(m.ref_id, a, b)
        least = int(t.settings.get("min_junction", 1))
        depth = j[:, 2:].sum(axis=1) if len(j) else np.zeros(0, dtype=np.int64)
        keep = depth >= least
        return j[keep], depth[keep]

    def _junction_unspliced(self, t, s0: int, e0: int) -> int:
        """Reads that run through the intron without splicing it (do not support the
        junction): depth of continuous coverage in the intron interior."""
        if e0 - s0 < 3 or self.model is None:
            return 0
        src = getattr(t, "source", None) or t
        pad = max(1, (e0 - s0) // 10)
        a, b = s0 + pad, e0 - pad
        if b <= a:
            a, b = s0, e0
        n = max(8, min(64, b - a))
        cov = src.coverage(self.model.ref_id, a, b, n)
        if cov is None or not len(cov):
            return 0
        return max(0, int(round(float(np.median(cov)))))

    @staticmethod
    def _junction_support_pct(support: int, unspliced: int) -> int:
        """Share of intron-crossing evidence that is this splice:
        support / (support + unspliced through the intron)."""
        total = max(0, int(support)) + max(0, int(unspliced))
        if total <= 0:
            return 0
        return int(round(100.0 * max(0, int(support)) / total))

    def _paint_junction_track(self, p, t, top, h, bp0, bp1, w) -> None:
        """Arcs from intron start to end: + strand above the line, - strand below
        (no strand: above), as high and as thick as the reads that span them.

        Each arc is labelled with its supporting reads and the splice share
        (support / support + unspliced through the intron). Labels use the blank
        half opposite the arc: reverse (−, blue, below) → upper blank region;
        forward (+, red, above) → lower blank region. Overlapping labels stack in
        layers; higher-read junctions keep the preferred layer and paint on top."""
        got = self._junction_arcs(t, bp0, bp1, w)
        pal = self.palette()
        mid = pal.color(pal.ColorRole.Mid)
        if isinstance(got, str):
            p.setPen(mid)
            p.drawText(QRectF(self.label_w + 6, top + 2, w - self.label_w - 12, NOTE_H),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, got)
            return
        mid_y = top + h / 2
        p.setPen(QPen(mid, 1))
        p.drawLine(QPointF(self.label_w, mid_y), QPointF(w, mid_y))
        j, depth = got
        if not len(j):
            return
        peak = max(1, int(depth.max()))
        self._junction_peak = getattr(self, "_junction_peak", {})
        self._junction_peak[id(t)] = peak
        room = h / 2 - 3
        small = QFont(p.font())
        small.setPointSize(7)
        fm = QFontMetrics(small)
        label_bg = QColor(pal.color(pal.ColorRole.Base))
        label_bg.setAlpha(220)
        arcs = []
        for (s0, e0, plus, minus, _unk), d in zip(j.tolist(), depth.tolist()):
            s0, e0, d = int(s0), int(e0), int(d)
            strand = 0 if plus >= minus and plus else 1 if minus else 2
            down = strand == 1
            x0, x1 = self.x_of(s0), self.x_of(e0)
            if x1 < self.label_w or x0 > w:
                continue
            hh = max(4.0, room * (0.3 + 0.7 * d / peak))   # a rare junction stays visible
            apex = mid_y + (hh if down else -hh)
            unspliced = self._junction_unspliced(t, s0, e0)
            pct = self._junction_support_pct(d, unspliced)
            text = f"{d:,} ({pct}%)"
            tw = fm.horizontalAdvance(text) + 6
            if down:
                # blue / reverse arc below: label in the upper blank region
                prefer_y = mid_y - JUNCTION_LABEL_H - 2
                stack_dir = -1          # further up when labels collide
            else:
                # red / forward arc above: label in the lower blank region
                prefer_y = mid_y + 2
                stack_dir = 1           # further down when labels collide
            arcs.append({"s0": s0, "e0": e0, "d": d, "down": down, "strand": strand,
                         "x0": x0, "x1": x1, "hh": hh, "apex": apex,
                         "text": text, "tw": tw, "prefer_y": prefer_y,
                         "stack_dir": stack_dir,
                         "unspliced": unspliced, "pct": pct})
        # higher read counts paint last (on top) and claim preferred label layers first
        arcs.sort(key=lambda a: a["d"])
        labels = self._pack_junction_labels(arcs, top + 1, top + h - 1,
                                            self.label_w, w)
        p.save()
        p.setClipRect(QRectF(self.label_w, top, w - self.label_w, h))
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.setBrush(Qt.BrushStyle.NoBrush)
        for a in arcs:
            color = QColor(self.junction_colors()[a["strand"]])
            color.setAlpha(200)
            p.setPen(QPen(color, max(1.0, min(5.0, 1 + 4 * a["d"] / peak))))
            path = QPainterPath(QPointF(a["x0"], mid_y))
            ctrl = mid_y + (a["hh"] if a["down"] else -a["hh"]) * 4 / 3
            path.cubicTo(QPointF(a["x0"], ctrl), QPointF(a["x1"], ctrl),
                         QPointF(a["x1"], mid_y))
            p.drawPath(path)
        p.setFont(small)
        for rect, a in labels:
            p.fillRect(rect, label_bg)
            p.setPen(pal.color(pal.ColorRole.Text))
            p.drawText(rect, Qt.AlignmentFlag.AlignCenter, a["text"])
        p.restore()

    def _pack_junction_labels(self, arcs, top: float, bottom: float,
                              left: float, right: float):
        """Place labels without overlap: higher-read junctions keep the preferred
        layer; others step along ``stack_dir``."""
        placed: list[QRectF] = []
        out: list[tuple[QRectF, dict]] = []
        step = JUNCTION_LABEL_H + JUNCTION_LABEL_GAP
        # claim preferred seats first: highest support first
        for a in sorted(arcs, key=lambda x: -x["d"]):
            tw = a["tw"]
            x = max(left + 1, min((a["x0"] + a["x1"]) / 2 - tw / 2, right - tw - 1))
            direction = int(a.get("stack_dir", 1 if not a["down"] else -1))
            rect = None
            for layer in range(24):
                y = a["prefer_y"] + direction * layer * step
                r = QRectF(x, y, tw, JUNCTION_LABEL_H)
                if r.top() < top or r.bottom() > bottom:
                    continue
                if any(r.intersects(p.adjusted(-2, -1, 2, 1)) for p in placed):
                    continue
                rect = r
                break
            if rect is None:
                continue
            placed.append(rect)
            out.append((rect, a))
        # paint low → high so the busiest junctions sit on top
        out.sort(key=lambda pair: pair[1]["d"])
        return out

    def _junction_hover(self, t, pos: QPointF, dy: float, h: float):
        """Key–value rows for the junction under the pointer, or a note string / None."""
        w = self.viewport().width()
        got = self._junction_arcs(t, self.bp_at(self.label_w), self.bp_at(w) + 1, w)
        if not isinstance(got, tuple):
            return got
        j, depth = got
        if not len(j):
            return None
        bp = self.bp_at_pos(pos)
        below = dy > h / 2
        best, best_d = None, None
        for k, (s0, e0, plus, minus, _u) in enumerate(j.tolist()):
            if not s0 <= bp < e0:
                continue
            strand_down = minus > plus
            if strand_down != below:
                continue
            if best_d is None or e0 - s0 < best_d:     # the innermost arc
                best, best_d = k, e0 - s0
        if best is None:
            return None
        s0, e0, plus, minus, unk = (int(v) for v in j[best].tolist())
        support = int(depth[best])
        unspliced = self._junction_unspliced(t, s0, e0)
        total = support + unspliced
        strand = "+" if plus >= minus and plus else "-" if minus else "unknown"
        strand_detail = strand
        if (plus and minus) or (unk and (plus or minus)):
            strand_detail = f"{strand}  (+ {plus}, - {minus}, ? {unk})"
        # Position only (no "Junction"); Reads = involved / support (%) / not support.
        pct = f" ({support / total:.1%})" if total else ""
        return [("Position", f"{s0 + 1:,}–{e0:,} ({e0 - s0:,} bp)"),
                ("Strand", strand_detail),
                ("Reads",
                 f"{total:,} involved\n{support:,} support{pct}\n{unspliced:,} not support")]

    def _variant_columns(self, t, bp0, bp1, w):
        """(x0, columns, a, b, items, genotypes, first column, end column) of the
        variants in view, one column per pixel; None when there is nothing to draw,
        or the reason (text) when the view is too wide."""
        m = self.model
        x0 = max(float(self.label_w), self.x_of(bp0))
        x1 = min(float(w), self.x_of(bp1))
        n = int(x1 - x0)
        if n <= 0:
            return None
        a, b = self.bp_at(x0), max(self.bp_at(x0) + 1, self.bp_at(x1))
        if not t.reads_visible(a, b):
            return f"Zoom in below {gt.VARIANT_WINDOW // 1000:,} kb to see the variants"
        items, gts = t.variants(m.ref_id, a, b)
        if not items:
            return None
        st = np.fromiter((it.start for it in items), dtype=np.int64, count=len(items))
        en = np.fromiter((it.end for it in items), dtype=np.int64, count=len(items))
        # columns from the bases' own x: counting from base a put every variant up
        # to a base to the right when the view's left edge was inside a base
        xb, ppb = self.x_of(0) - x0, self.ppb
        c0 = np.clip(np.floor(xb + st * ppb).astype(np.int64), 0, n - 1)
        c1 = np.clip(np.ceil(xb + en * ppb).astype(np.int64), 0, n)
        c1 = np.minimum(np.maximum(c1, c0 + 2), n)          # at least 2 px wide
        return x0, n, a, b, items, gts, c0, c1

    def _paint_variant_track(self, p, t, top, h, bp0, bp1, w) -> None:
        """VCF: a band of variant bars (the red part is the alternate allele
        frequency), then one row per sample coloured by genotype: grey hom ref,
        blue het, cyan hom var, pale no call."""
        got = self._variant_columns(t, bp0, bp1, w)
        pal = self.palette()
        if isinstance(got, str):
            p.setPen(pal.color(pal.ColorRole.Mid))
            p.drawText(QRectF(self.label_w + 6, top, w - self.label_w - 12, NOTE_H),
                       Qt.AlignmentFlag.AlignVCenter, got)
            return
        if got is None:
            return
        x0, n, _a, _b, items, gts, c0, c1 = got
        dark = pal.color(pal.ColorRole.Base).lightness() < 128
        # variant band
        bar_top, bar_h = top + 3, VAR_SITE_H - 6
        ref_c, alt_c = QColor("#5b84c8"), QColor("#d0463c")
        afs = [t.allele_freq(it, gts[i] if len(t.samples) else None)
               for i, it in enumerate(items)]
        if len(items) > 2 * n:
            # zoomed far out: the highest frequency per column
            col_af = np.full(n, -1.0)
            np.maximum.at(col_af, c0, np.array([-0.5 if f is None else f for f in afs]))
            spans = [(int(c), int(c) + 1, None if v == -0.5 else float(v))
                     for c, v in zip(np.flatnonzero(col_af > -1).tolist(),
                                     col_af[col_af > -1].tolist())]
        else:
            spans = list(zip(c0.tolist(), c1.tolist(), afs))
        for s0, s1, af in spans:
            r = QRectF(x0 + s0, bar_top, max(1, s1 - s0 - (1 if s1 - s0 > 3 else 0)), bar_h)
            p.fillRect(r, ref_c)
            if af:
                ah = bar_h * af
                p.fillRect(QRectF(r.left(), r.bottom() - ah, r.width(), ah), alt_c)
        # genotype rows
        rh = self._row_h(t)
        rows = min(len(t.samples), max(0, (h - VAR_SITE_H - 2) // rh))
        if rows <= 0 or not len(gts):
            return
        g = gts[:, :rows]
        img = np.zeros((n, rows), dtype=np.uint8)            # column-major, then .T
        width = c1 - c0
        narrow = width <= 6
        for d in range(6):
            sel = narrow & (width > d)
            if sel.any():
                np.maximum.at(img, c0[sel] + d, g[sel])
        for i in np.flatnonzero(~narrow).tolist():
            img[c0[i]:c1[i]] = np.maximum(img[c0[i]:c1[i]], g[i])
        img = img.T
        if rh >= 6:
            # a pale line between sample rows
            img = np.repeat(img, rh, axis=0)
            img[rh - 1::rh] = 0
        data = np.ascontiguousarray(img)
        qimg = QImage(data.data, data.shape[1], data.shape[0], data.strides[0],
                      QImage.Format.Format_Indexed8)
        qimg.setColorTable([QColor(c).rgba() for c in _GT_COLORS[dark]])
        rows_top = top + VAR_SITE_H + 2
        p.drawImage(QRectF(x0, rows_top, n, rows * rh), qimg)

    def _variant_hover(self, t, pos: QPointF, dy: float) -> str | None:
        got = self._variant_columns(t, self.bp_at(self.label_w),
                                    self.bp_at(self.viewport().width()) + 1,
                                    self.viewport().width())
        if not isinstance(got, tuple):
            return got
        x0, _n, _a, _b, items, gts, c0, c1 = got
        col = int(pos.x() - x0)
        under = np.flatnonzero((c0 <= col) & (col < c1)).tolist()
        if not under:
            return None
        i = under[0]
        it = items[i]
        ref, alt = it.info.get("REF", ""), it.info.get("ALT", "")
        head = f"{it.name}  {it.start + 1:,}  {_short(ref, 20)} > {_short(alt, 20)}"
        rh = self._row_h(t)
        row = int((dy - VAR_SITE_H - 2) // rh)
        if dy >= VAR_SITE_H + 2 and 0 <= row < len(t.samples):
            code = int(gts[i, row]) if gts.shape[1] > row else gt.GT_NOCALL
            return f"{t.samples[row]}: {gt.GT_NAMES.get(code, '?')}\n{head}"
        lines = [head, it.kind]
        af = t.allele_freq(it, gts[i] if len(t.samples) else None)
        if af is not None:
            lines.append(f"allele frequency {af:.3g}")
        for k in ("QUAL", "FILTER", "DP"):
            if k in it.info:
                lines.append(f"{k} {it.info[k]}")
        if len(t.samples):
            counts = np.bincount(gts[i], minlength=5)
            lines.append(f"het {counts[gt.GT_HET]:,}; hom var {counts[gt.GT_HOMALT]:,}; "
                         f"hom ref {counts[gt.GT_HOMREF]:,}; no call {counts[gt.GT_NOCALL]:,}")
        return "\n".join(lines)

    # ---------------------------------------------------------------- save image

    def page_height(self) -> int:
        """Height of the whole browser page: ruler, sequence and every track."""
        return int(self.header_h()) + 4

    def render_page(self, p: QPainter, w: int, h: int) -> None:
        """The browser view as on screen (same region and zoom), every track at full
        height and drawn directly, not from cached pictures (for PNG / PDF / SVG)."""
        m = self.model
        pal = self.palette()
        p.fillRect(QRectF(0, 0, w, h), pal.color(pal.ColorRole.Base))
        if m is None:
            return
        vw = self.viewport().width()
        bp0 = max(0, self.bp_at(self.label_w) - 1)
        bp1 = min(m.length, self.bp_at(vw) + 2)
        self._exporting = True
        try:
            self._paint_page(p, vw, h, bp0, bp1, 0)
        finally:
            self._exporting = False

    def save_image(self, path) -> Path:
        """The view as an image file, on the light page also in dark mode."""
        from editbrowser.widgets.image_export import write_image

        with _pal.light_export(self):
            pal = self.palette()
            return write_image(path, self.viewport().width(), self.page_height(),
                               self.render_page, pal.color(pal.ColorRole.Base),
                               self.model.ref_id if self.model is not None else "")

    MORE_H = 14      # the "⋯ N more rows" mark at a track's bottom right

    def _hidden_rows(self, t) -> int:
        """Rows (samples for a VCF) that do not fit in the track's height."""
        m = self.model
        if m is None or _is_signal(t) or _is_junction(t):
            return 0
        if _is_maf(t):
            return _maf.hidden_rows(self, t) if m is not None else 0
        if _is_variant(t):
            rows = max(0, (self.rows_height(t) - VAR_SITE_H - 2) // self._row_h(t))
            return max(0, len(t.samples) - rows)
        if t.kind == gt.KIND_ANNOTATION:
            return max(0, self._rows_in_view(t) - self._shown_rows(t))
        if t.grouped:
            # only the rows the view needs (not every row loaded for the sequence),
            # so the mark matches what expand_here will show, as on a gene track
            need = self._group_rows_in_view(t)
            return sum(max(0, need.get(g, 0) - shown)
                       for g, _y, shown in self._layout(t)[0])
        known = getattr(t, "rows_known", None)
        if known is not None and not known(m.ref_id):
            return 0
        span = self.visible_span()
        if span is not None and not t.reads_visible(span[0], span[1]):
            return 0
        # the rows the reads in view use, not all the rows loaded for the sequence
        a, b = (int(span[0]), int(span[1]) + 1) if span is not None else (0, 1)
        n = max(0, self._rows_in_view(t) - self._shown_rows(t))
        # A half-loaded place reports a tiny row count ("1 more row"), then the
        # real one. That showed and hid the mark and the coverage strip jumped.
        complete = getattr(t, "tile_complete", None)
        ready = span is None or complete is None or complete(m.ref_id, a, b)
        if ready:
            t._hidden_hold = (m.ref_id, a, b, n)
            return n
        hold = t.__dict__.get("_hidden_hold")
        if hold is not None and hold[0] == m.ref_id:
            lo, hi = max(a, hold[1]), min(b, hold[2])
            if hi - lo >= 0.5 * max(1, hold[2] - hold[1]):
                return hold[3]
        return 0

    def _more_cut(self, t) -> int:
        """Pixels at a track's bottom kept out of the sideways pixel shift for its
        "more rows" mark: the mark and the row above it. Its top edge is drawn
        half a pixel into that row; shifted with the reads, it stayed on screen as a
        grey line beside the mark (qian, 2026-11-29)."""
        return self.MORE_H + 2 if self._hidden_rows_now(t) else 0

    def _paint_more_mark(self, p, t, top, h, w) -> None:
        """A track too short for all its rows: "⋯ N more rows" at its bottom right
        (taller via Track height, Show all, or a drag of its bottom line)."""
        n = self._hidden_rows_now(t)
        if n <= 0:
            return
        pal = self.palette()
        font = QFont(p.font())
        font.setPointSize(7)
        font.setBold(True)   # always: BAM paint left bold on; annotation left regular
        p.setFont(font)
        what = "sample" if _is_variant(t) else "row"
        text = f"⋯ {n:,} more {what}{'s' if n != 1 else ''}"
        tw = QFontMetrics(font).horizontalAdvance(text) + 12
        r = QRectF(w - tw - 6, top + h - TRACK_GAP - self.MORE_H, tw, self.MORE_H - 1)
        if not hasattr(self, "_more_marks"):
            self._more_marks = {}
        self._more_marks[id(t)] = QRectF(r)
        bg = QColor(pal.color(pal.ColorRole.Base))
        bg.setAlpha(235)
        edge, ink = pal.color(pal.ColorRole.Mid), pal.color(pal.ColorRole.Text)

        def draw() -> None:
            p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
            p.setPen(QPen(edge, 1))
            p.setBrush(bg)
            p.drawRoundedRect(r, 6, 6)
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.setRenderHint(QPainter.RenderHint.Antialiasing, False)
            p.setPen(ink)
            p.drawText(r, Qt.AlignmentFlag.AlignCenter, text)

        _in_clip_pieces(p, r, draw)
        # as the drawing left the painter (save / restore undo it per piece)
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, False)
        p.setPen(ink)

    def _tile_ready_soon(self) -> None:
        """A BAM tile was decoded (called from its worker thread): draw again, once
        for a burst of tiles."""
        sig = getattr(self, "tileReady", None)
        if sig is not None:
            sig.emit()

    def _on_tile_ready(self) -> None:
        if getattr(self, "_tile_redraw_queued", False):
            return
        from PySide6.QtCore import QTimer

        self._tile_redraw_queued = True

        def go():
            self._tile_redraw_queued = False
            self._swap_resorted_rows()
            # new reads: what was worked out from the reads (introns, depth steps) is old
            self._reads_epoch = getattr(self, "_reads_epoch", 0) + 1
            self._tracks_changed_light()

        QTimer.singleShot(15, go)

    def _swap_resorted_rows(self) -> None:
        """The fixed rows of the sequence came in (``IndexedBamTrack.fixed_rows``):
        every read in view may have moved, once. Draw all the tiles in view with the
        new rows now, before the frame, so the picture changes at once. Drawn tile by
        tile, the old rows stayed beside the new ones for a few frames (a flash)."""
        try:
            cache = getattr(self, "_tile_cache", None)
            keys = getattr(self, "_col_keys", {})
            geom = getattr(self, "_swap_geom", {})
            m = self.model
            if cache is None or m is None:
                return
            tw = self.TILE_PX
            hval = self._hpx()                 # pixels (the scroll bar may count in units)
            k0 = max(0, int(hval // tw))
            k1 = int((hval + self._data_w()) // tw)
            swapped = False
            for t in list(self.tracks):
                if getattr(t, "fixed_rows", None) is None:
                    continue
                old, g = keys.get(id(t)), geom.get(id(t))
                if old is None or g is None:
                    continue
                top, tile_h, dpr, peak, font, bp0, bp1 = g
                ver = self._view_layout_version(t, bp0, bp1 + 1)
                if ver == old[8]:
                    continue
                new = (*old[:8], ver, *old[9:])
                for k in range(k0, k1 + 1):
                    key = (*new, k)
                    if key in cache:
                        continue
                    a = max(0, int(k * tw / self.ppb) - 1)
                    b = min(m.length, int((k + 1) * tw / self.ppb) + 2)
                    x = self.label_w + k * tw - hval
                    rows_ver = self._tile_rows_version(t, a, b)
                    pm = self._bake_tile_pixmap(t, a, b, x, top, tile_h, tw, dpr, peak,
                                                font, key)
                    self._keep_tile_version(key, rows_ver)
                    cache[key] = pm
                self._trim_tile_cache(cache)
                keys[id(t)] = new
                swapped = True
            if swapped:
                self.viewport().update()         # all of it: no shifted old pixels
        except Exception:  # noqa: BLE001, S110 - a Qt handler must never raise
            pass

    def _tracks_changed_light(self) -> None:
        """Rows may have grown with the new reads: lay out and draw again."""
        before = tuple(self._extra_spans) if hasattr(self, "_extra_spans") else None
        if hasattr(self, "_update_scrollbars"):
            self._update_scrollbars()
        vp = self.viewport()
        try:
            region = self._reads_came_region(before)
        except Exception:  # noqa: BLE001 - a Qt handler must never raise
            region = None
        if region is None:
            vp.update()
        elif not region.isEmpty():
            vp.update(region)

    def _reads_came_region(self, before):
        """Where new reads change the picture: the name column, the "more rows"
        marks and the tile columns still missing or out of date (drawing them asks a
        worker for the tile). None: everything (a track's height or rows changed, or
        a track drawn without tiles is in view). Reads come in all through a scroll,
        and a full redraw each time undid the sideways pixel shift."""
        from PySide6.QtCore import QRect
        from PySide6.QtGui import QRegion

        m = self.model
        cache = self.__dict__.get("_tile_cache")
        keys = self.__dict__.get("_col_keys")
        geom = self.__dict__.get("_swap_geom")
        if (m is None or not m.browser or cache is None or keys is None or geom is None
                or self.wrap_active() or self._zoom_live
                or self.verticalScrollBar().value() > 0):
            return None
        self._track_y()
        if before is None or tuple(self._extra_spans) != before:
            return None
        vp = self.viewport()
        w, vh = vp.width(), vp.height()
        tw = self.TILE_PX
        hval = self._hpx()
        k0, k1 = max(0, int(hval // tw)), int((hval + self._data_w()) // tw)
        region = QRegion(QRect(0, 0, self.label_w, vh))
        for t, (top, h) in zip(self.tracks, self._extra_spans):
            if h <= 0 or top > vh or top + h < 0:
                continue
            if t.kind == gt.KIND_ANNOTATION and not _is_gene_edit(t) and not _is_custom(t):
                continue                       # genes do not change with reads
            key, g = keys.get(id(t)), geom.get(id(t))
            if key is None or g is None or _is_custom(t) or _is_signal(t) \
                    or _is_variant(t) or _is_junction(t) or t.kind == gt.KIND_ANNOTATION:
                return None
            bp0, bp1 = g[5], g[6]
            if (key[2] != self.ppb or key[4] != self._shown_rows(t)
                    or key[8] != self._view_layout_version(t, bp0, bp1 + 1)):
                return None
            region += QRect(self.label_w, int(top + h - TRACK_GAP - self.MORE_H - 3),
                            w - self.label_w, self.MORE_H + 4)
            for k in range(k0, k1 + 1):
                tk = (*key, k)
                if tk in cache and self._tile_fresh(tk, t):
                    continue
                x = int(self.label_w + k * tw - hval)
                region += QRect(x, int(top), tw, int(h))
        return region

    def _paint_aln_track(self, p, t, top, h, bp0, bp1, w, mid) -> None:
        if getattr(self, "_gpu_prerender", False):
            return                # the GPU view keeps no read tiles to fill ahead
        elif getattr(self, "_gpu_frame", False):
            from editbrowser.widgets import gpu_reads

            if gpu_reads.active(self, p) and gpu_reads.paint_aln_track(
                    self, p, t, top, h, bp0, bp1, w, mid):
                return
        # Past BAM_READ_WINDOW the view must not touch BAM tiles at all: even a
        # 512 px picture tile is often < 100 kb, which made coverage()/layout_version
        # fetch reads for every track on every frame and kept the UI lagging.
        cov_band = self._aln_cov_band(t)
        if not self._aln_reads_here(t):
            note = self._zoom_note(t, "reads")
            if cov_band:
                self._paint_wide_mapping(p, t, top, bp0, bp1, w, mid, note)
            else:
                # Coverage is its own track: only the zoom note on the BAM row stack.
                # The rows still go (as _paint_wide_mapping does): kept, the loaders
                # went on reading tiles for a view that shows no reads.
                self._release_mapping_region(t)
                p.setPen(self._note_pen(note, mid))
                p.drawText(QRectF(self.label_w + 6, top + 2, w - self.label_w - 12, NOTE_H),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, note)
            return
        span = self._reads_span(t, bp0, bp1, w)
        body_h = h - TRACK_GAP
        if isinstance(span, tuple):
            # coverage and reads come from the tiles; scale to this window's peak
            # (held while panning) so the top tick matches what you can hover
            raw_peak, self._tile_peak = self._coverage_peaks(t, *span)
            self._cov_max = getattr(self, "_cov_max", {})
            self._cov_raw = getattr(self, "_cov_raw", {})
            # Restyle only when the place is loaded. Mid-load scale climbs were
            # redrawing every track and made the strip bounce.
            scale_changed = self._cov_max.get(id(t), self._tile_peak) != self._tile_peak
            complete = getattr(t, "tile_complete", None)
            ready = complete is None or complete(self.model.ref_id, *span)
            if scale_changed and ready and not self._view_busy():
                self.viewport().update()     # a new depth scale: shifted pixels are stale
            self._cov_max[id(t)] = self._tile_peak
            self._cov_raw[id(t)] = raw_peak
            if not t.grouped:
                # always pixel-shift on pan (do not wait for tile_complete — otherwise
                # every scroll is a full wipe + coverage LOD and the track goes white)
                cut = self._more_cut(t)
                self._blit_rects.append((top, body_h - cut))
            # the depth scale is only drawn in an embedded coverage strip: without one
            # it stays out of the tile key (a scroll changing the view's peak redrew
            # every read tile, and the stretched stand-in made the reads jump)
            self._paint_body(p, t, top, body_h, *span,
                             extra_key=(self._tile_peak,
                                        t.settings.get("coverage_scale",
                                                       DEFAULT_COVERAGE_SCALE),
                                        cov_band) if cov_band else None)
            self._paint_read_labels(p, t, top, body_h)
            if cov_band:
                self._paint_coverage_peak_label(p, t, top, raw_peak, cov_h=ALN_COV_H)
            if t.grouped:
                self._paint_group_heads(p, t, top + cov_band, h, w)
            return
        # Loading / too-many: keep the last-good reads stretched (zoom flash was
        # coverage + "Loading…" wiping the mapping strip until BAM caught up)
        if not t.grouped:
            cut = self._more_cut(t)
            self._blit_rects.append((top, body_h - cut))
        if self._keep_mapping_preview(p, t, top, body_h):
            if not self._view_busy() and cov_band:
                self._paint_alignment_head(p, t, top, bp0, bp1, w, mid, note=span)
            elif not self._view_busy() and isinstance(span, str):
                p.setPen(self._note_pen(span, mid))
                p.drawText(QRectF(self.label_w + 6, top + 2, w - self.label_w - 12, NOTE_H),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, span)
            return
        if cov_band:
            self._paint_alignment_head(p, t, top, bp0, bp1, w, mid, note=span)
        elif isinstance(span, str):
            p.setPen(self._note_pen(span, mid))
            p.drawText(QRectF(self.label_w + 6, top + 2, w - self.label_w - 12, NOTE_H),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, span)

    def _release_mapping_region(self, t) -> None:
        """Drop loaded BAM tiles when the view is past the read window so workers stop."""
        # Drop the "place in view" too. Leaving it set made the next zoom-in scan
        # the BAM on the UI thread just to decide whether reads should show.
        if hasattr(t, "_want"):
            t._want = None
        if getattr(t, "_region", None) is None and not getattr(t, "_pending", None):
            return
        cancel = getattr(t, "_cancel_far", None)
        if cancel is not None:
            try:
                cancel("", set())
            except Exception:  # noqa: BLE001, S110
                pass
        t._region = None

    def _paint_wide_mapping(self, p, t, top, bp0, bp1, w, mid, note: str) -> None:
        """>100 kb: coverage graph from .rvcov (if built) + zoom note. No BAM decode
        and no read rows — one cached strip per track so pan stays cheap."""
        from collections import OrderedDict

        from PySide6.QtGui import QPixmap

        self._release_mapping_region(t)
        m = self.model
        x0 = int(self.label_w)
        dw = max(1, int(w) - x0)
        body_h = WIDE_ALN_H
        dpr = self.viewport().devicePixelRatioF()
        a = max(0, self.bp_at(x0))
        b = max(a + 1, self.bp_at(w))
        # quantize so small pans reuse the strip
        tw = max(64, self.TILE_PX // 4)
        qa, qb = a - (a % tw), b + (tw - (b % tw)) % tw
        # Peak in the key: otherwise a first-paint "depth max 1" strip stayed cached
        # after the real .rvcov peak was known.
        raw_peak, scale_peak = self._coverage_peaks(t, a, b)
        cov_rev = id(getattr(t, "_cov_cache", None))
        key = (id(t), m.ref_id, qa, qb, dw, body_h, note, cov_rev, dpr,
               t.settings.get("coverage_scale", DEFAULT_COVERAGE_SCALE),
               int(scale_peak), int(raw_peak))
        cache = getattr(self, "_wide_map_cache", None)
        if cache is None:
            cache = self._wide_map_cache = OrderedDict()
        pm = cache.get(key)
        if pm is None:
            pm = QPixmap(int(dw * dpr), int(body_h * dpr))
            pm.setDevicePixelRatio(dpr)
            pm.fill(Qt.GlobalColor.transparent)
            tp = QPainter(pm)
            tp.setFont(p.font())
            tp.translate(-x0, -top)
            self._paint_alignment_head(tp, t, top, bp0, bp1, w, mid, note=note)
            tp.end()
            cache[key] = pm
            while len(cache) > 64:
                cache.popitem(last=False)
        else:
            cache.move_to_end(key)
            # Cache hit skips _paint_alignment_head — still publish the peak for the
            # name-column "depth max" label.
            self._cov_max = getattr(self, "_cov_max", {})
            self._cov_raw = getattr(self, "_cov_raw", {})
            self._cov_max[id(t)] = scale_peak
            self._cov_raw[id(t)] = raw_peak if raw_peak > 0 else scale_peak
        p.drawPixmap(QPointF(x0, top), pm)
        self._blit_rects.append((top, body_h))

    # Drawn rows are kept as pixmap tiles (TILE_PX wide, per zoom level): panning only
    # draws the tiles that come into view and copies the others. Missing tiles are
    # built under a per-frame budget on the UI thread, and also queued to a background
    # worker (QImage → swap into the cache) so mapping can appear mid-scroll without
    # hitching the gesture. Idle prerender fills neighbouring tiles ahead of the pan.
    TILE_PX = 512
    TILE_CACHE_BYTES = 512_000_000   # drawn tiles kept for pan/revisit + nearby zooms
    PREFETCH_TILES = 3               # idle / mid-pan: bake this many tiles past each edge
    TILES_PER_FRAME = 4              # full-quality tiles rasterized per paint (UI thread)
    MAX_BAKE_INFLIGHT = 16           # background QImage bakes in flight
    INLINE_TILE_READS = 2000         # a read tile with more is drawn by a worker
    INTERACT_SETTLE_MS = 90          # pan/scroll quiet this long → full-quality refine
    NEARBY_ZOOM_LOG = float(np.log(2.5))  # keep tiles within ~2.5× of current zoom longer

    def _read_span_kb(self, t) -> str:
        """'1,000 kb', or less where there are many reads (see reads_visible)."""
        span = self.visible_span()
        fn = getattr(t, "read_span_here", None)
        bp = fn(*span) if fn is not None and span is not None else gt.BAM_READ_WINDOW
        return f"{bp // 1000:,} kb" if bp >= 2000 else f"{bp:,} bp"

    def _zoom_note(self, t, what: str) -> str:
        """Why ``what`` (reads / junctions) are not shown: too many reads here, or a
        view wider than any read could be seen in. A file with no sequence by this
        name says so at every zoom: zooming in would not help."""
        missing = self._missing_sequence_note(t)
        if missing:
            return missing
        span = self.visible_span()
        fn = getattr(t, "reads_limited_by_depth", None)
        many = bool(fn(*span)) if fn is not None and span is not None else False
        if many:
            return (f"Too many reads at this width: zoom in below "
                    f"{self._read_span_kb(t)} to see the {what}")
        return f"Zoom in below {self._read_span_kb(t)} to see the {what}"

    def _note_pen(self, note: str, mid):
        """Grey for the usual notes; the text colour (black) for a file that cannot
        show anything here, which needs the user's attention."""
        if note.startswith(MISSING_SEQ_NOTE):
            return self.palette().color(self.palette().ColorRole.Text)
        return mid

    def _missing_sequence_note(self, t) -> str:
        """The note for a BAM with no sequence by the name of the one in view (aligned
        to another genome, or other sequence names); "" when it has it."""
        m = self.model
        names_fn = getattr(t, "chrom_names", None)
        if m is None or names_fn is None or not hasattr(t, "resolve"):
            return ""
        try:
            names = list(names_fn())
        except Exception:  # noqa: BLE001 - a file still opening: no verdict yet
            return ""
        if not names or t.resolve(m.ref_id) is not None:
            return ""
        shown = ", ".join(names[:3]) + (f" … ({len(names):,} in all)" if len(names) > 3
                                         else "")
        return (f"{MISSING_SEQ_NOTE} this file has no sequence named {m.ref_id} "
                f"(it has {shown}). Was it aligned to another genome?")

    def _reads_span(self, t, bp0: int, bp1: int, w: int):
        """(a, b) to draw reads for, or the reason (text) they are not drawn.

        Inside the read window the rows on screen are always drawn. A place with
        tens of thousands of alignments used to show only "zoom in to see them"
        even at ~50 kb — the track already hides overflow with "⋯ N more rows".
        """
        m = self.model
        missing = self._missing_sequence_note(t)
        if missing:
            return missing          # never "Loading reads…" for a sequence it lacks
        a = max(0, self.bp_at(max(self.label_w, self.x_of(bp0))))
        b = max(a + 1, self.bp_at(min(w, self.x_of(bp1))))
        if not t.reads_visible(a, b):
            return self._zoom_note(t, "reads")
        # Ask whether tiles are ready before count_in (that starts a fetch). A jump
        # from a coverage-only place used to block on the first decode per track.
        loaded = getattr(t, "loaded_near", None)
        req = getattr(t, "request_reads", None)
        # an online track whose server is not connected says so, and asks for
        # nothing until it is (qian 2026-12-20)
        off = getattr(t, "offline_note", None)
        offline = off() if off is not None else ""
        if offline:
            req = None
        if loaded is not None and not loaded(m.ref_id, a, b + 1):
            if req is not None:
                req(m.ref_id, a, b + 1)
            return offline or "Loading reads…"
        # While tiles are still arriving, do not grow the region just to decide.
        complete = getattr(t, "tile_complete", None)
        if complete is not None and not complete(m.ref_id, a, b + 1):
            if req is not None:
                req(m.ref_id, a, b + 1)
            count_fn = getattr(t, "count_loaded", None)
            if count_fn is not None and count_fn(m.ref_id, a, b + 1) <= 0:
                return offline or "Loading reads…"
        return a, b

    def _kick_bam_reads(self) -> None:
        """Start decoding BAM tiles for the place in view (no wait). Call after a
        jump into the read window so the first paint already has workers busy."""
        m = self.model
        span = self.visible_span() if m is not None else None
        if m is None or span is None:
            return
        a, b = int(span[0]), int(span[1])
        # The read queue serves the newest request first: tracks out of sight are
        # asked first, then the ones on screen from the bottom up, so the top track
        # on screen gets its reads first.
        spans = getattr(self, "_extra_spans", ())
        vtop = self.verticalScrollBar().value()
        vh = self.viewport().height()

        def on_screen(i: int) -> bool:
            return i >= len(spans) or (spans[i][0] - vtop < vh
                                       and spans[i][0] + spans[i][1] - vtop > 0)

        order = sorted(range(len(self.tracks)), key=lambda i: (on_screen(i), -i))
        for i in order:
            t = self.tracks[i]
            if getattr(t, "kind", None) != gt.KIND_ALIGNMENT:
                continue
            self._note_view_chrom(t)
            if not t.reads_visible(a, b):
                # Zooming in towards the read window: decode the middle of the view
                # already (behind every read in view), so crossing into reads finds
                # them mostly ready instead of starting then.
                warm = getattr(t, "prewarm_reads", None)
                span_fn = getattr(t, "read_span_here", None)
                win = (span_fn(a, b) if span_fn is not None
                       else getattr(t, "read_window", None))
                if warm is not None and win and b - a <= 2.5 * win:
                    mid = (a + b) // 2
                    warm(m.ref_id, mid - int(win * 0.4), mid + int(win * 0.4))
                continue
            req = getattr(t, "request_reads", None)
            if req is not None:
                req(m.ref_id, a, b)

    def _round_coverage_peak(self, raw: float) -> float:
        """Nice scale step above ``raw`` so one spike does not restyle every pan."""
        if raw <= 0:
            return 1.0
        mag = 10 ** np.floor(np.log10(raw))
        # fine steps: the top line sits close above the peak (qian 2026-12-16)
        for f in (1, 1.1, 1.2, 1.4, 1.6, 1.8, 2, 2.2, 2.5, 2.8, 3, 3.5, 4, 4.5, 5, 5.5,
                  6, 7, 8, 9, 10):
            if raw <= f * mag:
                return float(f * mag)
        return float(raw)

    def _coverage_peaks(self, t, a: int, b: int) -> tuple[float, float]:
        """(real maximum depth, rounded scale) for the visible window [a, b).

        Peak used to be taken from ± one screen of padding, so the top tick could
        show a depth that was only off-screen — linear bars never reached it, and
        hovering the visible hills found nothing near that max. Scale is still
        rounded and held while panning so the strip does not shake.
        """
        raw = float(t.coverage_peak(self.model.ref_id, a, b) or 0)
        rounded = self._round_coverage_peak(raw)
        ref = self.model.ref_id
        complete = getattr(t, "tile_complete", None)
        ready = complete is None or complete(ref, a, b)
        held = getattr(self, "_cov_scale_hold", None)
        if held is None:
            held = self._cov_scale_hold = {}
        prev = held.get(id(t))
        # Same place: ≥50% overlap, and not a big zoom jump. Zooming a locus out to
        # the whole scaffold used to keep the locus peak (wrong "depth max") while
        # first-open whole-scaffold views with no tiles stayed at peak 1 (solid grey).
        same = False
        if prev is not None and prev[0] == ref:
            _ref, pa, pb, _pr, _ps = prev
            old_span = max(1, pb - pa)
            new_span = max(1, b - a)
            overlap = max(0, min(b, pb) - max(a, pa))
            same = (overlap >= 0.5 * max(1, min(new_span, old_span))
                    and max(old_span, new_span) <= 2.5 * min(old_span, new_span))
        if not ready and same:
            # Only climb while loading — never shrink (that was the shake).
            raw_h = max(raw, prev[3])
            rounded_h = max(rounded, prev[4])
            held[id(t)] = (ref, a, b, raw_h, rounded_h)
            return raw_h, rounded_h
        if ready or prev is None or not same:
            held[id(t)] = (ref, a, b, raw if raw > 0 else (prev[3] if same else 0.0),
                           rounded if raw > 0 else (prev[4] if same else 1.0))
        got = held[id(t)]
        return got[3] if got[3] > 0 else raw, got[4]

    def _coverage_peak(self, t, a: int, b: int) -> float:
        """Rounded depth scale for the coverage bars."""
        return self._coverage_peaks(t, a, b)[1]

    def _view_busy(self) -> bool:
        """Camera moving: prefer last-good tiles (stretch) over a full bake.

        A track-height drag is not camera motion. That track is drawn again at the
        real row size (new rows appear as they fit); the others keep their tiles.
        """
        return bool(getattr(self, "_zoom_live", False)
                    or getattr(self, "_view_live", False))

    def _content_tile_h(self, t, height: int) -> int:
        """Pixel height of a track tile: whole rows, not the slack under the last row.

        Dragging the bottom edge changes the track every couple of pixels. The
        picture only changes when another row fits, so tiles stay valid in between
        (copied, like a sideways scroll) and are rebuilt when the content changes.
        """
        rh = max(1, self._row_h(t))
        height = max(1, int(height))
        if t.kind == gt.KIND_ANNOTATION or _is_custom(t):
            return max(rh, (height // rh) * rh)
        chrome = self._aln_cov_band(t)
        rows_px = max(0, height - chrome)
        rows = max(1, rows_px // rh)
        return min(height, chrome + rows * rh)

    def _tile_budget(self) -> int:
        """How many full-quality tiles this paint may rasterize (shared across tracks)."""
        if getattr(self, "_exporting", False) or getattr(self, "_extra_tiles", 0):
            return 10_000                    # export / idle prerender: finish the job
        if getattr(self, "_track_resize", None) is not None:
            return 48                        # the one track being resized, this frame
        if self._view_busy():
            return 1                         # keep the frame light while moving
        return self.TILES_PER_FRAME

    def _paint_body(self, p: QPainter, t, top: int, height: int, bp0: int, bp1: int,
                    extra_key=None) -> None:
        m = self.model
        w = self.viewport().width()
        if self._wrap_origin is not None or height <= 0 or getattr(self, "_exporting", False):
            # wrapped, or saved as an image: drawn directly (an SVG stays vector)
            self._cx0, self._cx1 = float(self.label_w), float(w)
            self._draw_body(p, t, top, bp0, bp1)
            return
        from collections import OrderedDict

        from PySide6.QtGui import QPixmap

        cache = getattr(self, "_tile_cache", None)
        if cache is None:
            cache = self._tile_cache = OrderedDict()
        tw = self.TILE_PX
        hval = self._hpx()
        dpr = self.viewport().devicePixelRatioF()
        extra = getattr(self, "_extra_tiles", 0)   # idle: the tiles beside the view too
        # Prefetch neighbours while panning (not during live zoom — that stretch path
        # must not bake a new ppb into the cache mid-gesture).
        pan_live = bool(getattr(self, "_view_live", False)) \
            and not bool(getattr(self, "_zoom_live", False))
        prefetch = extra or (self.PREFETCH_TILES if pan_live else 0)
        behind = ahead = prefetch
        lead = getattr(self, "_pan_dir", 0) if pan_live and not extra else 0
        if lead:
            # scrolling: the tiles coming into view first, twice as far; one behind
            ahead, behind = 2 * prefetch, 1
        k0 = max(0, int(hval // tw) - (behind if lead > 0 else ahead))
        k1 = int((hval + self._data_w()) // tw) + (ahead if lead >= 0 else behind)
        vis_k0 = max(0, int(hval // tw) - extra)
        vis_k1 = int((hval + self._data_w()) // tw) + extra
        if not extra:
            self._queue_prerender()
        colors = getattr(self, "type_colors", {}) or {}
        # wide BAM views skip group layout (no rows drawn) — keep the tile key cheap
        layout_key = None
        if t.kind != gt.KIND_ANNOTATION and self._aln_reads_here(t):
            layout_key = repr(self._layout(t)[0])
        # editing track: splice ticks live in tiles. RNA intron colour waits until
        # BAM tiles for the view are loaded — otherwise every arriving BAM tile
        # bumped reads_epoch and rebuilt the whole editing track (felt "stuck").
        edit_key = None
        if t.kind == gt.KIND_ANNOTATION and _is_gene_edit(t):
            cached = self._cached_junction_tracks()
            if cached:
                # whole-genome junction files: the colour does not change as reads
                # arrive, so arriving BAM tiles do not rebuild the editing track
                edit_key = (getattr(t, "revision", 0), "cache",
                            tuple(id(x) for x in cached))
            else:
                rna = self._rna_support_ready()
                edit_key = (getattr(t, "revision", 0),
                            getattr(self, "_reads_epoch", 0) if rna else "loading")
        live_names = self._names_live(t, bp0, bp1)
        if live_names and not _is_gene_edit(t):
            edit_key = _NAMES_LIVE          # tiles without names; names drawn on top
        tile_h = self._content_tile_h(t, height)
        epoch = getattr(self, "_tiles_epoch", 0)
        peak = getattr(self, "_tile_peak", 1.0)
        base_key = (id(t), m.ref_id, self.ppb, self._mode(t), self._shown_rows(t), tile_h,
                    repr(sorted(self.ann_style().items())),
                    layout_key,
                    self._view_layout_version(t, bp0, bp1 + 1), dpr,
                    hash(tuple(sorted(colors.items()))), epoch,
                    extra_key, edit_key)
        if t.kind != gt.KIND_ANNOTATION:
            # the tile keys of this read track (a sideways scroll waits for them)
            self._col_keys = getattr(self, "_col_keys", {})
            self._col_keys[id(t)] = base_key
            # what a re-sort needs to draw the whole view anew at once
            self._swap_geom = getattr(self, "_swap_geom", {})
            self._swap_geom[id(t)] = (top, tile_h, dpr, peak, p.font(), bp0, bp1)
        self._blit_geom = getattr(self, "_blit_geom", {})
        self._blit_geom[id(t)] = (m.ref_id, self.ppb, tile_h, dpr)
        clip = p.clipBoundingRect() if p.hasClipping() else None
        missing = any((*base_key, k) not in cache for k in range(vis_k0, vis_k1 + 1))
        mapping = t.kind != gt.KIND_ANNOTATION
        stretched = False
        # camera moving, or mapping tiles not ready yet: stretch the last good picture
        # so the reads never blank to coverage-only (that was the zoom flash).
        # The track whose height is being dragged is not stretched: its rows are
        # drawn at real size, and a new row is calculated when it fits.
        resizing_this = False
        rz = getattr(self, "_track_resize", None)
        if rz is not None and 0 <= rz[0] < len(self.tracks) and self.tracks[rz[0]] is t:
            resizing_this = True
        if missing and not extra and not resizing_this and (self._view_busy() or mapping):
            # Annotations: redraw cheap shapes at the *current* scale while zooming.
            # Stretching old tiles + new labels left a second scale ghosted on screen.
            if not mapping and self._view_busy():
                self._tiles_deferred = True
                # the tiles' span in one pass (per tile, a gene crossing a tile edge was
                # drawn twice and every tile queried the genes again)
                ks = [k for k in range(vis_k0, vis_k1 + 1)
                      if clip is None or clip.intersects(
                          QRectF(self.label_w + k * tw - hval, top, tw, height))]
                if ks:
                    a = max(0, int(ks[0] * tw / self.ppb) - 1)
                    b = min(m.length, int((ks[-1] + 1) * tw / self.ppb) + 2)
                    self._cx0 = float(self.label_w + ks[0] * tw - hval)
                    self._cx1 = float(self.label_w + (ks[-1] + 1) * tw - hval)
                    self._paint_tile_lod(p, t, top, a, b)
                self._cx0, self._cx1 = float(self.label_w), float(w)
                if live_names:
                    pal = self.palette()
                    self._paint_annotation_track(
                        p, t, top, bp0, bp1, pal.color(pal.ColorRole.Text), shapes=False)
                if pan_live:
                    self._enqueue_tile_range(
                        t, base_key, top, tile_h, tw, dpr, hval, vis_k0, vis_k1, peak,
                        epoch, p.font())
                return
            stretched = self._paint_zoom_preview(
                p, cache, base_key, top, height, hval, vis_k0, vis_k1) \
                or self._paint_zoom_snapshot(p, t, top, height, hval)
            if mapping:
                stretched = self._paint_loose_ppb_tiles(
                    p, cache, base_key, top, height, hval, vis_k0, vis_k1) or stretched
            if self._view_busy():
                # mid-pan: blit what we have; background workers bake real mapping tiles
                # so reads appear while the camera is still moving. Live zoom stays
                # stretch-only (no bake) so the gesture does not hitch.
                self._tiles_deferred = True
                if pan_live:
                    self._enqueue_tile_range(
                        t, base_key, top, tile_h, tw, dpr, hval, k0, k1, peak, epoch,
                        p.font())
                elif mapping and getattr(self, "_zoom_live", False):
                    self._zoom_bake(t, cache, base_key, top, tile_h, tw, dpr, hval,
                                    vis_k0, vis_k1, peak, epoch, p.font())
                self._cx0, self._cx1 = float(self.label_w), float(w)
                if stretched:
                    for k in range(vis_k0, vis_k1 + 1):
                        pm = cache.get((*base_key, k))
                        if pm is None:
                            continue
                        x = self.label_w + k * tw - hval
                        _blit(p, x, top, pm)
                    return
            # settled with a stretch: workers draw the new tiles and each one that
            # arrives repaints (no refine loop redrawing the page meanwhile)
        budget = self._tile_budget()
        builds = getattr(self, "_tile_builds", 0)
        # Each mapping track gets at least one full bake per frame so later BAMs
        # are not stuck on coverage-only while the first track spends the budget.
        track_builds = 0
        drew_tiles = False
        on0, on1 = int(hval // tw), int((hval + self._data_w()) // tw)   # really in view
        for k in range(vis_k0, vis_k1 + 1):
            x = self.label_w + k * tw - hval
            if (clip is not None and not extra
                    and not clip.intersects(QRectF(x, top, tw, height))):
                continue                     # shifted on screen, not drawn again
            key = (*base_key, k)
            pm = cache.get(key)
            if pm is not None and mapping and not self._tile_fresh(key, t):
                # reads came in over this tile (a scroll reached new tiles): keep its
                # picture, the rows of the reads in it did not move; a worker adds them
                a = max(0, int(k * tw / self.ppb) - 1)
                b = min(m.length, int((k + 1) * tw / self.ppb) + 2)
                self._enqueue_tile_bake(
                    key, t, a, b, x, top, tile_h, tw, dpr, peak, epoch, p.font())
            if pm is None:
                a = max(0, int(k * tw / self.ppb) - 1)
                b = min(m.length, int((k + 1) * tw / self.ppb) + 2)
                over = builds >= budget and (not mapping or track_builds >= 1)
                if pan_live or over:
                    self._enqueue_tile_bake(
                        key, t, a, b, x, top, tile_h, tw, dpr, peak, epoch, p.font())
                if self._view_busy() and mapping:
                    # mid-move UI thread: only blit cache hits (worker fills the rest)
                    self._tiles_deferred = True
                    if not self._blit_last_column(p, cache, t, k, x, top):
                        self._cx0, self._cx1 = float(x), float(x + tw)
                        self._paint_tile_lod(p, t, top, a, b)
                    continue
                complete = not mapping or t.tile_complete(m.ref_id, a, b)
                if not complete and on0 <= k <= on1:
                    # a tile reaching past the view's edge: ask for its reads too (the
                    # rows grow to it), or it stayed empty and the view redrew forever
                    t.count_in(m.ref_id, a, b)
                if (extra and not on0 <= k <= on1) or (mapping and (
                        stretched or not t.tile_complete(m.ref_id, a, b)
                        or t.count_in(m.ref_id, a, b) > self.INLINE_TILE_READS)):
                    # Never make the window wait for a tile it can do without: tiles
                    # beside the view, and many reads (a dense tile takes 100+ ms, and
                    # longer while the other tracks load), are drawn by a worker; its
                    # arrival repaints the view. Meanwhile the last picture stays
                    # stretched, or the track's coverage is drawn in the tile's place.
                    self._enqueue_tile_bake(
                        key, t, a, b, x, top, tile_h, tw, dpr, peak, epoch, p.font())
                    if mapping and not stretched and on0 <= k <= on1:
                        self._tiles_deferred = True
                    # reads loaded: their coverage meanwhile (still loading, it would
                    # wait for the reads, so the place stays empty as before)
                    if mapping and not stretched and on0 <= k <= on1 \
                            and not self._blit_last_column(p, cache, t, k, x, top) \
                            and t.tile_complete(m.ref_id, a, b):
                        self._cx0, self._cx1 = float(x), float(x + tw)
                        self._paint_tile_lod(p, t, top, a, b)
                    continue
                if over:
                    # over budget: keep the last picture; else cheap LOD (+ reads)
                    self._tiles_deferred = True
                    if not (mapping and (stretched or self._blit_last_column(
                            p, cache, t, k, x, top))):
                        self._cx0, self._cx1 = float(x), float(x + tw)
                        self._paint_tile_lod(p, t, top, a, b)
                    continue
                # BAM still filling: keep the last picture — never a white hole.
                # Three BAMs share one tile budget, so a later track often has no
                # cached column yet; LOD (+ reads when loaded) fills that gap.
                if mapping and not t.tile_complete(m.ref_id, a, b):
                    self._tiles_deferred = True
                    near = getattr(t, "loaded_near", None)
                    if near is not None and near(m.ref_id, a, b) and track_builds < 1:
                        ver = self._tile_rows_version(t, a, b)
                        pm = self._bake_tile_pixmap(
                            t, a, b, x, top, tile_h, tw, dpr, peak, p.font(), key)
                        self._keep_tile_version(key, ver)
                        builds += 1
                        track_builds += 1
                        self._tile_builds = builds
                        cache[key] = pm
                        self._trim_tile_cache(cache)
                    elif not self._blit_last_column(p, cache, t, k, x, top):
                        self._cx0, self._cx1 = float(x), float(x + tw)
                        self._paint_tile_lod(p, t, top, a, b)
                        continue
                    else:
                        continue
                else:
                    ver = self._tile_rows_version(t, a, b)
                    pm = self._bake_tile_pixmap(
                        t, a, b, x, top, tile_h, tw, dpr, peak, p.font(), key)
                    self._keep_tile_version(key, ver)
                    builds += 1
                    track_builds += 1
                    self._tile_builds = builds
                    cache[key] = pm
                    self._trim_tile_cache(cache)
            else:
                cache.move_to_end(key)
            _blit(p, x, top, pm)
            drew_tiles = True
        # neighbours beyond the visible strip: worker-only (do not block this paint)
        if pan_live and prefetch > extra:
            self._enqueue_tile_range(
                t, base_key, top, tile_h, tw, dpr, hval, k0, k1, peak, epoch, p.font())
        self._cx0, self._cx1 = float(self.label_w), float(w)
        # Editing: names / flags change live, so they are drawn over the tiles.
        # Plain GFF: names are drawn over the tiles too, centred on the part of the
        # gene in view, while the view holds few enough genes (_names_live); a
        # dense view keeps them baked into the tiles (the per-frame walk over
        # thousands of genes made a dense GFF hitch on every pan).
        if live_names:
            pal = self.palette()
            self._paint_annotation_track(p, t, top, bp0, bp1, pal.color(pal.ColorRole.Text),
                                         shapes=False)
        elif (t.kind == gt.KIND_ANNOTATION and getattr(self, "_gpu_frame", False)
                and drew_tiles and os.environ.get("EDITBROWSER_GPU_SHIFT_GFF") != "0"):
            # names baked into the tiles: everything here moves with the genome, so a
            # sideways scroll shifts it on the GPU and draws only the new strip
            self._blit_rects.append((top, tile_h - self._more_cut(t)))
        if not (t.kind == gt.KIND_ANNOTATION and _is_gene_edit(t)) and drew_tiles and not self._view_busy() and not extra \
                and not any((*base_key, k) not in cache for k in range(vis_k0, vis_k1 + 1)):
            self._store_zoom_snapshot(t, cache, base_key, top, height, hval, vis_k0, vis_k1)

    def _drawn_frontier(self, t, hval: float, dx: int) -> float | None:
        """Scroll position (px) up to which this read track has tiles for the
        *current* column key (``_col_keys``), going right (dx > 0: the right edge)
        or left (dx < 0: the left edge) from the view at ``hval``.

        Only exact current-key tiles count. Matching only scale/height (``_blit_geom``)
        treated leftover pictures as drawn, so Display > Scroll wait looked like a
        no-op while panning into columns that still needed a bake."""
        cache = getattr(self, "_tile_cache", None)
        bk = getattr(self, "_col_keys", {}).get(id(t))
        if cache is None or bk is None or bk[2] != self.ppb:
            return None
        n = len(bk)
        have = {key[-1] for key in cache if len(key) == n + 1 and key[:n] == bk}
        tw = self.TILE_PX
        if dx > 0:
            k = int((hval + self._data_w()) // tw)
            while k in have:
                k += 1
            return float(k * tw)
        k = int(hval // tw)
        while k >= 0 and k in have:
            k -= 1
        return float((k + 1) * tw)

    def _blit_last_column(self, p, cache, t, k: int, x: float, top: float) -> bool:
        """Draw the previous pixmap for this tile column so a rebuild does not flash white."""
        # Only a picture of the same place at the same scale and size: column k at
        # another zoom is another stretch of the sequence (that flashed wrong reads
        # in for a frame). Rows, version or depth scale may differ.
        tid = id(t)
        want = getattr(self, "_blit_geom", {}).get(tid)
        if want is None:
            return False
        for key in reversed(cache):
            if (len(key) > 9 and key[0] == tid and key[-1] == k and key[1] == want[0]
                    and key[2] == want[1] and key[5] == want[2] and key[9] == want[3]):
                _blit(p, x, top, cache[key])
                return True
        return False

    # a plain GFF draws its names over the tiles (each one centred on the part of
    # its gene in view, as on the editing track) while the view holds at most this
    # many features; more, and the names stay baked into the tiles
    LIVE_NAMES_MAX = 300

    def _names_live(self, t, bp0: int, bp1: int) -> bool:
        """Whether this annotation track's names are drawn over its tiles. The
        choice is made once per track, sequence, scale and look, so scrolling at
        one zoom never switches it (that would bake every tile again)."""
        if t.kind != gt.KIND_ANNOTATION:
            return False
        if _is_gene_edit(t):
            return True
        if self.model is None or self.ann_style().get("label") == "off":
            return False
        memo = self.__dict__.setdefault("_names_live_memo", {})
        key = (id(t), self.model.ref_id, self.ppb, self._mode(t),
               getattr(t, "revision", 0))
        got = memo.get(key)
        if got is None:
            span = max(1, bp1 - bp0)
            try:
                # the view and half a view either side: what a scroll brings in
                n = t.count_in(self.model.ref_id, max(0, bp0 - span // 2),
                               bp1 + span // 2 + 1)
            except Exception:  # noqa: BLE001 - names stay in the tiles
                n = self.LIVE_NAMES_MAX + 1
            got = n // 2 <= self.LIVE_NAMES_MAX       # about one view's worth
            if len(memo) > 256:
                memo.clear()
            memo[key] = got
        return got

    def _paint_tile_lod(self, p, t, top: int, a: int, b: int) -> None:
        """Motion / over-budget fallback while full tiles catch up: coverage (or
        annotation shapes) without the read rows. Drawing the rows here took 100+ ms
        a column; a sideways scroll now waits for the drawn tiles instead."""
        if t.kind == gt.KIND_ANNOTATION:
            pal = self.palette()
            fg = pal.color(pal.ColorRole.Text)
            # Editing stays on exons here too (few genes in a close view). A plain
            # GFF at chromosome scale uses IGV bars until the exon tiles arrive.
            if (not _is_gene_edit(t)
                    and ANN_BAR_GENE_BP * float(self.ppb) < ANN_DETAIL_PX
                    and self.model is not None
                    and t.count_in(self.model.ref_id, a, b + 1) >= ANN_BATCH_FEATURES
                    and self._paint_annotation_igv(p, t, top, a, b, fg, labels=False)):
                return
            self._paint_annotation_track(p, t, top, a, b, fg, labels=False)
            return
        band = self._aln_cov_band(t)
        if band:
            self._paint_coverage_bars(p, t, top, a, b, getattr(self, "_tile_peak", 1.0),
                                      cov_h=ALN_COV_H)

    # ---------------------------------------------------------------- tile bake / cache

    def _ensure_tile_bake(self) -> None:
        """Background pool + GUI-thread bridge for QImage tile bakes."""
        if getattr(self, "_bake_bridge", None) is not None:
            return
        from concurrent.futures import ThreadPoolExecutor

        from PySide6.QtCore import QObject, Signal

        class _BakeBridge(QObject):
            # key, QImage, epoch, labels, rows version
            ready = Signal(object, object, int, object, object)

        bridge = _BakeBridge(self)
        bridge.ready.connect(self._on_tile_baked)
        self._bake_bridge = bridge
        self._tile_bake_pool = ThreadPoolExecutor(
            max_workers=2, thread_name_prefix="tile-bake")
        self._tile_bake_pending: set = set()

    def _shutdown_tile_bake(self) -> None:
        pool = getattr(self, "_tile_bake_pool", None)
        if pool is None:
            return
        self._tile_bake_pool = None
        pending = getattr(self, "_tile_bake_pending", None)
        if pending is not None:
            pending.clear()
        try:
            pool.shutdown(wait=False, cancel_futures=True)
        except TypeError:
            pool.shutdown(wait=False)
        except Exception:
            pass

    def _trim_tile_cache(self, cache) -> None:
        """Drop oldest tiles first; prefer evicting zooms far from the camera."""
        used = sum(v.width() * v.height() * 4 for v in cache.values())
        cur = max(float(getattr(self, "ppb", 1.0) or 1.0), 1e-12)
        lim = self.NEARBY_ZOOM_LOG
        while len(cache) > 8 and used > self.TILE_CACHE_BYTES:
            victim = None
            for key in cache:
                ppb = max(float(key[2] or 0.0), 1e-12)
                if abs(np.log(ppb / cur)) > lim:
                    victim = key
                    break
            if victim is None:
                victim, old = cache.popitem(last=False)
            else:
                old = cache.pop(victim)
            used -= old.width() * old.height() * 4
            labels = getattr(self, "_tile_labels", None)
            if labels:
                labels.pop(victim, None)
            getattr(self, "_tile_vers", {}).pop(victim, None)

    def _preserve_nearby_zoom_tiles(self) -> None:
        """Keep tiles within ~2.5× of the current zoom hotter in the LRU."""
        cache = getattr(self, "_tile_cache", None)
        if not cache:
            return
        cur = max(float(self.ppb or 1.0), 1e-12)
        lim = self.NEARBY_ZOOM_LOG
        for key in list(cache.keys()):
            ppb = max(float(key[2] or 0.0), 1e-12)
            if abs(np.log(ppb / cur)) <= lim:
                cache.move_to_end(key)

    def _bake_tile_pixmap(self, t, a, b, x, top, tile_h, tw, dpr, peak, font, key=None):
        """UI-thread bake into a QPixmap (settled / idle prerender path); ``key``: keep
        the tile's read labels under it."""
        from PySide6.QtGui import QPixmap

        self._ensure_tile_bake()
        pm = QPixmap(int(tw * dpr), int(tile_h * dpr))
        pm.setDevicePixelRatio(dpr)
        pm.fill(Qt.GlobalColor.transparent)
        old_peak = getattr(self, "_tile_peak", 1.0)
        old_cx = (getattr(self, "_cx0", 0.0), getattr(self, "_cx1", 0.0))
        self._tile_peak = peak
        tp = QPainter(pm)
        tp.setFont(font)
        tp.translate(-x, -top)
        self._cx0, self._cx1 = float(x), float(x + tw)
        sink = self._label_sink = _new_label_sink(top)
        # Plain GFF: bake names into the tile (pan only blits) unless they are drawn
        # live over it (editing, or a view with few genes: see _names_live).
        ann_labels = _names_in_tile(t, key)
        try:
            self._draw_body(tp, t, top, a, b, labels=ann_labels)
        finally:
            tp.end()
            self._tile_peak = old_peak
            self._cx0, self._cx1 = old_cx
            self._label_sink = None
        if key is not None:
            self._keep_tile_labels(key, _pack_label_sink(sink))
        return pm

    def _enqueue_tile_range(self, t, base_key, top, tile_h, tw, dpr, hval,
                            k0, k1, peak, epoch, font) -> None:
        cache = getattr(self, "_tile_cache", None) or {}
        m = self.model
        if m is None:
            return
        for k in range(k0, k1 + 1):
            key = (*base_key, k)
            if key in cache and self._tile_fresh(key, t):
                continue
            x = self.label_w + k * tw - hval
            a = max(0, int(k * tw / self.ppb) - 1)
            b = min(m.length, int((k + 1) * tw / self.ppb) + 2)
            self._enqueue_tile_bake(
                key, t, a, b, x, top, tile_h, tw, dpr, peak, epoch, font)

    def _enqueue_tile_bake(self, key, t, a, b, x, top, tile_h, tw, dpr,
                           peak, epoch, font) -> None:
        """Queue a background QImage bake; main thread swaps it into the cache."""
        if getattr(self, "_exporting", False):
            return
        self._ensure_tile_bake()
        pending = self._tile_bake_pending
        if key in pending or len(pending) >= self.MAX_BAKE_INFLIGHT:
            return
        cache = getattr(self, "_tile_cache", None)
        if cache is not None and key in cache and self._tile_fresh(key, t):
            return
        mapping = t.kind != gt.KIND_ANNOTATION
        if mapping and self.model is not None \
                and not t.tile_complete(self.model.ref_id, a, b):
            return
        pending.add(key)
        tid = id(t)
        font = QFont(font)
        self._tile_bake_pool.submit(
            self._tile_bake_job, key, tid, a, b, float(x), int(top), int(tile_h),
            int(tw), float(dpr), float(peak), int(epoch), font)

    def _tile_bake_job(self, key, tid, a, b, x, top, tile_h, tw, dpr,
                       peak, epoch, font) -> None:
        """Worker: paint one tile into a QImage (CPU path; no QRhi)."""
        bridge = getattr(self, "_bake_bridge", None)
        delivered = False
        try:
            if epoch != getattr(self, "_tiles_epoch", 0):
                return
            t = next((tr for tr in getattr(self, "tracks", ()) if id(tr) == tid), None)
            if t is None or self.model is None:
                return
            if t.kind != gt.KIND_ANNOTATION \
                    and not t.tile_complete(self.model.ref_id, a, b):
                return
            img = QImage(int(tw * dpr), int(tile_h * dpr),
                         QImage.Format.Format_ARGB32_Premultiplied)
            if img.isNull():
                return
            img.setDevicePixelRatio(dpr)
            img.fill(Qt.GlobalColor.transparent)
            ver = self._tile_rows_version(t, a, b)    # before drawing: rows may grow
            # no lock: the drawing fields are per thread (see _per_thread), so the
            # window never waits for a worker's tile and two workers bake together
            if epoch != getattr(self, "_tiles_epoch", 0):
                return
            self._tile_peak = peak
            if self._zoom_live and _zoom_apart(key[2], self._ppb) > ZOOM_BAKE_STALE:
                return                  # a zoom far past this tile: not worth making
            PPB_PINS[(threading.get_ident(), id(self))] = float(key[2])
            self._hval_pin = float(self.label_w + key[-1] * tw - x)
            self._cx0, self._cx1 = float(x), float(x + tw)
            tp = QPainter(img)
            tp.setFont(font)
            tp.translate(-x, -top)
            sink = self._label_sink = _new_label_sink(top)
            ann_labels = _names_in_tile(t, key)
            try:
                self._draw_body(tp, t, top, a, b, labels=ann_labels)
            finally:
                tp.end()
            if bridge is not None:
                bridge.ready.emit(key, img, epoch, _pack_label_sink(sink), ver)
                delivered = True
        except Exception:
            pass
        finally:
            PPB_PINS.pop((threading.get_ident(), id(self)), None)
            self._hval_pin = None
            self._label_sink = None
            if not delivered:
                pending = getattr(self, "_tile_bake_pending", None)
                if pending is not None:
                    pending.discard(key)

    def _on_tile_baked(self, key, image, epoch: int, labels=None, ver=None) -> None:
        pending = getattr(self, "_tile_bake_pending", None)
        if pending is not None:
            pending.discard(key)
        if epoch != getattr(self, "_tiles_epoch", 0):
            return
        void = self.__dict__.get("_bake_void")
        if void and key in void:
            void.discard(key)              # made before new bases came
            return
        if image is None or image.isNull():
            return
        from collections import OrderedDict

        from PySide6.QtGui import QPixmap

        cache = getattr(self, "_tile_cache", None)
        if cache is None:
            cache = self._tile_cache = OrderedDict()
        if key in cache and not self._newer_rows(ver, getattr(self, "_tile_vers", {}).get(key)):
            return
        pm = QPixmap.fromImage(image)
        if pm.isNull():
            return
        cache[key] = pm
        cache.move_to_end(key)
        self._keep_tile_version(key, ver)
        self._keep_tile_labels(key, labels)
        self._trim_tile_cache(cache)
        self._update_tile_column(key)

    def _update_tile_column(self, key) -> None:
        """Draw again where one new tile goes: its column (a little wider, for the
        labels drawn over it). A redraw of the whole view per tile undid the sideways
        pixel shift while reads came in."""
        vp = self.viewport()
        try:
            k = key[-1]
            if (self.model is None or not isinstance(k, int) or self.wrap_active()
                    or key[2] != self.ppb):
                vp.update()
                return
            tw = self.TILE_PX
            x = int(self.label_w + k * tw - self._hpx())
            lo = max(self.label_w, x - 64)
            hi = min(vp.width(), x + tw + 64)
            if hi > lo:
                from PySide6.QtCore import QRect

                vp.update(QRect(lo, 0, hi - lo, vp.height()))
        except Exception:  # noqa: BLE001 - a Qt handler must never raise
            vp.update()

    # A read tile's own rows version. The tile key holds the whole view's version,
    # which changes only when every read may move (``layout_base``); reads packed
    # in at the edge of a scroll change only the tiles they reach. Such a tile keeps
    # its picture on screen (no read in it moved) until a worker draws it again.

    def _view_layout_version(self, t, start: int, end: int):
        base = getattr(t, "layout_base", None)
        if base is None:
            return t.layout_version(self.model.ref_id, start, end)
        return base(self.model.ref_id, start, end)

    def _tile_rows_version(self, t, a: int, b: int):
        if getattr(t, "layout_base", None) is None or self.model is None:
            return None
        return t.layout_version(self.model.ref_id, a, b)

    def _tile_fresh(self, key, t) -> bool:
        if getattr(t, "layout_base", None) is None or self.model is None:
            return True
        tw = self.TILE_PX
        k = key[-1]
        a = max(0, int(k * tw / self.ppb) - 1)
        b = min(self.model.length, int((k + 1) * tw / self.ppb) + 2)
        return getattr(self, "_tile_vers", {}).get(key) == t.layout_version(self.model.ref_id, a, b)

    @staticmethod
    def _newer_rows(ver, old) -> bool:
        if ver is None or old is None:
            return ver is not None
        try:
            return ver > old
        except TypeError:
            return ver != old

    def _keep_tile_version(self, key, ver) -> None:
        if "_tile_vers" not in self.__dict__:
            self._tile_vers = {}
        if ver is None:
            self._tile_vers.pop(key, None)
        else:
            self._tile_vers[key] = ver

    def _keep_tile_labels(self, key, labels) -> None:
        store = getattr(self, "_tile_labels", None)
        if store is None:
            store = self._tile_labels = {}
        if labels is None:
            store.pop(key, None)
        else:
            store[key] = labels

    def _label_tiles(self, t) -> list:
        """The read labels to draw over a read track: those of its tiles in view, and
        while some are missing (a zoom stretches the old ones, a scroll waits for new
        ones) those of the nearest scale drawn, as that picture is what is shown."""
        gpu = getattr(self, "_gpu_labels", None)
        if gpu is not None and id(t) in gpu:
            return gpu[id(t)]         # reads on the GPU: the labels of its chunks
        store = getattr(self, "_tile_labels", None)
        bk = getattr(self, "_col_keys", {}).get(id(t))
        cache = getattr(self, "_tile_cache", None)
        if not store or bk is None or cache is None:
            return []
        tw = self.TILE_PX
        hval = self._hpx()
        ks = range(int(hval // tw), int((hval + self._data_w()) // tw) + 1)
        picked = [store[(*bk, k)] for k in ks if (*bk, k) in store]
        if all((*bk, k) in cache for k in ks):
            return picked
        cur = max(float(self.ppb or 1.0), 1e-12)
        best = None
        for key in reversed(store):
            if (key[0] != bk[0] or key[1] != bk[1] or key[3:8] != bk[3:8]
                    or key[9] != bk[9] or key[11] != bk[11] or key[:-1] == bk):
                continue
            d = abs(np.log(max(float(key[2] or 0.0), 1e-12) / cur))
            if best is None or d < best[0]:
                best = (d, key[2], key[8])
        if best is not None:
            picked += [v for key, v in store.items()
                       if key[2] == best[1] and key[8] == best[2] and key[0] == bk[0]
                       and key[1] == bk[1] and key[3:8] == bk[3:8] and key[9] == bk[9]
                       and key[11] == bk[11]]
        return picked

    def _paint_read_labels(self, p, t, top: int, height: int) -> None:
        """Insertion and deletion lengths on a read track, drawn at screen size over
        its tiles each frame (like gene names), so a zoom never stretches the text.
        The tiles keep the marks themselves; only the few labels that fit are drawn.

        Insertion *numbers* only at closer zoom (``MISMATCH_MIN_PPB``); wider read
        views keep an orange tick for insertions above the Insertions size, without
        the length box."""
        if self._wrap_origin is not None or getattr(self, "_exporting", False):
            return
        ppb = self.ppb
        picked = self._label_tiles(t)
        if ppb < MISMATCH_MIN_PPB:
            # no insertion number boxes here; only deletions long enough for a tag
            picked = [v for v in picked if v["d"] is not None and v["dmax"] * ppb >= 18]
        if not picked:
            return
        body = max(v["body"] for v in picked)
        if body < 7:
            return
        x_base = self.x_of(0)
        w = self.viewport().width()
        lo, hi = float(self.label_w), float(w)
        if p.hasClipping():
            c = p.clipBoundingRect()
            lo, hi = max(lo, c.left()), min(hi, c.right())
        font = QFont(p.font())
        font.setPointSize(7)
        fm = QFontMetrics(font)

        def joined(kind):
            parts = [v[kind] for v in picked if v[kind] is not None]
            if not parts:
                return None
            return [np.concatenate([q[j] for q in parts]) for j in range(3)]

        def unique(pos, y):
            # tiles overlap by a base or two, and a stretched scale adds its own
            key = pos.astype(np.int64) * 1_000_003 + np.rint(y).astype(np.int64)
            return np.unique(key, return_index=True)[1]

        p.save()
        p.setClipRect(QRectF(self.label_w, top, w - self.label_w, height),
                      Qt.ClipOperation.IntersectClip)
        p.setFont(font)
        white = QColor("#ffffff")
        # numbers only when zoomed in enough; ticks without text are drawn in the tile
        ins = joined("i") if ppb >= MISMATCH_MIN_PPB else None
        if ins is not None:
            ip, iy, il = ins
            xs = x_base + ip * ppb
            ok = (xs >= lo - 40) & (xs <= hi + 40)
            if ppb < 2:
                ok &= il >= 20
            ip, iy, il, xs = ip[ok], iy[ok], il[ok], xs[ok]
            # dedupe tile overlap, then drop the shorter of any boxes that would merge
            u = unique(ip, iy)
            ip, iy, il, xs = ip[u], iy[u], il[u], xs[u]
            labels = [f"{int(n):,}" for n in il.tolist()]
            tws = np.fromiter((fm.horizontalAdvance(s) + 4 for s in labels),
                              dtype=np.float64, count=len(labels))
            ip, il, iy, xs, tws = _collapse_overlapping_ins(ip, il, iy, xs, tws)
            for x, y, n, tw in zip(xs.tolist(), iy.tolist(), il.tolist(), tws.tolist()):
                label = f"{int(n):,}"
                box = QRectF(float(x) - tw / 2, top + float(y), tw, body)
                p.fillRect(box, _INS)
                p.setPen(white)
                p.drawText(box, Qt.AlignmentFlag.AlignCenter, label)
        dels = joined("d")
        if dels is not None:
            ds, de, dy = dels
            x0 = x_base + ds * ppb
            x1 = x_base + de * ppb
            ok = (x1 - x0 >= 18) & (x1 >= lo) & (x0 <= hi)
            ds, de, dy, x0, x1 = ds[ok], de[ok], dy[ok], x0[ok], x1[ok]
            for j in unique(ds, dy).tolist():
                gw = float(x1[j] - x0[j])
                label = f"{int(de[j] - ds[j]):,}"
                tw = fm.horizontalAdvance(label) + 4
                if tw + 4 > gw:
                    continue
                box = QRectF(float(x0[j]) + (gw - tw) / 2, top + float(dy[j]), tw, body)
                p.fillRect(box, QColor(_pal.pick("#ffffff", "#34373c")))
                p.setPen(_DEL_LINE)
                p.drawText(box, Qt.AlignmentFlag.AlignCenter, label)
        p.restore()

    # ---------------------------------------------------------------- zoom / pan previews

    ZOOM_SETTLE_MS = 180    # a zoom step this long ago ends the zoom: draw it properly

    def begin_zoom_preview(self) -> None:
        """A zoom step: until the zoom stops, the tracks show their tiles from before,
        stretched (drawing every tile anew at each step is what made zooming slow)."""
        from PySide6.QtCore import QTimer

        # Capture only on the first step of a zoom gesture. Re-capturing mid-gesture
        # compounded stretched frames into ghosted tracks.
        if not getattr(self, "_zoom_live", False):
            self._capture_zoom_snapshots_from_tiles()
            # pan blit is for same-ppb sideways moves only — drop it for the zoom
            self._blit_rects = []
            self._cov_blit = []
        self._zoom_live = True
        timer = getattr(self, "_zoom_timer", None)
        if timer is None:
            timer = self._zoom_timer = QTimer(self)
            timer.setSingleShot(True)
            timer.timeout.connect(self._end_zoom_preview)
        timer.start(self.ZOOM_SETTLE_MS)

    def _keep_mapping_preview(self, p, t, top: int, height: int) -> bool:
        """Stretch last-good mapping pixels while BAM reloads for the new camera."""
        hval = self._hpx()
        if self._paint_zoom_snapshot(p, t, top, height, hval):
            return True
        cache = getattr(self, "_tile_cache", None)
        if not cache or self.model is None:
            return False
        base_key = (id(t), self.model.ref_id, self.ppb, self._mode(t), 0, height,
                    "", None, 0, self.viewport().devicePixelRatioF(), 0, 0, None, None)
        k1 = int((hval + self._data_w()) // self.TILE_PX) + 1
        return (self._paint_loose_ppb_tiles(p, cache, base_key, top, height, hval, 0, k1)
                or self._paint_zoom_preview(p, cache, base_key, top, height, hval, 0, k1))

    def _end_zoom_preview(self) -> None:
        self._zoom_live = False
        self._view_live = False
        self.viewport().update()

    def begin_view_interaction(self) -> None:
        """Pan / scroll in progress: keep the frame light (LOD / stretch), refine
        after the view settles — same idea as a game camera-move pass."""
        from PySide6.QtCore import QTimer

        self._view_live = True
        timer = getattr(self, "_view_timer", None)
        if timer is None:
            timer = self._view_timer = QTimer(self)
            timer.setSingleShot(True)
            timer.timeout.connect(self._end_view_interaction)
        timer.start(self.INTERACT_SETTLE_MS)

    def _end_view_interaction(self) -> None:
        self._view_live = False
        self.viewport().update()

    def _queue_tile_refine(self) -> None:
        """Next event-loop turn: continue rasterizing deferred tiles."""
        from PySide6.QtCore import QTimer

        if getattr(self, "_tile_refine_queued", False):
            return
        self._tile_refine_queued = True

        def go():
            self._tile_refine_queued = False
            if self._view_busy():
                return
            self.viewport().update()

        QTimer.singleShot(0, go)

    def _zoom_bake(self, t, cache, base_key, top, tile_h, tw, dpr, hval, k0, k1,
                   peak, epoch, font) -> None:
        """Mid-zoom: have workers make this read track's tiles at the current zoom
        when the nearest ones in the cache are 1.2x off or more, so the stretched
        picture shown meanwhile never stretches far (read arrows kept their size)."""
        tid, ref = id(t), base_key[1]
        last = self.__dict__.setdefault("_zoom_bake_at", {})
        got = last.get(tid)
        if got is not None and got[0] == ref and _zoom_apart(got[1], self.ppb) < ZOOM_BAKE_APART:
            return
        levels = [key[2] for key in cache if key[0] == tid and key[1] == ref]
        if levels:
            near = min(levels, key=lambda v: _zoom_apart(v, self.ppb))
            # zooming out only shrinks the old picture a little while the reads of
            # the wider view load, and its tiles hold many more reads: left as it was
            if near >= self.ppb or _zoom_apart(near, self.ppb) < ZOOM_BAKE_APART:
                return
        last[tid] = (ref, self.ppb)
        from PySide6.QtCore import QTimer

        # after this frame: tile workers starting mid-frame took the window's turn
        # at Python (each Qt call gives it up), and that frame took 3x as long
        ppb = self.ppb

        def go():
            try:
                if self.ppb == ppb and self.model is not None \
                        and self.model.ref_id == ref and t in self.tracks:
                    self._enqueue_tile_range(t, base_key, top, tile_h, tw, dpr, hval,
                                             k0, k1, peak, epoch, font)
            except Exception:  # noqa: BLE001, S110 - only the in-between tiles are lost
                pass

        QTimer.singleShot(0, go)

    def _paint_zoom_preview(self, p, cache, base_key, top, height, hval, k0, k1) -> bool:
        """Draw the cached tiles of another zoom level of this track, stretched to the
        current one. False when there are none to show.

        Matching is deliberately loose: BAM ``layout_key`` / ``layout_version`` change
        every zoom as reads reload, and requiring them made the preview miss — the
        track then fell back to coverage-only LOD and flashed."""
        tw = self.TILE_PX
        tid, ref = base_key[0], base_key[1]
        mode, dpr = base_key[3], base_key[9]
        by_ppb: dict = {}
        for key, pm in cache.items():
            # ignore layout / row-count / pixel-height: those change every zoom for BAMs
            # and were why the stretch missed (coverage-only flash)
            if (key[0] == tid and key[1] == ref and key[3] == mode and key[9] == dpr
                    and key[2] != self.ppb):
                by_ppb.setdefault(key[2], []).append((key[-1], pm))
        if not by_ppb:
            return False
        # the zoom levels nearest to this one, the nearest drawn last (on top): tiles
        # made mid-zoom (_zoom_bake) may cover only part of the view, the rest shows
        # the next nearest level stretched
        levels = sorted(by_ppb, key=lambda v: _zoom_apart(v, self.ppb))[:4]
        p.save()
        strip = QRectF(self.label_w, top, self._data_w(), height)
        p.setClipRect(strip, Qt.ClipOperation.IntersectClip)
        # Opaque wipe: WA_OpaquePaintEvent leaves prior-frame pixels otherwise.
        bg = self.palette().color(self.palette().ColorRole.Base)
        p.fillRect(strip, bg)
        drew = False
        right = self.label_w + self._data_w()
        for n, old in enumerate(reversed(levels)):
            scale = self.ppb / old
            wpx = tw * scale
            for k, pm in by_ppb[old]:
                x = self.label_w + (k * tw / old) * self.ppb - hval
                if x + wpx < self.label_w or x > right:
                    continue
                dest = QRectF(x, top, wpx, height)
                if n:
                    p.fillRect(dest, bg)       # a nearer level hides the one below
                p.drawPixmap(dest, pm, QRectF(0, 0, pm.width(), pm.height()))
                drew = True
        p.restore()
        return drew

    def _paint_loose_ppb_tiles(self, p, cache, base_key, top, height, hval, k0, k1) -> bool:
        """Same zoom, stale layout key: place old BAM tiles so pan is not coverage-only."""
        tw = self.TILE_PX
        tid, ref, ppb = base_key[0], base_key[1], base_key[2]
        mode, tile_h, dpr = base_key[3], base_key[5], base_key[9]
        by_prefix: dict = {}
        for key, pm in cache.items():
            # same pixel height only — a shorter tile stretched to a taller track
            # was the "more rows" drip
            if (key[0] == tid and key[1] == ref and key[2] == ppb and key[3] == mode
                    and key[5] == tile_h and key[9] == dpr):
                by_prefix.setdefault(key[:-1], []).append((key[-1], pm))
        if not by_prefix:
            return False
        prefix = base_key if base_key in by_prefix else next(reversed(list(by_prefix)))
        tiles = {k: pm for k, pm in by_prefix[prefix]}
        p.save()
        strip = QRectF(self.label_w, top, self._data_w(), height)
        p.setClipRect(strip, Qt.ClipOperation.IntersectClip)
        drew = False
        for k in range(k0, k1 + 1):
            pm = tiles.get(k)
            if pm is None:
                continue
            x = self.label_w + k * tw - hval
            if x + tw < self.label_w or x > self.label_w + self._data_w():
                continue
            p.drawPixmap(QRectF(x, top, tw, height), pm,
                         QRectF(0, 0, pm.width(), pm.height()))
            drew = True
        p.restore()
        return drew

    def _store_zoom_snapshot(self, t, cache, base_key, top, height, hval, k0, k1) -> None:
        """Remember the visible mapping strip at this zoom for stretch-on-zoom. Only the
        tiles are kept (Qt pixmaps are shared, so this is cheap); they are put together
        into one picture when a zoom first needs it. Doing that on every frame took
        about a seventh of each sideways scroll step."""
        tw = self.TILE_PX
        dpr = self.viewport().devicePixelRatioF()
        parts = []
        for k in range(k0, k1 + 1):
            tile = cache.get((*base_key, k))
            if tile is None:
                return
            parts.append((k * tw - hval, tile))
        snaps = self._zoom_snaps
        if snaps is None:
            snaps = self._zoom_snaps = {}
        strip = _TileStrip(parts, max(1, int(self._data_w())), max(1, height), dpr)
        snaps[id(t)] = (self.ppb, hval, height, self.model.ref_id if self.model else "", strip)

    def _capture_zoom_snapshots_from_tiles(self) -> None:
        """Build mapping-track zoom snapshots from the tile cache only.

        Never ``viewport.grab()``: on Retina, ``QPixmap.copy`` uses device pixels while
        track geometry is logical, so a wrong rectangle was stretched back onto the
        view (ghosted genes / coverage floating mid-screen). Grabs also baked labels
        and selection overlays into the stretch.
        """
        m = self.model
        if m is None or not m.browser or self.wrap_active():
            return
        if getattr(self, "_zoom_live", False):
            return
        cache = getattr(self, "_tile_cache", None)
        if not cache or not self._extra_spans:
            return
        snaps = getattr(self, "_zoom_snaps", None)
        if snaps is None:
            snaps = self._zoom_snaps = {}
        hval = self._hpx()
        tw = self.TILE_PX
        dpr = self.viewport().devicePixelRatioF()
        k0 = max(0, int(hval // tw))
        k1 = int((hval + self._data_w()) // tw)
        for t, (_top, h) in zip(self.tracks, self._extra_spans):
            if t.kind == gt.KIND_ANNOTATION or h <= 0:
                continue
            got = snaps.get(id(t))
            if got and got[0] == self.ppb and got[1] == hval and got[3] == m.ref_id \
                    and got[4] is not None and not got[4].isNull():
                continue
            body = h - TRACK_GAP
            # Any tiles for this track at the current ppb (layout key may vary).
            by_k: dict = {}
            for key, pm in cache.items():
                if (key[0] == id(t) and key[1] == m.ref_id and key[2] == self.ppb
                        and key[9] == dpr and key[5] == body):
                    by_k[key[-1]] = pm
            if not by_k or any(k not in by_k for k in range(k0, k1 + 1)):
                # incomplete: keep a prior good snap if we have one, else skip
                continue
            from PySide6.QtGui import QPixmap

            dw = max(1, int(self._data_w()))
            out = QPixmap(int(dw * dpr), int(max(1, body) * dpr))
            out.setDevicePixelRatio(dpr)
            out.fill(Qt.GlobalColor.transparent)
            tp = QPainter(out)
            for k in range(k0, k1 + 1):
                x = self.label_w + k * tw - hval
                tp.drawPixmap(QPointF(x - self.label_w, 0), by_k[k])
            tp.end()
            snaps[id(t)] = (self.ppb, hval, body, m.ref_id, out)

    # Back-compat name used by older tests / call sites
    _capture_zoom_snapshots_from_view = _capture_zoom_snapshots_from_tiles

    def _paint_zoom_snapshot(self, p, t, top, height, hval) -> bool:
        """Stretch the last full-view mapping strip to the new zoom. False if none."""
        snap = getattr(self, "_zoom_snaps", None) or {}
        got = snap.get(id(t))
        if not got or self.model is None:
            return False
        old_ppb, old_hval, old_h, ref, pm = got
        if isinstance(pm, _TileStrip):
            pm = pm.pixmap()
        if ref != self.model.ref_id or old_ppb <= 0 or pm is None or pm.isNull():
            return False
        # Zoom only: a different track height must not vertically smear the strip
        # (expand "more rows" used to stretch a short BAM picture down the page).
        if abs(int(old_h) - int(height)) > 1:
            return False
        scale = self.ppb / old_ppb
        # snapshot covered [old_hval/old_ppb …] at the left of the data area
        bp0 = old_hval / old_ppb
        x = self.label_w + bp0 * self.ppb - hval
        dpr = max(pm.devicePixelRatioF(), 1e-9)
        wpx = (pm.width() / dpr) * scale
        p.save()
        strip = QRectF(self.label_w, top, self._data_w(), height)
        p.setClipRect(strip, Qt.ClipOperation.IntersectClip)
        p.fillRect(strip, self.palette().color(self.palette().ColorRole.Base))
        p.drawPixmap(QRectF(x, top, wpx, height), pm,
                     QRectF(0, 0, pm.width(), pm.height()))
        p.restore()
        return True

    def _queue_prerender(self) -> None:
        """After the view has been still for a moment, draw the picture tiles just left
        and right of it, so the next pan step only copies them."""
        from PySide6.QtCore import QTimer

        timer = getattr(self, "_prerender_timer", None)
        if timer is None:
            timer = self._prerender_timer = QTimer(self)
            timer.setSingleShot(True)
            timer.setInterval(120)
            timer.timeout.connect(self._prerender)
        timer.start()

    def _prerender(self) -> None:
        from PySide6.QtGui import QPixmap

        vp = self.viewport()
        if not vp.isVisible() or self.model is None or not self.tracks:
            return
        if self._view_busy():
            return
        self._preserve_nearby_zoom_tiles()
        self._extra_tiles = self.PREFETCH_TILES
        try:
            # drawn off screen: only the tiles not in the cache yet cost anything
            if getattr(self, "gpu_active", lambda: False)():
                # the GPU view: paint the page into a throwaway picture (the reads
                # need no tiles there, see _paint_aln_track)
                from PySide6.QtGui import QPaintEvent

                pm = QPixmap(vp.size())
                pp = QPainter(pm)
                self._gpu_prerender = True
                try:
                    self._paint_frame(QPaintEvent(vp.rect()), pp)
                finally:
                    self._gpu_prerender = False
                    if pp.isActive():
                        pp.end()
            else:
                vp.render(QPixmap(vp.size()))
        finally:
            self._extra_tiles = 0
        from editbrowser.ui.gc_tuning import collect_when_still

        collect_when_still()       # the view is still: tidy memory now, not mid-pan

    def _draw_body(self, p: QPainter, t, top: int, a: int, b: int, labels: bool = True) -> None:
        pal = self.palette()
        if t.kind == gt.KIND_ANNOTATION:
            self._paint_annotation_track(p, t, top, a, b, pal.color(pal.ColorRole.Text),
                                         labels=labels)
            # bake splice / intron checks into tiles so pan only blits them
            if _is_gene_edit(t) and not labels:
                rh = self._row_h(t)
                body_h = int(self.ann_style()["model_h"]) if self._mode(t) != MODE_SQUISHED \
                    else rh - 1
                self._paint_gene_checks(p, t, top, a, b, rh, self._shown_rows(t), body_h)
        else:
            band = self._aln_cov_band(t)
            if band:
                self._paint_coverage_bars(p, t, top, a, b, getattr(self, "_tile_peak", 1.0),
                                          cov_h=ALN_COV_H)
            # past the read window tiles are coverage-only (see _paint_aln_track)
            if self._aln_reads_here(t):
                self._paint_alignment_rows(p, t, top + band, a, b)

    def _coverage_scale_of(self, t) -> str:
        return str(t.settings.get("coverage_scale", DEFAULT_COVERAGE_SCALE))

    def _coverage_bar_heights(self, cov: np.ndarray, peak: float, scale: str) -> np.ndarray:
        """Map depths to 0..1 for the coverage strip (linear or log)."""
        peak = max(float(peak), 1e-6)
        clipped = np.minimum(np.asarray(cov, dtype=np.float64), peak)
        if scale == "log":
            return np.log1p(clipped) / np.log1p(peak)
        return clipped / peak

    def _coverage_mid_depth(self, peak: float, scale: str) -> float:
        """Depth at half the strip height (matches ``_coverage_bar_heights``)."""
        peak = max(float(peak), 1e-6)
        if scale == "log":
            return float(np.expm1(0.5 * np.log1p(peak)))
        return peak * 0.5

    def _fmt_cov_tick(self, value: float) -> str:
        """Compact tick label for the coverage strip scale."""
        if value <= 0:
            return "0"
        if value >= 100:
            return f"{value:,.0f}"
        if value >= 10:
            return f"{value:.0f}"
        if value >= 1:
            return f"{value:.1f}".rstrip("0").rstrip(".")
        return f"{value:.2f}".rstrip("0").rstrip(".")

    def _paint_coverage_peak_label(self, p, t, top: float, peak: float,
                                   *, cov_h: int | None = None) -> None:
        """Coverage scale: bottom (0), middle, and top depth ticks.

        The top tick is the same ceiling the bars use (rounded scale). Labelling
        the unrounded max while scaling to a higher nice number left empty space
        above every bar on linear display.
        """
        if peak is None or peak <= 0:
            return
        cov_h = int(cov_h if cov_h is not None else ALN_COV_H)
        if cov_h < 16:
            return
        scale = self._coverage_scale_of(t)
        # Bars use the rounded scale in ``_cov_max`` / ``_tile_peak`` when present.
        scale_peak = float(getattr(self, "_cov_max", {}).get(id(t), peak) or peak)
        mid = self._coverage_mid_depth(scale_peak, scale)
        ticks = (
            (f"{scale_peak:,.0f}", top + 1),
            (self._fmt_cov_tick(mid), top + (cov_h - 10) * 0.5),
            ("0", top + cov_h - 11),
        )
        font = QFont(p.font())
        font.setPointSize(7)
        font.setBold(True)
        p.setFont(font)
        fm = QFontMetrics(font)
        x = float(self.label_w) + 4
        line_h = 10
        bg = self.palette().color(self.palette().ColorRole.Base)
        bg.setAlpha(200)
        p.setPen(QColor(_pal.pick("#3a4450", "#c3cad3")))
        for text, y in ticks:
            box = QRectF(x, y, fm.horizontalAdvance(text) + 6, line_h)
            p.fillRect(box, bg)
            p.drawText(box, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, text)

    def _paint_coverage_bars(self, p, t, top, a, b, peak, *, cov_h: int | None = None) -> None:
        cov_h = int(cov_h if cov_h is not None else ALN_COV_H)
        x0, x1 = self.x_of(a), self.x_of(b)
        n = max(1, int((x1 - x0) // 2))
        cov = t.coverage(self.model.ref_id, a, b, n)
        if cov is None or not len(cov) or cov_h < 8:
            return
        from PySide6.QtGui import QPolygonF

        scale = self._coverage_scale_of(t)
        frac = self._coverage_bar_heights(cov, peak, scale)
        base = top + cov_h - 1
        step = (x1 - x0) / len(cov)
        ys = (base - frac * max(1, cov_h - 4)).tolist()
        xs = (x0 + np.arange(len(cov) + 1) * step).tolist()
        pts = [QPointF(x0, base)]
        for i, y in enumerate(ys):
            pts += (QPointF(xs[i], y), QPointF(xs[i + 1], y))
        pts.append(QPointF(xs[-1], base))
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(_COV_FILL)
        p.drawPolygon(QPolygonF(pts))
        p.setBrush(Qt.BrushStyle.NoBrush)

    def _paint_coverage_track(self, p, t, top, h, bp0, bp1, w) -> None:
        """Standalone BAM coverage track (movable / resizable, like junctions)."""
        m = self.model
        if m is None or h <= 4:
            return
        a = max(0, self.bp_at(max(self.label_w, self.x_of(bp0))))
        b = max(a + 1, self.bp_at(min(w, self.x_of(bp1))))
        src = t._src() if hasattr(t, "_src") else t
        # Prefer the alignment track's peak hold when linked (same scale as before).
        raw_peak, scale_peak = self._coverage_peaks(src, a, b)
        self._cov_max = getattr(self, "_cov_max", {})
        self._cov_raw = getattr(self, "_cov_raw", {})
        self._cov_max[id(t)] = scale_peak
        self._cov_raw[id(t)] = raw_peak if raw_peak > 0 else scale_peak
        self._cov_max[id(src)] = scale_peak
        self._cov_raw[id(src)] = raw_peak if raw_peak > 0 else scale_peak
        # the bars run a few pixels past the right edge: the last base ends up to a
        # pixel short of it, and a sideways GPU scroll moved that empty column inside
        bpp = 1.0 / max(1e-9, float(self.ppb))
        b_draw = min(m.length, b + max(1, int(4 * bpp + 1)))
        self._paint_coverage_bars(p, t, top, a, b_draw, scale_peak, cov_h=h)
        self._paint_coverage_peak_label(p, t, top, raw_peak if raw_peak > 0 else scale_peak,
                                        cov_h=h)
        if getattr(self, "_gpu_frame", False) and os.environ.get("EDITBROWSER_GPU_SHIFT_COV") != "0":
            # a sideways GPU scroll may move these pixels while the depth scale holds
            self._cov_blit = getattr(self, "_cov_blit", [])
            self._cov_blit.append((top, h, t))

    COV_LABEL_W = 64      # the depth scale's boxes at the left of a coverage track

    def _cov_scale_holds(self, t) -> bool:
        """Would the coverage track keep its depth scale in the view as it is now
        (after a sideways scroll)? Same rules as _coverage_peaks, without keeping
        anything."""
        try:
            m = self.model
            src = t._src() if hasattr(t, "_src") else t
            prev = getattr(self, "_cov_scale_hold", {}).get(id(src))
            if m is None or prev is None or prev[0] != m.ref_id:
                return False
            # reads came in since the track was last drawn whole: depths in view may
            # have grown, so it is drawn whole once more (the moved columns kept the
            # depth of when they were drawn)
            epoch = getattr(self, "_reads_epoch", 0)
            drawn = self.__dict__.setdefault("_cov_epoch", {})
            if drawn.get(id(t)) != epoch:
                drawn[id(t)] = epoch
                return False
            a = max(0, self.bp_at(self.label_w))
            b = min(m.length, max(a + 1, self.bp_at(self.viewport().width())))
            complete = getattr(src, "tile_complete", None)
            if complete is not None and not complete(m.ref_id, a, b):
                # reads still coming: the depth there still grows, so the moved
                # columns would keep a part-loaded depth (the whole track is drawn)
                return False
            raw = float(src.coverage_peak(m.ref_id, a, b) or 0)
            return raw <= 0 or self._round_coverage_peak(raw) == prev[4]
        except Exception:  # noqa: BLE001 - when unsure: draw the track again
            return False

    def _paint_annotation_track(self, p, t, top, bp0, bp1, fg, *, shapes: bool = True,
                                labels: bool = True) -> None:
        # Same gene-model painter as the editing track. Smooth left/right scroll
        # comes from blitting tiles (see _paint_body), not from skipping exons.
        m = self.model
        editable = _is_gene_edit(t)
        rh = self._row_h(t)
        max_rows = self._shown_rows(t)
        squished = self._mode(t) == MODE_SQUISHED
        colors = getattr(self, "type_colors", {}) or {}
        # a GFF marked as transposable elements: coloured by TE class, not by strand
        from editbrowser.backends import te_classes as _te

        te_mode = not editable and _te.is_te_track(t) and _te.can_mark_te(t)
        st = self.ann_style()
        font = QFont(p.font())
        font.setPointSize(int(st["label_pt"]))
        font.setBold(False)           # a prior bold draw (group heads, ruler tags) must not stick
        p.setFont(font)
        fm = QFontMetrics(font)
        body_h = int(st["model_h"]) if not squished else rh - 1
        below = st["label"] == "below"
        if st["label"] == "off":
            labels = False
        named: set = set()        # (row, name): one name per feature (and per gene's parts)
        placed: dict[int, list[tuple[float, float]]] = {}   # row -> names written there
        fwd, rev = QColor(st["forward"]), QColor(st["reverse"])
        base = self.palette().color(self.palette().ColorRole.Base)
        # one junction scan for all names (not once per transcript name), over the
        # whole transcripts in view, not just the view: zoomed in on one exon, the
        # reads splicing an intron farther along were left out and the name went red
        # ("no read support") until zoomed out again (qian 2026-12-13)
        flag_support = {}
        if editable and labels:
            s0, s1 = self._transcripts_span(t, bp0, bp1)
            flag_support[None] = self.read_introns(s0, s1)
            flag_support["+"] = self.read_introns(s0, s1, strand="+")
            flag_support["-"] = self.read_introns(s0, s1, strand="-")
        # team: a confirmed gene's models say "Confirmed" (not "Approved"), and
        # approved / confirmed names stay green whatever the checks say (qian 2026-11-24)
        confirmed = frozenset()
        if editable and labels:
            try:
                got = getattr(self, "confirmed_genes", None)
                confirmed = frozenset(got(t) or ()) if got is not None else frozenset()
            except Exception:  # noqa: BLE001 - only the word and colour are lost
                confirmed = frozenset()
        team_names: dict = {}
        if editable and labels:
            try:
                got = getattr(self, "curator_labels", None)
                team_names = dict(got(t) or {}) if got is not None else {}
            except Exception:  # noqa: BLE001 - only the names are lost
                team_names = {}
        x_of = self._x_mapper()
        cx0 = getattr(self, "_cx0", self.label_w)
        cx1 = getattr(self, "_cx1", None)
        if cx1 is None:
            cx1 = self.viewport().width()
        widths = _text_widths(font, fm)
        kind_color: dict = {}       # one QColor per feature type for this draw
        for it, row in t.fetch(m.ref_id, bp0, bp1 + 1):
            if row >= max_rows:
                # a row below the track's height is hidden (the "more rows" mark says so),
                # not drawn over the last one
                continue
            y = top + row * rh
            x0, x1 = x_of(it.start), x_of(it.end)
            ck = _te.te_kind_of(it) if te_mode else it.kind
            color = kind_color.get(ck)
            if color is None:
                color = kind_color[ck] = _type_color(ck, colors)
            if it.kind == "peak":
                color = _sx.shaded(color, it, base)     # weak peaks lighter
            # Same strand colours as the editing track for gene / transcript models
            # (plain GFF used to keep type greens for mRNA / exon leftovers).
            geneish = (editable or _is_gene_model(it)
                       or "_gid" in it.info or "Parent" in it.info)
            if geneish and it.strand in ("+", "-") and not te_mode:
                color = rev if it.strand == "-" else fwd
                if "_gid" in it.info or it.kind.lower() in _GENE_KINDS:
                    color = _shade(color, "d", 135)
                k = it.info.get("_preview")
                if k is not None and k not in getattr(t, "preview_on", ()):
                    color = PREVIEW_GREY        # predicted, not ticked: grey
                if it.info.get("_orf"):
                    color = QColor("#27ae60")   # an ORF: green, as in RepeatViewer
            if shapes:
                self._draw_feature(p, it, x0, x1, y, body_h, color, squished,
                                   ticks=bool(st["arrows"]), x_of=x_of,
                                   editable=editable or geneish)
                if it.kind == "peak":
                    _sx.paint_summit(p, it, x_of, y, body_h)
            if shapes and it.info.get("_new_introns"):
                # the grey model's introns the current model lacks: a blue band with
                # end ticks, so where the isoform differs is plain to see (qian)
                hi = QColor("#2f6fe0")
                mid = y + 1 + body_h / 2
                for s0, e0 in it.info["_new_introns"]:
                    a, b = x_of(s0), x_of(e0)
                    if b < cx0 or a > cx1:
                        continue
                    p.fillRect(QRectF(a, y - 1, max(1.0, b - a), body_h + 4),
                               QColor(47, 111, 224, 45))
                    p.setPen(QPen(hi, 3))
                    p.drawLine(QPointF(a, mid), QPointF(b, mid))
                    p.fillRect(QRectF(a - 1, y - 1, 2, body_h + 4), hi)
                    p.fillRect(QRectF(b - 1, y - 1, 2, body_h + 4), hi)
            if shapes and it.info.get("_kept_introns"):
                # an intron of the model that this isoform keeps (no intron here):
                # the same blue band and end ticks over its exon, plus a dashed blue
                # outline, so "deletes intron N" is found at once (qian 2026-12-05)
                hi = QColor("#2f6fe0")
                for s0, e0 in it.info["_kept_introns"]:
                    a, b = x_of(s0), x_of(e0)
                    if b < cx0 or a > cx1:
                        continue
                    w = max(3.0, b - a)
                    p.fillRect(QRectF(a, y - 1, w, body_h + 4), QColor(47, 111, 224, 90))
                    p.setPen(QPen(hi, 1.5, Qt.PenStyle.DashLine))
                    p.setBrush(Qt.BrushStyle.NoBrush)
                    p.drawRect(QRectF(a, y - 1, w, body_h + 4))
                    p.fillRect(QRectF(a - 1, y - 3, 2, body_h + 8), hi)
                    p.fillRect(QRectF(a + w - 1, y - 3, 2, body_h + 8), hi)
            if editable and it.info.get("_preview") is not None \
                    and it.info["_preview"] == getattr(t, "preview_current", None) \
                    and not shapes:
                p.setPen(QPen(GENE_SELECTED, 1.5, Qt.PenStyle.DashLine))
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRect(QRectF(x0 - 2, y, x1 - x0 + 4, body_h + 2))
            name = _status_name(it, confirmed, team_names) if editable else it.name
            if not labels or squished or not name or (row, name) in named:
                continue
            text_w = widths.get(name)
            if text_w is None:
                text_w = widths[name] = fm.horizontalAdvance(name)
            vis0 = max(x0, cx0)
            vis1 = min(x1, cx1)
            if getattr(self, "_label_sink", None) is not None:
                # a baked tile: the name goes where every tile puts it (centred on its
                # visible part, a feature crossing tiles was named once per tile); a
                # long feature is named every few tiles, a short one once
                seg = max(3.0 * (cx1 - cx0), 1200.0)
                n_seg = max(1, round((x1 - x0) / seg))
                part = (x1 - x0) / n_seg
                j = min(n_seg - 1, max(0, int(((cx0 + cx1) / 2 - x0) // max(part, 1.0))))
                vis0, vis1 = x0 + j * part, x0 + (j + 1) * part
            if below:
                # the name under the model, plain text, centred on its visible part
                if vis1 - vis0 < 4:
                    continue
                cx = max(vis0 + text_w / 2, min((vis0 + vis1) / 2, vis1 - text_w / 2)) \
                    if vis1 - vis0 > text_w else (vis0 + vis1) / 2
                # integer pixels: fractional x/y anti-aliases into a faux-bold stroke, and
                # wipe the model's edge first — dark strand colours bleed into the name
                # row and make it look bold after the track is moved
                rect = QRectF(round(cx - text_w / 2 - 2), round(y + body_h + _name_drop(st)),
                              text_w + 4, st["label_pt"] + 4)
                # zoomed out, names would run into each other: a name that would touch
                # one already written in its row is left out (zoom in to see it)
                lo, hi = rect.left() - 4, rect.right() + 4
                if any(a < hi and lo < b for a, b in placed.get(row, ())):
                    continue
                placed.setdefault(row, []).append((lo, hi))
                p.fillRect(rect, base)
                # editing track: name goes red when any check fails (canonical splice,
                # RNA intron support when reads are loaded, CDS/start/stop/…)
                flagged = editable and self._gene_flagged(
                    t, it, support=flag_support.get(it.strand, flag_support.get(None)))
                p.setPen(self._name_pen(t, it, flagged, confirmed) or fg)
                p.drawText(rect, Qt.AlignmentFlag.AlignCenter, name)
                if editable:
                    self._paint_name_mark(p, t, it, flagged, rect, text_w)
            elif it.blocks:
                label = self._gene_label(it, color, y + 1, body_h, text_w, vis0, vis1)
                if label is None:
                    continue
                rect, pen, over_line, fill = label
                rect = QRectF(round(rect.left()), round(rect.top()),
                              round(rect.width()), round(rect.height()))
                if over_line:
                    # clear the strand arrows under the name, keep the line and exons
                    p.save()
                    p.setClipRect(rect)
                    p.fillRect(rect, base)
                    self._draw_feature(p, it, x0, x1, y, body_h, color, squished, ticks=False)
                    p.restore()
                    p.setFont(font)
                else:
                    # hide the chevrons behind the name, as on the other tracks
                    cx = rect.center().x()
                    left, right = _clear_of_chevrons(
                        cx - text_w / 2 - 4, cx + text_w / 2 + 4,
                        x0 + (8 if it.strand == "-" else 0) + 7)
                    patch = QRectF(left, rect.top(), right - left, rect.height()) & rect
                    p.fillRect(patch, fill)
                flagged = editable and self._gene_flagged(
                    t, it, support=flag_support.get(it.strand, flag_support.get(None)))
                pen = self._name_pen(t, it, flagged, confirmed) or pen
                p.setPen(pen)
                p.drawText(rect, Qt.AlignmentFlag.AlignCenter, name)
                if editable:
                    self._paint_name_mark(p, t, it, flagged, rect, text_w)
            elif vis1 - vis0 > text_w + 10:
                cx = (vis0 + vis1) / 2
                left, right = _clear_of_chevrons(cx - text_w / 2 - 4, cx + text_w / 2 + 4,
                                                 x0 + 7)
                patch = QRectF(round(left), round(y + 1), round(right - left), body_h)
                p.fillRect(patch, color)
                special = editable and self._name_pen(t, it, self._gene_flagged(
                    t, it, support=flag_support.get(it.strand, flag_support.get(None))),
                    confirmed)
                if special:
                    p.setPen(special)
                else:
                    p.setPen(QColor("#ffffff") if color.lightness() < 150
                             else QColor("#000000"))
                p.drawText(patch, Qt.AlignmentFlag.AlignCenter, name)
            else:
                continue
            named.add((row, name))
        if editable and labels:
            # splice / intron checks are in the tiles; only selection / drag on top
            self._paint_gene_marks(p, t, top, bp0, bp1, rh, max_rows, body_h,
                                   checks=getattr(self, "_wrap_origin", None) is not None
                                   or getattr(self, "_exporting", False))
            self._paint_overlay_spans(p, t, top, bp0, bp1)

    # ---------------------------------------------------------------- curated gene models

    def _canonical_sites(self):
        """Allowed (donor, acceptor) pairs: Gene editor toggles, else GT–AG only."""
        from editbrowser.backends import gene_models as gm

        return getattr(self, "canonical_sites", None) or gm.DEFAULT_CANONICAL_SITES

    def _splice_sites_of(self, t, tr, fetch):
        """Splice sites of a transcript, remembered until the next edit / site option."""
        cache = t.__dict__.setdefault("_site_cache", {})
        want = self._canonical_sites()
        key = (tr.id, t.revision, id(self.model), frozenset(want))
        got = cache.get(key)
        if got is None:
            from editbrowser.backends import gene_models as gm

            if len(cache) > 20_000:
                cache.clear()
            got = cache[key] = gm.splice_sites(tr, fetch, allowed=want)
        return got

    def _transcripts_span(self, t, bp0: int, bp1: int) -> tuple[int, int]:
        """[bp0, bp1) widened to the whole transcripts of the editing track ``t`` that
        reach into it (where their names' checks look for reads)."""
        lo, hi = int(bp0), int(bp1)
        m = self.model
        if m is None:
            return lo, hi
        for it, _row in t.fetch(m.ref_id, bp0, bp1 + 1):
            if it.info.get("_tid") is not None:
                lo, hi = min(lo, int(it.start)), max(hi, int(it.end))
        return lo, hi

    def _gene_flagged(self, t, it, support=...) -> bool:
        """Whether any check flags the transcript ``it`` stands for: non-canonical
        splice sites, missing RNA intron support when reads are loaded, CDS / start /
        stop / frame issues. The name is drawn red when this is true.
        ``support``: precomputed intron→read counts for the view (avoids one BAM
        junction scan per transcript while painting)."""
        tid = it.info.get("_tid")
        if tid is None or tid not in t.doc.tx_gene:
            return False
        _g, tr = t.doc.find(tid)
        if support is ...:
            support = self.read_introns(tr.start, tr.end, strand=tr.strand)
        cache = t.__dict__.setdefault("_flag_cache", {})
        want = self._canonical_sites()
        # RepeatMasker tracks and the TE share (Genes › TE overlap…) count too
        from editbrowser.backends.te_classes import is_te_track   # + GFFs marked TE

        rm = tuple(id(x) for x in self.tracks if is_te_track(x))
        from editbrowser.backends import protein_evidence as pe

        from editbrowser.backends import protein_domains as pd

        pt = tuple(id(x) for x in pe.protein_tracks(self.tracks))   # miniprot GFF
        dt = tuple(id(x) for x in self.tracks if pd.is_domain_track(x))   # BUSCO results
        key = (tid, t.revision, id(self.model), frozenset(want), rm + pt + dt,
               getattr(self, "te_share", None),
               None if support is None else self._support_token(support))
        got = cache.get(key)
        if got is None:
            from editbrowser.backends import gene_models as gm

            from editbrowser.widgets.gene_review import issue_kind

            if len(cache) > 20_000:
                cache.clear()
            found = gm.with_curator_flag(   # the curator's ✕ Problem button counts
                tr, gm.check_transcript(
                    tr, self._reference_bases(), support, allowed=want,
                    te=gm.te_hits(self.tracks, self.model.ref_id, tr.start, tr.end)
                    if rm and self.model is not None else None,
                    te_share=getattr(self, "te_share", gm.TE_OVERLAP_SHARE),
                    prot=pe.protein_hits(self.tracks, self.model.ref_id, tr.start, tr.end)
                    if pt and tr.cds and self.model is not None else None,
                    domains=pd.notes(self.tracks) if dt else None))
            got = cache[key] = bool(found)
            # the kinds, for the mark before the name (□ GC-AG / AT-AC, ✕ the rest)
            kinds = t.__dict__.setdefault("_flag_kinds", {})
            if len(kinds) > 20_000:
                kinds.clear()
            kinds[tid] = frozenset(issue_kind(i.text) for i in found)
        return got

    def _support_token(self, support) -> tuple:
        """What a name check's result depends on in ``support``: its serial when
        read_introns made it (the same dict across scroll frames), else the epochs
        and its id as before."""
        got = getattr(self, "_support_toks", {}).get(id(support))
        if got is not None and got[0] is support:
            return ("s", got[1])
        return (getattr(self, "_tiles_epoch", 0), getattr(self, "_reads_epoch", 0),
                id(support))

    def _reference_bases(self):
        """fetch(start, end) on the loaded sequence, or None without one."""
        m = self.model
        ref = (m.reference or "") if m is not None else ""
        if m is None or len(ref) < m.length or m.length <= 0:
            return None
        return lambda s, e: ref[max(0, s):max(0, e)]

    @staticmethod
    def _wide(a: int, b: int) -> tuple[int, int]:
        """A window around [a, b) on a grid of its own width, three widths wide: while
        the view pans, the same window (and what was worked out for it) is reused."""
        # the width rounded up to a power of two: a view that pans keeps it exactly
        w = 1 << max(0, (max(1, b - a) - 1).bit_length())
        lo = max(0, (a // w) * w - w)
        return lo, lo + 4 * w

    def _aln_gives_junctions(self, x, a: int, b: int) -> bool:
        """Whether this alignment track should supply splice evidence here.

        Spliced RNA with a cache always counts. Unspliced / DNA after a cache
        build does not. Without a cache, only zoomed-in (reads visible) tracks
        are used — live tile junctions.
        """
        if getattr(x, "has_junction_cache", lambda: False)():
            return bool(getattr(x, "has_spliced_reads", lambda: False)())
        return bool(x.reads_visible(a, b))

    def _cached_junction_tracks(self) -> list:
        """Alignment tracks with a junction file that holds splices (RNA). When any
        is open, intron support comes from these alone: a BAM without one (no
        coverage built) used to hold the colour back for every gene until its own
        reads were all loaded, which in deep places could be never (qian
        2026-12-04: green introns on some genes, nothing on others)."""
        return [x for x in self.tracks
                if x.kind == gt.KIND_ALIGNMENT
                and getattr(x, "has_junction_cache", lambda: False)()
                and getattr(x, "has_spliced_reads", lambda: False)()]

    def _rna_support_ready(self) -> bool:
        """True when RNA junction evidence is available: a spliced ``.rvcov.npz``
        cache, or every in-view alignment track that still needs tiles has them."""
        m = self.model
        if m is not None and self._cached_junction_tracks():
            return True
        span = self.visible_span()
        if m is None or span is None:
            return False
        a, b = int(span[0]), int(span[1])
        tracks = [x for x in self.tracks if x.kind == gt.KIND_ALIGNMENT]
        if not tracks:
            return False
        usable = False
        for x in tracks:
            if getattr(x, "has_junction_cache", lambda: False)():
                if getattr(x, "has_spliced_reads", lambda: False)():
                    usable = True
                continue
            if not x.reads_visible(a, b):
                continue
            usable = True
            complete = getattr(x, "tile_complete", None)
            if complete is not None and not complete(m.ref_id, a, b):
                return False
            loaded = getattr(x, "loaded_near", None)
            if loaded is not None and not loaded(m.ref_id, a, b + 1):
                return False
        return usable

    def read_introns(self, a: int, b: int, only=None, strand: str | None = None) -> dict | None:
        """{(intron start, end): reads} from the alignment tracks over [a, b) (and
        around it), or None while no alignment track can supply junctions. ``only``:
        just these tracks. ``strand`` ``+`` / ``-``: only that strand's junctions
        (plus unstranded); the other strand is left out so a gene does not match
        opposite transcription. Unspliced / DNA BAMs (empty junction cache) are
        skipped."""
        m = self.model
        if m is None:
            return None
        tracks = []
        for x in self.tracks:
            if x.kind != gt.KIND_ALIGNMENT or (only is not None and x not in only):
                continue
            if self._aln_gives_junctions(x, a, b):
                tracks.append(x)
        if not tracks:
            return None
        if only is None:
            # junction files when there are any (complete at once); live reads of
            # other BAMs would only add a part of what they hold, late
            cached = [x for x in tracks if x in self._cached_junction_tracks()]
            if cached:
                tracks = cached
        # while BAM tiles are still arriving, skip junction scans — the editing
        # track was rebuilding on every tile and freezing navigation
        if only is None and not self._rna_support_ready():
            return None
        wa, wb = self._wide(a, b)
        if all(getattr(x, "has_spliced_reads", lambda: False)()
               or x.reads_visible(wa, wb) for x in tracks):
            a, b = wa, wb
        want = _strand_want(strand)
        # junction files hold the whole genome: reads arriving while the view scrolls
        # do not change them, so their counts are kept across those frames (the
        # epochs in the key made a wide editing view rescan every frame)
        live = not all(getattr(x, "has_junction_cache", lambda: False)() for x in tracks)
        key = (m.ref_id, a, b, want,
               (getattr(self, "_tiles_epoch", 0), getattr(self, "_reads_epoch", 0))
               if live else None, tuple(id(x) for x in tracks))
        memo = self.__dict__.setdefault("_gene_supports", {})
        got = memo.get(key)
        if got is not None:
            return got
        out = _sum_junctions([x.junctions(m.ref_id, a, b) for x in tracks], want)
        self._gene_support = (key, out)
        # a serial per worked-out dict: the name checks (_gene_flagged) key on it, so
        # a kept dict keeps their results too; the dict is held so its id stays its
        toks = self.__dict__.setdefault("_support_toks", {})
        self._support_serial = getattr(self, "_support_serial", 0) + 1
        toks[id(out)] = (out, self._support_serial)
        while len(toks) > 24:
            toks.pop(next(iter(toks)))
        # a few kept (all strands of a draw): one slot made the three strand scans
        # of each draw push each other out, so every frame scanned all three again
        memo[key] = out
        while len(memo) > 12:
            memo.pop(next(iter(memo)))
        return out

    def mean_depth(self, a: int, b: int, only=None) -> float:
        """Mean read depth over [a, b), summed over the alignment tracks showing reads
        (``only``: just these)."""
        m = self.model
        total = 0.0
        if m is None or b <= a:
            return total
        for x in self.tracks:
            if x.kind == gt.KIND_ALIGNMENT and x.reads_visible(a, b) \
                    and (only is None or x in only):
                d = x.coverage(m.ref_id, a, b, max(1, min(b - a, 500)))
                if d is not None and len(d):
                    total += float(np.mean(d))
        return total

    def depth_profile(self, a: int, b: int, only=None):
        """Read depth per base over [a, b), summed over the alignment tracks showing
        reads (``only``: just these); None when none does."""
        m = self.model
        if m is None or b <= a:
            return None
        total = None
        for x in self.tracks:
            if x.kind == gt.KIND_ALIGNMENT and x.reads_visible(a, b) \
                    and (only is None or x in only):
                d = x.coverage(m.ref_id, a, b, b - a)
                if d is not None and len(d) == b - a:
                    total = np.asarray(d, dtype=float) + (0 if total is None else total)
        return total

    def evidence_edges(self, a: int, b: int, strand: str | None = None) -> set:
        """Exon / block edges of the other annotation tracks, the ends of the introns
        reads show and the steps of the read depth, over [a, b): what an exon edge can
        match or snap to. The annotation an editing track was copied from is not
        evidence (it holds every edge as it was), so its edges are left out.
        ``strand`` ``+`` / ``-``: only same-strand (or unstranded) features and
        junctions — the opposite strand is ignored so the magnet does not pull to the
        wrong direction."""
        m = self.model
        if m is None:
            return set()
        narrow = b - a
        a, b = self._wide(a, b)          # reused while the view pans
        want = _strand_want(strand)
        key = (m.ref_id, a, b, want, narrow <= COVERAGE_EDGE_SPAN,
               getattr(self, "_tiles_epoch", 0),
               getattr(self, "_reads_epoch", 0), tuple(id(x) for x in self.tracks))
        from editbrowser.backends import gene_models as gm

        copies = {x.path for x in self.tracks if _is_gene_edit(x)}
        got = getattr(self, "_edge_cache", None)
        if got is not None and got[0] == key:
            return got[1]
        edges: set = set()
        for x in self.tracks:
            if x.kind == gt.KIND_ANNOTATION and not _is_gene_edit(x) \
                    and gm.curated_path(x.path) not in copies:
                for it, _r in x.fetch(m.ref_id, a, b):
                    if not _same_strand(getattr(it, "strand", "."), want):
                        continue
                    for blk in it.ref_blocks:
                        edges.update((blk[0], blk[1]))
        for s, e in (self.read_introns(a, b, strand=want) or {}):
            edges.update((s, e))
        if narrow <= COVERAGE_EDGE_SPAN:
            # the depth comes from the coverage profile, which new reads do not change:
            # kept apart, so reads arriving while panning do not make it work again
            ckey = (m.ref_id, a, b, tuple(id(x) for x in self.tracks))
            cov = getattr(self, "_cov_edge_cache", None)
            if cov is None or cov[0] != ckey:
                cov = self._cov_edge_cache = (ckey, self._coverage_edges(a, b, limit=False))
            edges.update(cov[1])
        self._edge_cache = (key, edges)
        return edges

    def source_edges(self, a: int, b: int, strand: str | None = None) -> set:
        """Exon edges of the annotations the editing tracks were copied from, over
        [a, b). Not evidence for snapping, but an edge still there is a right edge.
        ``strand`` keeps opposite-strand models from counting as a match."""
        m = self.model
        if m is None:
            return set()
        a, b = self._wide(a, b)
        want = _strand_want(strand)
        key = (m.ref_id, a, b, want, getattr(self, "_tiles_epoch", 0),
               tuple(id(x) for x in self.tracks))
        got = getattr(self, "_source_edge_cache", None)
        if got is not None and got[0] == key:
            return got[1]
        from editbrowser.backends import gene_models as gm

        copies = {x.path for x in self.tracks if _is_gene_edit(x)}
        edges: set = set()
        for x in self.tracks:
            if x.kind == gt.KIND_ANNOTATION and not _is_gene_edit(x) \
                    and gm.curated_path(x.path) in copies:
                for it, _r in x.fetch(m.ref_id, a, b):
                    if not _same_strand(getattr(it, "strand", "."), want):
                        continue
                    for blk in it.ref_blocks:
                        edges.update((blk[0], blk[1]))
        self._source_edge_cache = (key, edges)
        return edges

    def snap_edges(self, a: int, b: int, drag: dict) -> set:
        """What a dragged exon edge snaps to: the evidence, and also the edges of the
        annotation the editing track came from and of the other transcripts on it (to
        line isoforms up). Its own starting place counts only when the evidence has it,
        so an edge does not stick where the old annotation put it. Only same-strand
        edges count (the transcript's strand)."""
        m = self.model
        t = drag["track"]
        _g, tr = t.doc.find(drag["tid"])
        want = _strand_want(tr.strand)
        edges = set(self.evidence_edges(a, b, strand=want))
        independent = drag["from"] in edges
        if m is not None:
            from editbrowser.backends import gene_models as gm

            for x in self.tracks:
                if x is t:
                    for it, _r in x.fetch(m.ref_id, a, b):
                        tid = it.info.get("_tid")
                        if tid in (None, drag["tid"]):
                            continue
                        if tid in t.doc.tx_gene:
                            _og, other = t.doc.find(tid)
                            if not _same_strand(other.strand, want):
                                continue
                        elif not _same_strand(getattr(it, "strand", "."), want):
                            continue
                        for blk in it.blocks:
                            edges.update((blk[0], blk[1]))
                elif x.kind == gt.KIND_ANNOTATION and not _is_gene_edit(x) \
                        and gm.curated_path(x.path) == t.path:
                    for it, _r in x.fetch(m.ref_id, a, b):
                        if not _same_strand(getattr(it, "strand", "."), want):
                            continue
                        for blk in it.ref_blocks:
                            edges.update((blk[0], blk[1]))
        if not independent:
            edges.discard(drag["from"])
        return edges

    def _sharp_step_at(self, pos: int) -> bool:
        """True when read depth has a sharp step at ``pos`` (the coverage-edge
        detector: high side ≥ 3× the low side and the sharpest nearby)."""
        span = self.visible_span()
        if span is None or span[1] - span[0] > COVERAGE_EDGE_SPAN:
            return False
        return pos in self._coverage_edges(*span, limit=False)

    def snap_evidence_label(self, pos: int, drag: dict) -> str:
        """What put an amber snap at ``pos``: annotation track name, other isoform,
        or ``evidence``. Sharp coverage steps are green (``sharp step``), not amber."""
        m = self.model
        if m is None:
            return "evidence"
        t = drag["track"]
        _g, tr = t.doc.find(drag["tid"])
        want = _strand_want(tr.strand)
        span = self.visible_span() or (pos, pos + 1)
        a, b = span
        from editbrowser.backends import gene_models as gm

        copies = {x.path for x in self.tracks if _is_gene_edit(x)}
        labels: list[str] = []

        def add(label: str) -> None:
            if label not in labels:
                labels.append(label)

        for x in self.tracks:
            if x.kind == gt.KIND_ANNOTATION and not _is_gene_edit(x) \
                    and gm.curated_path(x.path) not in copies:
                for it, _r in x.fetch(m.ref_id, a, b):
                    if not _same_strand(getattr(it, "strand", "."), want):
                        continue
                    if any(pos in (blk[0], blk[1]) for blk in it.ref_blocks):
                        add(x.name)
                        break
            elif x is t:
                for it, _r in x.fetch(m.ref_id, a, b):
                    tid = it.info.get("_tid")
                    if tid in (None, drag["tid"]):
                        continue
                    if tid in t.doc.tx_gene:
                        _og, other = t.doc.find(tid)
                        if not _same_strand(other.strand, want):
                            continue
                        if any(pos in (blk[0], blk[1]) for blk in it.blocks):
                            add(f"isoform {other.name}")
                    elif _same_strand(getattr(it, "strand", "."), want) \
                            and any(pos in (blk[0], blk[1]) for blk in it.blocks):
                        add("isoform")
            elif x.kind == gt.KIND_ANNOTATION and not _is_gene_edit(x) \
                    and gm.curated_path(x.path) == t.path:
                for it, _r in x.fetch(m.ref_id, a, b):
                    if not _same_strand(getattr(it, "strand", "."), want):
                        continue
                    if any(pos in (blk[0], blk[1]) for blk in it.ref_blocks):
                        add(x.name)
                        break
        if not labels:
            return "evidence"
        if len(labels) > 1:
            return f"{labels[0]} +"
        return labels[0]

    def _coverage_edges(self, a: int, b: int, limit: bool = True) -> set:
        """Where the read depth clearly steps up or down: the mean depth over
        COVERAGE_EDGE_W bases on one side is at least COVERAGE_EDGE_MIN and at least
        three times that on the other side, and the step is the sharpest one nearby.
        These are the ends of transcripts and exons the reads show; the small ups and
        downs of a pile of reads do not count."""
        m = self.model
        out: set = set()
        if m is None or (limit and b - a > COVERAGE_EDGE_SPAN) or b - a < 2 * COVERAGE_EDGE_W:
            return out
        w = COVERAGE_EDGE_W
        for x in self.tracks:
            if x.kind != gt.KIND_ALIGNMENT or not x.reads_visible(a, b):
                continue
            d = x.coverage(m.ref_id, a, b, b - a)
            if d is None or len(d) < 2 * w:
                continue
            d = np.asarray(d, dtype=float)
            c = np.concatenate([[0.0], np.cumsum(d)])
            i = np.arange(w, len(d) - w + 1)
            left = (c[i] - c[i - w]) / w
            right = (c[i + w] - c[i]) / w
            hi, lo = np.maximum(left, right), np.minimum(left, right)
            ok = (hi >= COVERAGE_EDGE_MIN) & (lo * 3 <= hi)
            jump = np.where(ok, hi - lo, 0.0)
            for k in np.nonzero(ok)[0].tolist():
                near = jump[max(0, k - w):k + w + 1]
                if jump[k] >= near.max():         # the sharpest step around here
                    out.add(int(a + i[k]))
        return out

    # ---------------------------------------------------------------- isoform previews

    def set_isoform_preview(self, track, gene_id=None, cands=None) -> None:
        """Predicted isoforms drawn grey under their gene's transcripts on the editing
        track, every one shown (the track opens past its height here); None: none."""
        if track is None:
            for t in self.tracks:
                if getattr(t, "previews", None):
                    t.set_previews(None, None)
                    t._expanded = None          # back to the height the user set
                    t.__dict__.pop("_expanded_rows", None)
            self._tracks_changed()
            return
        track.set_previews(gene_id, cands)
        if track in self.tracks and cands:
            self.expand_here(self.tracks.index(track))
        self._tracks_changed()

    def set_isoform_ticked(self, track, rows) -> None:
        """The ticked predictions: drawn in the normal colours, the others grey."""
        if track is not None and set(rows) != track.preview_on:
            track.preview_on = set(rows)
            track.revision += 1
            self._tracks_changed()

    def set_isoform_current(self, track, current: int | None) -> None:
        """Frame the predicted isoform under the mouse in the dialog."""
        if track is not None and track.preview_current != current:
            track.preview_current = current
            self.viewport().update()        # the frame is drawn over the tiles

    def _paint_gene_checks(self, p, t, top, bp0, bp1, rh, max_rows, body_h) -> None:
        """Non-canonical splice ticks and RNA intron support (green / red dashed).
        Drawn into tiles so navigation only copies them."""
        from editbrowser.backends import gene_models as gm

        fetch = self._reference_bases()
        marks = bp1 - bp0 <= GENE_MARKS_SPAN
        has_reads = marks and self.read_introns(bp0, bp1) is not None
        if not marks or (fetch is None and not has_reads):
            return
        shown = t.fetch(self.model.ref_id, bp0, bp1 + 1)
        font = QFont(p.font())
        font.setPointSize(8)
        p.setFont(font)
        bad = QColor(GENE_PROBLEM)
        minor = QColor(GENE_MINOR)
        support_by = {}
        for it, row in shown:
            if row >= max_rows:
                continue
            if "_tid" in it.info:
                _g, tr = t.doc.find(it.info["_tid"])
                sites = self._splice_sites_of(t, tr, fetch) if fetch is not None else []
            elif it.info.get("_preview") is not None and it.blocks:
                # a predicted isoform (Assemble isoforms): the same checks as a model,
                # so its splice sites and intron support show before it is added (qian)
                tr = gm.Transcript(f"preview {it.info['_preview']}", strand=it.strand,
                                   exons=[(s0, e0) for s0, e0, *_r in it.blocks])
                sites = (gm.splice_sites(tr, fetch, allowed=self._canonical_sites())
                         if fetch is not None else [])
            else:
                continue
            y = top + row * rh
            bases: list = []
            for site in sites:
                if site.canonical:
                    continue
                # GC-AG / AT-AC (alternative splice sites) violet, other pairs red (qian)
                tick = minor if gm.is_minor_site(site.donor, site.acceptor) else bad
                for bp in (site.start, site.end):
                    x = self.x_of(bp)
                    p.fillRect(QRectF(x - 1, y, 2, body_h + 2), tick)
                # the bases found there, in bold beside each red tick, on the
                # intron side: written after the intron lines below, on a small
                # patch, so the green / red line does not run through them (qian)
                bold = QFont(p.font())
                bold.setBold(True)
                fm_b = QFontMetrics(bold)
                bases.extend((r0, r1, text, fm_b, tick) for r0, r1, text
                             in self._splice_base_spans(site, tr.strand, fm_b, body_h))
            if not has_reads:
                self._draw_splice_bases(p, bases, y, body_h)
                continue
            # only same-strand junctions: opposite transcription is not support
            if tr.strand not in support_by:
                support_by[tr.strand] = self.read_introns(bp0, bp1, strand=tr.strand) or {}
            support = support_by[tr.strand]
            mid = y + 1 + body_h / 2
            for s, e in tr.introns():
                x0, x1 = self.x_of(s), self.x_of(e)
                # green only when the reads splice here, not mostly a few bases off
                n = gm.intron_supported(support, s, e)
                if n:
                    p.setPen(QPen(GENE_MATCH, 2.5))
                    p.drawLine(QPointF(x0, mid), QPointF(x1, mid))
                    continue
                # red dashed intron line is enough; no □ (same meaning)
                p.setPen(QPen(bad, 2, Qt.PenStyle.DashLine))
                p.drawLine(QPointF(x0, mid), QPointF(x1, mid))
            self._draw_splice_bases(p, bases, y, body_h)

    def _name_pen(self, t, it, flagged: bool, confirmed=frozenset()) -> QColor | None:
        """A model's name colour on the editing track: green when approved or
        confirmed (always, qian 2026-11-24), violet when only an alternative splice
        site (GC-AG / AT-AC) fails, red for any other failing check; None: as usual."""
        if not _is_gene_edit(t):
            return None
        tid = it.info.get("_tid")
        got = t.doc.find(tid) if tid in getattr(t.doc, "tx_gene", {}) else None
        if got is not None and (got[1].tag in ("Approved", "Finished", "Confirmed")
                                or got[0].id in confirmed):
            from editbrowser.ui import palette

            return QColor(palette.get("approved"))
        if not flagged:
            return None
        kinds = set(t.__dict__.get("_flag_kinds", {}).get(tid, ()))
        return GENE_MINOR if kinds and not kinds - {"minor"} else GENE_PROBLEM

    def _paint_name_mark(self, p, t, it, flagged: bool, rect, text_w: float) -> None:
        """The curation mark left of a gene name on the editing track, as in the
        Curate list (editbrowser.ui.palette.mark_kind / draw_mark; qian 2026-11-20).
        The plain grey dot is left out here."""
        from editbrowser.ui import palette

        tid = it.info.get("_tid")
        tag = ""
        isoforms = False
        if tid is not None:
            got = t.doc.find(tid) if tid in getattr(t.doc, "tx_gene", {}) else None
            tag = getattr(got[1], "tag", "") if got else ""
            isoforms = bool(got) and len(getattr(got[0], "transcripts", ())) > 1
        elif "_gid" in it.info:
            return
        kinds = set(t.__dict__.get("_flag_kinds", {}).get(tid, ())) if flagged else set()
        if flagged and not kinds:
            kinds = {"splice"}
        kind = palette.mark_kind(tag, bool(kinds - {"minor"}), isoforms=isoforms,
                                 star="minor" in kinds, marked="marked" in kinds)
        if kind == "none":
            return
        size = max(6.0, min(10.0, rect.height() - 3))
        w = palette.mark_width(kind, size)
        x = rect.center().x() - text_w / 2 - w - 3
        if x < self.label_w + 1:
            return
        y = rect.center().y() - size / 2
        p.save()
        p.fillRect(QRectF(x - 1, y - 1, w + 2, size + 2), self.palette().base().color())
        palette.draw_mark(p, kind, x, y, size, ink=self.palette().text().color())
        p.restore()

    def _draw_splice_bases(self, p, bases: list, y: float, body_h: float) -> None:
        """The bold bases of wrong splice sites, centred on the model's height, each
        on a patch of the background so the intron line under them is cut."""
        if not bases:
            return
        p.save()
        back = QColor(self.palette().base().color())
        for r0, r1, text, fm, *col in bases:
            f = QFont(p.font())
            f.setBold(True)
            p.setFont(f)
            th = float(fm.height())
            r = QRectF(r0, y + 1 + (body_h - th) / 2, r1 - r0, th)
            p.fillRect(r.adjusted(-1, 1, 1, -1), back)
            p.setPen(col[0] if col else QColor(GENE_PROBLEM))
            p.drawText(r, Qt.AlignmentFlag.AlignCenter, text)
        p.restore()

    def _splice_base_spans(self, site, strand: str, fm, body_h: float) -> list:
        """Where the bases of a wrong splice site are written: [(x0, x1, text)] just
        inside the intron beside its two red ticks, or [] when the intron is too
        narrow on screen."""
        x0, x1 = self.x_of(site.start), self.x_of(site.end)
        tw = fm.horizontalAdvance("GT") + 2
        if x1 - x0 < 2 * tw + 10 or fm.height() > body_h + 4:
            return []
        left, right = (site.acceptor, site.donor) if strand == "-" \
            else (site.donor, site.acceptor)
        return [(x0 + 2, x0 + 2 + tw, left), (x1 - 2 - tw, x1 - 2, right)]

    def _paint_gene_marks(self, p, t, top, bp0, bp1, rh, max_rows, body_h,
                          *, checks: bool = True) -> None:
        """Over a curated track: optional splice/intron checks, then the selected
        transcripts and the exon edge being dragged. Vertical green bars use
        canonical boundaries only (``edge_verdicts``), not RNA."""
        if checks:
            self._paint_gene_checks(p, t, top, bp0, bp1, rh, max_rows, body_h)
        if getattr(self, "_exporting", False):
            return
        shown = t.fetch(self.model.ref_id, bp0, bp1 + 1)
        # dark page: the white frames were brighter than the model and pulled the eye
        # off it (qian 2026-12-13); dimmed and thinner there, light page unchanged
        frame_ink = QColor(GENE_SELECTED)
        frame_ink.setAlphaF(_pal.pick(1.0, 0.45))
        exon_ink = QColor(GENE_SELECTED)
        exon_ink.setAlphaF(_pal.pick(1.0, 0.6))
        exon_w = _pal.pick(2.0, 1.25)
        pen = QPen(frame_ink, _pal.pick(1.5, 1.0), Qt.PenStyle.DashLine)
        chosen = set(t.selected)
        for it, row in shown:
            gid = it.info.get("_gid")
            if gid is not None and gid in getattr(t, "genes_sel", ()) and row < max_rows:
                y = top + row * rh
                p.setPen(pen)
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRect(QRectF(self.x_of(it.start) - 2, y, self.x_of(it.end)
                                  - self.x_of(it.start) + 4, body_h + 2))
                continue
            tid = it.info.get("_tid")
            if tid not in chosen or row >= max_rows:
                continue
            y = top + row * rh
            p.setPen(pen)
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawRect(QRectF(self.x_of(it.start) - 2, y, self.x_of(it.end)
                              - self.x_of(it.start) + 4, body_h + 2))
            if t.selected[0] == tid and t.exon is not None and t.exon < len(it.blocks) \
                    and len(it.blocks) > 1:
                s, e, _q = it.blocks[t.exon]
                p.setPen(QPen(exon_ink, exon_w))
                p.drawPath(self._exon_outline(it, s, e, y, body_h))
            if t.selected[0] == tid and bp1 - bp0 <= MATCH_SPAN:
                # drawn after the selected exon's frame, so the frame never hides them
                for x, ok in self.edge_verdicts(bp0, bp1).items():
                    if ok:
                        xx = self.x_of(x)
                        p.fillRect(QRectF(xx - 1.5, y - 2, 3, body_h + 6), GENE_MATCH)
        drag = self._gene_drag
        if drag is not None and drag["track"] is t:
            self._paint_gene_drag(p, t, drag, top, rh, max_rows, body_h, shown)

    def _exon_outline(self, it, s: int, e: int, y: float, body_h: float):
        """The selected exon's frame, following its shape: full height over its CDS,
        the thin UTR height elsewhere (as _draw_feature draws them). A box at full
        height made a selected exon's UTR look like CDS, so the ORF's start and end
        were lost (qian 2026-12-13, dark mode)."""
        from PySide6.QtGui import QPainterPath

        thin = max(2.0, body_h * 0.55)
        mid_y = y + 1 + body_h / 2
        path = QPainterPath()
        path.addRect(QRectF(self.x_of(s), mid_y - thin / 2,
                            self.x_of(e) - self.x_of(s), thin))
        for a, b in it.thick or ():
            a, b = max(a, s), min(b, e)
            if b > a:
                part = QPainterPath()
                part.addRect(QRectF(self.x_of(a), y + 1, self.x_of(b) - self.x_of(a), body_h))
                path = path.united(part)
        return path.simplified()

    def _gene_drag_kind(self, drag) -> str:
        """``reads`` / ``step`` (green), ``evidence`` (amber: annotation / isoform),
        or ``free`` (red). A sharp coverage step is green with a ``sharp step`` tip."""
        if not drag.get("snapped"):
            return "free"
        n = drag.get("reads")
        if n is None and drag.get("track") is not None:
            _g, tr = drag["track"].doc.find(drag["tid"])
            n = self._gene_edge_read_support(tr, drag["pos"])
            drag["reads"] = n
        if n:
            return "reads"
        if self._sharp_step_at(drag["pos"]):
            return "step"
        return "evidence"

    def _paint_gene_drag(self, p, t, drag, top, rh, max_rows, body_h, shown) -> None:
        row = next((r for it, r in shown if it.info.get("_tid") == drag["tid"]), None)
        if row is None or row >= max_rows:
            return
        y = top + row * rh
        _g, tr = t.doc.find(drag["tid"])
        s, e = tr.exons[drag["index"]]
        s, e = (drag["pos"], e) if drag["side"] == "start" else (s, drag["pos"])
        x0, x1 = self.x_of(s), self.x_of(e)
        kind = self._gene_drag_kind(drag)
        pen = {"reads": GENE_MATCH, "step": GENE_MATCH,
               "evidence": GENE_EVIDENCE, "free": GENE_PROBLEM}[kind]
        fill = QColor(pen)
        fill.setAlpha(70)
        p.fillRect(QRectF(x0, y + 1, x1 - x0, body_h), fill)
        x = self.x_of(drag["pos"])
        p.setPen(QPen(pen, 1))
        text = f"{drag['pos'] + (1 if drag['side'] == 'start' else 0):,}"
        site = self._gene_edge_bases(tr, drag)
        if site:
            text += f"  {site}"
        # the verdict as a sign too, not only a colour: ✓ reads, ≈ annotation, ✕ none
        text = {"reads": "✓ ", "step": "✓ ", "evidence": "≈ "}.get(kind, "✕ ") + text
        if kind == "reads":
            text += f"  ⇥ {drag['reads']:,} reads"
        elif kind == "step":
            text += "  ⇥ sharp step"
        elif kind == "evidence":
            why = drag.get("evidence_why") or self.snap_evidence_label(drag["pos"], drag)
            drag["evidence_why"] = why
            text += f"  ⇥ {why}"
        fm = QFontMetrics(p.font())
        box = QRectF(x + 4, y - 1, fm.horizontalAdvance(text) + 8, fm.height() + 2)
        p.fillRect(box, self.palette().color(self.palette().ColorRole.Base))
        p.drawText(box, Qt.AlignmentFlag.AlignCenter, text)

    def _gene_edge_read_support(self, tr, pos: int) -> int:
        """How many spliced reads use ``pos`` as a donor or acceptor end."""
        span = self.visible_span()
        if span is None:
            return 0
        support = self.read_introns(*span, strand=tr.strand) or {}
        return int(sum(n for (s, e), n in support.items() if s == pos or e == pos))

    def _gene_edge_bases(self, tr, drag) -> str:
        """The two intron bases beside the dragged edge, along the transcript, or ""
        for the outer end of a transcript."""
        from editbrowser.backends import gene_models as gm

        fetch = self._reference_bases()
        i, side = drag["index"], drag["side"]
        if fetch is None or (side == "start" and i == 0) or (
                side == "end" and i == len(tr.exons) - 1):
            return ""
        pos = drag["pos"]
        bases = fetch(pos - 2, pos) if side == "start" else fetch(pos, pos + 2)
        return gm.reverse_complement(bases) if tr.strand == "-" else bases

    def _row_has_other_transcript(self, t, ref_id: str, row: int,
                                  selected: set[str]) -> bool:
        """True when ``row`` draws a transcript that is not in ``selected``.

        Used so green guide lines of the selected isoform do not steal clicks meant
        to select a sibling transcript of the same gene.
        """
        span = self.visible_span()
        if span is None or row < 0:
            return False
        for it, r in t.fetch(ref_id, span[0], span[1] + 1):
            if r != row:
                continue
            tid = it.info.get("_tid")
            if tid is not None and tid not in selected:
                return True
        return False

    def gene_edge_at(self, pos: QPointF):
        """(track index, transcript, exon index, "start" / "end") of the exon edge under
        the pointer on a curated track, or None. A selected transcript goes first.

        Selected edges are hit by X alone in that curated track's band (green guides),
        except on another isoform's row — there a click must select that transcript.
        """
        m = self.model
        if hasattr(self, "_track_y"):
            self._track_y()
        y = self._header_y(pos)
        if m is None or y is None or not self.in_header(pos) or pos.x() < self.label_w:
            return None
        x = pos.x()
        grab = GENE_EDGE_GRAB
        best = None

        def consider(i: int, tid: str, k: int, side: str, edge: int, selected: bool):
            nonlocal best
            d = abs(self.x_of(edge) - x)
            if d > grab:
                return
            rank = (0 if selected else 1, d, i)
            if best is None or rank < best[0]:
                best = (rank, (i, tid, k, side))

        # 1) Selected transcripts: X near an exon edge and Y inside that track band
        #    (guides span empty rows / the gene bar). Skip sibling isoform rows.
        for i, t in enumerate(self.tracks):
            if not _is_gene_edit(t) or not t.selected:
                continue
            if not (0 <= i < len(self._extra_spans)):
                continue
            top, th = self._extra_spans[i]
            if th <= 0 or not (top <= y < top + th):
                continue
            rh = self._row_h(t)
            row = int((y - top) // rh) if rh > 0 else 0
            if self._row_has_other_transcript(t, m.ref_id, row, set(t.selected)):
                continue
            for tid in t.selected:
                found = t.doc.find(tid)
                if found is None:
                    continue
                _g, tr = found
                for k, (s, e) in enumerate(tr.exons):
                    consider(i, tid, k, "start", s, True)
                    consider(i, tid, k, "end", e, True)
        if best is not None:
            return best[1]

        # 2) Unselected edge (Alt/Cmd drag): must be on the transcript's own row.
        i = self.track_at_y(y)
        if i < 0 or not _is_gene_edit(self.tracks[i]):
            return None
        t = self.tracks[i]
        top, _th = self._extra_spans[i]
        rh = self._row_h(t)
        row = int((y - top) // rh) if rh > 0 else 0
        bp = self.bp_at_pos(pos)
        slack = max(1, int(grab / max(self.ppb, 1e-9)))
        for it, r in t.fetch(m.ref_id, bp - slack, bp + slack + 1):
            if r != row or r >= self._shown_rows(t):
                continue
            tid = it.info.get("_tid")
            if tid is None:
                continue
            for k, (s, e, _q) in enumerate(it.blocks):
                consider(i, tid, k, "start", s, tid in t.selected)
                consider(i, tid, k, "end", e, tid in t.selected)
        return best[1] if best else None

    def gene_track_changed(self, t) -> None:
        """After an edit: only the edited track is drawn again (its tiles carry its
        revision), the others keep their pictures."""
        self._update_scrollbars()
        self.viewport().update()

    def _update_gene_track(self, t) -> None:
        """Repaint just the band of one track (a drag moves only there)."""
        try:
            i = self.tracks.index(t)
            top, h = self._extra_spans[i]
        except (ValueError, IndexError):
            self.viewport().update()
            return
        v = self.verticalScrollBar().value() if self.model is not None and \
            self.model.browser else 0
        from PySide6.QtCore import QRect

        vp = self.viewport()
        vp.update(QRect(0, int(top - v) - 4, vp.width(), int(h) + 30))
        # the guide line runs through every track: its old and new columns
        for x in (getattr(self, "_guide_drawn", None), self._gene_guide_x()):
            if x is not None:
                vp.update(QRect(int(x) - 3, 0, 7, vp.height()))
        self._guide_drawn = self._gene_guide_x()

    def _gene_drag_to(self, pos: QPointF) -> None:
        d = self._gene_drag
        # the edge between two bases nearest the pointer, so it follows the mouse evenly
        edge = int(round((pos.x() - self.x_of(0)) / max(self.ppb, 1e-9)))
        lo, hi = d["track"].doc.exon_limits(d["tid"], d["index"], d["side"])
        from PySide6.QtWidgets import QApplication

        d["snapped"] = False
        d["reads"] = None
        d["evidence_why"] = None
        if not QApplication.keyboardModifiers() & Qt.KeyboardModifier.ShiftModifier:
            # snap to an evidence edge nearby (hold Shift for a free drag)
            reach = GENE_SNAP_PX / max(self.ppb, 1e-9)
            span = self.visible_span() or (edge, edge)
            near = [x for x in self.snap_edges(*span, d) if abs(x - edge) <= reach
                    and lo <= x <= hi]
            if near:
                edge = min(near, key=lambda x: abs(x - edge))
                d["snapped"] = True
        new = max(lo, min(edge, hi, self.model.length))
        if d["snapped"]:
            _g, tr = d["track"].doc.find(d["tid"])
            d["reads"] = self._gene_edge_read_support(tr, new)
            kind_now = "reads" if d["reads"] else (
                "step" if self._sharp_step_at(new) else "evidence")
            if kind_now == "evidence":
                d["evidence_why"] = self.snap_evidence_label(new, d)
        kind = self._gene_drag_kind(d)
        if new != d["pos"] or d.get("shown_kind") != kind \
                or d.get("shown_why") != d.get("evidence_why"):
            d["pos"], d["shown_kind"] = new, kind
            d["shown_why"] = d.get("evidence_why")
            self._update_gene_track(d["track"])

    def _gene_click(self, i: int, t, hits, event) -> None:
        """A click on a curated track selects.

        Cmd / Ctrl+click toggles; Shift+click selects the range from the last
        plain click (anchor) to this model, in on-screen row order.
        """
        mods = event.modifiers()
        add = bool(mods & (Qt.KeyboardModifier.ControlModifier
                           | Qt.KeyboardModifier.MetaModifier))
        extend = bool(mods & Qt.KeyboardModifier.ShiftModifier) and not add
        span = self.visible_span()
        if not hits:
            if not add and not extend:
                t.select(None)
        else:
            it = hits[0]
            if "_gid" in it.info:
                order = t.visible_gene_ids(self.model.ref_id, *span) if span and extend \
                    else None
                t.select_gene(it.info["_gid"], add=add, extend=extend, order=order)
            elif "_tid" not in it.info:
                pass                                           # a predicted isoform
            else:
                bp = self.bp_at_pos(event.position())
                exon = next((k for k, (s, e, _q) in enumerate(it.blocks) if s <= bp < e),
                            None)
                order = t.visible_transcript_ids(self.model.ref_id, *span) \
                    if span and extend else None
                # range select: no single-exon focus
                t.select(it.info["_tid"], add=add, extend=extend,
                         exon=None if extend else exon, order=order)
        self.viewport().update()
        self.geneSelectionChanged.emit()

    def _paint_annotation_igv(self, p, t, top, bp0, bp1, fg, *, labels: bool) -> bool:
        """IGV chromosome-scale genes: each feature is still drawn, as a bounds bar.

        Returns True when this path ran. A close view (few features) returns False so
        the exon-level painter is used. No density histogram.
        """
        m = self.model
        if m is None:
            return False
        n_here = t.count_in(m.ref_id, bp0, bp1 + 1)
        if n_here < ANN_BATCH_FEATURES:
            return False
        ix = t.index(m.ref_id)
        if ix is None or not len(ix):
            return False
        rh = self._row_h(t)
        max_rows = self._shown_rows(t)
        squished = self._mode(t) == MODE_SQUISHED
        st = self.ann_style()
        body_h = int(st["model_h"]) if not squished else rh - 1
        if st["label"] == "off":
            labels = False
        if self._wrap_origin is not None:
            x_origin = self.label_w - self._wrap_origin * self.ppb
        else:
            x_origin = self.label_w - self._hval()
        cx0 = float(getattr(self, "_cx0", self.label_w))
        cx1 = getattr(self, "_cx1", None)
        if cx1 is None:
            cx1 = float(self.viewport().width())
        else:
            cx1 = float(cx1)
        ppb = float(self.ppb)
        rows_arr = self._ann_row_array(t, ix)
        from editbrowser.backends import te_classes as _te

        color_ids = self._ann_color_ids(ix, te=_te.is_te_track(t) and _te.can_mark_te(t))
        lo, hi = ix.query_range(int(bp0), int(bp1) + 1)
        if hi <= lo:
            return True
        starts = ix.starts[lo:hi]
        ends = ix.ends[lo:hi]
        rows = rows_arr[lo:hi]
        cids = color_ids[lo:hi]
        keep = (ends > bp0) & (rows < max_rows)
        if not keep.any():
            return True
        starts, ends, rows, cids = starts[keep], ends[keep], rows[keep], cids[keep]
        x0 = x_origin + starts.astype(np.float64) * ppb
        x1 = x_origin + ends.astype(np.float64) * ppb
        vis = (x1 > cx0) & (x0 < cx1)
        if not vis.any():
            return True
        x0, x1, rows, cids = x0[vis], x1[vis], rows[vis], cids[vis]
        # clip to the view; IGV draws integer pixels
        x0 = np.maximum(x0, cx0)
        x1 = np.minimum(x1, cx1)
        w = np.maximum(1.0, x1 - x0)
        # same-row genes that collapse to the same pixels become one bar (IGV look)
        if len(x0) > 1:
            x0, w, rows, cids = self._merge_ann_bars(x0, w, rows, cids)
        st_fwd, st_rev = QColor(st["forward"]), QColor(st["reverse"])
        custom = getattr(self, "type_colors", {}) or {}
        names = getattr(ix, "_ann_kind_names", {})
        # one QPainter.drawRects per colour — IGV reuses one Graphics2D per colour too
        by_cid: dict[int, list] = {}
        ybase, rh_f, body = float(top), float(rh), float(body_h)
        for i in range(len(x0)):
            by_cid.setdefault(int(cids[i]), []).append(
                QRectF(float(x0[i]), ybase + float(rows[i]) * rh_f, float(w[i]), body))
        p.setPen(Qt.PenStyle.NoPen)
        for cid, rects in by_cid.items():
            p.setBrush(self._ann_cid_color(cid, st_fwd, st_rev, names, custom))
            p.drawRects(rects)
        # names only when a mid-size gene is wide enough to hold one (chromosome
        # view: skip the label pass — same look as IGV when nothing fits)
        if (labels and not squished and st["label"] != "off"
                and 50_000 * ppb >= 24):
            self._paint_annotation_igv_labels(
                p, t, top, bp0, bp1, rh, body_h, max_rows, fg, st, cx0, cx1)
        return True

    @staticmethod
    def _merge_ann_bars(x0, w, rows, cids, gap: float = 0.75):
        """Join same-row, same-colour bars that touch on screen (IGV look, fewer rects)."""
        order = np.lexsort((x0, rows, cids))
        x0, w, rows, cids = x0[order], w[order], rows[order], cids[order]
        x1 = x0 + w
        if len(x0) == 1:
            return x0, w, rows.astype(np.int32, copy=False), cids.astype(np.int16, copy=False)
        fresh = np.empty(len(x0), dtype=bool)
        fresh[0] = True
        fresh[1:] = ((cids[1:] != cids[:-1]) | (rows[1:] != rows[:-1])
                     | (x0[1:] > x1[:-1] + gap))
        run = np.cumsum(fresh) - 1
        out_x1 = np.full(int(run[-1]) + 1, -np.inf, dtype=np.float64)
        np.maximum.at(out_x1, run, x1)
        at = np.flatnonzero(fresh)
        return (x0[at], out_x1 - x0[at],
                rows[at].astype(np.int32, copy=False), cids[at].astype(np.int16, copy=False))

    def _ann_row_array(self, t, ix):
        rows, _n = t._rows_of(ix, self.model.ref_id)
        if getattr(ix, "_ann_row_src", None) is not rows:
            ix._ann_row_arr = np.asarray(rows, dtype=np.int32)
            ix._ann_row_src = rows
        return ix._ann_row_arr

    def _ann_color_ids(self, ix, te: bool = False):
        """0–3 strand/gene colours; higher ids are feature types (built once). In a
        track marked as transposable elements every feature is coloured by TE class."""
        got = getattr(ix, "_ann_color_ids", None)
        if (got is not None and len(got) == len(ix.items)
                and getattr(ix, "_ann_color_te", False) == te):
            return got
        out = np.empty(len(ix.items), np.int16)
        kind_id: dict[str, int] = {}
        names: dict[int, str] = {}
        nxt = 4
        if te:
            from editbrowser.backends.te_classes import te_kinds

            te_of = te_kinds(ix)
        for i, it in enumerate(ix.items):
            kind = (te_of[i] if te else it.kind) or "feature"
            low = kind.lower()
            geneish = not te and (low in _GENE_KINDS or low in _TRANSCRIPT_KINDS
                                  or bool(it.blocks and it.thick))
            if geneish and it.strand in "+-":
                gene = "_gid" in it.info or low in _GENE_KINDS
                if it.strand == "-":
                    out[i] = 3 if gene else 1
                else:
                    out[i] = 2 if gene else 0
            else:
                cid = kind_id.get(kind)
                if cid is None:
                    cid = nxt
                    nxt += 1
                    kind_id[kind] = cid
                    names[cid] = kind
                out[i] = cid
        ix._ann_color_ids = out
        ix._ann_color_te = te
        ix._ann_kind_names = names
        return out

    def _ann_cid_color(self, cid: int, fwd: QColor, rev: QColor, names, custom) -> QColor:
        if cid == 0:
            return fwd
        if cid == 1:
            return rev
        if cid == 2:
            return _shade(fwd, "d", 135)
        if cid == 3:
            return _shade(rev, "d", 135)
        return _type_color(names.get(cid, "feature"), custom)

    def _paint_annotation_igv_labels(self, p, t, top, bp0, bp1, rh, body_h, max_rows,
                                     fg, st, cx0, cx1) -> None:
        """Names where they fit (IGV skips names that collide on a row)."""
        font = QFont(p.font())
        font.setPointSize(int(st["label_pt"]))
        font.setBold(False)
        p.setFont(font)
        fm = QFontMetrics(font)
        widths = _text_widths(font, fm)
        base = self.palette().color(self.palette().ColorRole.Base)
        below = st["label"] == "below"
        placed: dict[int, list[tuple[float, float]]] = {}
        named: set = set()
        x_of = self._x_mapper()
        fwd, rev = QColor(st["forward"]), QColor(st["reverse"])
        for it, row in t.fetch(self.model.ref_id, bp0, bp1 + 1):
            if row >= max_rows or not it.name or (row, it.name) in named:
                continue
            xa, xb = x_of(it.start), x_of(it.end)
            vis0, vis1 = max(xa, cx0), min(xb, cx1)
            # too narrow for a name at this zoom (most chromosome-scale genes)
            if vis1 - vis0 < max(ANN_DETAIL_PX, 8):
                continue
            text_w = widths.get(it.name)
            if text_w is None:
                text_w = widths[it.name] = fm.horizontalAdvance(it.name)
            y = top + row * rh
            if below:
                cx = max(vis0 + text_w / 2, min((vis0 + vis1) / 2, vis1 - text_w / 2)) \
                    if vis1 - vis0 > text_w else (vis0 + vis1) / 2
                rect = QRectF(round(cx - text_w / 2 - 2), round(y + body_h + _name_drop(st)),
                              text_w + 4, st["label_pt"] + 4)
                a, b = rect.left() - 4, rect.right() + 4
                if any(u < b and a < v for u, v in placed.get(row, ())):
                    continue
                placed.setdefault(row, []).append((a, b))
                p.fillRect(rect, base)
                p.setPen(fg)
                p.drawText(rect, Qt.AlignmentFlag.AlignCenter, it.name)
            elif vis1 - vis0 > text_w + 10:
                cx = (vis0 + vis1) / 2
                patch = QRectF(round(cx - text_w / 2 - 2), round(y + 1),
                               text_w + 4, body_h)
                color = rev if it.strand == "-" else fwd
                if "_gid" in it.info or (it.kind or "").lower() in _GENE_KINDS:
                    color = _shade(color, "d", 135)
                p.fillRect(patch, color)
                p.setPen(QColor("#ffffff") if color.lightness() < 150 else QColor("#000000"))
                p.drawText(patch, Qt.AlignmentFlag.AlignCenter, it.name)
            else:
                continue
            named.add((row, it.name))

    def _x_mapper(self):
        """``x_of`` for one draw: the scroll position read once, not per call (a gene
        track zoomed out maps millions of positions while zooming). Same arithmetic."""
        if self._wrap_origin is not None:
            return self.x_of
        lw, ppb, hv = self.label_w, self.ppb, self._hval()
        return lambda bp: lw + bp * ppb - hv

    def _draw_feature(self, p, it, x0: float, x1: float, y: float, body_h: float,
                      color: QColor, squished: bool, ticks: bool = True,
                      x_of=None, *, editable: bool = False) -> None:
        if x_of is None:
            x_of = self.x_of
        # IGV drawFeatureBounds: under a few pixels, one mark — but never for gene
        # models (plain GFF used this on short exons and painted green ticks).
        if (not editable and (x1 - x0) < ANN_DETAIL_PX
                and not it.blocks and not _is_gene_model(it)):
            p.fillRect(QRectF(x0, y + 1, max(1.0, x1 - x0), body_h), color)
            return
        if it.blocks:
            # gene model: line through introns, exons thin, CDS full height
            mid_y = y + 1 + body_h / 2
            ppb = self.ppb
            # the intron line: a shade darker, lighter on a dark page
            p.setPen(QPen(_shade(color, "l" if _pal.is_dark() else "d", 130), 1))
            p.drawLine(QPointF(x0, mid_y), QPointF(x1, mid_y))
            thin = max(2.0, body_h * 0.55)
            light = _shade(color, "l", 115)
            for s_, e_, _q in it.blocks:
                p.fillRect(QRectF(x_of(s_), mid_y - thin / 2,
                                  max(1.0, (e_ - s_) * ppb), thin), light)
            for s_, e_ in it.thick:
                p.fillRect(QRectF(x_of(s_), y + 1, max(1.0, (e_ - s_) * ppb),
                                  body_h), color)
            if ticks and not squished and x1 - x0 > 30:
                exons = [(x_of(s_), x_of(e_)) for s_, e_, _q in it.blocks]
                self._strand_ticks(p, it.strand, x0 + (8 if it.strand == "-" else 0),
                                   x1 - (8 if it.strand == "+" else 0), mid_y,
                                   _shade(color, "d", 160), inside=exons,
                                   inside_color=QColor(255, 255, 255, 170))
            if it.strand in ("+", "-") and x1 - x0 > 6:
                # the 3' end is pointed, at the height of the part it ends on (a thin
                # UTR gets a thin point), inside the model's span
                rev = it.strand == "-"
                end = it.start if rev else it.end
                in_cds = any(s_ <= end <= e_ for s_, e_ in it.thick)
                h = body_h if in_cds else thin
                top = y + 1 if in_cds else mid_y - thin / 2
                fill = color if in_cds else light
                d = min(max(2.5, h * 0.6), (x1 - x0) / 3)
                cut = QRectF(x0, top, d, h) if rev else QRectF(x1 - d, top, d, h)
                p.fillRect(cut, self.palette().color(self.palette().ColorRole.Base))
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(fill)
                p.drawPolygon(_pointed_bar(cut.left(), cut.right(), top, h, rev, tip=d))
                p.setBrush(Qt.BrushStyle.NoBrush)
        elif it.strand in ("+", "-") and x1 - x0 > 4:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(color)
            p.drawPolygon(_pointed_bar(x0, x1, y + 1, body_h, it.strand == "-"))
            p.setBrush(Qt.BrushStyle.NoBrush)
            if ticks and not squished and x1 - x0 > 16:
                self._strand_ticks(p, it.strand, x0, x1 - 6, y + 1 + body_h / 2,
                                   QColor(255, 255, 255, 170))
        else:
            p.fillRect(QRectF(x0, y + 1, max(1.0, x1 - x0), body_h), color)
            if ticks and not squished and x1 - x0 > 16:
                self._strand_ticks(p, it.strand, x0, x1, y + 1 + body_h / 2,
                                   QColor(255, 255, 255, 170))

    def _gene_label(self, it, color: QColor, y: float, body_h: float, text_w: int,
                    vis0: float, vis1: float):
        """Where to write a gene model's name: (rect, pen, over the line?, fill) or None.
        Inside its widest visible CDS part when it fits there (it is full height already).
        Never as a filled box on a thin UTR or a non-coding exon, which would look like
        an exon of its own: there the name sits over the line with no box."""
        best = None
        for s_, e_ in it.thick:
            a, b = max(self.x_of(s_), vis0), min(self.x_of(e_), vis1)
            if b - a > text_w + 6 and (best is None or b - a > best[1] - best[0]):
                best = (a, b)
        if best is not None:
            a, b = best
            pen = QColor("#ffffff") if color.lightness() < 150 else QColor("#000000")
            return QRectF(a, y, b - a, body_h), pen, False, color
        if vis1 - vis0 > text_w + 10:
            base = self.palette().color(self.palette().ColorRole.Base)
            pen = QColor("#000000") if base.lightness() > 128 else QColor("#ffffff")
            cx = (vis0 + vis1) / 2
            # no background: the intron line and thin exons show between the letters
            return QRectF(cx - text_w / 2 - 3, y, text_w + 6, body_h), pen, True, None
        return None

    @staticmethod
    def _strand_ticks(p, strand: str, x0: float, x1: float, y: float, color: QColor,
                      skip: QRectF | None = None, inside=None,
                      inside_color: QColor | None = None) -> None:
        """Chevrons along a feature; with ``inside`` (x ranges, e.g. exons) those
        within a range use ``inside_color`` so they read on the filled part."""
        if strand not in "+-" or strand == "":
            return
        step = 14
        d = 2.5 if strand == "+" else -2.5
        ad = abs(d)
        out_ln, in_ln = [], []
        # the same x positions as adding 14 again and again, made with NumPy and
        # kept only where the painter can draw: a long gene used to walk (and test
        # every exon at) each chevron along its whole length, mostly off the tile
        first = x0 + step / 2
        if not first < x1 - 3:
            return
        cnt = int((x1 - 3 - first) // step) + 3
        xs = np.add.accumulate(np.concatenate(([first], np.full(cnt - 1, float(step)))))
        xs = xs[xs < x1 - 3]
        span = _painter_x_span(p)
        if span is not None:
            xs = xs[(xs >= span[0] - 8) & (xs <= span[1] + 8)]
        if skip is not None and len(xs):
            xs = xs[~((skip.left() - 3 <= xs) & (xs <= skip.right() + 3))]
        on = np.zeros(len(xs), dtype=bool)
        if inside is not None and len(xs):
            near = np.zeros(len(xs), dtype=bool)
            for a, b in inside:
                on |= (a <= xs - ad) & (xs + ad <= b)
                near |= (a - ad < xs) & (xs < b + ad)
            keep = on | ~near        # straddles an exon edge: skip it
            xs, on = xs[keep], on[keep]
        for x, o in zip(xs.tolist(), on.tolist()):
            (in_ln if o else out_ln).extend((
                QLineF(x - d, y - 2.5, x, y), QLineF(x - d, y + 2.5, x, y)))
        if out_ln:
            p.setPen(QPen(color, 1))
            p.drawLines(out_ln)
        if in_ln:
            p.setPen(QPen(inside_color, 1))
            p.drawLines(in_ln)

    def _paint_alignment_head(self, p, t, top, bp0, bp1, w, mid, note: str = "") -> None:
        """Wide views: coverage only (from the whole-genome cache when built), and why
        no reads are drawn."""
        m = self.model
        x_start = int(max(self.label_w, self.x_of(bp0)))
        x_end = int(min(w, self.x_of(bp1)))
        a = max(0, self.bp_at(x_start))
        b = max(a + 1, self.bp_at(x_end))
        cov = t.coverage(m.ref_id, a, b, max(1, (x_end - x_start) // 2))
        self._cov_max = getattr(self, "_cov_max", {})
        self._cov_raw = getattr(self, "_cov_raw", {})
        if cov is not None and len(cov):
            # Same hold as the read view: a partial BAM peak used to restyle the
            # strip and flip the max label on every arriving tile.
            raw_peak, peak = self._coverage_peaks(t, a, b)
            cov_hi = float(np.max(cov)) if len(cov) else 0.0
            # Wide views: coverage_peak used to be 0 (no BAM tiles) → rounded to 1,
            # so bars went solid grey and the label said "depth max 1". Prefer the
            # profile's own max whenever the tile/cache peak is missing or tiny.
            if raw_peak <= 0 or (cov_hi > 0 and peak < cov_hi * 0.05 and peak <= 1.5):
                raw_peak = cov_hi or raw_peak
                peak = self._round_coverage_peak(raw_peak) if raw_peak > 0 else 1.0
            elif peak <= 0:
                peak = cov_hi or 1.0
                raw_peak = peak
            self._cov_max[id(t)] = peak
            self._cov_raw[id(t)] = raw_peak
            from PySide6.QtGui import QPolygonF

            scale = self._coverage_scale_of(t)
            frac = self._coverage_bar_heights(cov, peak, scale)
            base = top + ALN_COV_H - 1
            step = (x_end - x_start) / len(cov)
            ys = (base - frac * (ALN_COV_H - 4)).tolist()
            xs = (x_start + np.arange(len(cov) + 1) * step).tolist()
            pts = [QPointF(x_start, base)]
            for i, y in enumerate(ys):
                pts += (QPointF(xs[i], y), QPointF(xs[i + 1], y))
            pts.append(QPointF(xs[-1], base))
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(_COV_FILL)
            p.drawPolygon(QPolygonF(pts))
            p.setBrush(Qt.BrushStyle.NoBrush)
            self._paint_coverage_peak_label(p, t, top, raw_peak, cov_h=ALN_COV_H)
        else:
            self._cov_max[id(t)] = 0.0
        if note:
            pen = self._note_pen(note, mid)
            if cov is None and isinstance(t, gt.IndexedBamTrack) and not note.startswith(
                    MISSING_SEQ_NOTE):
                note += "; right-click the track name to compute whole-genome coverage"
            p.setPen(pen)
            p.drawText(QRectF(self.label_w + 6, top + ALN_COV_H + 2, w - self.label_w - 12,
                              NOTE_H),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, note)

    def _mismatches_wide(self) -> bool:
        """True when the view is no wider than Display > Mismatches up to: mismatches
        and insertions are marked at any zoom and in every mode (IGV), as 1 px ticks."""
        window = int(getattr(self, "mismatch_window_bp", MISMATCH_WINDOW_BP) or 0)
        if window <= 0 or self.ppb <= 0:
            return False
        view_bp = max(1.0, self.viewport().width() - self.label_w) / self.ppb
        return view_bp <= window * 1.001

    def _paint_alignment_rows(self, p, t, rows_top, a, b) -> None:
        m = self.model
        rh = self._row_h(t)
        collapsed = self._mode(t) == MODE_COLLAPSED
        squished = self._mode(t) == MODE_SQUISHED or collapsed
        close = self.ppb >= MISMATCH_MIN_PPB and not squished
        marks = close or self._mismatches_wide()
        # Display > Show mismatches / insertions, and the track's own menu ticks
        st = t.settings
        # on/off from the track menu; Display only sets the size thresholds.
        # Mismatches follow the zoom window. Insertions longer than the Insertions
        # size: an orange tick whenever reads are drawn; the length number only when
        # zoomed in closer (see _paint_read_details / _paint_read_labels).
        # Display > Mismatches 0 ("Not show"): none at any zoom (qian)
        mism_off = int(getattr(self, "mismatch_window_bp", MISMATCH_WINDOW_BP) or 0) <= 0
        show_mism = marks and not mism_off and bool(st.get("show_mismatches", True))
        show_ins = bool(st.get("show_insertions", True))
        # base modifications of a modBAM (5mC, 5hmC, 6mA…): where mismatches show
        show_mods = marks and bool(st.get("show_mods", True))
        mod_parts: list = []      # per read: (positions, code index, probability, codes, y)
        ins_over = max(0, int(getattr(self, "ins_over", INDEL_OVER) or 0))
        # Gaps longer than the size are highlighted: deletions (dark line), splices
        # (thin blue line; a blue block in collapsed mode). Shorter ones stay open.
        # Collapsed (qian): every gap, deletion or splice of any size, is always a
        # light-blue block; Highlight gap and the Gaps size apply to the other modes.
        show_gaps = collapsed or bool(st.get("show_gaps", True))
        gap_over = 0 if collapsed else (
            max(0, int(getattr(self, "gap_over", INDEL_OVER) or 0)) if show_gaps else None)
        del_lines: list = []
        del_labels: list = []
        faint_lines: list = []
        open_rects: list = []     # short deletions a pixel wide or more: cut open
        open_lines: list = []
        gap_arrays: list = []
        gap_ys: list = []
        mis_parts: list = []      # per read: (positions, base codes, opacity, y)
        ins_parts: list = []      # per read: (positions, lengths, y)
        by_quality = bool(t.settings.get("shade_quality", True))
        letters = self.ppb >= 7.0 and not squished
        ref = m.reference or ""
        font = QFont(p.font())
        font.setPointSize(7)
        # collapsed: rows touch, so the reads read as a density picture
        body = rh if collapsed else rh - (2 if not squished else 1)
        ppb = self.ppb
        x_base = self.x_of(0)
        fills: dict = {}
        key_ix: dict = {}     # style -> its number (bars are drawn colour by colour)
        bar_s: list = []      # per read: bar starts, ends (bases), y, style, strand,
        bar_e: list = []      # pointed end
        read_y: list = []
        read_k: list = []
        read_rev: list = []
        read_pt: list = []
        polys: dict = {}      # style -> read ends drawn pointed (strand)
        tips: dict = {}       # (point length, height, reverse) -> triangle at 0, 0
        clip_marks: list = []
        color_of = self._read_colorer(t)
        shade = bool(t.settings.get("shade_mapq", True))
        shade_sec = bool(t.settings.get("shade_secondary", True))
        clip_min = int(t.settings.get("clip_min", DEFAULT_CLIP_MIN)) \
            if t.settings.get("flag_clips", True) else 0
        # allele bars need every read here: close zoom only (wide views stay cheap).
        # They are drawn on the track's own coverage strip; with no strip (coverage
        # is its own track) they were painted above the track, out of sight, after
        # reading every read's mismatches for nothing.
        alleles = {} if close and self._aln_cov_band(t) else None  # position -> {base: reads}
        pairs = t.pairs and not squished and not collapsed
        chrom = t.resolve(m.ref_id)
        mate_lines: list = []
        intron_rects: list = []   # collapsed: each splice gap as a light-blue block (IGV)
        # Deep places: only the rows on screen. Fetching every alignment for allele
        # bars used to force the "N alignments: zoom in" blank above MAX_DRAWN.
        count_fn = getattr(t, "count_loaded", None)
        n_here = count_fn(m.ref_id, a, b + 1) if count_fn is not None else 0
        shown_only = alleles is None or n_here > MAX_DRAWN
        placed = self._placed(t, a, b + 1, shown_only=shown_only)
        _prime_marks([it for it, y_ in placed if y_ is not None],
                     ref if show_mism else "", gap_over, by_quality)
        if alleles is not None and ref:
            gt.prime_mismatches([it for it, _y in placed], ref)
        for it, yoff in placed:
            # cs (PAF / long-read tags): always expand blocks before gaps / marks so
            # Highlight gap matches BAM (CIGAR) behaviour, not only when mismatches show
            if getattr(it, "cs", None):
                gt.cs_details(it)
            if ref and alleles is not None:
                for pos, base, _k in gt.mismatches_against(it, ref, a, b + 1, offsets=True):
                    d = alleles.setdefault(pos, {})
                    d[base] = d.get(base, 0) + 1
            if yoff is None:
                continue
            y = rows_top + yoff
            if show_mism and ref:
                arr = _mismatch_arrays(it, ref, by_quality)
                if arr is not None:
                    pos = arr[0]
                    i0, i1 = np.searchsorted(pos, (a, b + 1))
                    if i1 > i0:
                        mis_parts.append((pos[i0:i1], arr[1][i0:i1], arr[2][i0:i1], y))
            if show_ins:
                arr = _insertion_arrays(it)
                if arr is not None:
                    ins_parts.append((arr[0], arr[1], y))
            if show_mods:
                arr = _mod_arrays(it)
                if arr is not None:
                    i0, i1 = np.searchsorted(arr[0], (a, b + 1))
                    if i1 > i0:
                        mod_parts.append((arr[0][i0:i1], arr[1][i0:i1], arr[2][i0:i1],
                                          arr[3], y))
            rev = it.strand == "-"
            faint = (shade_sec and it.secondary) or (
                shade and it.mapq is not None and it.mapq == 0)
            key = (color_of(it), faint)
            ki = key_ix.get(key)
            if ki is None:
                fill = QColor(key[0])
                edge = _edge_color(fill)
                if faint:
                    fill.setAlpha(_SECONDARY_ALPHA)
                    edge.setAlpha(_SECONDARY_ALPHA)
                fills[key] = (fill, QPen(edge, 1))
                polys[key] = []
                ki = key_ix[key] = len(key_ix)
            if pairs:
                span = gt._pair_span(it, chrom)
                if span is not None:
                    # the line to the mate, under the bars (each mate draws its side)
                    x0 = x_base + (it.end if span[1] >= it.start else span[1]) * ppb
                    x1 = x_base + (max(span[1], it.start)) * ppb
                    if x1 > x0:
                        mate_lines.append(QLineF(x0, y + body / 2, x1, y + body / 2))
            # the read's bars (short deletions joined in; one line per gap, see
            # _gap_plan), kept on the read as arrays: every bar of the tile is placed
            # at once below (long reads hold hundreds)
            (bs_, be_), gaps = _bar_arrays(it, gap_over)
            if gaps is not None:
                gap_arrays.append(gaps)
                gap_ys.append(y)
            bar_s.append(bs_)
            bar_e.append(be_)
            read_y.append(y)
            read_k.append(ki)
            read_rev.append(rev)
            read_pt.append(not squished and not collapsed and ppb * (it.end - it.start) > 10)
            if clip_min:
                left, right = style.clips(it)
                if left >= clip_min:
                    x = x_base + it.start * ppb
                    clip_marks.append(QLineF(x, y - 0.5, x, y + body + 0.5))
                if right >= clip_min:
                    x = x_base + it.end * ppb
                    clip_marks.append(QLineF(x, y - 0.5, x, y + body + 0.5))
        # every bar of the tile at once: x and width in pixels, the pointed end (the
        # strand) cut off the end bar and drawn as a small triangle
        bx = by = bwd = bk = None
        if bar_s:
            nb = np.fromiter((len(v) for v in bar_s), dtype=np.int64, count=len(bar_s))
            bS = np.concatenate(bar_s)
            bE = np.concatenate(bar_e)
            by = np.repeat(np.asarray(read_y, dtype=np.float64), nb)
            bk = np.repeat(np.asarray(read_k, dtype=np.int64), nb)
            bx = x_base + bS * ppb
            bwd = np.maximum(1.0, (bE - bS) * ppb)
            pt = np.asarray(read_pt, dtype=bool) & (nb > 0)
            if pt.any():
                rv = np.asarray(read_rev, dtype=bool)
                first = np.cumsum(nb) - nb
                endi = np.where(rv, first, first + nb - 1)[pt]
                ok = bwd[endi] > 3
                endi, erev = endi[ok], rv[pt][ok]
                d = np.minimum(max(3.0, body * 0.5), bwd[endi] * 0.5)
                ex0, ew0 = bx[endi], bwd[endi]
                bx[endi] = np.where(erev, ex0 + d, ex0)
                bwd[endi] = ew0 - d
                keys = list(fills)
                for kk, dd, r_, x0_, w0_, y_ in zip(bk[endi].tolist(), d.tolist(),
                                                    erev.tolist(), ex0.tolist(),
                                                    ew0.tolist(), by[endi].tolist()):
                    tk = (dd, body, r_)
                    tri = tips.get(tk)
                    if tri is None:
                        mid_ = body / 2
                        tri = tips[tk] = QPolygonF(
                            [QPointF(dd, 0), QPointF(0, mid_), QPointF(dd, body)] if r_ else
                            [QPointF(0, 0), QPointF(dd, mid_), QPointF(0, body)])
                    polys[keys[kk]].append(tri.translated(x0_ if r_ else x0_ + w0_ - dd, y_))
            # colour by colour (the order the styles first came up), reads in order
            order = np.argsort(bk, kind="stable")
            bx, by, bwd, bk = bx[order], by[order], bwd[order], bk[order]
        if gap_arrays:
            # every gap of the tile at once (vectorised): pixels, then lines by kind
            gs = np.concatenate([g[0] for g in gap_arrays])
            ge = np.concatenate([g[1] for g in gap_arrays])
            gk = np.concatenate([g[2] for g in gap_arrays])
            gy = np.repeat(np.asarray(gap_ys, dtype=np.float64),
                           [len(g[0]) for g in gap_arrays])
            x0 = x_base + gs * ppb
            x1 = x_base + ge * ppb
            ym = gy + body / 2
            # collapsed: every gap a full-height blue block
            if collapsed:
                sel = (gk == 0) | (gk == 1)
                intron_rects.extend(zip(x0[sel].tolist(), gy[sel].tolist(),
                                        (x1 - x0)[sel].tolist(), [body] * int(sel.sum())))
            line_kinds = ((2, faint_lines),)
            for kind, out in line_kinds:
                sel = gk == kind
                out.extend(QLineF(u, v, w_, v) for u, w_, v in
                           zip(x0[sel].tolist(), x1[sel].tolist(), ym[sel].tolist()))
            sel = (gk == 3) & (x1 - x0 >= 1.0)
            if sel.any():
                ox0, ox1, oy = x0[sel].tolist(), x1[sel].tolist(), gy[sel].tolist()
                open_rects.extend(QRectF(u, v, w_ - u, body) for u, w_, v in
                                  zip(ox0, ox1, oy))
                open_lines.extend(QLineF(u, v + body / 2, w_, v + body / 2) for u, w_, v in
                                  zip(ox0, ox1, oy))
            # expanded / squished: a highlighted gap, deletion or splice alike, is a
            # dark line with its length (qian: short-read splices like long-read gaps)
            sel = (gk == 0) | (gk == 1)
            if collapsed:
                sel = np.zeros(len(gk), dtype=bool)     # blocks (above), no lines
            del_lines.extend(QLineF(u, v, w_, v) for u, w_, v in
                             zip(x0[sel].tolist(), x1[sel].tolist(), ym[sel].tolist()))
            sink = getattr(self, "_label_sink", None)
            if sink is not None:
                # those a tag could fit on after a zoom in (18 px at 9x): at wide zoom
                # most deletions never could, and each frame looks at these
                big = sel & (x1 - x0 >= 2.0)
                if not squished and big.any():
                    sink["d"].append((gs[big], ge[big], gy[big] - sink["top"]))
                    sink["body"] = body
            elif not squished:
                lab = sel & (x1 - x0 >= 18)
                del_labels.extend(zip(x0[lab].tolist(), gy[lab].tolist(),
                                      (x1 - x0)[lab].tolist(), (ge - gs)[lab].tolist()))
        if mate_lines:
            p.setPen(QPen(_MATE_LINE, 1))
            p.drawLines(mate_lines)
        if faint_lines:
            p.setPen(QPen(_GAP_FAINT, 1))
            p.drawLines(faint_lines)
        if del_lines:
            p.setPen(QPen(_DEL_LINE, 2 if body >= 6 else 1))
            p.drawLines(del_lines)
        p.setPen(Qt.PenStyle.NoPen)
        # One instanced draw for splice gaps and read bars (a game batches by
        # pipeline, not by colour). Two GPU passes here used to stall twice per tile.
        from editbrowser.ui import gpu_rects

        on_gpu = False
        n_bars = 0 if bx is None else len(bx)
        styles = list(fills.values())
        if gpu_rects.wanted(len(intron_rects) + n_bars):
            bar_batch: list[tuple] = []
            if intron_rects:
                ir, ig, ib, ia = (_INTRON_FILL.redF(), _INTRON_FILL.greenF(),
                                  _INTRON_FILL.blueF(), _INTRON_FILL.alphaF())
                bar_batch.extend((x, y, w, h, ir, ig, ib, ia) for x, y, w, h in intron_rects)
            if n_bars:
                rgba = [(f.redF(), f.greenF(), f.blueF(), f.alphaF()) for f, _pen in styles]
                bar_batch.extend((x, y, w, body, *rgba[k]) for x, y, w, k in
                                 zip(bx.tolist(), by.tolist(), bwd.tolist(), bk.tolist()))
            on_gpu = gpu_rects.paint_colored_rects(p, bar_batch)
        if not on_gpu and (n_bars or intron_rects):
            # compiled: tens of thousands of bars filled straight into the pixels
            ni = len(intron_rects)
            if ni:
                ia_ = np.asarray(intron_rects, dtype=np.float64).reshape(ni, 4)
                fx = np.concatenate([ia_[:, 0], bx]) if n_bars else ia_[:, 0]
                fy = np.concatenate([ia_[:, 1], by]) if n_bars else ia_[:, 1]
                fw = np.concatenate([ia_[:, 2], bwd]) if n_bars else ia_[:, 2]
                fh = np.concatenate([ia_[:, 3], np.full(n_bars, float(body))])
            else:
                fx, fy, fw, fh = bx, by, bwd, np.full(n_bars, float(body))
            argb = np.asarray([f.rgba() for f, _pen in styles] or [0], dtype=np.uint32)
            fc = np.concatenate([np.full(ni, _INTRON_FILL.rgba(), dtype=np.uint32),
                                 argb[bk] if n_bars else np.zeros(0, dtype=np.uint32)])
            on_gpu = _fill_rects_fast(p, fx, fy, fw, fh, fc)
        if not on_gpu:
            if intron_rects:
                p.setBrush(_INTRON_FILL)
                p.drawRects([QRectF(*r) for r in intron_rects])
            if n_bars:
                cuts = np.flatnonzero(np.diff(bk)) + 1
                for lo_, hi_ in zip([0, *cuts.tolist()], [*cuts.tolist(), n_bars]):
                    p.setBrush(styles[int(bk[lo_])][0])
                    p.drawRects([QRectF(x, y, w, body) for x, y, w in
                                 zip(bx[lo_:hi_].tolist(), by[lo_:hi_].tolist(),
                                     bwd[lo_:hi_].tolist())])
        for key, (fill, _pen) in fills.items():
            if polys[key]:
                p.setBrush(fill)
                path = QPainterPath()
                for poly in polys[key]:
                    path.addPolygon(poly)
                p.drawPath(path)
        p.setBrush(Qt.BrushStyle.NoBrush)
        if open_rects:
            # short deletions: the joined bar is cut open where they show (a pixel or
            # more) and a thin light line joins the two sides; one call each
            if getattr(self, "_label_sink", None) is not None:      # a tile: clear
                p.setCompositionMode(QPainter.CompositionMode.CompositionMode_Clear)
                p.setBrush(QColor(0, 0, 0))
                p.drawRects(open_rects)
                p.setCompositionMode(QPainter.CompositionMode.CompositionMode_SourceOver)
            else:
                pal = self.viewport().palette()
                p.setBrush(pal.color(pal.ColorRole.Base))
                p.drawRects(open_rects)
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.setPen(QPen(_GAP_FAINT, 1))
            p.drawLines(open_lines)
        if del_labels and body >= 7:
            # the deletion's length on a white tag over its line, where it fits
            p.setFont(font)
            fm = QFontMetrics(font)
            for x0, y_, gw, n in del_labels:
                label = f"{n:,}"
                tw = fm.horizontalAdvance(label) + 4
                if tw + 4 > gw:
                    continue
                box = QRectF(x0 + (gw - tw) / 2, y_, tw, body)
                p.fillRect(box, QColor(_pal.pick("#ffffff", "#34373c")))
                p.setPen(_DEL_LINE)
                p.drawText(box, Qt.AlignmentFlag.AlignCenter, label)
        if mod_parts:
            self._paint_read_mods(p, mod_parts, body)       # under the mismatches
        if mis_parts or ins_parts:
            self._paint_read_details(p, t, mis_parts, ins_parts, a, b, body, font,
                                     letters, min_ins=ins_over + 1)
        if clip_marks:
            # clips at a canonical splice edge of the selected transcript: teal, like
            # that edge; every other clip stays mid grey (RNA support is the intron line)
            span = self.visible_span()
            near = span is not None and span[1] - span[0] <= MATCH_SPAN
            xs = [self.x_of(e) for e, good in self.edge_verdicts(*span).items() if good] \
                if near else []
            ok = [ln for ln in clip_marks if any(abs(ln.x1() - x) <= 1.5 for x in xs)]
            other = [ln for ln in clip_marks if ln not in ok] if ok else clip_marks
            width = 1.0          # a thin cap (was 2 / 1.5 px: too heavy, qian)
            if other:
                p.setPen(QPen(_CLIP, width))
                p.drawLines(other)
            if ok:
                p.setPen(QPen(GENE_MATCH, width))
                p.drawLines(ok)
        if alleles:
            self._paint_allele_bars(p, t, rows_top - 2 - ALN_COV_H, a, b, alleles)

    def _paint_read_mods(self, p, mod_parts, body) -> None:
        """Base modifications over the read bars: a called base is the colour of its
        modification when likely modified (5mC red, 5hmC purple, 6mA orange…) and
        blue when likely not, stronger the surer the call. Every mark at once."""
        from editbrowser.backends import modbases as mb

        ppb = self.ppb
        x_base = self.x_of(0)
        w = max(1.0, ppb)
        xs_all, ys_all, argb_all = [], [], []
        for pos, code, prob, codes, y in mod_parts:
            prob = prob.astype(np.float64)
            on = prob >= 128
            # 0.3 at an even call, 1 at a certain one, on either side
            alpha = np.where(on, 0.3 + 0.7 * (prob - 128) / 127.0,
                             0.3 + 0.7 * (127 - prob) / 127.0)
            rgb = np.empty(len(pos), dtype=np.uint32)
            off = QColor(mb.UNMODIFIED_COLOR).rgb() & 0xFFFFFF
            rgb[:] = off
            for k, name in enumerate(codes):
                col = QColor(mb.MOD_COLORS.get(name, mb.OTHER_COLOR)).rgb() & 0xFFFFFF
                rgb[on & (code == k)] = col
            argb = (np.rint(alpha * 255).astype(np.uint32) << 24) | rgb
            xs_all.append(x_base + pos * ppb)
            ys_all.append(np.full(len(pos), float(y)))
            argb_all.append(argb)
        xs, ys, argb = (np.concatenate(v) for v in (xs_all, ys_all, argb_all))
        n = len(xs)
        p.setPen(Qt.PenStyle.NoPen)
        if not _fill_rects_fast(p, xs, ys, np.full(n, w), np.full(n, float(body)), argb):
            # one drawRects per colour (the alpha in eight steps keeps them few)
            step = (argb >> 24) // 32
            key = (argb & 0xFFFFFF).astype(np.uint64) * 8 + step
            for k in np.unique(key).tolist():
                sel = key == k
                c = QColor.fromRgb(int(k // 8))
                c.setAlpha(min(255, int(k % 8) * 32 + 31))
                p.setBrush(c)
                p.drawRects([QRectF(x, y_, w, body) for x, y_ in
                             zip(xs[sel].tolist(), ys[sel].tolist())])
            p.setBrush(Qt.BrushStyle.NoBrush)

    def _paint_read_details(self, p, t, mis_parts, ins_parts, a, b, body, font,
                            letters, *, min_ins: int = 1) -> None:
        """Mismatches (faded by base quality) and insertions (with their length when
        there is room) over the read bars: every mark of the tile at once (vectorised;
        each read's marks are worked out once and kept on the read)."""
        ppb = self.ppb
        x_base = self.x_of(0)
        fm = QFontMetrics(font)
        p.setFont(font)
        w = max(1.0, ppb)
        p.setPen(Qt.PenStyle.NoPen)
        if mis_parts:
            pos = np.concatenate([m[0] for m in mis_parts])
            code = np.concatenate([m[1] for m in mis_parts]).astype(np.int64)
            step = np.concatenate([m[2] for m in mis_parts]).astype(np.int64)
            ys = np.repeat(np.asarray([m[3] for m in mis_parts], dtype=np.float64),
                           [len(m[0]) for m in mis_parts])
            xs = x_base + pos * ppb
            group = code * 9 + step
            order = np.argsort(group, kind="stable")
            group, xs, ys = group[order], xs[order], ys[order]
            keys, starts = np.unique(group, return_index=True)
            ends = list(starts[1:].tolist()) + [len(group)]
            from editbrowser.ui import gpu_rects

            gpu = gpu_rects.wanted(len(group))
            colors: list[QColor] = []
            for k in keys.tolist():
                c_, st_ = divmod(k, 9)
                base = _MARK_BASES[c_] if c_ < 5 else "?"
                c = QColor(self._colors.get(base, (QColor("#888888"), None))[0])
                if st_ < 8:
                    c.setAlphaF(st_ / 8)
                colors.append(c)
            done = False
            if gpu:
                mis_batch: list[tuple] = []
                for c, s0, s1 in zip(colors, starts.tolist(), ends):
                    cr, cg, cb, ca = c.redF(), c.greenF(), c.blueF(), c.alphaF()
                    mis_batch.extend((x, y, w, body, cr, cg, cb, ca) for x, y in
                                     zip(xs[s0:s1].tolist(), ys[s0:s1].tolist()))
                done = gpu_rects.paint_colored_rects(p, mis_batch)
            if not done:
                n_ = len(xs)
                argb = np.repeat(np.asarray([c.rgba() for c in colors], dtype=np.uint32),
                                 np.diff([*starts.tolist(), n_]))
                done = _fill_rects_fast(p, xs, ys, np.full(n_, w), np.full(n_, float(body)),
                                        argb)
            if not done:
                for c, s0, s1 in zip(colors, starts.tolist(), ends):
                    p.setBrush(c)
                    p.drawRects([QRectF(x, y, w, body) for x, y in
                                 zip(xs[s0:s1].tolist(), ys[s0:s1].tolist())])
            p.setBrush(Qt.BrushStyle.NoBrush)
            if letters:
                for k, s0, s1 in zip(keys.tolist(), starts.tolist(), ends):
                    c_ = k // 9
                    base = _MARK_BASES[c_] if c_ < 5 else "?"
                    p.setPen(self._colors.get(base, (None, QColor("#000000")))[1])
                    for x, y in zip(xs[s0:s1].tolist(), ys[s0:s1].tolist()):
                        p.drawText(QRectF(x, y, w, body), Qt.AlignmentFlag.AlignCenter, base)
        if not ins_parts:
            return
        # insertions: plain lines in one call (wide views hold thousands); a box with
        # the length where there is room
        ip = np.concatenate([m[0] for m in ins_parts])
        il = np.concatenate([m[1] for m in ins_parts])
        iy = np.repeat(np.asarray([m[2] for m in ins_parts], dtype=np.float64),
                       [len(m[0]) for m in ins_parts])
        keep = (il >= min_ins) & (ip >= a) & (ip <= b)
        if not keep.any():
            return
        ip, il, iy = ip[keep], il[keep], iy[keep]
        ix = x_base + ip * ppb
        sink = getattr(self, "_label_sink", None)
        # Tick width by length class; neighbours that would merge on screen collapse
        # to the longer insertion so two small ticks never look like one fat bar.
        widths = _ins_tick_widths(il)
        ip, il, iy, ix, widths = _collapse_overlapping_ins(ip, il, iy, ix, widths)
        if len(ip) == 0:
            return

        def _tick_rects(mask, inset: float = 0.0):
            return [QRectF(x - w_ / 2, y + inset, w_, body - 2 * inset)
                    for x, y, w_ in zip(ix[mask].tolist(), iy[mask].tolist(),
                                        widths[mask].tolist())]

        def _draw_ticks(parts) -> None:
            """(mask, inset) groups of ticks, in order, in the insertion colour."""
            parts = [(m_, i_) for m_, i_ in parts if m_.any()]
            if not parts:
                return
            fx = np.concatenate([ix[m_] - widths[m_] / 2 for m_, _i in parts])
            fy = np.concatenate([iy[m_] + i_ for m_, i_ in parts])
            fw = np.concatenate([widths[m_] for m_, _i in parts])
            fh = np.concatenate([np.full(int(m_.sum()), body - 2 * i_) for m_, i_ in parts])
            if _fill_rects_fast(p, fx, fy, fw, fh,
                                np.full(len(fx), _INS.rgba(), dtype=np.uint32)):
                return
            for m_, i_ in parts:
                p.drawRects(_tick_rects(m_, inset=i_))

        if sink is not None:
            # a tile: always the orange tick; length boxes only when zoomed in enough
            # (drawn over tiles at screen size — see _paint_read_labels)
            if body >= 7 and ppb >= MISMATCH_MIN_PPB / 2:
                big = il > 1
                if big.any():
                    sink["i"].append((ip[big], iy[big] - sink["top"], il[big]))
                    sink["body"] = body
            # where a box will cover it, the tick is inset so a square end does not
            # stick out above/below the length label
            boxed = (il > 1) & ((il >= 20) if ppb < 2 else True) \
                if ppb >= MISMATCH_MIN_PPB and body >= 7 else np.zeros(len(ip), dtype=bool)
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(_INS)
            _draw_ticks([(~boxed, 0.0), (boxed, 2.0)])
            p.setBrush(Qt.BrushStyle.NoBrush)
            return
        # live (non-tile) paint: numbers only at closer zoom; otherwise a length-scaled tick
        labelled = ppb >= MISMATCH_MIN_PPB and body >= 7
        boxed = (il > 1) & ((il >= 20) if ppb < 2 else True) if labelled \
            else np.zeros(len(ip), dtype=bool)
        line = ~boxed
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(_INS)
        _draw_ticks([(line, 0.0)])
        if boxed.any():
            # number boxes are wider than ticks — collapse again so two nearby labels
            # do not fuse into one oversized block
            bip, bil, biy, bix = ip[boxed], il[boxed], iy[boxed], ix[boxed]
            labels = [f"{int(n):,}" for n in bil.tolist()]
            tws = np.fromiter(
                (max(fm.horizontalAdvance(s) + 4, float(w_))
                 for s, w_ in zip(labels, widths[boxed].tolist())),
                dtype=np.float64, count=len(labels))
            bip, bil, biy, bix, tws = _collapse_overlapping_ins(
                bip, bil, biy, bix, tws)
            white = QColor("#ffffff")
            for x, y, n, tw in zip(bix.tolist(), biy.tolist(), bil.tolist(),
                                   tws.tolist()):
                label = f"{int(n):,}"
                box = QRectF(x - tw / 2, y, tw, body)
                p.fillRect(box, _INS)
                p.setPen(white)
                p.drawText(box, Qt.AlignmentFlag.AlignCenter, label)
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(_INS)
        p.setBrush(Qt.BrushStyle.NoBrush)

    def _paint_allele_bars(self, p, t, cov_top, a, b, alleles) -> None:
        """Coverage bars split by base where enough reads differ from the reference
        (IGV's allele-frequency threshold, 20 % by default)."""
        threshold = float(t.settings.get("allele_threshold", 0.2))
        lo, hi = max(a, 0), max(a + 1, b + 1)
        cov = t.coverage(self.model.ref_id, lo, hi, hi - lo)
        if cov is None or not len(cov):
            return
        peak = getattr(self, "_tile_peak", 1.0) or 1.0
        scale = (ALN_COV_H - 4) / peak
        base_y = cov_top + ALN_COV_H - 1
        ppb = self.ppb
        x_base = self.x_of(0)
        ref = self.model.reference or ""
        bars: dict = {}
        for pos, counts in alleles.items():
            k = pos - lo
            if not 0 <= k < len(cov):
                continue
            depth = float(cov[k])
            alt = sum(counts.values())
            if depth < 3 or alt / depth < threshold:
                continue
            x = x_base + pos * ppb
            w = max(1.0, ppb - (1 if ppb >= 4 else 0))
            y = base_y
            parts = sorted(counts.items(), key=lambda kv: -kv[1])
            ref_n = max(0.0, depth - alt)
            if pos < len(ref) and ref_n:
                parts.append((ref[pos].upper(), ref_n))
            for base, n in parts:
                h = min(depth, peak) * scale * (n / depth)
                bars.setdefault(base, []).append((x, y - h, w, h))
                y -= h
        p.setPen(Qt.PenStyle.NoPen)
        from editbrowser.ui import gpu_rects

        gpu = gpu_rects.wanted(sum(len(rs) for rs in bars.values()))
        allele_batch: list[tuple] = []
        styled_bars: list[tuple] = []
        for base, rs in bars.items():
            c = self._colors.get(base, (QColor("#888888"), None))[0]
            styled_bars.append((c, rs))
            if gpu:
                cr, cg, cb, ca = c.redF(), c.greenF(), c.blueF(), c.alphaF()
                allele_batch.extend((x, y, ww, hh, cr, cg, cb, ca) for x, y, ww, hh in rs)
        if not (gpu and gpu_rects.paint_colored_rects(p, allele_batch)):
            for c, rs in styled_bars:
                p.setBrush(c)
                p.drawRects([QRectF(x, y, w, h) for x, y, w, h in rs])
        p.setBrush(Qt.BrushStyle.NoBrush)

    def _track_info_rows(self, t, h: int) -> list[tuple[str, str]]:
        """Under the colour key of a mapping track, as room allows: its groups (when
        grouped), how its reads are drawn and its height."""
        if t.kind != gt.KIND_ALIGNMENT:
            return []
        rows: list[tuple[str, str]] = []
        group = t.settings.get("group_by", style.GROUP_NONE)
        if group and group != style.GROUP_NONE:
            label = dict(style.GROUP_MODES).get(group, str(group))
            if group == style.COLOR_TAG:
                label = f"Tag {t.settings.get('group_tag', '')}".strip()
            rows.append(("", f"Group: {label.rstrip('…')}"))
        rows.append(("", f"Display: {self._mode(t).capitalize()}"))
        rows.append(("", "Track height: all rows" if t.settings.get("show_all")
                     else f"Track height: {max(0, int(h) - TRACK_GAP):,} px"))
        return rows

    def _paint_color_legend(self, p: QPainter, t, y: float, y_end: float,
                            font: QFont, mid: QColor, track_h: int = 0) -> None:
        """'Colour by' mode and its key, in the name column under the track name; then
        Group, Display and Height for a mapping track (lines that do not fit go)."""
        self._paint_legend_rows(p, self._color_legend_rows(t, track_h), y, y_end, font, mid)

    def _color_legend_rows(self, t, track_h: int = 0) -> list[tuple[str, str]]:
        """The rows of ``_paint_color_legend``: (colour or "", text)."""
        mode = t.settings.get("color_by", style.COLOR_STRAND)
        tag_name = t.settings.get("color_tag", "")
        rows = [("", "Colour: " + style.mode_label(mode, tag_name))]
        rows += style.legend(mode, tag_name=tag_name)
        if mode in (style.COLOR_READ_GROUP, style.COLOR_SAMPLE, style.COLOR_LIBRARY):
            palette = style.group_colors(getattr(t, "read_groups", {}), mode)
            rows += [(c, v) for v, c in list(palette.items())[:8]]
        info = self._track_info_rows(t, track_h)
        if info:
            rows += [("", "")] + info          # a little air after the colour key
        return rows

    def _repeat_legend(self, t) -> list[tuple[str, str]]:
        """A RepeatMasker track's colour key, as RepeatViewer groups and colours TEs: one
        row per TE category in the file (retrotransposons, then DNA transposons, then
        the rest), with the repeat types drawn in it ("LTR · Ty3_gypsy, Ty1_copia");
        types of no known category share one grey "Other" row at the end."""
        from editbrowser.backends.te_classes import te_category, te_kind_counts, te_rank

        counts = te_kind_counts(t)          # a GFF marked as TEs: by its TE classes
        custom = getattr(self, "type_colors", {}) or {}
        groups: dict[tuple, list] = {}
        for kind, n in sorted(counts.items(), key=lambda kv: -kv[1]):
            c = _type_color(kind, custom).name()
            cat = te_category(kind)
            parts = [x for x in kind.split("/") if x]
            # Class_I/LINE, Class_II/Subclass_2/Helitron: the class alone says little
            name = parts[-1] if parts and parts[0].lower() in (
                "class_i", "class_ii", "repeat", "unknown") else (parts[0] if parts else kind)
            g = groups.setdefault((te_rank(cat), cat or "Other", c), [0, []])
            g[0] += n
            if name not in g[1] and name.lower() != (cat or "").lower():
                g[1].append(name)
        rows = []
        for (_rank, cat, c), (_n, names) in sorted(
                groups.items(), key=lambda kv: (kv[0][0], -kv[1][0])):
            if cat == "Other":
                rows.append((c, "Other"))
            else:
                rows.append((c, cat + (" (" + ", ".join(names) + ")" if names else "")))
        return rows

    def _paint_legend_rows(self, p: QPainter, rows, y: float, y_end: float,
                           font: QFont, mid: QColor) -> None:
        """Colour swatch + text rows in the name column; rows that do not fit go."""
        fm = QFontMetrics(font)
        p.setFont(font)
        line_h = 11
        for color, text in rows:
            if y + line_h > y_end:
                break
            if not text:
                y += 4
                continue
            x = 6.0
            if color.startswith(style.RAMP):
                # a range (MAPQ, identity): a gradient bar, its ticks on the line below
                if y + 2 * line_h > y_end:
                    break
                lo, hi = color[len(style.RAMP):].split(":")
                bar_w = max(40.0, min(130.0, self.label_w - x - 12))
                grad = QLinearGradient(x, 0, x + bar_w, 0)
                grad.setColorAt(0, QColor(lo))
                grad.setColorAt(1, QColor(hi))
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(grad)
                p.drawRoundedRect(QRectF(x, y + 2, bar_w, 7), 2, 2)
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.setPen(mid)
                ticks = text.split("|")
                aligns = (Qt.AlignmentFlag.AlignLeft, Qt.AlignmentFlag.AlignHCenter,
                          Qt.AlignmentFlag.AlignRight)
                for i, tick in enumerate(ticks):
                    a = aligns[0] if i == 0 else aligns[2] if i == len(ticks) - 1 \
                        else aligns[1]
                    cx = x + bar_w * i / max(1, len(ticks) - 1)
                    tw = fm.horizontalAdvance(tick) + 2
                    left = cx if i == 0 else cx - tw if i == len(ticks) - 1 else cx - tw / 2
                    p.drawText(QRectF(left, y + line_h, tw, line_h),
                               a | Qt.AlignmentFlag.AlignVCenter, tick)
                y += 2 * line_h
                continue
            if color:
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(_pal.visible(color))
                p.drawRoundedRect(QRectF(x, y + 2, 9, 7), 2, 2)
                p.setBrush(Qt.BrushStyle.NoBrush)
                x += 13
            p.setPen(mid)
            p.drawText(QRectF(x, y, self.label_w - x - 4, line_h),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                       fm.elidedText(text, Qt.TextElideMode.ElideRight, int(self.label_w - x - 4)))
            y += line_h

    def _read_colorer(self, t):
        """Function item -> fill colour (hex) for the track's "Colour by" setting."""
        mode = t.settings.get("color_by", style.COLOR_STRAND)
        if mode == style.COLOR_STRAND:
            return lambda it: style.REV if it.strand == "-" else style.FWD
        chrom = self.model.ref_id if self.model is not None else ""
        kw = {"chrom": chrom, "tag_name": t.settings.get("color_tag", ""),
              "read_groups": getattr(t, "read_groups", {}),
              "palette": style.group_colors(getattr(t, "read_groups", {}), mode)}
        if mode == style.COLOR_INSERT:
            kw["insert_range"] = t.insert_range(chrom)
        return lambda it: style.read_color(it, mode, **kw)

    def _sample_label_rows(self, t, top: int, h: int, fm) -> list:
        """A VCF track's sample names beside their rows: (y0, y1, text, width). Names
        beside the track name or note are kept to under half the column."""
        if _is_maf(t):
            return _maf.label_rows(self, t, top, h, fm, NAME_LINE_H)
        if not (_is_variant(t) and t.samples and self._row_h(t) >= 8):
            return []
        rh = self._row_h(t)
        rows = min(len(t.samples), max(0, (h - TRACK_GAP - VAR_SITE_H - 2) // rh))
        y0 = top + VAR_SITE_H + 2
        out = []
        for r in range(rows):
            ya = y0 + r * rh - 1
            limit = self.label_w - 20 if ya > top + 3 * NAME_LINE_H + 12 \
                else int(self.label_w * 0.45)
            text = fm.elidedText(t.samples[r], Qt.TextElideMode.ElideMiddle, limit)
            out.append((ya, ya + rh + 1, text, fm.horizontalAdvance(text)))
        return out

    def _paint_extra_labels(self, p: QPainter, fg: QColor, mid: QColor) -> None:
        if getattr(self, "_gpu_frame", False):
            # a GPU frame painting only parts: nothing to do when the name column is
            # not among them (a sideways scroll leaves it as it is)
            from PySide6.QtCore import QRect

            reg = getattr(self, "_gpu_region", None)
            if reg is not None and not reg.intersects(
                    QRect(0, 0, int(self.label_w), self.viewport().height())):
                return
        font = QFont(p.font())
        fm = QFontMetrics(font)
        small = QFont(font)
        small.setPointSize(7)
        fm_small = QFontMetrics(small)
        last = len(self._extra_spans) - 1
        only = getattr(self, "_frozen_pin_i", None)
        if getattr(self, "_pinned_pass", False) and only is None:
            return
        stuck: set[int] = set()
        if only is None and self.model is not None and self.model.browser \
                and hasattr(self, "stuck_frozen_tracks"):
            v = self.verticalScrollBar().value()
            if v > 0:
                stuck = {i for i, *_rest in self.stuck_frozen_tracks(v)}
        # On screen, each track's block of the name column is kept as a picture and
        # only drawn again when something in it changes: drawing the names, notes and
        # colour keys took about a sixth of every sideways scroll step. Exports draw
        # directly (vector text in SVG / PDF).
        dev = p.device()
        # (the GPU view paints on its overlay image: the same pictures are kept)
        cached = (dev is self.viewport() or getattr(self, "_gpu_frame", False)) \
            and not self._exporting
        dpr = dev.devicePixelRatioF() if cached else 1.0
        store = self._label_blocks
        if store is None:
            store = self._label_blocks = {}
        rule = self._track_rule_color()
        for k, (t, (top, h)) in enumerate(zip(self.tracks, self._extra_spans)):
            if only is not None and k != only:
                continue
            if h <= 0 or k in stuck:
                continue                 # hidden, or drawn in the pinned overlay
            spec = self._label_spec(t, h, fm, fm_small, k < last)
            if not cached:
                self._paint_label_block(p, t, top, h, spec, font, small,
                                        fg=fg, mid=mid, rule=rule, fm=fm, fm_small=fm_small)
                continue
            # drawn on the column's own colour (what is under it on screen), so the
            # text is the same pixels as when drawn directly; the column's right edge
            # stays outside the block, the line under the track is drawn after it
            col = self.palette().color(self.palette().ColorRole.Window)
            key = (spec[:-1], h, self.label_w, dpr, font.key(), fg.rgba(), mid.rgba(),
                   col.rgba())
            got = store.get(id(t))
            if got is None or got[0] != key:
                from PySide6.QtGui import QPixmap

                pm = QPixmap(max(1, int((self.label_w - 1) * dpr)), max(1, int(h * dpr)))
                pm.setDevicePixelRatio(dpr)
                pm.fill(col)
                bp = QPainter(pm)
                bp.setRenderHints(p.renderHints())
                self._paint_label_block(bp, t, 0, h, spec[:-1] + (False,), font, small,
                                        fg=fg, mid=mid, rule=rule, fm=fm, fm_small=fm_small)
                bp.end()
                got = store[id(t)] = (key, pm)
            _blit(p, 0, top, got[1])
            if spec[-1]:
                p.setPen(QPen(rule, 1))
                p.drawLine(QPointF(0, top + h - 2), QPointF(self.label_w, top + h - 2))
        p.setFont(font)

    def _label_spec(self, t, h: int, fm, fm_small, rule_below: bool) -> tuple:
        """What a track's block of the name column shows (all of it, so that the same
        spec always draws the same picture)."""
        name = t.name
        if _is_gene_edit(t):
            from editbrowser.backends.gene_models import TRACK_SUFFIX

            name = name.removesuffix(" " + TRACK_SUFFIX)
        name = f"Pinned: {name}" if t.settings.get("frozen") else name
        samples = tuple(self._sample_label_rows(t, 0, h, fm_small))
        note = self._label_note(t)
        legend: tuple = ()
        if t.kind != gt.KIND_ANNOTATION and not _is_custom(t):
            legend = tuple(self._color_legend_rows(t, h))
        else:
            from editbrowser.backends.te_classes import is_te_track

            if is_te_track(t):          # RepeatMasker, or a GFF marked as TEs
                legend = tuple(self._repeat_legend(t))
        return (name, samples, note, legend, rule_below)

    def _label_note(self, t) -> str:
        """The small grey line under a track's name."""
        note = ""
        if _is_junction(t):
            # no "most reads" line; only a filter that hides junctions is noted
            least = int(t.settings.get("min_junction", 1))
            if least > 1:
                note = f"junctions with ≥ {least} reads"
        elif _is_maf(t):
            note = _maf.note(self, t)
        elif _is_variant(t):
            n_s = len(t.samples)
            note = f"{n_s:,} samples" if n_s else "sites only"
            if self.model is not None and t.count(self.model.ref_id):
                note += f"; {t.count(self.model.ref_id):,} variants"
        elif _is_signal(t):
            note = {"bigwig": "bigWig", "methylation": "% methylated"}.get(
                t.format, "bedGraph")
            if gt.is_bam_coverage_bigwig(t):
                note = "coverage"              # a BAM's own coverage (shorter, clearer)
            if t.format == "methylation" and t.sampled(*self.visible_span()):
                note += " (sampled)"       # a wide view of an indexed file
            how = []
            if t.settings.get("range_max") is None:
                how.append("autoscale (shared)" if t.settings.get("scale_group")
                           else "autoscale")
            if t.format != "methylation":
                # qian 2026-12-14: always say which scale the bars use
                how.append("log" if t.settings.get("coverage_scale") == "log"
                           else "linear")
            shares = t.settings.get("shares")
            if shares and gt.is_bam_coverage_bigwig(t):
                how.append({"mismatch": "mismatches", "methyl": "methylated C"}.get(
                    str(shares), str(shares)))
            if how:
                note += "; " + ", ".join(how)
        elif _is_coverage(t):
            peak = getattr(self, "_cov_raw", {}).get(id(t))
            if not peak:
                peak = getattr(self, "_cov_max", {}).get(id(t))
            note = f"depth max {peak:,.0f}" if peak else "coverage"
            note += "; " + ("log" if self._coverage_scale_of(t) == "log" else "linear")
        elif t.kind != gt.KIND_ANNOTATION:
            peak = getattr(self, "_cov_raw", {}).get(id(t))
            if not peak:
                peak = getattr(self, "_cov_max", {}).get(id(t))
            if peak and self._aln_cov_band(t):
                note = f"depth max {peak:,.0f}"
        elif self.model is not None:
            n = t.count(self.model.ref_id)
            note = (f"{n:,} feature" + ("" if n == 1 else "s")) if n \
                else "none on this sequence"
            if _is_gene_edit(t):
                note = f"Editing, {note}"
        if _is_online(t):
            # read from the web (qian 2026-12-09); right-click downloads it
            note = f"{ONLINE}; {note}" if note else ONLINE
        return note

    def _paint_label_block(self, p: QPainter, t, top: float, h: int, spec, font, small, *,
                           fm, fm_small, fg: QColor, mid: QColor, rule: QColor) -> None:
        """One track's name, note, colour key and the line under it, in the name column."""
        name, samples, note, legend, rule_below = spec
        editing = _is_gene_edit(t)
        indent = 0
        if editing:
            # a light warm tint over the cell, a solid edge on its left, the pencil,
            # and the name in bold
            accent = QColor(EDIT_ACCENT)
            tint = QColor(accent)
            tint.setAlpha(EDIT_TINT_ALPHA)
            cell_h = max(0.0, h - 2.0)
            p.fillRect(QRectF(0, top, self.label_w - 1, cell_h), tint)
            p.fillRect(QRectF(0, top, 3, cell_h), accent)
            _paint_pencil(p, 6, top + 2.5, QColor(fg))
            indent = EDIT_PENCIL_W
            font = QFont(font)
            font.setBold(True)
            fm = QFontMetrics(font)
        p.setFont(font)
        p.setPen(fg)
        # a tall track shows a long name on up to NAME_MAX_LINES lines
        fit = 1 + max(0, (h - TRACK_GAP - 16 - 14 - 4) // NAME_LINE_H)
        # a VCF's sample names sit right-aligned beside their rows, which start
        # under the variant band: the name and note lines beside them stop short
        # (the name wraps in the room left, the note goes on two lines)
        samples = [(ya + top, yb + top, s_, w_) for ya, yb, s_, w_ in samples]

        def room(y0: float, y1: float) -> float:
            taken = [w_ for ya, yb, _s, w_ in samples if ya < y1 and yb > y0]
            return self.label_w - 10 - (max(taken) + 8 if taken else 0)

        name_w = self.label_w - 12 - indent
        if samples:
            name_w = min(name_w, int(room(top + NAME_LINE_H, top + 3 * NAME_LINE_H)))
        name_lines = wrap_track_name(fm, name, name_w, min(NAME_MAX_LINES, fit))

        for j, line in enumerate(name_lines):
            y_ = top + j * NAME_LINE_H
            line = fm.elidedText(line, Qt.TextElideMode.ElideRight,
                                 int(min(self.label_w - 10, room(y_ + 2, y_ + 14)) - indent))
            p.drawText(QRectF(6 + indent, y_, self.label_w - 10 - indent, 16),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, line)
        below = (len(name_lines) - 1) * NAME_LINE_H     # the note and legend move down
        noted = bool(note) and h > 28 + below
        note_lines = 1
        if noted:
            p.setFont(small)
            p.setPen(mid)
            y_ = top + 14 + below
            # as many lines as the track's height gives (qian 2026-12-14: a taller
            # track shows the whole note), broken after "; " and ", "; only the last
            # line that fits is shortened with …
            fit_lines = max(1, int((h - 14 - below - 6) // 11))
            lines = _wrap_note(note, lambda j: room(y_ + 11 * j + 1, y_ + 11 * j + 11),
                               fm_small, fit_lines)
            note_lines = len(lines)
            for j, text in enumerate(lines):
                yy = y_ + 11 * j
                x0 = 6.0
                if text.startswith(ONLINE):
                    # "Online" in bold blue (qian 2026-12-09, 2026-12-18), the rest as before
                    bold = QFont(small)
                    bold.setBold(True)
                    p.setFont(bold)
                    p.setPen(online_ink())
                    p.drawText(QRectF(x0, yy, self.label_w - 10, 12),
                               Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                               ONLINE)
                    x0 += QFontMetrics(bold).horizontalAdvance(ONLINE)
                    p.setFont(small)
                    p.setPen(mid)
                    text = text[len(ONLINE):]
                text = fm_small.elidedText(text, Qt.TextElideMode.ElideRight,
                                           int(room(yy + 1, yy + 11) - (x0 - 6)))
                p.drawText(QRectF(x0, yy, max(0.0, self.label_w - 4 - x0), 12),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, text)
        if samples:
            # sample names beside their rows
            p.setFont(small)
            p.setPen(fg)
            for ya, yb, text, _w in samples:
                p.drawText(QRectF(14, ya, self.label_w - 18, yb - ya),
                           Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight, text)
        if legend:
            # the key sits just under the name, or under the note when there is one
            key_y = top + (14 + 11 * note_lines + 3 if noted else 18) + below
            self._paint_legend_rows(p, legend, key_y, top + h - 4, small, mid)
        if rule_below:
            p.setPen(QPen(rule, 1))
            p.drawLine(QPointF(0, top + h - 2), QPointF(self.label_w, top + h - 2))

    # ---------------------------------------------------------------- hover

    def track_items_at(self, pos: QPointF):
        """(track index, items under pos, depth text or None) in a track body, or None."""
        m = self.model
        y = self._header_y(pos)
        if m is None or y is None or not self.in_header(pos) or pos.x() < self.label_w:
            return None
        i = self.track_at_y(y)
        if i < 0:
            return None
        t = self.tracks[i]
        top, _h = self._extra_spans[i]
        bp = self.bp_at_pos(pos)
        slack = max(1, int(3 / max(self.ppb, 1e-9)))
        if _is_variant(t):
            return i, [], self._variant_hover(t, pos, y - top)
        if _is_maf(t):
            return i, [], _maf.hover(self, t, pos, y - top)
        if _is_junction(t):
            self._link_junctions(t)
            return i, [], self._junction_hover(t, pos, y - top, _h - TRACK_GAP)
        if _is_coverage(t):
            self._link_coverage(t)
            a = int(self.bp_at(pos.x()))
            b = max(a + 1, int(self.bp_at(pos.x() + 2)))
            cov = t.coverage(m.ref_id, a, b, 1)
            depth = float(cov[0]) if cov is not None and len(cov) else 0.0
            return i, [], [f"Depth: {depth:,.0f}", f"Position: {bp + 1:,}"]
        if _is_signal(t):
            # the value under the pointer: the highest in its pixel column
            a = self.bp_at(pos.x())
            b = max(a + 1, self.bp_at(pos.x() + 1))
            got = t.signal(m.ref_id, a, b, 1)
            if gt.is_bam_coverage_bigwig(t):
                # a BAM's coverage bigWig: Depth / Position, as the coverage track
                depth = float(got[0]) if got is not None and len(got) and \
                    np.isfinite(got[0]) else 0.0
                lines = [f"Depth: {depth:,.0f}", f"Position: {bp + 1:,}"]
                lines += self._read_shares_hover(t, a, b)
                return i, [], lines
            if got is None or not len(got) or not np.isfinite(got[0]):
                return i, [], f"Position {bp + 1:,}: no value"
            where = f"{a + 1:,}" if b - a <= 1 else f"{a + 1:,}–{b:,}"
            ctrl = _sx.overlay_hover(self, t, a, b)
            if ctrl:
                return i, [], [f"Position {where}: {_fmt_value(float(got[0]))}", ctrl]
            return i, [], f"Position {where}: {_fmt_value(float(got[0]))}"
        if t.kind == gt.KIND_ANNOTATION:
            row = int((y - top) // self._row_h(t))
            hits = [it for it, r in t.fetch(m.ref_id, bp - slack, bp + slack + 1)
                    if r == row and r < self._shown_rows(t)]
        else:
            rows_top = top + self._aln_cov_band(t)
            if y < rows_top:
                # The bar is the max over the pixel, not one base: a single base
                # often sits in a dip and the tip never matches the gray you are on.
                a = int(self.bp_at(pos.x()))
                b = max(a + 1, int(self.bp_at(pos.x() + 2)))
                cov = t.coverage(m.ref_id, a, b, 1)
                depth = float(cov[0]) if cov is not None and len(cov) else 0.0
                return i, [], [f"Depth: {depth:,.0f}", f"Position: {bp + 1:,}"]
            # the same test as drawing: when the view is too wide for reads (only the
            # "Zoom in" note is drawn) there is nothing to hover
            span = self.visible_span()
            if span is None or not t.reads_visible(span[0], span[1]):
                return i, [], None
            dy = y - rows_top
            rh = self._row_h(t)
            # Already-loaded reads only: a hover must not decode BAM or drop the
            # region, which rebuilt every tile and flashed the tracks white.
            hits = [it for it, yoff in self._placed(
                        t, bp - slack, bp + slack + 1, shown_only=True, loaded_only=True)
                    if yoff is not None and yoff <= dy < yoff + rh]
        # the item under the pointer first, then the near ones
        hits.sort(key=lambda it: 0 if it.start <= bp < it.end else 1)
        return i, hits, None

    def track_hover_card(self, pos: QPointF) -> dict | None:
        """Figure-1 style card data: ``rows`` like the click popup, or None."""
        y = self._header_y(pos)
        if self.model is None or y is None or not self.in_header(pos):
            return None
        i = self.track_at_y(y)
        if i < 0:
            return None
        t = self.tracks[i]
        if pos.x() < self.label_w:
            # Name + path only: plain left-aligned lines (no "Path" label, not bold).
            return {"lines": [t.name, str(t.path)], "rows": [],
                    "track_name": "", "footer": None}
        if _is_gene_edit(t):
            # the editing track: its own card (who changed what), when it gives one
            rows_of = getattr(t, "hover_rows", None)
            if rows_of is None or not bool(self.ann_style().get("hover_info", True)):
                return None
            found = self.track_items_at(pos)
            rows = rows_of(found[1][0]) if found is not None and found[1] else None
            return {"rows": rows, "track_name": "", "footer": None} if rows else None
        # Display → "Show feature info on hover" covers reads, junctions, and genes.
        if not bool(self.ann_style().get("hover_info", True)):
            return None
        found = self.track_items_at(pos)
        if found is None:
            return None
        _i, hits, depth = found
        if depth:
            # Junction hover: key–value rows. Coverage: plain lines (Position / Depth).
            if isinstance(depth, list):
                if depth and isinstance(depth[0], (tuple, list)):
                    return {"rows": list(depth), "track_name": "", "footer": None}
                return {"lines": [str(x) for x in depth], "rows": [], "compact": True,
                        "track_name": "", "footer": None}
            return {"lines": [depth], "rows": [], "compact": True,
                    "track_name": "", "footer": None}
        if not hits:
            return None
        chrom = self.model.ref_id if self.model is not None else ""
        rows = style.details(hits[0], chrom=chrom)
        if len(hits) > 1:
            rows = list(rows) + [("Also here", f"{len(hits) - 1} more; click for details")]
        # Read details only — the BAM name made the hover card needlessly wide.
        return {"rows": rows, "track_name": "", "footer": "Click for details"}

    def track_tooltip(self, pos: QPointF) -> str | None:
        card = self.track_hover_card(pos)
        if card is None:
            return None
        parts = list(card.get("lines") or ())
        parts.extend(f"{k}\t{v}" for k, v in card.get("rows") or ())
        if card.get("footer"):
            parts.append(card["footer"])
        return "\n".join(parts)
    # ---------------------------------------------------------------- mouse: ruler, track order

    def _in_ruler(self, pos: QPointF) -> bool:
        if self.model is None or self.wrap_active() or pos.x() < self.label_w:
            return False
        y = self._header_y(pos)
        return y is not None and 0 <= y < self.RULER_ZONE

    RULER_ZONE = 24

    def tracks_mouse_press(self, event) -> bool:
        """Left button on the ruler starts a region selection; on a track name, a move.
        Genome browser: right-click or Shift+click on the ruler zooms out there."""
        if self.model is None:
            return False
        # click (details popup, drag, …) replaces the hover card
        if hasattr(self, "_hide_track_hover"):
            self._hide_track_hover()
        pos = event.position()
        if self.ruler_zoom_out_click(event):
            return True
        if event.button() != Qt.MouseButton.LeftButton:
            return False
        y = self._header_y(pos)
        if y is not None and self.in_header(pos):
            hit = QPointF(pos.x(), y)
            for k, t in enumerate(self.tracks):
                r = getattr(self, "_more_marks", {}).get(id(t))
                if r is not None and r.contains(hit) and self._hidden_rows(t) > 0:
                    self.expand_here(k)     # the "⋯ more rows" mark: all rows, here
                    return True
        browser = self.model.browser
        if self._in_ruler(pos) or (browser and pos.x() >= self.label_w and (
                getattr(self, "select_mode", False) or self._in_sequence_rows(pos))):
            # drag on the ruler, the sequence rows, or anywhere in select mode (S):
            # mark a region
            self.set_selected_track(None)   # click away: clear name-column selection
            self._ruler_drag = (pos.x(), pos.x())
            self.setFocus(Qt.FocusReason.MouseFocusReason)   # Enter / Esc for the selection
            return True
        # an exon edge wins over the track's bottom height line: a short gene track's
        # height latch used to cover the model and steal the left-right drag
        edge = self.gene_edge_at(pos) if event.button() == Qt.MouseButton.LeftButton else None
        if edge is not None and not _edit_modifier(event.modifiers()) and \
                edge[1] not in self.tracks[edge[0]].selected:
            edge = None              # an unselected transcript: Alt / Cmd + drag, or select first
        if edge is not None:
            self.set_selected_track(None)
            self._resize_hover = None
            i, tid, index, side = edge
            t = self.tracks[i]
            t.select(tid, exon=index)
            self.geneSelectionChanged.emit()
            _g, tr = t.doc.find(tid)
            self._gene_drag = {"i": i, "track": t, "tid": tid, "index": index,
                               "side": side, "pos": tr.exons[index][side == "end"],
                               "from": tr.exons[index][side == "end"]}
            span = self.visible_span()
            # an edge already on a boundary the evidence shows starts out snapped;
            # green for junction reads or a sharp coverage step; amber for models
            self._gene_drag["snapped"] = bool(
                span and self._gene_drag["from"] in self.evidence_edges(
                    *span, strand=tr.strand))
            self._gene_drag["reads"] = (
                self._gene_edge_read_support(tr, self._gene_drag["from"])
                if self._gene_drag["snapped"] else None)
            self._gene_drag["evidence_why"] = None
            if self._gene_drag["snapped"] and not self._gene_drag["reads"] \
                    and not self._sharp_step_at(self._gene_drag["from"]):
                self._gene_drag["evidence_why"] = self.snap_evidence_label(
                    self._gene_drag["from"], self._gene_drag)
            self._gene_drag["shown_kind"] = self._gene_drag_kind(self._gene_drag)
            self._gene_drag["shown_why"] = self._gene_drag.get("evidence_why")
            # left-right arrow, held as an app override so a tooltip cannot put
            # the pointer back while the exon edge is dragged
            self.viewport().unsetCursor()
            self._apply_resize_cursor(Qt.CursorShape.SizeHorCursor)
            self.viewport().update()
            return True
        # Name column first: a click selects; a drag past TRACK_DRAG_THRESH reorders.
        # Height resize is only from the data side of the rule — the latch used to
        # steal clicks on the legend / name and make selection feel dead.
        if browser and pos.x() < self.label_w and self._in_sequence_rows(pos):
            # the names of the sequence rows: highlighted like a track's
            self.set_selected_track(self.SEQUENCE_ROWS)
            return True
        if self.tracks and pos.x() < self.label_w and self.in_header(pos):
            y = self._header_y(pos)
            k = self.track_at_y(y) if y is not None else -1
            if k >= 0:
                # Drop slot stays unset until the pointer moves past the threshold,
                # so a click (or 1–2 px jitter) never flashes the full-width blue line.
                self._track_drag = k
                self._track_drag_mods = event.modifiers()
                self._track_drag_origin = QPointF(pos)
                self._track_drop = None
                self.setFocus(Qt.FocusReason.MouseFocusReason)
                mods = event.modifiers()
                add = bool(mods & (Qt.KeyboardModifier.ControlModifier
                                   | Qt.KeyboardModifier.MetaModifier
                                   | Qt.KeyboardModifier.AltModifier))
                extend = bool(mods & Qt.KeyboardModifier.ShiftModifier)
                # Select on press so the left accent appears immediately. A plain
                # press on one track of a multi-selection keeps the block until
                # release (so a drag can still move every selected track).
                selected = [i for i in self.selected_tracks if i >= 0]
                if add or extend or not (len(selected) > 1 and k in selected):
                    self.set_selected_track(k, add=add, extend=extend)
                return True
        k = self.resize_edge_at(pos)
        if k >= 0 and pos.x() >= self.label_w:
            # drag a track's bottom line to set its height (data area only)
            self.set_selected_track(None)
            self._track_resize = (k, pos.y(), self._rows_area_h(self.tracks[k]))
            self._apply_resize_cursor(True)
            return True
        if self.tracks and pos.x() >= self.label_w and self.in_header(pos):
            y = self._header_y(pos)
            if y is not None and self.track_at_y(y) >= 0:
                # drag the track body to pan (as in IGV); a click without moving
                # opens the item under the pointer. Clicking the data clears the
                # name-column selection (same idea as Esc).
                self.set_selected_track(None)
                self._body_press = (pos.x(), self._hpx(), False)
                return True
        # Empty chrome (below tracks, gaps): clear the name-column highlight.
        if self.selected_tracks:
            self.set_selected_track(None)
            return True
        return False

    def tracks_mouse_move(self, event) -> bool:
        pos = event.position()
        if self._gene_drag is not None:
            self._gene_drag_to(pos)
            return True
        if self._track_resize is not None:
            i, y0, h0 = self._track_resize
            # 2 px steps while dragging: fewer layout passes, still feels smooth
            new_h = max(MIN_ROWS_H, int(h0 + pos.y() - y0))
            new_h = max(MIN_ROWS_H, (new_h // 2) * 2)
            new_h = self._clamp_rows_height(self.tracks[i], new_h)
            if self.tracks[i].settings.get("height") != new_h:
                self.set_track_height(i, new_h, live=True)
            return True
        press = getattr(self, "_body_press", None)
        if press is not None:
            x0, h0, moved = press
            dx = pos.x() - x0
            if moved or abs(dx) > 3:
                import time

                self._interactive_at = time.monotonic()     # a drag: see _nav_sync_soon
                if not moved:
                    self.viewport().setCursor(Qt.CursorShape.ClosedHandCursor)
                    self._body_press = (x0, h0, True)
                self._set_hpx(h0 - dx)
            return True
        if self._ruler_drag is not None:
            x = max(float(self.label_w), min(pos.x(), float(self.viewport().width())))
            self._ruler_drag = (self._ruler_drag[0], x)
            self.viewport().update()
            return True
        if self._track_drag is not None:
            self._drag_pos = QPointF(pos)
            origin = getattr(self, "_track_drag_origin", None)
            if origin is not None and (
                    abs(pos.x() - origin.x()) < TRACK_DRAG_THRESH
                    and abs(pos.y() - origin.y()) < TRACK_DRAG_THRESH):
                return True                 # still a click: no drop line yet
            self._update_track_drop()
            if not getattr(self, "_autoscrolling", False):
                self._drag_autoscroll()
            return True
        return False

    def _update_track_drop(self) -> None:
        y = self._header_y(self._drag_pos)
        if y is not None:
            self._track_drop = self._drop_index(y)
            self.viewport().update()

    def _drag_autoscroll(self) -> None:
        """While a track name is dragged near the top or bottom edge, the page scrolls
        (faster the closer to the edge), so a track can pass a tall read track."""
        self._autoscrolling = False
        if self._track_drag is None:
            return
        y = self._drag_pos.y()
        h = self.viewport().height()
        edge = 40
        step = 0
        if y < edge:
            step = -int(4 + (edge - y) * 0.8)
        elif y > h - edge:
            step = int(4 + (y - (h - edge)) * 0.8)
        if not step:
            return
        v = self.verticalScrollBar()
        before = v.value()
        v.setValue(before + step)
        if v.value() != before:
            self._update_track_drop()
            from PySide6.QtCore import QTimer

            self._autoscrolling = True
            QTimer.singleShot(30, self._drag_autoscroll)

    def _select_mode_data_area(self, pos: QPointF) -> bool:
        """S held (vertical position line): the tracking data area, not the name
        column — same place a drag marks a region."""
        return (getattr(self, "select_mode", False)
                and self.model is not None and self.model.browser
                and not self.wrap_active()
                and pos.x() >= self.label_w
                and not self._in_ruler(pos))

    def ruler_zoom_out_click(self, event) -> bool:
        """Right-click (a two-finger click on a trackpad) on the genome browser's
        ruler: back one stop in the view history (zoom out 2x when there is none).
        Shift + click: zoom out, keeping the clicked place under the mouse.

        With S held, right-click anywhere on the tracking display does the same
        as on the position scale (ruler).

        The fallback zoom-out does not push history, so another right-click zooms
        out again instead of jumping back to the view that was just left."""
        m = self.model
        pos = event.position()
        if m is None or not m.browser:
            return False
        in_ruler = self._in_ruler(pos)
        if not (in_ruler or self._select_mode_data_area(pos)):
            return False
        right = event.button() == Qt.MouseButton.RightButton
        # Shift+click zoom-out stays ruler-only (tracks use Shift for selection)
        shift = (in_ruler and event.button() == Qt.MouseButton.LeftButton
                 and event.modifiers() & Qt.KeyboardModifier.ShiftModifier)
        if not (right or shift):
            return False
        back = getattr(self, "back_to_previous_view", None)
        if right and back is not None and back():
            return True
        self._restoring_view = True
        try:
            self.zoom(0.5, pos.x())
        finally:
            self._restoring_view = False
        return True

    def ruler_double_click(self, pos: QPointF) -> bool:
        """Double-click on the genome browser's ruler: zoom to the bases there.

        With S held, double-click anywhere on the tracking display does the same."""
        m = self.model
        if m is None or not m.browser:
            return False
        if not (self._in_ruler(pos) or self._select_mode_data_area(pos)):
            return False
        self._ruler_drag = None
        bp = max(0, min(m.length - 1, self.bp_at(pos.x())))
        self.set_region_selection(bp, bp + 1)
        self.show_base(bp, zoom_to_letters=True)
        return True

    def _more_mark_at(self, pos: QPointF) -> bool:
        """Whether ``pos`` (viewport) is on a "⋯ N more rows" pill."""
        marks = getattr(self, "_more_marks", None)
        if not marks or not self.tracks or not self.in_header(pos):
            return False
        y = self._header_y(pos)
        if y is None:
            return False
        hit = QPointF(float(pos.x()), float(y))
        for t in self.tracks:
            r = marks.get(id(t))
            if r is not None and r.contains(hit) and self._hidden_rows(t) > 0:
                return True
        return False

    def tracks_hover_cursor(self, pos: QPointF):
        """Cursor hint: hand on "more rows", up-down on a track's bottom line,
        left-right on an exon edge. None elsewhere, so the arrow stays (the ruler
        is still dragged to zoom and names to reorder)."""
        from PySide6.QtWidgets import QApplication

        # The pill sits on the height line; the resize cursor used to cover the click.
        if self._more_mark_at(pos):
            self._resize_hover = None
            return Qt.CursorShape.PointingHandCursor
        # exon edges before the height line: a short gene track's bottom grab used to
        # cover the model, so the pointer never became the left-right arrow
        edge = self.gene_edge_at(pos)
        if edge is not None and (edge[1] in self.tracks[edge[0]].selected
                                 or _edit_modifier(QApplication.keyboardModifiers())):
            self._resize_hover = None
            return Qt.CursorShape.SizeHorCursor
        # Only where a press really starts the drag (gene_edge_at above): the green
        # guides crossing BAM / other tracks keep the plain arrow (qian).
        # height latch: data side only (name column is for select / reorder)
        if pos.x() >= self.label_w and self.resize_edge_at(pos) >= 0:
            return Qt.CursorShape.SplitVCursor
        if getattr(self, "select_mode", False) and pos.x() >= self.label_w:
            return Qt.CursorShape.CrossCursor
        return None

    def _selected_exon_edge_x(self, x: float):
        """Nearest selected exon edge within ``GENE_EDGE_GRAB`` of ``x``, or None."""
        best = None
        for t in self.tracks:
            if not _is_gene_edit(t) or not t.selected:
                continue
            for tid in t.selected:
                found = t.doc.find(tid)
                if found is None:
                    continue
                _g, tr = found
                for s, e in tr.exons:
                    for edge in (s, e):
                        d = abs(self.x_of(edge) - x)
                        if d <= GENE_EDGE_GRAB and (best is None or d < best):
                            best = d
        return best

    def tracks_mouse_release(self, event) -> bool:
        drag = self._gene_drag
        if drag is not None:
            self._gene_drag = None
            self.viewport().unsetCursor()
            self.viewport().update()
            hint = self.tracks_hover_cursor(event.position())
            if hint in (Qt.CursorShape.SplitVCursor,
                        Qt.CursorShape.SizeHorCursor,
                        Qt.CursorShape.SplitHCursor):
                self._apply_resize_cursor(
                    True if hint == Qt.CursorShape.SplitVCursor else hint)
            else:
                self._apply_resize_cursor(False)
            if drag["pos"] != drag["from"]:
                self.geneEdgeMoved.emit(drag["i"], drag["tid"], drag["index"], drag["side"],
                                        drag["pos"])
            return True
        if self._track_resize is not None:
            self._track_resize = None
            # keep SplitV if the pointer is still on the line; otherwise drop it
            self._apply_resize_cursor(self.resize_edge_at(event.position()) >= 0)
            # rows were drawn during the drag; do not wipe the tile cache
            self.viewport().update()
            self.tracksReordered.emit()     # the panel remembers the tracks' settings
            return True
        press = getattr(self, "_body_press", None)
        if press is not None:
            self._body_press = None
            if press[2]:
                self.viewport().unsetCursor()
                self._interactive_at = 0.0
                self.viewChanged.emit()         # where the drag stopped, at once
            else:
                # a click (no drag) in the tracks: the marked region goes away (kept
                # a moment: the second click of a double-click zooms to it)
                if getattr(self, "region_sel", None) is not None:
                    import time

                    self._sel_cleared = (self.region_sel, time.monotonic())
                    self.set_region_selection(None)
                found = self.track_items_at(event.position())
                if found is not None and _is_gene_edit(self.tracks[found[0]]):
                    self._gene_click(found[0], self.tracks[found[0]], found[1], event)
                elif found is not None and found[1]:
                    self.trackItemClicked.emit(found[0], found[1][0],
                                               event.globalPosition().toPoint())
            return True
        if self._ruler_drag is not None:
            x0, x1 = sorted(self._ruler_drag)
            self._ruler_drag = None
            if x1 - x0 >= 4:
                m = self.model
                a = max(0, self.bp_at(x0))
                b = min(m.length, max(a + 1, self.bp_at(x1)))
                if getattr(self, "sel_chip_off", False):
                    # genome browser: the region stays marked; Select zooms there
                    self.set_region_selection(a, b)
                else:
                    self.set_region_selection(None)
                    self.show_range(a, b)
            elif getattr(self, "sel_chip_off", False) and self.model is not None:
                # genome browser: a click clears a marked region; with none marked,
                # it marks one position (zooming keeps it in place)
                sel = getattr(self, "region_sel", None)
                if sel is not None and sel[1] - sel[0] > 1:
                    self.set_region_selection(None)
                else:
                    bp = max(0, min(self.model.length - 1, self.bp_at(x0)))
                    self.set_region_selection(bp, bp + 1)
            else:
                self.set_region_selection(None)
            self.viewport().update()
            return True
        if self._track_drag is not None:
            src, dst = self._track_drag, self._track_drop
            mods = getattr(self, "_track_drag_mods", Qt.KeyboardModifier.NoModifier)
            self._track_drag = self._track_drop = None
            self._track_drag_origin = None
            self._track_drag_mods = Qt.KeyboardModifier.NoModifier
            self.viewport().unsetCursor()
            selected = [k for k in self.selected_tracks if 0 <= k < len(self.tracks)]
            multi = len(selected) > 1 and src in selected
            # dst stays None until the press moves past TRACK_DRAG_THRESH (no blue line)
            if dst is None or dst in (src, src + 1):
                # a click without moving selects the track (no name-column tint);
                # Cmd / Ctrl adds to the selection, Shift extends a range; menu on right-click.
                # A plain click inside a multi-selection selects only the clicked track.
                # Cmd / Ctrl / Alt and Shift were applied on press; applying them
                # again here toggled the track back off and moved the Shift range
                if not (mods & (Qt.KeyboardModifier.ControlModifier
                                | Qt.KeyboardModifier.MetaModifier
                                | Qt.KeyboardModifier.AltModifier
                                | Qt.KeyboardModifier.ShiftModifier)):
                    self.set_selected_track(src)
                return True
            if dst is not None:
                # dst is an insertion slot 0..n (before that track, or n = end).
                if multi:
                    self.move_tracks_block(selected, dst)
                else:
                    self.move_track(src, dst - 1 if dst > src else dst)
            self.viewport().update()
            return True
        return False

    # ---------------------------------------------------------------- region selection

    def set_region_selection(self, a: int | None, b: int | None = None) -> None:
        """Select [a, b) on the reference (None clears it). It is drawn as a band
        over every track, with a small bar to zoom there."""
        self.region_sel = None if a is None or b is None or b <= a else (int(a), int(b))
        self._place_sel_chip()
        self.viewport().update()
        if hasattr(self, "regionSelectionChanged"):
            self.regionSelectionChanged.emit()

    def tracks_key_release(self, event) -> bool:
        """S let go: the line goes; a region marked meanwhile stays, for the next S."""
        if event.key() == Qt.Key.Key_S and not event.isAutoRepeat() and \
                getattr(self, "select_mode", False):
            self.set_select_mode(False)
            return True
        return False

    def set_select_mode(self, on: bool) -> None:
        self.select_mode = bool(on)
        vp = self.viewport()
        if on:
            vp.setCursor(Qt.CursorShape.CrossCursor)
            pos = vp.mapFromGlobal(QCursor.pos())
            if vp.rect().contains(pos) and pos.x() >= self.label_w:
                self.set_ruler_hover(float(pos.x()))
        else:
            vp.unsetCursor()
            self.set_ruler_hover(None)
        vp.update()

    def go_to_selection(self) -> None:
        sel = self.region_sel
        if sel is not None:
            self.set_region_selection(None)
            self.show_range(*sel)

    def _sel_chip_widget(self):
        if self._sel_chip is None:
            self._sel_chip = _RegionChip(self)
        return self._sel_chip

    def _place_sel_chip(self) -> None:
        sel, m = self.region_sel, self.model
        if sel is None or m is None or self.wrap_active() or getattr(self, "sel_chip_off", False):
            if self._sel_chip is not None:
                self._sel_chip.hide()
            return
        chip = self._sel_chip_widget()
        chip.set_region(m.ref_id, *sel)
        vp = self.viewport()
        x0, x1 = self.x_of(sel[0]), self.x_of(sel[1])
        lo, hi = float(self.label_w) + 4, float(vp.width()) - chip.width() - 4
        x = min(max((x0 + x1) / 2 - chip.width() / 2, lo), max(lo, hi))
        y = self.RULER_ZONE + 4          # the ruler stays pinned in the genome browser
        y = max(2, y)
        from PySide6.QtCore import QPoint

        target = QPoint(int(x), int(y))
        if chip.pos() != target:
            chip.move(target)
        if not chip.isVisible():
            chip.show()
            chip.raise_()

    def tracks_key_press(self, event) -> bool:
        if event.key() == Qt.Key.Key_B and not event.modifiers() and \
                self.model is not None and self.model.browser:
            self.bookmarkRequested.emit()
            return True
        if event.key() in (Qt.Key.Key_Delete, Qt.Key.Key_Backspace) and \
                not event.modifiers():
            idxs = [i for i in self.selected_tracks if i >= 0]
            if idxs:
                sig = getattr(self, "tracksRemoveRequested", None)
                if sig is not None:
                    sig.emit(idxs)
                else:
                    self.remove_tracks(idxs)
                return True
        if event.key() == Qt.Key.Key_Escape and self.selected_tracks and \
                self.region_sel is None:
            self.set_selected_track(None)
            return True
        if event.key() == Qt.Key.Key_Escape and self.region_sel is not None:
            self.set_region_selection(None)
            return True
        if event.key() == Qt.Key.Key_S and not event.modifiers() and \
                self.model is not None and self.model.browser:
            if event.isAutoRepeat():
                return True                 # S held down: one press, not a stream of them
            sel = self.region_sel
            if sel and sel[1] - sel[0] > 1:
                self.set_select_mode(False)
                self.go_to_selection()      # a region is marked: S zooms there
            else:
                # nothing marked: while S is held the position line follows the mouse
                # over every track and a drag marks a region (released: line gone)
                self.set_select_mode(True)
            return True
        if event.key() == Qt.Key.Key_Escape and getattr(self, "select_mode", False):
            self.set_select_mode(False)
            return True
        if event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter) and self.region_sel:
            self.go_to_selection()
            return True
        return False

    def _paint_region_selection(self, p: QPainter, h: float) -> None:
        sel = self.region_sel
        if sel is None or self.model is None:
            return
        x0, x1 = self.x_of(sel[0]), self.x_of(sel[1])
        w = self.viewport().width()
        if x1 < self.label_w or x0 > w:
            return
        x0, x1 = max(x0, float(self.label_w)), min(x1, float(w))
        p.setClipping(False)
        p.fillRect(QRectF(x0, 0, max(1.0, x1 - x0), h), _SEL_FILL)
        p.fillRect(QRectF(x0, 0, max(1.0, x1 - x0), 3), _SEL_EDGE)
        p.setPen(QPen(_SEL_EDGE, 1))
        p.drawLine(QPointF(x0, 0), QPointF(x0, h))
        p.drawLine(QPointF(x1, 0), QPointF(x1, h))

    def set_menu_track(self, index: int | None) -> None:
        """Highlight the track whose menu is open (None: no highlight)."""
        if getattr(self, "menu_track", None) != index:
            self.menu_track = index
            self.viewport().update()

    def set_selected_track(self, index: int | None, *, add: bool = False,
                           extend: bool = False) -> None:
        """Select a track name (for Delete / move / multi-select). ``add`` (Cmd / Ctrl)
        toggles it in the selection; ``extend`` (Shift) selects the range from the
        primary selection to ``index``. None clears it. A plain selection washes the
        name column lightly (not a left bar or top line); the menu tint is stronger."""
        if index is None:
            new: list[int] = []
        elif index == self.SEQUENCE_ROWS:
            new = [self.SEQUENCE_ROWS]
        elif add and not extend:
            cur = [i for i in self.selected_tracks if i >= 0]
            new = [i for i in cur if i != index] if index in cur else cur + [index]
        elif extend:
            # Shift: the range from the last track clicked without Shift (either way)
            anchor = getattr(self, "_track_anchor", None)
            if anchor is None or anchor < 0 or anchor >= len(self.tracks):
                anchor = next((i for i in self.selected_tracks if i >= 0), index)
            lo, hi = sorted((anchor, index))
            new = list(range(lo, hi + 1))
        else:
            new = [index]
        if not extend:
            self._track_anchor = index if index is not None and index >= 0 else None
        if new != self.selected_tracks:
            self.selected_tracks = new
            self.viewport().update()

    SEQUENCE_ROWS = -1      # selected_track for the reference / reverse complement /
                            # translation rows
    NAME_SEL_ALPHA = 30     # soft name-column wash when selected (menu uses 45)

    def _name_column_band(self, k: int) -> tuple[float, float] | None:
        """Page y-range ``(y0, y1)`` for a name-column highlight, or None if hidden."""
        spans = getattr(self, "_extra_spans", [])
        pinned = getattr(self, "_pinned_pass", False)
        only = getattr(self, "_frozen_pin_i", None)
        m = self.model
        floor = 0.0
        if not pinned and m is not None and m.browser and not self.wrap_active():
            v = self.verticalScrollBar().value()
            if v > 0:
                floor = v + self.browser_pinned_h()
        if k == self.SEQUENCE_ROWS:
            got = self._sequence_rows_span()
            if got is None or (floor and not pinned):
                return None
            top, hh = got
        elif only is not None:
            if k != only or not 0 <= k < len(spans):
                return None
            top, hh = spans[k]
        elif not 0 <= k < len(spans) or pinned:
            return None
        else:
            top, hh = spans[k]
        y0, y1 = max(top, floor), top + hh - 1
        return (y0, y1) if y1 > y0 else None

    def _paint_selected_track_names(self, p: QPainter) -> None:
        """Soft wash over the whole name column of selected tracks — not a left
        accent bar and not a top drop line."""
        if not self.selected_tracks:
            return
        fill = QColor("#3d7be0")
        fill.setAlpha(self.NAME_SEL_ALPHA)
        p.save()
        p.setClipping(False)
        for k in self.selected_tracks:
            band = self._name_column_band(k)
            if band is None:
                continue
            y0, y1 = band
            p.fillRect(QRectF(0, y0, self.label_w - 1, y1 - y0), fill)
        p.restore()

    def _paint_menu_track(self, p: QPainter) -> None:
        """Name-column selection wash, then a stronger tint while a track menu is
        open. While tracks scroll under the pinned ruler, highlights stay below
        it (the pinned pass draws stuck frozen tracks)."""
        self._paint_selected_track_names(p)
        menu = getattr(self, "menu_track", None)
        if menu is None:
            return
        band = self._name_column_band(menu)
        if band is None:
            return
        y0, y1 = band
        fill = QColor("#3d7be0")
        fill.setAlpha(45)
        p.save()
        p.setClipping(False)
        p.fillRect(QRectF(0, y0, self.label_w - 1, y1 - y0), fill)
        p.restore()

    def _paint_bookmarks(self, p: QPainter, h: float) -> None:
        """Bookmarks of this sequence: a flag with the name on the ruler and a dashed
        line (a light band for a region) down through the tracks."""
        flags = getattr(self, "bookmark_flags", None)
        if not flags or self.model is None:
            return
        w = self.viewport().width()
        f = QFont(p.font())
        f.setPointSize(8)
        f.setBold(True)
        fm = QFontMetrics(f)
        p.save()
        p.setClipRect(QRectF(self.label_w, 0, w - self.label_w, h))
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        for a, b, name, color in flags:
            x0, x1 = self.x_of(a), self.x_of(b)
            if x1 < self.label_w - 200 or x0 > w:
                continue
            c = QColor(color)
            # only the ruler is marked: the tracks below stay as they are
            rz = float(self.RULER_ZONE)
            if x1 - x0 >= 3:
                band = QColor(c)
                band.setAlpha(40)
                p.fillRect(QRectF(x0, 0, x1 - x0, rz), band)
            p.setPen(QPen(c, 1, Qt.PenStyle.DashLine))
            p.drawLine(QPointF(x0, 0), QPointF(x0, rz))
            if x1 - x0 >= 3:
                p.drawLine(QPointF(x1, 0), QPointF(x1, rz))
            text = fm.elidedText(name, Qt.TextElideMode.ElideRight, 160)
            tw = fm.horizontalAdvance(text) + 16
            from PySide6.QtGui import QPolygonF

            flag = QPolygonF([QPointF(x0, 1), QPointF(x0 + tw, 1), QPointF(x0 + tw - 5, 8.5),
                              QPointF(x0 + tw, 16), QPointF(x0, 16)])
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(c)
            p.drawPolygon(flag)
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.setPen(QColor("#ffffff"))
            p.setFont(f)
            p.drawText(QRectF(x0 + 5, 1, tw - 10, 15),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, text)
        p.restore()

    def _paint_ruler_edges(self, p: QPainter, x0: float, x1: float, a: int, b: int) -> None:
        """A region on the ruler: its first and last position in tags just outside the
        edges, over the tick numbers there; one position: a single tag on it."""
        if b <= a:
            self._paint_ruler_tags(p, [(x0, f"{a:,}", 0)])
            return
        self._paint_ruler_tags(p, [(x0, f"{a:,}", -1), (x1, f"{b:,}", 1)])

    def _paint_ruler_tags(self, p: QPainter, tags) -> None:
        """Position tags on the ruler's number row: blue text on white with a blue
        edge. Each tag is (x, text, side): -1 ends at x, 1 starts at x, 0 centred."""
        w = self.viewport().width()
        f = QFont(p.font())
        f.setPointSize(8)
        f.setBold(True)
        fm = QFontMetrics(f)
        p.save()
        p.setClipRect(QRectF(self.label_w, 0, w - self.label_w, self.RULER_ZONE))
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setFont(f)
        blue = QColor(_pal.pick("#1f5fbf", "#8fb4f5"))
        for x, text, side in tags:
            tw = fm.horizontalAdvance(text) + 10
            left = x - tw if side < 0 else x if side > 0 else x - tw / 2
            box = QRectF(left, 2, tw, 15)
            p.setPen(QPen(blue, 1))
            p.setBrush(QColor(_pal.pick("#ffffff", "#2b2d31")))
            p.drawRoundedRect(box.adjusted(0.5, 0.5, -0.5, -0.5), 4, 4)
            p.setPen(blue)
            p.drawText(box, Qt.AlignmentFlag.AlignCenter, text)
        p.restore()

    def set_ruler_hover(self, x: float | None) -> None:
        """Genome browser: the position under the mouse on the ruler, shown as a tag
        there with a line down through the tracks (None hides them)."""
        if getattr(self, "_ruler_hover", None) != x:
            self._ruler_hover = x
            self.viewport().update()

    def _paint_ruler_hover(self, p: QPainter, h: float) -> None:
        x = getattr(self, "_ruler_hover", None)
        m = self.model
        if x is None or m is None or self._ruler_drag is not None:
            return
        bp = max(0, min(m.length - 1, self.bp_at(x)))
        p.save()
        p.setClipping(False)
        p.setPen(QPen(_SEL_EDGE, 1))
        p.drawLine(QPointF(x, 0), QPointF(x, h))      # through every track
        p.restore()
        self._paint_ruler_tags(p, [(x, f"{bp + 1:,}", 0)])

    def _paint_lines_through(self, p: QPainter, y0: float, y1: float) -> None:
        """The vertical lines that run through every track, drawn again from ``y0``
        to ``y1`` (viewport y): over the frozen tracks pinned at the top, which are
        painted after the page. Hover position, selected-transcript edges, the
        dragged-edge guide, the marked column and the ruler selection."""
        m = self.model
        if m is None:
            return
        w = self.viewport().width()
        lw = float(self.label_w)
        sel = self.region_sel
        if sel is not None:
            x0, x1 = max(self.x_of(sel[0]), lw), min(self.x_of(sel[1]), float(w))
            if x1 >= x0:
                p.fillRect(QRectF(x0, y0, max(1.0, x1 - x0), y1 - y0), _SEL_FILL)
                p.setPen(QPen(_SEL_EDGE, 1))
                p.drawLine(QPointF(x0, y0), QPointF(x0, y1))
                p.drawLine(QPointF(x1, y0), QPointF(x1, y1))
        mark = getattr(self, "mark_bp", None)
        if mark is not None:
            x = self.x_of(mark)
            col = QRectF(x, y0, max(2.0, self.ppb), y1 - y0)
            p.fillRect(col, QColor(31, 95, 191, 28))
            p.setPen(QPen(_SEL_EDGE, 1))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawRect(col)
        p.save()
        p.translate(0, y0)
        self._paint_match_lines(p, y1 - y0)
        self._paint_gene_guide(p, y1 - y0)
        p.restore()
        x = getattr(self, "_ruler_hover", None)
        if x is not None and self._ruler_drag is None and x >= lw:
            p.setPen(QPen(_SEL_EDGE, 1))
            p.drawLine(QPointF(x, y0), QPointF(x, y1))

    def _gene_guide_x(self) -> float | None:
        d = self._gene_drag
        return None if d is None or self.model is None else self.x_of(d["pos"])

    def edge_verdicts(self, a: int, b: int, minor: bool = False) -> dict:
        """For every exon edge of the selected transcript: True (green vertical bar /
        guide) only when that edge is an allowed splice boundary (GT–AG by default;
        GC–AG / AT–AC if ticked in the Gene editor). False (red) for other internal
        edges; None (grey) for the transcript's outer ends. RNA support does not
        affect this — it colours the intron connection line green when reads splice
        there (even for a wrong site), and leaves that line uncoloured when no
        alignment track is loaded."""
        tr = track = None
        for t in self.tracks:
            if _is_gene_edit(t) and t.selected and t.selected[0] in t.doc.tx_gene:
                track, tr = t, t.doc.find(t.selected[0])[1]
                break
        if tr is None:
            return {}
        canonical: set = set()
        alt: set = set()        # ``minor``: GC-AG / AT-AC sites not ticked, "minor"
        fetch = self._reference_bases()
        if fetch is not None:
            from editbrowser.backends import gene_models as gm

            for site in self._splice_sites_of(track, tr, fetch):
                if site.canonical:
                    canonical.update((site.start, site.end))
                elif minor and gm.is_minor_site(site.donor, site.acceptor):
                    alt.update((site.start, site.end))
        out: dict[int, bool | None] = {}
        for x in (v for s, e in tr.exons for v in (s, e)):
            if x in canonical:
                out[x] = True
            elif x in alt and x not in (tr.start, tr.end):
                out[x] = "minor"
            else:
                out[x] = None if x in (tr.start, tr.end) else False
        return out

    def selected_exon_edges(self) -> list[int]:
        """Exon edges of the transcript selected on an editing track (none: [])."""
        for t in self.tracks:
            if _is_gene_edit(t) and t.selected and t.selected[0] in t.doc.tx_gene:
                _g, tr = t.doc.find(t.selected[0])
                return [x for s, e in tr.exons for x in (s, e)]
        return []

    def _paint_match_lines(self, p: QPainter, h: float) -> None:
        """Every exon edge of the selected transcript gets a faint line down through
        every track: green on an allowed splice boundary, red on other internal
        edges, grey on the outer ends."""
        m = self.model
        span = self.visible_span() if m is not None else None
        edges = self.selected_exon_edges()
        if not edges or span is None or span[1] - span[0] > MATCH_SPAN \
                or self._gene_drag is not None:
            return
        verdicts = self.edge_verdicts(*span, minor=True)
        good = QColor(GENE_MATCH)
        good.setAlpha(150)
        bad = QColor(GENE_PROBLEM)
        bad.setAlpha(170)
        p.save()
        p.setClipping(False)
        neutral = QColor(128, 128, 128, 140)
        alt = QColor(GENE_MINOR)
        alt.setAlpha(190)
        # the two edges of the intron picked in the Curate panel: twice as wide
        focus = getattr(self, "focus_edges", None) or ()
        for e, ok in verdicts.items():
            if not span[0] <= e <= span[1]:
                continue
            # an alternative site (□ GC-AG / AT-AC): violet like its □, not red (qian)
            p.setPen(QPen(neutral if ok is None else alt if ok == "minor" else
                          good if ok else bad,
                          2 if e in focus else 1, Qt.PenStyle.DashLine))
            x = self.x_of(e)
            if x >= self.label_w:
                p.drawLine(QPointF(x, 0), QPointF(x, h))
        p.restore()

    def _paint_gene_guide(self, p: QPainter, h: float) -> None:
        """While an exon edge is dragged: a line through every track (ruler, reads,
        other annotations) at the new edge, to line it up with the evidence.
        Green when spliced reads or a sharp coverage step use that edge; amber when
        snapped to an annotation / isoform; red when free."""
        x = self._gene_guide_x()
        if x is None or x < self.label_w:
            return
        p.save()
        p.setClipping(False)
        kind = self._gene_drag_kind(self._gene_drag) if self._gene_drag else "free"
        if kind in ("reads", "step"):
            p.setPen(QPen(GENE_MATCH, 2))
        elif kind == "evidence":
            p.setPen(QPen(GENE_EVIDENCE, 2))
        else:
            p.setPen(QPen(GENE_PROBLEM, 1))
        p.drawLine(QPointF(x, 0), QPointF(x, h))
        p.restore()

    def _drop_index(self, y: float) -> int:
        """Insertion slot (0..n) for header y: before the track whose middle is below y."""
        for i, (top, h) in enumerate(self._extra_spans):
            if y < top + h / 2:
                return i
        return len(self._extra_spans)

    def _paint_drag_overlay(self, p: QPainter) -> None:
        """Selected ruler region, or where a dragged track would land."""
        h = self.viewport().height() + self.verticalScrollBar().value()
        self._paint_menu_track(p)
        self._paint_bookmarks(p, h)
        self._paint_region_selection(p, h)
        sel = self.region_sel
        if sel is not None and self._ruler_drag is None and self.model is not None \
                and self.model.browser:
            self._paint_ruler_edges(p, self.x_of(sel[0]), self.x_of(sel[1]), sel[0] + 1,
                                    sel[1] if sel[1] - sel[0] > 1 else sel[0] + 1)
        self._paint_ruler_hover(p, h)
        self._paint_match_lines(p, h)
        self._paint_gene_guide(p, h)
        if self._ruler_drag is not None:
            x0, x1 = sorted(self._ruler_drag)
            p.setClipping(False)
            p.fillRect(QRectF(x0, 0, max(1.0, x1 - x0), h), QColor(31, 95, 191, 40))
            p.setPen(QPen(QColor(_pal.pick("#1f5fbf", "#6f9ef0")), 1))
            p.drawLine(QPointF(x0, 0), QPointF(x0, h))
            p.drawLine(QPointF(x1, 0), QPointF(x1, h))
            if self.model is not None and x1 - x0 >= 4:
                a, b = max(0, self.bp_at(x0)), self.bp_at(x1)
                self._paint_ruler_edges(p, x0, x1, a + 1, b)
        if self._track_drag is not None and self._track_drop is not None and \
                self._extra_spans and not getattr(self, "_pinned_pass", False):
            # (once: the pinned rows' pass paints in unscrolled page y, so a second
            # line showed a few pixels off, through a track's name; qian 2026-12-09)
            spans = self._extra_spans
            k = self._track_drop
            y = spans[k][0] if k < len(spans) else spans[-1][0] + spans[-1][1]
            p.setClipping(False)
            moving = [i for i in self.selected_tracks
                      if 0 <= i < len(spans) and self._track_drag in self.selected_tracks]
            if len(moving) < 2:
                moving = [self._track_drag]
            for i in moving:
                top, hh = spans[i]
                p.fillRect(QRectF(0, top, self.label_w - 1, hh - 1), QColor(31, 95, 191, 25))
            # in the gap between the tracks, above the next one's name
            p.fillRect(QRectF(0, y - 3, self.viewport().width(), 2.5),
                       QColor(_pal.pick("#1f5fbf", "#6f9ef0")))


class _RegionChip(QWidget):
    """Floating bar over a ruler selection: where it is, Go (zoom there) and ×."""

    def __init__(self, canvas) -> None:
        from PySide6.QtWidgets import QHBoxLayout, QLabel, QToolButton

        super().__init__(canvas.viewport())
        self.canvas = canvas
        self.setObjectName("regionChip")
        self.setAttribute(Qt.WidgetAttribute.WA_StyledBackground, True)
        self.setStyleSheet(
            "#regionChip { background: #1f5fbf; border-radius: 5px; }"
            "#regionChip QLabel { color: white; padding: 0 2px; }"
            "#regionChip QToolButton { color: white; border: none; padding: 1px 7px;"
            " border-radius: 4px; font-weight: 600; }"
            "#regionChip QToolButton:hover { background: rgba(255,255,255,0.22); }"
            "#regionChip QToolButton#goButton { background: white; color: #1f5fbf; }"
            "#regionChip QToolButton#goButton:hover { background: #e6eefb; }")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(8, 3, 4, 3)
        lay.setSpacing(6)
        self.label = QLabel(self)
        lay.addWidget(self.label)
        self.go = QToolButton(self)
        self.go.setObjectName("goButton")
        self.go.setText("Go")
        self.go.setToolTip("Zoom to the selected region (Enter)")
        self.go.clicked.connect(canvas.go_to_selection)
        lay.addWidget(self.go)
        self.clear = QToolButton(self)
        self.clear.setText("×")
        self.clear.setToolTip("Clear the selection (Esc)")
        self.clear.clicked.connect(lambda: canvas.set_region_selection(None))
        lay.addWidget(self.clear)
        self.setCursor(Qt.CursorShape.ArrowCursor)

    def set_region(self, chrom: str, a: int, b: int) -> None:
        n = b - a
        size = f"{n / 1e6:.2f} Mb" if n >= 1e6 else f"{n / 1e3:.1f} kb" if n >= 1e3 \
            else f"{n} bp"
        text = f"{chrom}:{a + 1:,}–{b:,} ({size})"
        if self.label.text() != text:
            self.label.setText(text)
            self.adjustSize()


ONLINE = "Online"        # the name cell's word for a track read from the web
# its ink: the blue of the Online side tab, so the word stands out from the grey note
# (qian 2026-12-18); a lighter blue in dark mode. Blue reads in both colour schemes.
ONLINE_INK = ("#1f6fcc", "#6aa8ef")


def online_ink() -> QColor:
    """The colour "Online" is written in (light or dark page, read at paint time)."""
    return QColor(_pal.pick(*ONLINE_INK))


def _is_online(t) -> bool:
    """A track read from a web address (not a file on this computer)."""
    try:
        if getattr(t, "web", None) is not None or (getattr(t, "settings", None) or {}).get("url"):
            return True
        hit = getattr(t, "_online_path", None)
        if hit is None or hit[0] != str(t.path):
            from editbrowser.backends import web_files as wf

            hit = (str(t.path), bool(wf.is_web_path(t.path)))
            try:
                t._online_path = hit
            except Exception:  # noqa: BLE001 - a track without a __dict__
                pass
        return hit[1]
    except Exception:  # noqa: BLE001 - only a label
        return False
