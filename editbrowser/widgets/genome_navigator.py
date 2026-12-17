"""Genome Browser navigation: the right-hand rail (every chromosome, bookmarks with
notes, recent places), the breadcrumb bar (back / forward, chromosome › range › gene)
and the history behind back / forward.

The rail and the bar only show and ask; ContigViewPanel moves the view."""

from __future__ import annotations

import time
from dataclasses import asdict, dataclass, field

from PySide6.QtCore import QPointF, QRectF, QSize, Qt, QTimer, Signal
from PySide6.QtGui import (QActionGroup, QColor, QCursor, QFont, QFontMetrics, QIcon, QPainter,
                           QPen, QPixmap)
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QColorDialog,
    QComboBox,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMenu,
    QScrollArea,
    QSizePolicy,
    QSpacerItem,
    QSpinBox,
    QStackedWidget,
    QStyle,
    QStyleOptionComboBox,
    QStyleOptionToolButton,
    QStylePainter,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from editbrowser.widgets.side_tab_icons import draw_tab_glyph, tab_color, tab_glyph

BOOKMARK_COLORS = ("#d9534f", "#6f5bd3", "#2a9d8f", "#e08a2c", "#3d7be0")
MAX_RECENT = 12
MAX_HISTORY = 100
SORT_FILE, SORT_NAME, SORT_LENGTH, SORT_DENSITY = "file", "name", "length", "density"
SORT_CHOICES = (("File order", SORT_FILE), ("Name", SORT_NAME),
                ("Longest", SORT_LENGTH), ("Most features", SORT_DENSITY))
BM_SORT_ADDED, BM_SORT_NAME, BM_SORT_POSITION, BM_SORT_COLOR = (
    "added", "name", "position", "color")
BM_SORT_CHOICES = (("Added order", BM_SORT_ADDED), ("Name", BM_SORT_NAME),
                   ("Position", BM_SORT_POSITION), ("Colour", BM_SORT_COLOR))
FIND_LIMIT = 200          # results listed in the Find section
FIND_MIN_CHARS = 2        # don't search while the first letter is still being typed
FIND_DEBOUNCE_MS = 450    # wait after typing before searching
TRACK_HOVER_DELAY_MS = 550  # Tracks list tip: wait before showing (less twitchy)


def natural_key(name: str) -> list:
    """scaffold_2 before scaffold_10: digits compare as numbers."""
    import re

    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", name)]


DEFAULT_JUMP_BP = 20_000      # width shown after a click when the view was a whole sequence
RAIL_W = 290            # the rail's default width
RAIL_MIN_W = 200        # and never narrower than this
RAIL_FIELD_H = 22       # combo / filter height (match Display spin boxes)
# Nested list viewports (Genome / Tracks / Bookmarks / Find): same idea as the
# chromosome map — a short inner scroll stays smooth; the outer rail only moves
# section chrome, not hundreds of rows.
RAIL_LIST_ROWS = 10
TRACK_LIST_ROWS = 50     # tracks shown before the Tracks list scrolls
TRACK_ROW_H = 24
BOOKMARK_ROW_H = 40
FIND_ROW_H = 40
FIND_EMPTY_HINT = "Type a gene name, ID or note. Enter searches right away."
# the Find page also searches the bases of the sequence in view (a motif, a primer,
# a monomer): this entry of the "what to search" list stands for it
FIND_SEQUENCE = "::sequence::"
FIND_SEQUENCE_NAME = "Sequence (bases)"
FIND_SEQUENCE_HINT = ("Type or paste bases (IUPAC codes allowed), then press Enter. "
                      "Both strands of the sequence in view are searched.")
FIND_SEQUENCE_MIN_TYPED = 8   # typing searches from this length on; Enter from 4
# Slim pill scrollbars (rail sets its own sheet, so repeat the app look here).
_SCROLLBAR_QSS = """
QScrollBar:vertical {
    border: none; background: transparent; margin: 0px; width: 8px;
}
QScrollBar:horizontal {
    border: none; background: transparent; margin: 0px; height: 8px;
}
QScrollBar::sub-page, QScrollBar::add-page { background: transparent; }
QScrollBar::handle:vertical {
    background: rgba(100, 110, 125, 0.35); border: none; border-radius: 4px;
    min-height: 20px; width: 6px; margin: 1px 1px;
}
QScrollBar::handle:vertical:hover { background: rgba(100, 110, 125, 0.55); }
QScrollBar::handle:vertical:pressed { background: rgba(100, 110, 125, 0.75); }
QScrollBar::handle:horizontal {
    background: rgba(100, 110, 125, 0.35); border: none; border-radius: 4px;
    min-width: 20px; height: 6px; margin: 1px 1px;
}
QScrollBar::handle:horizontal:hover { background: rgba(100, 110, 125, 0.55); }
QScrollBar::handle:horizontal:pressed { background: rgba(100, 110, 125, 0.75); }
QScrollBar::add-line, QScrollBar::sub-line {
    width: 0px; height: 0px; border: none; background: transparent;
}
QScrollBar::up-arrow, QScrollBar::down-arrow,
QScrollBar::left-arrow, QScrollBar::right-arrow {
    width: 0px; height: 0px; background: transparent;
}
"""


@dataclass
class Bookmark:
    name: str
    chrom: str
    start: int                  # 0-based
    end: int                    # end exclusive; start + 1 for a single position
    note: str = ""
    color: str = BOOKMARK_COLORS[0]
    group: str = ""             # the group it belongs to ("" = no group)

    def position(self) -> str:
        """1-based place only (no chromosome), for tip / list lines."""
        if self.end - self.start <= 1:
            return f"{self.start + 1:,}"
        return f"{self.start + 1:,}-{self.end:,}"

    def locus(self) -> str:
        return f"{self.chrom}:{self.position()}"

    def to_json(self) -> dict:
        d = asdict(self)
        if not d.get("group"):
            d.pop("group", None)        # sessions without groups stay as they were
        return d

    @classmethod
    def from_json(cls, d: dict) -> Bookmark | None:
        try:
            return cls(name=str(d.get("name", "")), chrom=str(d["chrom"]),
                       start=int(d["start"]), end=int(d.get("end", int(d["start"]) + 1)),
                       note=str(d.get("note", "")),
                       color=str(d.get("color", BOOKMARK_COLORS[0])),
                       group=" ".join(str(d.get("group") or "").split()))
        except (KeyError, TypeError, ValueError):
            return None


# ---------------------------------------------------------------- BED import / export

def _is_num(v: str) -> bool:
    try:
        float(v)
    except ValueError:
        return False
    return True


def _is_int_list(v: str) -> bool:
    parts = [x for x in v.split(",") if x != ""]
    return bool(parts) and all(x.lstrip("-").isdigit() for x in parts)


def _rgb_hex(v: str) -> str | None:
    parts = v.split(",")
    if len(parts) != 3 or not all(x.strip().isdigit() for x in parts):
        return None
    r, g, b = (max(0, min(255, int(x))) for x in parts)
    if r == g == b == 0:
        return None             # 0,0,0 is BED's "no colour"
    return f"#{r:02x}{g:02x}{b:02x}"


# what a standard BED column 5..12 may hold; the first one that does not fit starts
# the free text (a description) that becomes the bookmark note
_BED_COLUMN_OK = (
    lambda v: v == "." or _is_num(v),                       # score
    lambda v: v in ("+", "-", "."),                          # strand
    lambda v: v.isdigit(),                                   # thickStart
    lambda v: v.isdigit(),                                   # thickEnd
    lambda v: v in ("0", ".") or _rgb_hex(v) is not None or v == "0,0,0",   # itemRgb
    lambda v: v.isdigit(),                                   # blockCount
    _is_int_list,                                            # blockSizes
    _is_int_list,                                            # blockStarts
)


def bookmarks_from_bed(text: str, chroms: dict[str, int] | None = None,
                       first_color: int = 0, group: str = ""
                       ) -> tuple[list[Bookmark], list[str]]:
    """Bookmarks from BED text: chrom, start (0-based), end (exclusive), then optional
    name, score, strand, thickStart, thickEnd, itemRgb (the bookmark colour) and
    blocks. Anything after the standard columns, or a column that is not what BED
    expects there (a description in column 5, say), becomes the note. ``track`` /
    ``browser`` / ``#`` lines are skipped. With ``chroms`` (name -> length), lines on
    other sequences are skipped and ends are clipped to the sequence. Returns the
    bookmarks and a short reason for each skipped line."""
    out: list[Bookmark] = []
    skipped: list[str] = []
    for ln_no, raw in enumerate(text.splitlines(), 1):
        line = raw.rstrip("\r\n")
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        cols = line.split("\t") if "\t" in line else line.split()
        if len(cols) < 3 or not cols[1].strip().isdigit() or not cols[2].strip().isdigit():
            skipped.append(f"line {ln_no}: needs chrom, start and end")
            continue
        chrom = cols[0].strip()
        start, end = int(cols[1]), int(cols[2])
        if chroms is not None:
            if chrom not in chroms:
                skipped.append(f"line {ln_no}: {chrom} is not in this genome")
                continue
            end = min(end, chroms[chrom])
            if start >= chroms[chrom]:
                skipped.append(f"line {ln_no}: {start + 1:,} is past the end of {chrom}")
                continue
        end = max(end, start + 1)
        name = cols[3].strip() if len(cols) > 3 and cols[3].strip() not in ("", ".") else ""
        color = None
        note_from = len(cols)
        for k, ok in enumerate(_BED_COLUMN_OK):
            idx = 4 + k
            if idx >= len(cols):
                break
            v = cols[idx].strip()
            if not ok(v):
                note_from = idx
                break
            if k == 4:
                color = _rgb_hex(v)
        else:
            note_from = min(note_from, 4 + len(_BED_COLUMN_OK))
        note = " ".join(c.strip() for c in cols[note_from:] if c.strip())
        bm = Bookmark(name=name, chrom=chrom, start=start, end=end, note=note,
                      color=color or BOOKMARK_COLORS[(first_color + len(out))
                                                    % len(BOOKMARK_COLORS)],
                      group=group)
        if not bm.name:
            bm.name = bm.locus()
        out.append(bm)
    return out, skipped


def bookmarks_to_bed(bookmarks: list[Bookmark], track_name: str = "Bookmarks") -> str:
    """BED9 (+ the note as a 10th column when any bookmark has one): it reads back
    with ``bookmarks_from_bed`` and loads in IGV / UCSC as a coloured track."""
    def clean(v: str) -> str:
        return " ".join(str(v).split())

    any_note = any(b.note.strip() for b in bookmarks)
    title = clean(track_name).replace('"', "'") or "Bookmarks"
    rows = [f'track name="{title}" itemRgb="On"']
    for b in bookmarks:
        c = QColor(b.color)
        rgb = f"{c.red()},{c.green()},{c.blue()}" if c.isValid() else "0"
        cols = [b.chrom, str(b.start), str(b.end), clean(b.name) or b.locus(), "0", ".",
                str(b.start), str(b.end), rgb]
        if any_note:
            cols.append(clean(b.note) or ".")
        rows.append("\t".join(cols))
    return "\n".join(rows) + "\n"


# ---------------------------------------------------------------- bookmark groups
# A bookmark has one group or none (""). The Bookmarks tab shows all of them (None),
# one group (its name) or those without a group ("").

def bookmark_group_names(bookmarks: list[Bookmark], groups=()) -> list[str]:
    """The groups in order: those given (empty ones too), then any other group a
    bookmark names, each once."""
    out: list[str] = []
    for g in list(groups or ()) + [b.group for b in bookmarks]:
        g = " ".join(str(g or "").split())
        if g and g not in out:
            out.append(g)
    return out


def same_bookmark_key(b: Bookmark) -> tuple:
    """Two bookmarks with this the same are one: group, place and name."""
    return (b.group or "", b.chrom, b.start, b.end, " ".join((b.name or "").split()))


def dedupe_bookmarks(bookmarks: list[Bookmark]) -> list[Bookmark]:
    """Each bookmark once per group: a later one with the same name and place as an
    earlier one is dropped (the first keeps its colour and note, qian 2026-12-14)."""
    seen: set = set()
    out: list[Bookmark] = []
    for b in bookmarks:
        k = same_bookmark_key(b)
        if k not in seen:
            seen.add(k)
            out.append(b)
    return out


def bookmarks_in_group(bookmarks: list[Bookmark], shown: str | None) -> list[Bookmark]:
    """The bookmarks of the group shown (None: all, "": those without a group)."""
    if shown is None:
        return list(bookmarks)
    return [b for b in bookmarks if (b.group or "") == shown]


def group_name_from_path(path) -> str:
    """A BED file's group: its name without .gz and the BED ending."""
    from pathlib import Path

    name = Path(str(path)).name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    for ext in (".bed12", ".bed6", ".bed3", ".bed", ".txt", ".tsv"):
        if name.lower().endswith(ext) and len(name) > len(ext):
            name = name[: -len(ext)]
            break
    return " ".join(name.split()) or "Imported"


def free_group_name(name: str, groups) -> str:
    """``name``, or "name 2", "name 3"... when a group of that name is there."""
    have = set(groups or ())
    if name not in have:
        return name
    k = 2
    while f"{name} {k}" in have:
        k += 1
    return f"{name} {k}"


def group_label(shown: str | None) -> str:
    """The name of what the Bookmarks tab shows, for the Group button and menus."""
    if shown is None:
        return "All"
    return shown or "No group"


_KEEP = object()


@dataclass
class Place:
    """A recent place: where the view went on purpose (search, gene, bookmark…)."""
    label: str
    chrom: str
    start: int
    end: int
    when: float = field(default_factory=time.time)

    def to_json(self) -> dict:
        return asdict(self)

    @classmethod
    def from_json(cls, d: dict) -> Place | None:
        try:
            return cls(label=str(d["label"]), chrom=str(d["chrom"]), start=int(d["start"]),
                       end=int(d["end"]), when=float(d.get("when", time.time())))
        except (KeyError, TypeError, ValueError):
            return None


class History:
    """Back / forward: the places the view settled on, newest last."""

    def __init__(self) -> None:
        self.stops: list[tuple[str, int, int]] = []
        self.index = -1

    def record(self, chrom: str, a: int, b: int) -> bool:
        """Remember where the view is now; False when it is (about) the same place."""
        if 0 <= self.index < len(self.stops):
            c0, a0, b0 = self.stops[self.index]
            span = max(1, b0 - a0)
            if c0 == chrom and abs(a - a0) < span * 0.1 and abs((b - a) - span) < span * 0.1:
                return False
        del self.stops[self.index + 1:]
        self.stops.append((chrom, a, b))
        if len(self.stops) > MAX_HISTORY:
            del self.stops[0]
        self.index = len(self.stops) - 1
        return True

    def can_back(self) -> bool:
        return self.index > 0

    def can_forward(self) -> bool:
        return self.index < len(self.stops) - 1

    def back(self) -> tuple[str, int, int] | None:
        if not self.can_back():
            return None
        self.index -= 1
        return self.stops[self.index]

    def forward(self) -> tuple[str, int, int] | None:
        if not self.can_forward():
            return None
        self.index += 1
        return self.stops[self.index]


def span_text(a: int, b: int) -> str:
    """'2.10–2.18 Mb', '12.4–15.0 kb' or '1,204–1,890 bp' for a region."""
    n = b - a
    if n >= 2_000_000 or b >= 10_000_000 and n >= 200_000:
        return f"{a / 1e6:.2f}–{b / 1e6:.2f} Mb"
    if n >= 2_000:
        return f"{a / 1e3:,.1f}–{b / 1e3:,.1f} kb"
    return f"{a + 1:,}–{b:,} bp"


def ago(when: float, now: float | None = None) -> str:
    s = max(0, int((now or time.time()) - when))
    if s < 60:
        return "now"
    if s < 3600:
        return f"{s // 60} min ago"
    if s < 86400:
        return f"{s // 3600} h ago"
    return f"{s // 86400} d ago"


def _palette_colors(w: QWidget) -> tuple[QColor, QColor, QColor, QColor]:
    pal = w.palette()
    base = pal.color(pal.ColorRole.Base)
    dark = base.lightness() < 128
    text = pal.color(pal.ColorRole.Text)
    muted = QColor("#9aa3ad" if dark else "#6b7480")
    line = QColor("#3a3f47" if dark else "#e3e6ea")
    return base, text, muted, line


# ---------------------------------------------------------------- the rail


BOOKMARK_DOTS_KEY = "genome_list/bookmark_dots"   # QSettings: dots on the bars
BOOKMARK_DOT_R = 2.5                               # dot radius (px); was 3.5


def bookmark_dots_shown() -> bool:
    """Display › Genome list › Show bookmark dots (default on)."""
    try:
        from PySide6.QtCore import QSettings

        v = QSettings().value(BOOKMARK_DOTS_KEY, True)
        return v not in (False, "false", "0", 0)
    except Exception:
        return True


def set_bookmark_dots_shown(on: bool) -> None:
    """Remember the choice and draw every open Genome list again."""
    try:
        from PySide6.QtCore import QSettings
        from PySide6.QtWidgets import QApplication

        QSettings().setValue(BOOKMARK_DOTS_KEY, bool(on))
        for w in QApplication.allWidgets():
            if isinstance(w, ChromosomeMap):
                w.update()
    except Exception:       # called from a Qt slot: never raise
        pass


class ChromosomeMap(QWidget):
    """Every chromosome as a bar (length to scale, feature density as ticks); the one
    in view in bold with a red box where the view is, bookmarks as dots. Click a bar
    to go there, a name for the whole chromosome."""

    goRequested = Signal(str, int, int)        # chrom, start, end (end 0: whole)
    ROW_H = 24
    NAME_W = 70

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.chroms: list[tuple[str, int]] = []
        self.density: dict[str, list[float]] = {}
        self.current = ""
        self.view: tuple[int, int] | None = None
        self.view_w = 0                            # current width in bp (for clicks)
        self.marks: list[tuple[str, int, str]] = []    # chrom, position, colour
        self.setMouseTracking(True)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)

    def sizeHint(self) -> QSize:
        return QSize(RAIL_W - 30, max(1, len(self.chroms)) * self.ROW_H + 4)

    def set_chroms(self, chroms: list[tuple[str, int]]) -> None:
        self.chroms = list(chroms)
        self.setFixedHeight(max(1, len(self.chroms)) * self.ROW_H + 4)
        self.update()

    def row_of(self, chrom: str) -> int:
        for i, (c, _n) in enumerate(self.chroms):
            if c == chrom:
                return i
        return -1

    def _bar(self, i: int) -> QRectF:
        longest = getattr(self, "_longest", None)
        if longest is None or longest[0] is not self.chroms:
            longest = self._longest = (self.chroms, max((n for _c, n in self.chroms),
                                                        default=1) or 1)
        longest = longest[1]
        x0 = self.NAME_W
        full = max(10.0, self.width() - x0 - 6)
        n = self.chroms[i][1]
        return QRectF(x0, i * self.ROW_H + 7, max(6.0, full * n / longest), 10)

    def paintEvent(self, event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        _base, text, muted, _line = _palette_colors(self)
        accent = QColor("#3d7be0")
        bar_bg = QColor(accent)
        bar_bg.setAlpha(40)
        tick = QColor(accent)
        tick.setAlpha(150)
        f = QFont(self.font())
        f.setPointSize(9)
        bold = QFont(f)
        bold.setBold(True)
        fm = QFontMetrics(f)
        top = event.rect().top() // self.ROW_H
        last = event.rect().bottom() // self.ROW_H + 1
        show_dots = bookmark_dots_shown()
        for i in range(max(0, top), min(len(self.chroms), last + 1)):
            chrom, n = self.chroms[i]
            y = i * self.ROW_H
            here = chrom == self.current
            p.setFont(bold if here else f)
            p.setPen(text if here else muted)
            p.drawText(QRectF(0, y, self.NAME_W - 6, self.ROW_H),
                       Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft,
                       fm.elidedText(chrom, Qt.TextElideMode.ElideMiddle, self.NAME_W - 8))
            bar = self._bar(i)
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(bar_bg)
            p.drawRoundedRect(bar, 2, 2)
            dens = self.density.get(chrom)
            if dens:
                step = bar.width() / len(dens)
                for k, v in enumerate(dens):
                    if v > 0:
                        c = QColor(tick)
                        c.setAlpha(int(60 + 170 * min(1.0, v)))
                        p.fillRect(QRectF(bar.left() + k * step, bar.top() + 1,
                                          max(1.0, step - 0.3), bar.height() - 2), c)
            for c_, pos, color in (self.marks if show_dots else ()):
                if c_ == chrom and n:
                    x = bar.left() + bar.width() * pos / n
                    p.setPen(QPen(QColor(_base), 0.8))
                    p.setBrush(QColor(color))
                    p.drawEllipse(QPointF(x, bar.top()), BOOKMARK_DOT_R, BOOKMARK_DOT_R)
            if here and self.view is not None and n:
                a, b = self.view
                x0 = bar.left() + bar.width() * a / n
                x1 = bar.left() + bar.width() * b / n
                if x1 - x0 < 4:
                    x0, x1 = (x0 + x1) / 2 - 2, (x0 + x1) / 2 + 2
                p.setPen(QPen(QColor("#d9534f"), 1.5))
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRect(QRectF(x0, bar.top() - 1, x1 - x0, bar.height() + 2))
        p.end()

    def _hit(self, pos: QPointF) -> tuple[int, int | None]:
        i = int(pos.y() // self.ROW_H)
        if not 0 <= i < len(self.chroms):
            return -1, None
        bar = self._bar(i)
        if pos.x() < bar.left() - 2 or pos.x() > bar.right() + 2:
            return i, None
        n = self.chroms[i][1]
        frac = min(1.0, max(0.0, (pos.x() - bar.left()) / max(1.0, bar.width())))
        return i, int(frac * n)

    def mouseMoveEvent(self, event) -> None:
        i, bp = self._hit(event.position())
        if i < 0:
            if getattr(self, "_hints", None) is not None:
                self._hints.hide()
            return
        chrom, n = self.chroms[i]
        lines = [f"{chrom} ({n:,} bp)"]
        if bp is not None:
            lines.append(f"Click to go to {bp + 1:,}")
        else:
            lines.append("Click to go to its start")
        if getattr(self, "_hints", None) is None:
            from editbrowser.widgets.track_item_popup import HoverTipBinder

            self._hints = HoverTipBinder(self, delay_ms=200)
        self._hints.refresh(self, *lines)

    def leaveEvent(self, event) -> None:  # noqa: N802
        if getattr(self, "_hints", None) is not None:
            self._hints.hide()
        super().leaveEvent(event)

    def mousePressEvent(self, event) -> None:
        if getattr(self, "_hints", None) is not None:
            self._hints.hide()
        if event.button() != Qt.MouseButton.LeftButton:
            return
        i, bp = self._hit(event.position())
        if i < 0:
            return
        chrom, n = self.chroms[i]
        # keep the width in view; a view of a whole sequence (or none yet) becomes
        # DEFAULT_JUMP_BP, so a click always lands on a readable stretch
        w = self.view_w or 0
        if w <= 0 or (self.view is not None and self.view[0] <= 0
                      and w >= self._length(self.current)):
            w = DEFAULT_JUMP_BP
        w = max(100, min(n, w))
        if bp is None:
            bp = 0                  # the name: the start of the sequence
        a = max(0, min(n - w, bp - w // 2))
        self.goRequested.emit(chrom, a, min(n, a + w))

    def _length(self, chrom: str | None) -> int:
        for c, n in self.chroms:
            if c == chrom:
                return n
        return 0


def _bm_key(bm: Bookmark) -> tuple:
    """What makes a bookmark the same one after the list is rebuilt."""
    return (bm.chrom, bm.start, bm.end, bm.name, bm.color)


class _ListRow(QFrame):
    """One row of the Bookmarks / Find lists: a dot, a title, a place and a note.
    Hover uses the same name+detail card as the Tracks list (no QToolTip)."""

    clicked = Signal()
    menuRequested = Signal(object)
    middleClicked = Signal()
    hoverText = Signal(object)
    hoverLeft = Signal(object)

    def __init__(self, title: str, where: str, note: str = "", color: str | None = None,
                 mono_title: bool = False, parent: QWidget | None = None,
                 tip_lines: list[str] | None = None, *,
                 name_first: bool = False, show_note: bool = True,
                 tip_delay_ms: int | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("navRow")
        self.setCursor(Qt.CursorShape.ArrowCursor)
        self.setAttribute(Qt.WidgetAttribute.WA_Hover, True)
        self.setToolTip("")
        # Figure-2 HoverCard lines: title first, then locus (compact = size to text).
        self.tip_lines = list(tip_lines) if tip_lines is not None else (
            [title, where] + ([note] if note and show_note else []))
        self.tip_compact = True
        # Bookmarks: show tip immediately (like read hover); tracks keep the dwell.
        self.tip_delay_ms = (0 if tip_delay_ms is None and name_first
                             else (TRACK_HOVER_DELAY_MS if tip_delay_ms is None
                                   else int(tip_delay_ms)))
        _base, text, muted, _line = _palette_colors(self)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 3, 6, 3)
        lay.setSpacing(0)
        self.title = _ElidedLabel(title, self)
        tf = QFont(self.font())
        if mono_title:
            tf.setFamily("Menlo")
            tf.setStyleHint(QFont.StyleHint.Monospace)
        else:
            tf.setWeight(QFont.Weight.DemiBold)
        self.title.setFont(tf)
        self.where = _ElidedLabel(where, self) if name_first else QLabel(where, self)
        wf = QFont(self.font())
        wf.setPointSize(max(8, wf.pointSize() - 2))
        if not mono_title:
            wf.setFamily("Menlo")
            wf.setStyleHint(QFont.StyleHint.Monospace)
        self.where.setFont(wf)
        self.where.setStyleSheet(f"color: {muted.name()};")
        if name_first:
            # Name on its own line (full width); locus under it — name never loses to coords.
            head = QHBoxLayout()
            head.setSpacing(8)
            if color:
                dot = QLabel(self)
                dot.setFixedSize(10, 10)
                dot.setStyleSheet(f"background: {color}; border-radius: 5px;")
                head.addWidget(dot, 0, Qt.AlignmentFlag.AlignVCenter)
            head.addWidget(self.title, 1)
            lay.addLayout(head)
            if color:
                self.where.setContentsMargins(18, 0, 0, 0)
            lay.addWidget(self.where)
            self.where.setVisible(bool(where))      # nothing to repeat: one line
        else:
            head = QHBoxLayout()
            head.setSpacing(8)
            if color:
                dot = QLabel(self)
                dot.setFixedSize(10, 10)
                dot.setStyleSheet(f"background: {color}; border-radius: 5px;")
                head.addWidget(dot, 0, Qt.AlignmentFlag.AlignVCenter)
            head.addWidget(self.title, 1)
            head.addWidget(self.where, 0, Qt.AlignmentFlag.AlignRight)
            lay.addLayout(head)
        self.note = None
        if note and show_note:
            self.note = QLabel(note, self)
            self.note.setWordWrap(True)
            self.note.setStyleSheet(f"color: {muted.name()};")
            if color:
                self.note.setContentsMargins(18, 0, 0, 0)
            lay.addWidget(self.note)
        self.setStyleSheet("QFrame#navRow { border-radius: 6px; }"
                           "QFrame#navRow:hover { background: palette(alternate-base); }"
                           # the clicked row: the Curate list's selected look
                           "QFrame#navRow[current=\"true\"] {"
                           " background: rgba(61,123,224,0.18); }")
        del text

    def set_current(self, on: bool) -> None:
        """Mark this row as the one clicked last (light blue rounded background)."""
        if bool(self.property("current")) == bool(on):
            return
        self.setProperty("current", bool(on))
        self.style().unpolish(self)
        self.style().polish(self)
        self.update()

    def tip_needed(self) -> bool:
        """Hover card only when the row truncates name or place (full text already shown)."""
        title = self.title
        if isinstance(title, _ElidedLabel) and title.is_elided():
            return True
        where = self.where
        if isinstance(where, _ElidedLabel) and where.is_elided():
            return True
        return False

    def enterEvent(self, event) -> None:  # noqa: N802
        self.hoverText.emit(self)
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:  # noqa: N802
        self.hoverLeft.emit(self)
        super().leaveEvent(event)

    last_modifiers = Qt.KeyboardModifier.NoModifier

    def mousePressEvent(self, event) -> None:
        self.hoverLeft.emit(self)
        self.last_modifiers = event.modifiers()
        if event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit()
        elif event.button() == Qt.MouseButton.RightButton:
            self.menuRequested.emit(event.globalPosition().toPoint())
        elif event.button() == Qt.MouseButton.MiddleButton:
            self.middleClicked.emit()

    def contextMenuEvent(self, event) -> None:
        event.accept()


# the "Density of" picker: a flat rounded field with a small chevron, like the
# breadcrumb chips
_COMBO_QSS = """
QComboBox#densityCombo {
    border: 1px solid palette(midlight); border-radius: 6px;
    padding: 0px 22px 0px 8px; background: palette(base);
}
QComboBox#densityCombo:hover { border-color: #3d7be0; }
QComboBox#densityCombo:on { border-color: #3d7be0; }
QComboBox#densityCombo::drop-down {
    subcontrol-origin: padding; subcontrol-position: center right;
    width: 20px; border: none; background: transparent;
}
QComboBox#densityCombo::down-arrow { image: none; width: 0px; height: 0px; }
"""


class _ElidedLabel(QLabel):
    """A one-line label that may be narrower than its text: the middle of the text
    gives way to "…" (the whole text in the tooltip unless one is set)."""

    def __init__(self, text: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._full = ""
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.setText(text)

    def setText(self, text: str) -> None:          # noqa: N802 (Qt name)
        self._full = text
        self._elide()

    def full_text(self) -> str:
        return self._full

    def is_elided(self) -> bool:
        """True when the visible text is shorter than the full string (a "…" was cut in)."""
        if not self._full:
            return False
        room = max(10, self.width())
        shown = self.fontMetrics().elidedText(self._full, Qt.TextElideMode.ElideMiddle, room)
        return shown != self._full

    def minimumSizeHint(self) -> QSize:
        return QSize(20, super().minimumSizeHint().height())

    def sizeHint(self) -> QSize:
        return QSize(self.fontMetrics().horizontalAdvance(self._full) + 2,
                     super().sizeHint().height())

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._elide()

    def _elide(self) -> None:
        shown = self.fontMetrics().elidedText(self._full, Qt.TextElideMode.ElideMiddle,
                                              max(10, self.width()))
        QLabel.setText(self, shown)


class _ElidedCheck(QCheckBox):
    """A tick box whose label gives way to "…" in the middle when the rail is narrow.
    It can be dragged up or down: ``dragMoved(global y)`` while it moves and
    ``dragDone(global y)`` where it is let go (a drag never ticks the box).
    ``hoverText`` / ``hoverLeft`` drive the delayed name+path tip (no QToolTip)."""

    dragMoved = Signal(float)
    dragDone = Signal(float)
    hoverText = Signal(object)   # this widget — dwell before tip
    hoverLeft = Signal(object)
    menuRequested = Signal(object)  # global QPoint — same track menu as the view
    DRAG_PX = 5

    def __init__(self, text: str, parent: QWidget | None = None, *,
                 path: str = "") -> None:
        super().__init__(parent)
        self._press_y: float | None = None
        self._dragging = False
        self._full = text
        self.path = path
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        self.setText(text)
        self.setToolTip("")          # figure-3 card instead of the system tip

    def full_text(self) -> str:
        return self._full

    def minimumSizeHint(self) -> QSize:
        return QSize(40, super().minimumSizeHint().height())

    def enterEvent(self, event) -> None:  # noqa: N802
        self.hoverText.emit(self)
        super().enterEvent(event)

    def leaveEvent(self, event) -> None:  # noqa: N802
        self.hoverLeft.emit(self)
        super().leaveEvent(event)

    def mousePressEvent(self, event) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            self._press_y = event.globalPosition().y()
            self._dragging = False
            self.hoverLeft.emit(self)   # tip off while clicking / dragging
        super().mousePressEvent(event)

    def mouseMoveEvent(self, event) -> None:
        y = event.globalPosition().y()
        if self._press_y is not None and not self._dragging \
                and abs(y - self._press_y) >= self.DRAG_PX:
            self._dragging = True
            self.setDown(False)                 # a drag does not tick or untick
            self.setCursor(Qt.CursorShape.ClosedHandCursor)
            self.hoverLeft.emit(self)
        if self._dragging:
            self.dragMoved.emit(y)
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event) -> None:
        dragging, self._dragging, self._press_y = self._dragging, False, None
        if dragging:
            self.unsetCursor()
            self.setDown(False)
            self.dragDone.emit(event.globalPosition().y())
            event.accept()
            return
        super().mouseReleaseEvent(event)

    def contextMenuEvent(self, event) -> None:  # noqa: N802
        self.hoverLeft.emit(self)
        self.menuRequested.emit(event.globalPos())
        event.accept()

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        # the text gets what is left beside the tick box
        box = self.style().pixelMetric(QStyle.PixelMetric.PM_IndicatorWidth) + 8
        room = max(10, self.width() - box)
        shown = self.fontMetrics().elidedText(self._full, Qt.TextElideMode.ElideMiddle, room)
        if shown != self.text():
            self.setText(shown)


class _PixelScrollArea(QScrollArea):
    """Trackpad-smooth vertical scroll; at the top/bottom edge, let a parent scroll."""

    def wheelEvent(self, event) -> None:  # noqa: N802
        pixel = event.pixelDelta()
        angle = event.angleDelta()
        if not pixel.isNull():
            dy, dx = pixel.y(), pixel.x()
        else:
            # Mouse wheel: angle is 1/8°, typically 120 per notch → ~30 px steps.
            dy, dx = angle.y() // 4, angle.x() // 4
        if event.modifiers() & Qt.KeyboardModifier.ShiftModifier and abs(dx) > abs(dy):
            dy = dx
        bar = self.verticalScrollBar()
        if dy == 0 or bar.maximum() <= bar.minimum():
            event.ignore()
            return
        old = bar.value()
        bar.setValue(old - dy)
        if bar.value() == old:
            event.ignore()          # already at the edge → outer rail can move
        else:
            event.accept()


class _WrapRow(QWidget):
    """A row of controls that wraps: all on one line when the side panel is wide
    enough, the ones that do not fit on a line below. So the row never sets how
    narrow the panel can be dragged. A control added with right=True sits at the
    right edge of its line."""

    GAP = 6
    VGAP = 4

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._items: list[tuple[QWidget, bool]] = []
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)

    def add(self, w: QWidget, right: bool = False) -> None:
        w.setParent(self)
        self._items.append((w, right))
        self.updateGeometry()

    def _shown(self) -> list[tuple[QWidget, bool]]:
        return [(w, r) for w, r in self._items if not w.isHidden()]

    def _lines(self, width: int) -> list[list[tuple[QWidget, bool]]]:
        lines: list[list[tuple[QWidget, bool]]] = [[]]
        x = 0
        for w, r in self._shown():
            sw = w.sizeHint().width()
            if lines[-1] and x + self.GAP + sw > width:
                lines.append([])
                x = 0
            x += (self.GAP if lines[-1] else 0) + sw
            lines[-1].append((w, r))
        return lines

    def _height(self, lines) -> int:
        hs = [max((w.sizeHint().height() for w, _r in ln), default=0) for ln in lines]
        return sum(hs) + self.VGAP * max(0, len(hs) - 1)

    def sizeHint(self) -> QSize:  # noqa: N802
        shown = self._shown()
        w = sum(c.sizeHint().width() for c, _r in shown) + self.GAP * max(0, len(shown) - 1)
        return QSize(w, self._height([shown]))

    def minimumSizeHint(self) -> QSize:  # noqa: N802
        shown = self._shown()
        w = max((c.sizeHint().width() for c, _r in shown), default=0)
        return QSize(w, self._height([shown]))

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        self._place()

    def showEvent(self, event) -> None:  # noqa: N802
        super().showEvent(event)
        self._place()

    def _place(self) -> None:
        try:
            lines = self._lines(self.width())
            y = 0
            for ln in lines:
                h = max((w.sizeHint().height() for w, _r in ln), default=0)
                x = 0
                for w, r in ln:
                    sh = w.sizeHint()
                    left = max(x, self.width() - sh.width()) if r else x
                    w.setGeometry(left, y + (h - sh.height()) // 2, sh.width(), sh.height())
                    x = left + sh.width() + self.GAP
                y += h + self.VGAP
            need = self._height(lines)
            if need > 0 and self.height() != need:
                self.setFixedHeight(need)      # one line or two: the page makes room
        except Exception:  # noqa: BLE001 - Qt handlers must not raise
            pass


def _fit_list_scroll(area: QScrollArea, n: int, row_h: int,
                     max_rows: int = RAIL_LIST_ROWS) -> None:
    """Cap a nested list viewport so the outer rail stays light to scroll."""
    if n <= 0:
        area.setFixedHeight(0)
        area.hide()
        return
    area.show()
    area.setFixedHeight(min(n, max_rows) * row_h + 6)


def rail_button_qss(name: str, cls: str = "QToolButton") -> str:
    """The side panel's buttons: all alike, a fill a little lighter than the panel
    and a grey edge (as the window's own Setting button), rounded; none in colour."""
    pal = QApplication.palette()
    win = pal.color(pal.ColorRole.Window)
    dark = win.lightness() < 128
    fill = win.lighter(125 if dark else 106).name()
    press = win.darker(105).name()
    edge = (win.lighter(160) if dark else win.darker(128)).name()
    return (f"{cls}#{name} {{ background: {fill}; color: palette(button-text);"
            f" border: 1px solid {edge}; border-radius: 5px; padding: 0px 10px; }}"
            f"{cls}#{name}:hover {{ border-color: #3d7be0; }}"
            f"{cls}#{name}:pressed {{ background: {press}; }}"
            f"{cls}#{name}:disabled {{ color: palette(mid); }}")


def _flat_sort_style(btn: QToolButton, muted: str, font: QFont) -> None:
    """The small grey "Sort: … ▾" text button of a count row (Genome, Bookmarks)."""
    name = btn.objectName() or "flatSortBtn"
    btn.setObjectName(name)
    btn.setFont(font)
    btn.setFixedHeight(QFontMetrics(font).height() + 4)
    btn.setMinimumWidth(0)
    btn.setMaximumWidth(16777215)
    btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
    btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
    btn.setCursor(Qt.CursorShape.PointingHandCursor)
    btn.setStyleSheet(
        f"QToolButton#{name} {{ color: {muted}; border: none; padding: 0px;"
        " background: transparent; }"
        f"QToolButton#{name}:hover {{ color: #3d7be0; }}"
        f"QToolButton#{name}::menu-indicator {{ image: none; width: 0px; }}")


def _small_font(font: QFont) -> QFont:
    f = QFont(font)
    f.setPointSizeF(max(8.0, (f.pointSizeF() or 12.0) - 1.0))
    return f


def _search_icon(color: str) -> QIcon:
    """A small magnifier for the left end of a search box."""
    pm = QPixmap(32, 32)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    pen = QPen(QColor(color), 3.2)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    p.setPen(pen)
    p.drawEllipse(QRectF(7, 7, 13, 13))
    p.drawLine(QPointF(18.5, 18.5), QPointF(25, 25))
    p.end()
    return QIcon(pm)


def _fill_list_scroll(area: QScrollArea, n: int, spacer: QSpacerItem | None = None,
                      layout=None) -> None:
    """A list that has a page to itself (Bookmarks, Find): it takes the page's whole
    height, the rows at its top; hidden while empty, when ``spacer`` takes the height
    so the controls above stay at the top of the page."""
    area.setMinimumHeight(0)
    area.setMaximumHeight(16777215)
    area.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Expanding)
    area.setVisible(n > 0)
    if spacer is not None:
        spacer.changeSize(0, 0, QSizePolicy.Policy.Minimum,
                          QSizePolicy.Policy.Minimum if n > 0 else QSizePolicy.Policy.Expanding)
        if layout is not None:
            layout.invalidate()


class _ChevronCombo(QComboBox):
    """A combo box whose arrow is a thin painted chevron (the style sheet hides the
    platform arrow). It may be narrower than its longest entry: the shown entry then
    gives way to "…" in the middle, and the chevron stays in sight.
    Wheel events are ignored so scrolling the rail does not change the selection."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.setMinimumContentsLength(4)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)

    def wheelEvent(self, event) -> None:  # noqa: N802
        event.ignore()

    def paintEvent(self, event) -> None:
        sp = QStylePainter(self)
        opt = QStyleOptionComboBox()
        self.initStyleOption(opt)
        room = self.style().subControlRect(QStyle.ComplexControl.CC_ComboBox, opt,
                                           QStyle.SubControl.SC_ComboBoxEditField, self).width()
        room = min(room, self.width() - 30) if room > 0 else self.width() - 30
        opt.currentText = self.fontMetrics().elidedText(
            opt.currentText, Qt.TextElideMode.ElideMiddle, max(10, room))
        sp.drawComplexControl(QStyle.ComplexControl.CC_ComboBox, opt)
        sp.drawControl(QStyle.ControlElement.CE_ComboBoxLabel, opt)
        sp.end()
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        pen = QPen(self.palette().color(self.palette().ColorRole.PlaceholderText), 1.5)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(pen)
        cx, cy = self.width() - 13.0, self.height() / 2
        p.drawPolyline([QPointF(cx - 4, cy - 2), QPointF(cx, cy + 2), QPointF(cx + 4, cy - 2)])
        p.end()


# the rail's pages, picked from the tabs on its right edge (as in RepeatViewer)
# each tab has a menu of the same name (qian 2026-12-13, plan "Menus and side
# panel"); the Online tab became the Online tracks section of Browse
# order (qian 2026-12-14): Curate and Team, then Find, above Display; Sessions last
RAIL_PAGES = (("browse", "Browse"), ("bookmarks", "Bookmarks"), ("curate", "Curate"),
              ("team", "Team"), ("find", "Find"), ("display", "Display"),
              ("sessions", "Sessions"))
# pages whose tab shows only now and then (none since Online joined Browse)
RAIL_OPTIONAL_PAGES: tuple[str, ...] = ()
RAIL_PAGE_HINTS = {
    "browse": "Genome, tracks and online tracks",
    "bookmarks": "Places you marked (B), with their notes",
    "display": "How the tracks are drawn",
    "find": "Find a gene, ID or note in an annotation track",
    "curate": "Curate genes: the genes to fix, one by one",
    "team": "Curate with others: share, sync, approve",
    "sessions": "Saved views: open, save or start a session",
}
# a key per tab, in tab order (⌘1 … ⌘7 on macOS); the key of the tab in front folds
# the rail to its tabs and back, as a click on that tab does (qian 2026-11-26)
RAIL_PAGE_KEYS = ("Ctrl+1", "Ctrl+2", "Ctrl+3", "Ctrl+4", "Ctrl+5", "Ctrl+6", "Ctrl+7")
# the page each section added later goes on
SECTION_PAGE = {"Display": "display", "Sessions": "sessions", "Genes": "curate",
                "Gene editor": "curate", "Team": "team", "Online tracks": "browse"}
RAIL_PAGE_KEY = "genome_browser/rail_page"
RAIL_FOLDED_KEY = "genome_browser/rail_folded"
SIDE_TAB_W = 22          # the tabs' width; their height follows the name
SIDE_TAB_X = 2.0         # the tabs' left edge in the white column
SIDE_COL_W = 25          # the white column the tabs sit in
SIDE_TAB_PAD = 2         # panel grey right of the column
SIDE_TAB_EDGE = "#c8c8c8"       # RepeatViewer's colours
SIDE_TAB_ON = "#3d6ea8"
SIDE_TAB_ON_EDGE = "#335c8c"
SIDE_TAB_TEXT = "#212121"
SIDE_TAB_ICON = 12        # an upright icon at the foot of each tab (qian 2026-12-17)
SIDE_TAB_ICON_GAP = 3     # between the icon and the name


class _SideTabs(QWidget):
    """Tabs down the right edge of the rail, their names turned on end; the one in
    front is filled blue."""

    currentChanged = Signal(int)
    currentClicked = Signal()          # the tab in front clicked again: fold / unfold

    def __init__(self, names: list[str], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.names = list(names)
        self.hints: list[str] = [""] * len(self.names)
        self.keys: list[str] = [""] * len(self.names)     # shown after the hint
        # an icon under each name, upright, so the tabs are told apart at a glance
        self.glyphs: list[str] = [tab_glyph(n) for n in self.names]
        self.current = 0
        self.hidden: set[int] = set()      # tabs not shown now (no room taken)
        self._wheel = 0
        self.setMouseTracking(True)
        self.setFixedWidth(SIDE_COL_W + SIDE_TAB_PAD)
        self.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Expanding)

    def _tab_font(self, bold: bool = False, smaller: float = 2.0) -> QFont:
        """The label font, two points under the default; ``smaller=1`` is the size the
        tabs are measured with (as in RepeatViewer), so they keep their length."""
        f = QFont(self.font())
        f.setPointSizeF(max(7.0, (f.pointSizeF() or 13.0) - smaller))
        f.setBold(bold)
        return f

    def _rects(self, icons: bool | None = None) -> list[QRectF]:
        """The tabs' rectangles. With icons each tab is longer by the icon; when the
        strip is too short for that (a low window) the icons are left out, so they
        never make the window's minimum height grow."""
        if icons is None:
            r = self._rects(True)
            shown = [x for x in r if not x.isEmpty()]
            if not shown or shown[-1].bottom() + 4 <= self.height():
                return r
            return self._rects(False)
        fm = QFontMetrics(self._tab_font(True, smaller=1.0))
        y, out = 2.0, []                   # close under the line above
        for i, name in enumerate(self.names):
            if i in self.hidden:
                out.append(QRectF())       # empty: never hit, never drawn
                continue
            h = fm.horizontalAdvance(name) + 12
            if icons and i < len(self.glyphs) and self.glyphs[i]:
                h += SIDE_TAB_ICON + SIDE_TAB_ICON_GAP
            out.append(QRectF(SIDE_TAB_X, y, SIDE_TAB_W, h))
            y += h + 2.5
        return out

    def minimumSizeHint(self) -> QSize:  # noqa: N802
        r = [x for x in self._rects(False) if not x.isEmpty()]   # icons need no room
        return QSize(SIDE_TAB_W + 6, int(r[-1].bottom()) + 4 if r else 0)

    def set_current(self, i: int) -> None:
        i = max(0, min(int(i), len(self.names) - 1))
        if i in self.hidden:
            return
        if i != self.current:
            self.current = i
            self.update()
            self.currentChanged.emit(i)

    def tab_at(self, pos) -> int:
        for i, r in enumerate(self._rects()):
            if r.contains(QPointF(pos)):
                return i
        return -1

    def mousePressEvent(self, event) -> None:  # noqa: N802
        i = self.tab_at(event.position())
        if i >= 0 and event.button() == Qt.MouseButton.LeftButton:
            if i in self.hidden:
                return
            if i == self.current:
                self.currentClicked.emit()
            else:
                self.set_current(i)

    def mouseMoveEvent(self, event) -> None:  # noqa: N802
        i = self.tab_at(event.position())
        tip = self.hints[i] if i >= 0 else ""
        if tip and i < len(self.keys) and self.keys[i]:
            tip = f"{tip} ({self.keys[i]})"
        if tip != self.toolTip():
            self.setToolTip(tip)       # shown as the rounded hover card

    def wheelEvent(self, event) -> None:  # noqa: N802
        """The wheel over the tabs steps to the tab above or below (one notch, or a
        trackpad's worth of it, per tab); folded, the wheel does nothing."""
        if getattr(self, "folded", False):
            event.ignore()
            return
        d = event.angleDelta()
        self._wheel += d.y() if abs(d.y()) >= abs(d.x()) else d.x()
        while abs(self._wheel) >= 120:
            step = -1 if self._wheel > 0 else 1
            self._wheel -= 120 if self._wheel > 0 else -120
            j = self.current + step
            while j in self.hidden and 0 <= j + step < len(self.names):
                j += step               # step over a tab that is not shown
            self.set_current(j)
        event.accept()

    def paintEvent(self, event) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        pal = self.palette()
        # as RepeatViewer: a white column (a hairline on its left) on the panel grey
        p.fillRect(self.rect(), pal.color(pal.ColorRole.Window))
        col = QRectF(0, 0, SIDE_COL_W, self.height())
        p.fillRect(col, pal.color(pal.ColorRole.Base))
        # RepeatViewer's colours are for a light window. On a dark one the names were
        # dark on dark (only the tab in front could be read): take them from the palette.
        dark = pal.color(pal.ColorRole.Base).lightness() < 128
        edge = pal.color(pal.ColorRole.Mid) if dark else QColor(SIDE_TAB_EDGE)
        text = pal.color(pal.ColorRole.WindowText) if dark else QColor(SIDE_TAB_TEXT)
        p.setPen(QPen(edge, 0.5))
        p.drawLine(QPointF(0.25, 0), QPointF(0.25, self.height()))
        rects = self._rects()
        with_icons = rects == self._rects(True)
        for i, (name, r) in enumerate(zip(self.names, rects)):
            if r.isEmpty():
                continue
            on = i == self.current and not getattr(self, "folded", False)
            # rounded tabs close together; the one in front filled blue
            p.setPen(QPen(QColor(SIDE_TAB_ON_EDGE) if on else edge, 1))
            p.setBrush(QColor(SIDE_TAB_ON) if on else pal.color(pal.ColorRole.Base))
            radius = 5.0
            p.drawRoundedRect(r.adjusted(0.5, 0.5, -0.5, -0.5), radius, radius)
            p.setFont(self._tab_font(on))
            ink = QColor("white") if on else text
            p.setPen(ink)
            glyph = self.glyphs[i] if with_icons and i < len(self.glyphs) else ""
            if glyph:
                # the icon sits at the foot (where the name starts), upright
                s = float(SIDE_TAB_ICON)
                icon = QRectF(r.center().x() - s / 2, r.bottom() - 6.0 - s, s, s)
                draw_tab_glyph(p, glyph, icon,
                               ink if on else tab_color(glyph, dark, ink))
                r = r.adjusted(0, 0, 0, -(s + SIDE_TAB_ICON_GAP))
            p.save()
            p.translate(r.center())
            p.rotate(-90)
            p.drawText(QRectF(-r.height() / 2, -r.width() / 2, r.height(), r.width()),
                       Qt.AlignmentFlag.AlignCenter, name)
            p.restore()
        p.end()


class _Section(QWidget):
    """A rail section in the style of the main window's side panels: a small ▼ / ▶
    and the title in regular weight (click either to fold), a note or button on the
    right, and its content."""

    toggled = Signal(bool)
    HEAD_H = 24          # header row (title + ▶ / ▼)

    def __init__(self, title: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(4)
        title_font = QFont(self.font())
        base = title_font.pointSizeF() or 12.0
        title_font.setPointSizeF(base + 0.5)     # slightly above the panel default
        self.arrow = QLabel(self)
        self.arrow.setFixedSize(14, self.HEAD_H)
        self.arrow.setAlignment(Qt.AlignmentFlag.AlignCenter)
        af = QFont(title_font)
        af.setPointSizeF(max(7.0, title_font.pointSizeF() * 0.75))
        self.arrow.setFont(af)
        self.arrow.setCursor(Qt.CursorShape.PointingHandCursor)
        self.arrow.mousePressEvent = lambda e: self.head.toggle()  # type: ignore[method-assign]
        row.addWidget(self.arrow)
        self.head = QToolButton(self)
        self.head.setCheckable(True)
        self.head.setChecked(True)
        self.head.setAutoRaise(True)
        self.head.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.head.setToolTip("")  # HoverCard via NavigatorRail._hints
        self.hint = f"Show or hide {title}"
        self.head.setCursor(Qt.CursorShape.PointingHandCursor)
        self.head.setFont(title_font)
        self.head.setFixedHeight(self.HEAD_H)
        self.head.setStyleSheet(
            "QToolButton { border: none; padding: 0px; margin: 0px; background: transparent; }")
        self.head.setText(title)
        self._title = title
        self.head.toggled.connect(self._on_toggle)
        row.addWidget(self.head)
        row.addStretch(1)
        self.right = QHBoxLayout()
        self.right.setContentsMargins(0, 0, 0, 0)
        self.right.setSpacing(2)
        row.addLayout(self.right)
        lay.addLayout(row)
        self.body = QWidget(self)
        self.content = QVBoxLayout(self.body)
        self.content.setContentsMargins(0, 2, 0, 0)
        self.content.setSpacing(4)
        lay.addWidget(self.body)
        self._on_toggle(True)

    def _on_toggle(self, on: bool) -> None:
        self.arrow.setText("▼" if on else "▶")
        self.body.setVisible(on)
        self.toggled.emit(on)

    def set_open(self, on: bool) -> None:
        if getattr(self, "pinned", False):
            on = True               # the only section of its page: always open
        self.head.setChecked(on)

    def pin_open(self) -> None:
        """The page's only section: the page title names it, so no fold header."""
        self.pinned = True
        self.arrow.hide()
        self.head.hide()
        self.set_open(True)


class NavigatorRail(QWidget):
    """The right-hand rail of the Genome Browser: Genome (every sequence, shaded by
    the feature density of one chosen track) and Bookmarks. Each section folds."""

    goRequested = Signal(str, int, int, str)       # chrom, start, end, label
    addBookmarkRequested = Signal()
    editBookmarkRequested = Signal(int)
    deleteBookmarkRequested = Signal(int)
    importBookmarksRequested = Signal()
    exportBookmarksRequested = Signal()
    deleteBookmarksRequested = Signal(list)        # several bookmark indices
    moveBookmarksRequested = Signal(list, str)     # indices, group ("" = no group)
    bookmarkGroupShown = Signal(object)            # None (all), "" (no group) or a name
    newBookmarkGroupRequested = Signal(list)       # indices to put in the new group
    renameBookmarkGroupRequested = Signal(str)
    deleteBookmarkGroupRequested = Signal(str)
    manageBookmarksRequested = Signal()
    densityTrackChanged = Signal(str)              # a track path, "" for none
    sortChanged = Signal(str)                      # how the sequence list is ordered
    findRequested = Signal(str, str)               # track path ("" = all), text
    findSaveRequested = Signal()                   # save the sequence hits as BED
    sectionToggled = Signal(str, bool)             # "genome" / "bookmarks", open
    trackShown = Signal(int, bool)                 # track index, shown (one at a time)
    tracksShown = Signal(list)                     # [(index, shown), ...] Shift range
    trackMoved = Signal(int, int)                  # track index, insertion slot 0..n
    trackMenuRequested = Signal(int, object)       # track index, global QPoint

    def sizeHint(self) -> QSize:
        # not the width of the longest track name: that only gives way to "…"
        return QSize(RAIL_W, super().sizeHint().height())

    def minimumSizeHint(self) -> QSize:
        # as narrow as the content allows (the Bookmarks header with + Add and ⋯),
        # with room for the scroll bar, so dragging never cuts anything off
        sb = self.style().pixelMetric(QStyle.PixelMetric.PM_ScrollBarExtent)
        if getattr(self, "folded", False):
            return QSize(self.side_tabs.width(), super().minimumSizeHint().height())
        w = max(pg["body"].minimumSizeHint().width() for pg in self._pages.values())
        w += sb + 2 + self.side_tabs.width()
        return QSize(max(RAIL_MIN_W, w), super().minimumSizeHint().height())

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)

        self.setObjectName("navigatorRail")
        self.bookmarks: list[Bookmark] = []
        self.bm_groups: list[str] = []
        self.bm_shown: str | None = None        # the group shown; None: all
        self._bm_selected: set[int] = set()     # Cmd / Shift-clicked bookmarks
        self._bm_anchor: int | None = None
        self.recent: list[Place] = []
        self._track_tip = None
        self._track_tip_for = None
        self._track_tip_timer = QTimer(self)
        self._track_tip_timer.setSingleShot(True)
        self._track_tip_timer.timeout.connect(self._show_track_tip)
        from editbrowser.widgets.track_item_popup import HoverTipBinder

        self._hints = HoverTipBinder(self, on_arm=self._hide_track_tip)
        outer = QHBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)
        # one page per tab on the right edge: Browse, Display, Find, Curate
        self._stack = QStackedWidget(self)
        outer.addWidget(self._stack, 1)
        self.side_tabs = _SideTabs([t for _k, t in RAIL_PAGES], self)
        self.side_tabs.hints = [RAIL_PAGE_HINTS.get(k, "") for k, _t in RAIL_PAGES]
        from PySide6.QtGui import QKeySequence

        self.side_tabs.keys = [QKeySequence(k).toString(QKeySequence.SequenceFormat.NativeText)
                               for k in RAIL_PAGE_KEYS]
        outer.addWidget(self.side_tabs)
        self._pages: dict[str, dict] = {}
        for key, title in RAIL_PAGES:
            self._pages[key] = self._make_page(key, title)
        self.side_tabs.currentChanged.connect(self._on_page_tab)
        # the tab in front, clicked again, folds the rail to its tabs (and back)
        self.side_tabs.currentClicked.connect(lambda: self.set_folded(not self.folded))
        self.folded = False
        self._wanted_page = ""
        for key in RAIL_OPTIONAL_PAGES:          # shown when they have something
            self.side_tabs.hidden.add(self.page_keys().index(key))
        page = self._pages["browse"]
        body, lay = page["body"], page["lay"]
        self._scroll = page["scroll"]
        self._body = body
        muted = _palette_colors(self)[2].name()

        # Genome
        self.genome = _Section("Genome", body)
        self.genome.toggled.connect(lambda on: self.sectionToggled.emit("genome", on))
        self.genome_count = QLabel("", body)
        self.genome_count.setStyleSheet(f"color: {muted};")
        dens = QHBoxLayout()
        dens.setSpacing(6)
        dl = QLabel("Density of", body)
        dl.setStyleSheet(f"color: {muted};")
        dens.addWidget(dl)
        self.density_track = _ChevronCombo(body)
        self.density_track.setObjectName("densityCombo")
        self.density_track.setFixedHeight(RAIL_FIELD_H)
        sf = QFont(self.density_track.font())
        sf.setPointSizeF(max(8.0, sf.pointSizeF() - 1.5))
        self.density_track.setFont(sf)
        self._hints.bind(
            self.density_track,
            "Which track shades the sequence bars. Features (GFF / BED): darker where "
            "more start; signal (bigWig): darker where higher. Both are scaled to the "
            "top 1% so one outlier does not pale the rest")
        self.density_track.currentIndexChanged.connect(
            lambda _i: self.densityTrackChanged.emit(str(self.density_track.currentData() or "")))
        dens.addWidget(self.density_track, 1)
        # e.g. while a BAM's coverage of every sequence is worked out
        self.map = ChromosomeMap(body)
        self.map.goRequested.connect(
            lambda c, a, b: self.goRequested.emit(c, a, b, ""))
        self.map_scroll = _PixelScrollArea(body)
        self.map_scroll.setWidget(self.map)
        self.map_scroll.setWidgetResizable(True)
        self.map_scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.map_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        # Sort (menu with a tick) + filter on the names
        self.sort = QToolButton(body)
        self.sort.setObjectName("orderBtn")
        self.sort.setText("Sort: File order ▾")
        small = _small_font(sf)
        _flat_sort_style(self.sort, muted, small)
        self.genome_count.setFont(small)
        self._hints.bind(self.sort, "Order of the sequences")
        sort_menu = QMenu(self.sort)
        self._sort_group = QActionGroup(sort_menu)
        self._sort_group.setExclusive(True)
        self._sort_actions: dict[str, object] = {}
        self._sort_key = SORT_FILE
        for label, key in SORT_CHOICES:
            act = sort_menu.addAction(label)
            act.setCheckable(True)
            act.setData(key)
            self._sort_group.addAction(act)
            self._sort_actions[key] = act
            if key == SORT_FILE:
                act.setChecked(True)
        self._sort_group.triggered.connect(self._sort_picked)
        self.sort.setMenu(sort_menu)
        self.filter = QLineEdit(body)
        self.filter.setPlaceholderText("Filter sequences…")
        self.filter.setFixedHeight(RAIL_FIELD_H)
        self.filter.setFont(sf)
        self.filter.setClearButtonEnabled(True)
        self.filter.textChanged.connect(self._apply_filter)
        self.filter.addAction(_search_icon(muted), QLineEdit.ActionPosition.LeadingPosition)
        # top: the filter (many sequences only); the count with the sort on its right;
        # what shades the bars; then the sequences
        self.genome.content.addWidget(self.filter)
        count_row = QHBoxLayout()
        count_row.setContentsMargins(0, 0, 0, 0)
        count_row.addWidget(self.genome_count)
        count_row.addStretch(1)
        count_row.addWidget(self.sort)
        self.genome.content.addLayout(count_row)
        self.genome.content.addLayout(dens)
        self.genome.content.addWidget(self.map_scroll)
        self._all_chroms: list[tuple[str, int]] = []
        lay.addWidget(self.genome)
        lay.addWidget(self._rule(body))

        # Tracks: every track in the order drawn, a tick to show or hide each
        self.tracks_section = _Section("Tracks", body)
        self.tracks_section.toggled.connect(lambda on: self.sectionToggled.emit("tracks", on))
        self.tracks_count = QLabel("", body)
        self.tracks_count.setFont(self.tracks_section.head.font())
        self.tracks_count.setStyleSheet(f"color: {muted};")
        self.tracks_count.setFixedHeight(_Section.HEAD_H)
        self.tracks_section.right.addWidget(self.tracks_count)
        tracks_body = QWidget(body)
        self.tracks_box = QVBoxLayout(tracks_body)
        self.tracks_box.setContentsMargins(0, 0, 0, 0)
        self.tracks_box.setSpacing(2)          # the track names close together
        self.tracks_scroll = _PixelScrollArea(body)
        self.tracks_scroll.setWidget(tracks_body)
        self.tracks_scroll.setWidgetResizable(True)
        self.tracks_scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.tracks_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.tracks_section.content.addWidget(self.tracks_scroll)
        _fit_list_scroll(self.tracks_scroll, 0, TRACK_ROW_H)
        self.tracks_empty = QLabel("Add tracks from the Tracks menu or by dropping files "
                                   "on the view.", body)
        self.tracks_empty.setWordWrap(True)
        self.tracks_empty.setStyleSheet(f"color: {muted};")
        self.tracks_section.content.addWidget(self.tracks_empty)
        self.track_boxes: list[QCheckBox] = []
        self._tracks_sig = None
        self._track_anchor: int | None = None   # last plain click for Shift-range ticks
        lay.addWidget(self.tracks_section)
        lay.addWidget(self._rule(body))

        # Bookmarks
        self.bm_section = _Section("Bookmarks", body)
        self.bm_section.toggled.connect(lambda on: self.sectionToggled.emit("bookmarks", on))
        self.add_btn = QToolButton(body)
        self.add_btn.setObjectName("bmAddBtn")
        self.add_btn.setText("+ Add")
        self.add_btn.setFont(sf)
        self.add_btn.setFixedHeight(RAIL_FIELD_H)
        self.add_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.add_btn.setStyleSheet(rail_button_qss("bmAddBtn"))
        self.add_btn.clicked.connect(self.addBookmarkRequested)
        self._hints.bind(
            self.add_btn,
            "Bookmark the selected region or the middle of the view (B)")
        self.bm_more = QToolButton(body)
        self.bm_more.setText("⋯")
        self.bm_more.setAutoRaise(True)
        self.bm_more.setFixedSize(22, RAIL_FIELD_H)
        self._hints.bind(
            self.bm_more,
            "Import from BED…",
            "Export to BED…")
        self.bm_more.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.bm_more.setStyleSheet(
            "QToolButton { border: none; padding: 0px 4px; margin: 0px; }"
            "QToolButton::menu-indicator { image: none; width: 0px; }")
        more = QMenu(self.bm_more)
        self.import_action = more.addAction("Import from BED…")
        self.import_action.triggered.connect(self.importBookmarksRequested)
        self.export_action = more.addAction("Export to BED…")
        self.export_action.triggered.connect(self.exportBookmarksRequested)
        self.bm_more.setMenu(more)
        # Order button (menu with a tick) + filter field.
        self.bm_sort = QToolButton(body)
        self.bm_sort.setObjectName("bmOrderBtn")
        self.bm_sort.setText("Sort: Added ▾")
        bsf = _small_font(sf)
        _flat_sort_style(self.bm_sort, muted, bsf)
        self._hints.bind(self.bm_sort, "Order of the list")
        bm_menu = QMenu(self.bm_sort)
        self._bm_sort_group = QActionGroup(bm_menu)
        self._bm_sort_group.setExclusive(True)
        self._bm_sort_actions: dict[str, object] = {}
        self._bm_sort_key = BM_SORT_ADDED
        for label, key in BM_SORT_CHOICES:
            act = bm_menu.addAction(label)
            act.setCheckable(True)
            act.setData(key)
            self._bm_sort_group.addAction(act)
            self._bm_sort_actions[key] = act
            if key == BM_SORT_ADDED:
                act.setChecked(True)
        self._bm_sort_group.triggered.connect(self._bm_sort_picked)
        self.bm_sort.setMenu(bm_menu)
        # which group is shown: the same small grey button as Sort
        self.bm_group = QToolButton(body)
        self.bm_group.setObjectName("bmGroupBtn")
        self.bm_group.setText("Group: All ▾")
        _flat_sort_style(self.bm_group, muted, bsf)
        self._hints.bind(self.bm_group, "Show one group of bookmarks, or all of them")
        self._bm_group_menu = QMenu(self.bm_group)
        self._bm_group_menu.aboutToShow.connect(self._fill_bm_group_menu)
        self.bm_group.setMenu(self._bm_group_menu)
        self.bm_filter = QLineEdit(body)
        self.bm_filter.setPlaceholderText("Filter bookmarks…")
        self.bm_filter.setFixedHeight(RAIL_FIELD_H)
        self.bm_filter.setFont(sf)
        self.bm_filter.setClearButtonEnabled(True)
        self.bm_filter.textChanged.connect(lambda _t: self._rebuild_bookmarks())
        self.bm_filter.addAction(_search_icon(muted),
                                 QLineEdit.ActionPosition.LeadingPosition)
        # top: the filter (full width, as Find's search box), + Add and ⋯ beside it;
        # then the count with the sort on its right; then the list
        bm_tools = QHBoxLayout()
        bm_tools.setContentsMargins(0, 0, 0, 0)
        bm_tools.setSpacing(4)
        # Manage: the window with every group (new, rename, delete, move bookmarks)
        self.manage_btn = QToolButton(body)
        self.manage_btn.setObjectName("bmManageBtn")
        self.manage_btn.setText("Manage")
        self.manage_btn.setFont(sf)
        self.manage_btn.setFixedHeight(RAIL_FIELD_H)
        self.manage_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.manage_btn.setStyleSheet(rail_button_qss("bmManageBtn"))
        self.manage_btn.clicked.connect(self.manageBookmarksRequested)
        self._hints.bind(self.manage_btn,
                         "Manage bookmarks: groups, and moving bookmarks between them")
        # the filter gives way first, so the button row never widens the panel
        self.bm_filter.setMinimumWidth(26)
        bm_tools.addWidget(self.bm_filter, 1)
        bm_tools.addWidget(self.add_btn)
        bm_tools.addWidget(self.manage_btn)
        # no ⋯ button (qian 2026-12-13): Import / Export are in the Bookmarks menu and
        # on a bookmark's right-click; the button stays hidden for older callers
        self.bm_more.hide()
        self.bm_section.content.addLayout(bm_tools)
        self.bm_count = QLabel("", body)
        self.bm_count.setFont(bsf)
        self.bm_count.setStyleSheet(f"color: {muted};")
        # count on the left, Group and Sort on the right; Group and Sort go to a
        # line of their own when the panel is narrow (the row never sets its width)
        bm_pick = QWidget(body)
        pick_lay = QHBoxLayout(bm_pick)
        pick_lay.setContentsMargins(0, 0, 0, 0)
        pick_lay.setSpacing(10)
        pick_lay.addWidget(self.bm_group)
        pick_lay.addWidget(self.bm_sort)
        self.bm_count_row = _WrapRow(body)
        self.bm_count_row.add(self.bm_count)
        self.bm_count_row.add(bm_pick, right=True)
        self.bm_section.content.addWidget(self.bm_count_row)
        self.bm_count.hide()
        self.bm_sort.hide()
        self.bm_group.hide()
        bm_body = QWidget(body)
        self.bm_box = QVBoxLayout(bm_body)
        self.bm_box.setContentsMargins(0, 0, 0, 0)
        self.bm_box.setSpacing(2)
        self.bm_box.setAlignment(Qt.AlignmentFlag.AlignTop)
        self.bm_scroll = _PixelScrollArea(body)
        self.bm_scroll.setWidget(bm_body)
        self.bm_scroll.setWidgetResizable(True)
        self.bm_scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.bm_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.bm_section.content.addWidget(self.bm_scroll)
        _fill_list_scroll(self.bm_scroll, 0)
        self.bm_empty = QLabel("Press B to bookmark the place in view, with a note, or import a BED file from the Bookmarks menu.", body)
        self.bm_empty.setWordWrap(True)
        self.bm_empty.setStyleSheet(f"color: {muted};")
        self.bm_section.content.addWidget(self.bm_empty)
        self._bm_fill = QSpacerItem(0, 0, QSizePolicy.Policy.Minimum,
                                    QSizePolicy.Policy.Expanding)
        self.bm_section.content.addItem(self._bm_fill)
        # Bookmarks has a tab (page) of its own
        bm_page = self._pages["bookmarks"]
        bm_page["lay"].addWidget(self.bm_section, 1)      # the list fills the page
        self.bm_section.pin_open()
        lay.addLayout(page["extra"])
        lay.addStretch(1)

        # Find: features of one annotation track (or all of them) by name, ID or note
        self.find_section = _Section("Find", body)
        self.find_section.toggled.connect(lambda on: self.sectionToggled.emit("find", on))
        self.find_count = QLabel("", body)
        self.find_count.setStyleSheet(f"color: {muted};")
        cf = QFont(self.find_count.font())
        cf.setPointSizeF(max(8.0, (cf.pointSizeF() or 12.0) - 1.0))
        self.find_count.setFont(cf)
        self.find_track = _ChevronCombo(body)
        self.find_track.setObjectName("densityCombo")
        self.find_track.setFixedHeight(RAIL_FIELD_H)
        self.find_track.setFont(sf)
        self._hints.bind(
            self.find_track,
            "Which annotation track to search (GFF, GTF, BED…); "
            "mapped reads are not searched")
        self.find_track.currentIndexChanged.connect(lambda _i: self._find_mode_changed())
        self.find_box = QLineEdit(body)
        self.find_box.setPlaceholderText("Gene name, ID or note…")
        self.find_box.setFixedHeight(RAIL_FIELD_H)
        self.find_box.setFont(sf)
        self.find_box.setClearButtonEnabled(True)
        self.find_box.addAction(_search_icon(muted),
                                QLineEdit.ActionPosition.LeadingPosition)
        self._find_timer = QTimer(self)
        self._find_timer.setSingleShot(True)
        self._find_timer.setInterval(FIND_DEBOUNCE_MS)
        self._find_timer.timeout.connect(self._find_now)
        self.find_box.textChanged.connect(lambda _t: self._find_timer.start())
        # Enter searches even with one character; typing waits for FIND_MIN_CHARS.
        self.find_box.returnPressed.connect(lambda: self._find_now(force=True))
        # the search box on top, full width; under it the track searched, the same
        # width and left edge (no "In" label beside it: it pushed the box out of line),
        # then the count and the results, which fill the rest of the page
        self.find_section.content.addWidget(self.find_box)
        self.find_section.content.addWidget(self.find_track)
        # searching the bases: how many differences are allowed, one strand or both
        # it wraps (Both strands and Save BED go to a line below) when the panel is
        # narrow, so in the Sequence (bases) search the panel can still be dragged narrow
        self.find_opts = _WrapRow(body)
        mm = QWidget(self.find_opts)
        opts = QHBoxLayout(mm)
        opts.setContentsMargins(0, 0, 0, 0)
        opts.setSpacing(6)
        ml = QLabel("Mismatches", mm)
        ml.setFont(sf)
        ml.setStyleSheet(f"color: {muted};")
        self.find_mismatches = QSpinBox(mm)
        self.find_mismatches.setRange(0, 20)
        self.find_mismatches.setFixedHeight(RAIL_FIELD_H)
        self.find_mismatches.setFont(sf)
        self.find_mismatches.setToolTip(
            "Positions of the query that may differ from the sequence (at most a "
            "third of its bases)")
        self.find_both = QCheckBox("Both strands", self.find_opts)
        self.find_both.setFont(sf)
        self.find_both.setChecked(True)
        self.find_save = QToolButton(self.find_opts)
        self.find_save.setText("Save BED…")
        self.find_save.setAutoRaise(True)
        self.find_save.setFont(sf)
        self.find_save.setCursor(Qt.CursorShape.PointingHandCursor)
        self.find_save.setToolTip("Save the places found as a BED file")
        self.find_save.setEnabled(False)
        self.find_save.clicked.connect(self.findSaveRequested.emit)
        opts.addWidget(ml)
        opts.addWidget(self.find_mismatches)
        self.find_opts.add(mm)
        self.find_opts.add(self.find_both)
        self.find_opts.add(self.find_save, right=True)
        self.find_opts.setVisible(False)
        self.find_mismatches.valueChanged.connect(lambda _v: self._find_now(force=True))
        self.find_both.toggled.connect(lambda _on: self._find_now(force=True))
        self.find_section.content.addWidget(self.find_opts)
        self.find_section.content.addSpacing(2)
        self.find_section.content.addWidget(self.find_count)
        # an empty count line would leave a gap under the drop-down (qian 2026-12-14)
        self.find_count.setVisible(False)
        find_body = QWidget(body)
        self.find_results = QVBoxLayout(find_body)
        self.find_results.setContentsMargins(0, 0, 0, 0)
        self.find_results.setSpacing(2)
        self.find_results.setAlignment(Qt.AlignmentFlag.AlignTop)
        self.find_scroll = _PixelScrollArea(body)
        self.find_scroll.setWidget(find_body)
        self.find_scroll.setWidgetResizable(True)
        self.find_scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.find_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.find_section.content.addWidget(self.find_scroll)
        self.find_note = QLabel("Add a GFF, GTF or BED track to search its features.", body)
        self.find_note.setWordWrap(True)
        self.find_note.setStyleSheet(f"color: {muted};")
        self.find_section.content.addWidget(self.find_note)
        # with no results the controls stay at the top (the spacer takes the height)
        self._find_fill = QSpacerItem(0, 0, QSizePolicy.Policy.Minimum,
                                      QSizePolicy.Policy.Expanding)
        self.find_section.content.addItem(self._find_fill)
        _fill_list_scroll(self.find_scroll, 0, self._find_fill, self.find_section.content)
        self._find_last = ("", "")
        find_page = self._pages["find"]
        find_page["lay"].addWidget(self.find_section, 1)   # the results fill the page
        self.find_section.pin_open()
        for key in ("bookmarks", "find", "display", "curate", "team", "sessions"):
            pg = self._pages[key]
            pg["lay"].addLayout(pg["extra"])
            if key not in ("bookmarks", "find"):      # those lists take the height
                pg["lay"].addStretch(1)
        # kept for callers that add sections (each goes on its own page now)
        self._extra = self._pages["curate"]["extra"]
        self._extra_body = self._pages["curate"]["body"]
        for sec in (self.genome, self.tracks_section, self.bm_section, self.find_section):
            self._hints.bind(sec.head, sec.hint)
        # one flat panel background, like the main window's side panels: the
        # sequence list sits on it with no box of its own
        self.map_scroll.viewport().setAutoFillBackground(False)
        self.map.setAutoFillBackground(False)
        for pg in self._pages.values():
            pg["scroll"].viewport().setAutoFillBackground(False)
        for area in (self.tracks_scroll, self.bm_scroll, self.find_scroll,
                     self.map_scroll):
            area.viewport().setAutoFillBackground(False)
            area.verticalScrollBar().valueChanged.connect(self._on_rail_scrolled)
        self.setStyleSheet(
            "QWidget#navigatorRail, QWidget#navigatorBody { background: palette(window); }"
            "QScrollArea { background: transparent; border: none; }"
            "QLineEdit { border: 1px solid palette(midlight); border-radius: 6px;"
            " padding: 0px 8px; background: palette(base); }"
            "QLineEdit:focus { border-color: #3d7be0; }"
            + _COMBO_QSS + _SCROLLBAR_QSS)

    def _on_rail_scrolled(self, _value: int = 0) -> None:
        """Drop hover cards while the outer rail moves (they would lag the scroll)."""
        self._hints.hide()
        self._hide_track_tip()

    def add_section(self, title: str) -> "_Section":
        """A section of the rail's own style on its page (``SECTION_PAGE``), hidden
        until shown. The only section of a page shows without a fold header."""
        key = SECTION_PAGE.get(title, "curate")
        page = self._pages[key]
        holder = QWidget(page["body"])
        box = QVBoxLayout(holder)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(page["extra"].spacing())
        sec = _Section(title, holder)
        self._hints.bind(sec.head, sec.hint)
        box.addWidget(sec)
        rule = self._rule(holder)
        box.addWidget(rule)
        page["extra"].addWidget(holder)
        sec.holder = holder
        sec.page = key
        if key in ("display", "curate", "team", "sessions"):     # alone on its page
            sec.pin_open()
            rule.hide()
        holder.hide()
        return sec

    pageChanged = Signal(str)                      # "browse" / "display" / …

    def _make_page(self, key: str, title: str) -> dict:
        """One page of the rail: its sections, straight from the top (no title line)."""
        scroll = _PixelScrollArea(self._stack)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.verticalScrollBar().valueChanged.connect(self._on_rail_scrolled)
        body = QWidget()
        body.setObjectName("navigatorBody")
        scroll.setWidget(body)
        lay = QVBoxLayout(body)
        lay.setContentsMargins(10, 6, 6, 6)    # left pad so form labels are not clipped
        lay.setSpacing(6)          # a little air between section headers; rules add the break
        head = QLabel(title, body)
        head.setObjectName("railPageTitle")
        hf = QFont(head.font())
        hf.setBold(True)
        hf.setPointSizeF((hf.pointSizeF() or 12.0) + 1.5)
        head.setFont(hf)
        head.hide()                # the tab names the page: the sections start at the top
        extra = QVBoxLayout()
        extra.setContentsMargins(0, 0, 0, 0)
        extra.setSpacing(lay.spacing())
        self._stack.addWidget(scroll)
        return {"key": key, "title": head, "scroll": scroll, "body": body, "lay": lay,
                "extra": extra}

    def page_keys(self) -> list[str]:
        return [k for k, _t in RAIL_PAGES]

    def page_hidden(self, key: str) -> bool:
        keys = self.page_keys()
        return key in keys and keys.index(key) in self.side_tabs.hidden

    def set_page_hidden(self, key: str, hidden: bool) -> None:
        """Show or hide a page's tab (the Online tab follows the genome). A hidden
        page in front gives way to Browse."""
        keys = self.page_keys()
        if key not in keys or hidden == self.page_hidden(key):
            return
        i = keys.index(key)
        if hidden:
            self.side_tabs.hidden.add(i)
            if self.side_tabs.current == i:
                self.side_tabs.set_current(0)
        else:
            self.side_tabs.hidden.discard(i)
            if self._wanted_page == key:      # it was in front when the app closed
                self.side_tabs.set_current(i)
        self.side_tabs.updateGeometry()
        self.side_tabs.update()

    def page_layout(self, key: str) -> QVBoxLayout:
        """The layout of a page's body (for a widget that fills the page)."""
        return self._pages[key]["lay"]

    def current_page(self) -> str:
        return self.page_keys()[self.side_tabs.current]

    def show_page(self, key: str) -> None:
        """Bring a page to the front (its tab turns blue)."""
        if key in self._pages:
            self.side_tabs.set_current(self.page_keys().index(key))

    def press_page(self, key: str) -> None:
        """A page's key (⌘1 … ⌘7): that page to the front; the key of the page already
        in front folds the rail to its tabs, or opens it again (as a click does)."""
        if key not in self._pages or self.page_hidden(key):
            return
        if key == self.current_page():
            self.set_folded(not self.folded)
        else:
            self.show_page(key)

    def show_section(self, sec: "_Section") -> None:
        """The page holding ``sec`` to the front, the section open."""
        for key, pg in self._pages.items():
            if pg["body"].isAncestorOf(sec):
                self.show_page(key)
                break
        sec.set_open(True)

    foldedChanged = Signal(bool)

    def set_folded(self, on: bool, remember: bool = True) -> None:
        """Only the tabs (the pages folded away), or the page in front again
        (``remember``: kept for the next start)."""
        on = bool(on)
        if on == self.folded:
            return
        self.folded = on
        self._hints.hide()
        self._hide_track_tip()
        self._stack.setVisible(not on)
        self.side_tabs.folded = on          # no tab is blue while the pages are away
        self.side_tabs.update()
        self.setMaximumWidth(self.side_tabs.width() if on else 16777215)
        self.setMinimumWidth(self.side_tabs.width() if on else 0)
        if remember:
            try:
                from PySide6.QtCore import QSettings

                QSettings().setValue(RAIL_FOLDED_KEY, on)
            except Exception:  # noqa: BLE001 - only a remembered state
                pass
        self.foldedChanged.emit(on)

    def _on_page_tab(self, i: int) -> None:
        self.set_folded(False)
        self._hints.hide()
        self._hide_track_tip()
        key = self.page_keys()[i]
        self._stack.setCurrentWidget(self._pages[key]["scroll"])
        try:
            from PySide6.QtCore import QSettings

            QSettings().setValue(RAIL_PAGE_KEY, key)
        except Exception:  # noqa: BLE001 - only a remembered tab
            pass
        self.pageChanged.emit(key)

    def restore_page(self) -> None:
        """The page that was in front last time."""
        from PySide6.QtCore import QSettings

        key = str(QSettings().value(RAIL_PAGE_KEY, "browse") or "browse")
        # never the Online page at start: its list is read from UCSC only on a click
        self._wanted_page = "" if key in RAIL_OPTIONAL_PAGES else key
        self.show_page(key if key in self._pages and not self.page_hidden(key)
                       else "browse")
        folded = QSettings().value(RAIL_FOLDED_KEY, False)
        self.set_folded(str(folded).lower() in ("1", "true"))

    @staticmethod
    def _rule(parent: QWidget) -> QFrame:
        r = QFrame(parent)
        r.setFrameShape(QFrame.Shape.HLine)
        r.setStyleSheet("color: palette(mid);")
        r.setFixedHeight(1)
        return r

    def sections(self, page: str | None = None) -> list["_Section"]:
        """Every foldable section of the rail (or of one page), top to bottom."""
        keys = [page] if page else self.page_keys()
        return [s for k in keys for s in self._pages[k]["body"].findChildren(_Section)
                if not getattr(s, "pinned", False)]

    def set_all_open(self, on: bool, page: str | None = None) -> None:
        for sec in self.sections(page):
            sec.set_open(on)

    def contextMenuEvent(self, event) -> None:  # noqa: N802
        """Right-click on the rail (a header or empty space): open or fold every
        section at once. Rows and lists with menus of their own keep those."""
        self._hints.hide()
        page = self.current_page()
        if not self.sections(page):
            # a page with nothing to fold (Team): no Expand all / Collapse all
            event.accept()
            return
        menu = QMenu(self)
        menu.addAction("Expand all", lambda: self.set_all_open(True, page))
        menu.addAction("Collapse all", lambda: self.set_all_open(False, page))
        menu.exec(event.globalPos())
        event.accept()

    # ------------------------------------------------ genome

    def set_chroms(self, chroms: list[tuple[str, int]]) -> None:
        self._all_chroms = list(chroms)
        n = len(chroms)
        self.genome_count.setText(f"{n:,} sequences" if n > 1 else "")
        self.genome_count.setVisible(n > 1)
        self.filter.setVisible(n > 12)
        self.sort.setVisible(n > 1)
        self._apply_filter()

    def set_sort(self, key: str) -> None:
        act = self._sort_actions.get(key) or self._sort_actions.get(SORT_FILE)
        if act is not None:
            act.setChecked(True)
        self._sort_key = key if key in self._sort_actions else SORT_FILE
        self._show_sort()
        self._apply_filter()

    def _sort_picked(self, action) -> None:
        key = str(action.data() or SORT_FILE)
        self._sort_key = key
        self._show_sort()
        self._apply_filter()
        self.sortChanged.emit(key)

    def _show_sort(self) -> None:
        label = dict((k, t) for t, k in SORT_CHOICES).get(self._sort_key, "File order")
        self.sort.setText(f"Sort: {label} ▾")

    def _sorted(self, chroms: list[tuple[str, int]]) -> list[tuple[str, int]]:
        key = self._sort_key or SORT_FILE
        if key == SORT_NAME:
            return sorted(chroms, key=lambda c: natural_key(c[0]))
        if key == SORT_LENGTH:
            return sorted(chroms, key=lambda c: -c[1])
        if key == SORT_DENSITY:
            dens = self.map.density or {}
            return sorted(chroms, key=lambda c: -sum(dens.get(c[0], ()) or (0,)))
        return list(chroms)

    def _apply_filter(self, *_a) -> None:
        q = self.filter.text().strip().lower()
        chroms = [c for c in self._all_chroms if q in c[0].lower()] if q else self._all_chroms
        chroms = self._sorted(chroms)
        self.map.set_chroms(chroms)
        self.map_scroll.setFixedHeight(min(self.map.minimumHeight(), 10 * ChromosomeMap.ROW_H + 6))
        self._scroll_to_current()

    def set_view(self, chrom: str, a: int, b: int) -> None:
        changed = chrom != self.map.current
        if not changed and self.map.view == (a, b):
            return
        old = self.map.row_of(self.map.current)
        self.map.current = chrom
        self.map.view = (a, b)
        self.map.view_w = b - a
        # only the rows that change are drawn again (not every sequence's density bar)
        for i in {old, self.map.row_of(chrom)}:
            if i >= 0:
                self.map.update(0, i * self.map.ROW_H, self.map.width(), self.map.ROW_H)
        if changed:
            self._scroll_to_current()

    def _scroll_to_current(self) -> None:
        i = self.map.row_of(self.map.current)
        if i >= 0:
            self.map_scroll.ensureVisible(10, i * ChromosomeMap.ROW_H + ChromosomeMap.ROW_H // 2,
                                          0, ChromosomeMap.ROW_H)

    def set_density(self, density: dict[str, list[float]]) -> None:
        """Values 0–1 along each sequence: darker is more."""
        self.map.density = density
        if self._sort_key == SORT_DENSITY:
            self._apply_filter()
        self.map.update()

    # ------------------------------------------------ find

    def set_find_tracks(self, tracks: list[tuple[str, str]], sequence: bool = False) -> None:
        """The annotation tracks that can be searched: (path, name). ``sequence``:
        the bases of the sequence in view can be searched too (the last entry)."""
        combo = self.find_track
        # what the user chose stays chosen; nothing chosen yet: the first entry (the
        # bases are the last one, so they are not searched by default)
        current = getattr(self, "_find_pick", None)
        combo.blockSignals(True)
        combo.clear()
        if len(tracks) > 1:
            combo.addItem("All annotation tracks", "")
        for path, name in tracks:
            combo.addItem(name, path)
        if sequence:
            combo.addItem(FIND_SEQUENCE_NAME, FIND_SEQUENCE)
        k = combo.findData(current) if current is not None else 0
        combo.setCurrentIndex(max(k, 0))
        combo.blockSignals(False)
        has = bool(tracks) or sequence
        self.find_track.setEnabled(has)
        self.find_box.setEnabled(has)
        self._find_mode_changed(search=False)
        if has and self.find_note.text().startswith("Add a GFF"):
            self.find_note.setText(self._find_hint())   # a feature track was added since
            self.find_note.setVisible(not self.find_box.text().strip())
        if not has:
            self.set_find_results([], 0)
            self.find_note.setText("Add a GFF, GTF or BED track to search its features.")
            self.find_note.setVisible(True)

    def find_sequence_mode(self) -> bool:
        """True when the Find page searches the bases, not the annotation."""
        return self.find_track.currentData() == FIND_SEQUENCE

    def _find_hint(self) -> str:
        return FIND_SEQUENCE_HINT if self.find_sequence_mode() else FIND_EMPTY_HINT

    def _find_mode_changed(self, search: bool = True) -> None:
        """Annotation or bases: the box's hint and the options under it follow."""
        if search:                                   # chosen by hand, not by a refill
            self._find_pick = self.find_track.currentData()
        seq = self.find_sequence_mode()
        self.find_opts.setVisible(seq)
        self.find_box.setPlaceholderText("Bases, e.g. GGATCCNNRY…" if seq
                                         else "Gene name, ID or note…")
        if not self.find_box.text().strip() and self.find_box.isEnabled():
            self.find_note.setText(self._find_hint())
        if search:
            self._find_last = ("", "")
            self._find_now(force=seq)

    def set_find_status(self, text: str) -> None:
        """A line under the box while a long search runs ("Searching… 40 %")."""
        self.find_count.setText(text)
        self.find_count.setVisible(bool(text))
        if text:
            self.find_note.setVisible(False)

    def set_find_message(self, text: str) -> None:
        """No results, and why (a query that cannot be searched)."""
        self.set_find_results([], 0)
        self.find_note.setText(text)
        self.find_note.setVisible(True)

    def _find_now(self, force: bool = False) -> None:
        self._find_timer.stop()
        text = self.find_box.text().strip()
        path = str(self.find_track.currentData() or "")
        seq = path == FIND_SEQUENCE
        if not text:
            self._find_last = ("", "")
            self.set_find_results([], 0)
            return
        # While typing, wait for a couple of characters so each keystroke is not a
        # search (bases: for a query long enough to be worth a pass over the sequence).
        if not force and len(text) < (FIND_SEQUENCE_MIN_TYPED if seq else FIND_MIN_CHARS):
            if self._find_last != ("", ""):
                self._find_last = ("", "")
                self.set_find_results([], 0)
            self.find_count.setText("")
            self.find_count.setVisible(False)
            self.find_note.setVisible(False)
            return
        key = text
        if seq:
            key = f"{text}|{self.find_mismatches.value()}|{int(self.find_both.isChecked())}"
        if (path, key) == self._find_last:
            return
        self._find_last = (path, key)
        self.findRequested.emit(path, text)

    def set_find_results(self, hits: list, total: int, more: bool = False) -> None:
        """``hits``: (name, chrom, start, end, detail); ``total`` found (more may exist
        than are listed). ``more``: the search stopped at these, how many more is
        not known."""
        self._clear(self.find_results)
        self.find_hits = list(hits)
        for name, chrom, a, b, detail in hits:
            where = f"{chrom}:{a + 1:,}-{b:,}"
            tip = [name, where] + ([detail] if detail else [])
            # the name on a line of its own (the full width), place and kind under it
            under = f"{chrom}:{a + 1:,}" + (f" ({detail})" if detail else "")
            row = _ListRow(name, under, parent=self.find_scroll.widget(),
                           tip_lines=tip, name_first=True,
                           tip_delay_ms=TRACK_HOVER_DELAY_MS)
            row.clicked.connect(lambda c=chrom, a_=a, b_=b, n=name:
                                self.goRequested.emit(c, a_, b_, n))
            row.hoverText.connect(self._arm_track_tip)
            row.hoverLeft.connect(self._hide_track_tip)
            self.find_results.addWidget(row)
        _fill_list_scroll(self.find_scroll, len(hits), self._find_fill,
                          self.find_section.content)
        text = self.find_box.text().strip()
        if not text:
            self.find_count.setText("")
        elif more and hits:
            self.find_count.setText(f"first {len(hits):,} found, there are more")
        elif total > len(hits):
            self.find_count.setText(f"first {len(hits):,} of {total:,}")
        else:
            self.find_count.setText(f"{total:,} found" if total else "")
        self.find_count.setVisible(bool(self.find_count.text()))  # no empty gap line
        if not self.find_box.isEnabled():
            pass                                  # "Add a GFF, GTF or BED track…" stays
        elif text and not hits:
            self.find_note.setText("Nothing matches.")
            self.find_note.setVisible(True)
        elif not text:
            self.find_note.setText(self._find_hint())
            self.find_note.setVisible(True)
        else:
            self.find_note.setVisible(False)
        self.find_count.setVisible(bool(self.find_count.text()))
        self.find_save.setEnabled(bool(hits) and self.find_sequence_mode())


    def set_density_tracks(self, tracks: list[tuple[str, str]], current: str) -> None:
        """The tracks that can shade the bars: (path, name)."""
        combo = self.density_track
        combo.blockSignals(True)
        combo.clear()
        combo.addItem("None", "")
        for path, name in tracks:
            combo.addItem(name, path)
        k = combo.findData(current)
        combo.setCurrentIndex(max(k, 0))
        combo.blockSignals(False)

    # ------------------------------------------------ tracks

    def set_tracks(self, tracks: list[tuple[str, bool, str]]) -> None:
        """The tracks in the order they are drawn: (name, shown, path)."""
        sig = tuple(tracks)
        if sig == self._tracks_sig:
            return
        self._hide_track_tip()
        self._tracks_sig = sig
        self._clear(self.tracks_box)
        self.track_boxes = []
        if self._track_anchor is not None and self._track_anchor >= len(tracks):
            self._track_anchor = None
        for i, (name, shown, path) in enumerate(tracks):
            box = _ElidedCheck(name, path=path or "")
            small = QFont(box.font())
            small.setPointSizeF(max(8.0, small.pointSizeF() - 1.5))   # a little smaller
            box.setFont(small)
            box.setChecked(shown)
            box.toggled.connect(lambda on, i=i: self._on_track_toggled(i, bool(on)))
            box.dragMoved.connect(lambda y, i=i: self._track_drag_at(i, y))
            box.dragDone.connect(lambda y, i=i: self._track_drop_at(i, y))
            box.hoverText.connect(self._arm_track_tip)
            box.hoverLeft.connect(self._hide_track_tip)
            box.menuRequested.connect(
                lambda pos, i=i: self.trackMenuRequested.emit(i, pos))
            self.tracks_box.addWidget(box)
            self.track_boxes.append(box)
        _fit_list_scroll(self.tracks_scroll, len(tracks), TRACK_ROW_H,
                         max_rows=TRACK_LIST_ROWS)
        n_on = sum(1 for _n, on, _t in tracks if on)
        self.tracks_count.setText(f"{n_on} of {len(tracks)} shown" if n_on < len(tracks)
                                  else (f"{len(tracks)}" if tracks else ""))
        self.tracks_empty.setVisible(not tracks)

    def _arm_track_tip(self, widget) -> None:
        """Show the figure-2 name + detail card (tracks dwell; bookmarks like reads)."""
        needed = getattr(widget, "tip_needed", None)
        if callable(needed) and not needed():
            # Bookmarks / Find: name and place already fit — no duplicate info window.
            if widget is self._track_tip_for:
                self._hide_track_tip()
            return
        if widget is self._track_tip_for and self._track_tip is not None:
            return
        self._hints.hide()
        self._hide_track_tip()
        self._track_tip_for = widget
        delay = getattr(widget, "tip_delay_ms", TRACK_HOVER_DELAY_MS)
        if delay is None:
            delay = TRACK_HOVER_DELAY_MS
        if int(delay) <= 0:
            self._show_track_tip()
        else:
            self._track_tip_timer.start(int(delay))

    def _hide_track_tip(self, _box=None) -> None:
        self._track_tip_timer.stop()
        tip = self._track_tip
        self._track_tip = None
        self._track_tip_for = None
        if tip is not None:
            tip.hide()
            tip.close()
            tip.deleteLater()

    def _tip_lines_for(self, widget) -> list[str]:
        if isinstance(widget, _ElidedCheck):
            name, path = widget.full_text(), widget.path
            return [name] + ([path] if path and path != name else [])
        return list(getattr(widget, "tip_lines", ()) or ())

    def _show_track_tip(self) -> None:
        """Rounded HoverCard (same style as track-label tips in the view)."""
        from editbrowser.widgets.track_item_popup import HoverCard

        widget = self._track_tip_for
        if widget is None or not widget.isVisible():
            return
        # Still under this row (or a child label / colour dot)? Crossing away cancels.
        under = QApplication.widgetAt(QCursor.pos())
        over = under is widget
        w = under
        while w is not None and not over:
            if w is widget:
                over = True
                break
            w = w.parentWidget()
        if not over:
            self._hide_track_tip()
            return
        lines = [ln for ln in self._tip_lines_for(widget) if ln]
        if not lines:
            return
        host = self.window() or self
        tip = HoverCard(lines=lines, parent=host,
                        compact=bool(getattr(widget, "tip_compact", False)))
        self._track_tip = tip
        tip.show_at(QCursor.pos())

    def _on_track_toggled(self, i: int, on: bool) -> None:
        """One tick, or Shift-click: the same shown state from the last click through ``i``."""
        shift = bool(QApplication.keyboardModifiers() & Qt.KeyboardModifier.ShiftModifier)
        if shift and self._track_anchor is not None and self.track_boxes:
            a, b = sorted((self._track_anchor, i))
            b = min(b, len(self.track_boxes) - 1)
            changes: list[tuple[int, bool]] = []
            for k in range(a, b + 1):
                box = self.track_boxes[k]
                if box.isChecked() != on:
                    box.blockSignals(True)
                    box.setChecked(on)
                    box.blockSignals(False)
                changes.append((k, on))
            # Keep emitting trackShown for the clicked row (compat) and a batch for the rest.
            self.tracksShown.emit(changes)
            return
        self._track_anchor = i
        self.trackShown.emit(i, on)
        self.tracksShown.emit([(i, on)])

    def _track_slot(self, gy: float) -> int:
        """The gap (0 = above the first name) nearest global y ``gy``."""
        for k, box in enumerate(self.track_boxes):
            mid = box.mapToGlobal(box.rect().center()).y()
            if gy < mid:
                return k
        return len(self.track_boxes)

    def _drop_line(self) -> QFrame:
        line = getattr(self, "_track_line", None)
        if line is None:
            line = QFrame(self._body)
            line.setFixedHeight(2)
            line.setStyleSheet("background: #3d7be0;")
            self._track_line = line
        return line

    def _track_drag_at(self, i: int, gy: float) -> None:
        """While a name is dragged: a blue line where it would go."""
        boxes = self.track_boxes
        if not boxes:
            return
        k = self._track_slot(gy)
        ref = boxes[min(k, len(boxes) - 1)]
        top = ref.mapTo(self._body, ref.rect().topLeft())
        y = top.y() - 2 if k < len(boxes) else top.y() + ref.height()
        line = self._drop_line()
        line.setGeometry(top.x(), int(y), ref.width(), 2)
        line.setVisible(k not in (i, i + 1))      # no line where it already is
        line.raise_()

    def _track_drop_at(self, i: int, gy: float) -> None:
        line = getattr(self, "_track_line", None)
        if line is not None:
            line.hide()
        k = self._track_slot(gy)
        if k in (i, i + 1):
            return
        self.trackMoved.emit(i, k)

    # ------------------------------------------------ bookmarks

    @staticmethod
    def _clear(box: QVBoxLayout) -> None:
        while box.count():
            w = box.takeAt(0).widget()
            if w is not None:
                w.deleteLater()

    def set_bookmarks(self, bookmarks: list[Bookmark], groups: list[str] | None = None,
                      shown=_KEEP) -> None:
        """The bookmarks, the groups (empty ones too) and the group shown (None: all,
        "": those without a group)."""
        self.bookmarks = list(bookmarks)
        self._bm_selected.clear()
        self._bm_anchor = None
        if groups is not None:
            self.bm_groups = list(groups)
        self.bm_groups = bookmark_group_names(self.bookmarks, self.bm_groups)
        if shown is not _KEEP:
            self.bm_shown = shown
        if self.bm_shown is not None and (
                (self.bm_shown and self.bm_shown not in self.bm_groups)
                or (not self.bm_shown and not self.bm_groups)):
            self.bm_shown = None
        self.export_action.setEnabled(bool(self.bookmarks))
        has = bool(self.bookmarks)
        self.bm_sort.setVisible(has)
        self.bm_count.setVisible(has)
        self.bm_group.setVisible(has or bool(self.bm_groups))
        self.bm_filter.setEnabled(has)
        self._apply_bm_shown()

    def shown_bookmarks(self) -> list[Bookmark]:
        """The bookmarks of the group shown (all when no group is picked)."""
        return bookmarks_in_group(self.bookmarks, self.bm_shown)

    def _apply_bm_shown(self) -> None:
        """Group button text, overview dots and the list for the group shown."""
        name = group_label(self.bm_shown)
        if len(name) > 18:
            name = name[:8] + "…" + name[-8:]
        self.bm_group.setText(f"Group: {name} ▾")
        self.map.marks = [(b.chrom, (b.start + b.end) // 2, b.color)
                          for b in self.shown_bookmarks()]
        self.map.update()
        self._rebuild_bookmarks()
        row = getattr(self, "bm_count_row", None)
        if row is not None:
            row.updateGeometry()
            row._place()

    def show_bookmark_group(self, group: str | None) -> None:
        """Show one group (None: all) and tell the window."""
        if group == self.bm_shown:
            return
        self.bm_shown = group
        self._bm_selected.clear()
        self._bm_anchor = None
        self._apply_bm_shown()
        self.bookmarkGroupShown.emit(group)

    def _fill_bm_group_menu(self) -> None:
        from editbrowser.widgets.common import menu_name

        m = self._bm_group_menu
        m.clear()
        fill_bookmark_group_menu(m, self.bookmarks, self.bm_groups, self.bm_shown,
                                 self.show_bookmark_group, menu_name)
        m.addSeparator()
        m.addAction("Manage bookmarks…", self.manageBookmarksRequested.emit)

    def _bm_sort_picked(self, action) -> None:
        key = str(action.data() or BM_SORT_ADDED)
        if key == self._bm_sort_key:
            return
        self._bm_sort_key = key
        self._show_bm_sort()
        self._rebuild_bookmarks()

    def _show_bm_sort(self) -> None:
        label = dict((k, t) for t, k in BM_SORT_CHOICES).get(self._bm_sort_key, "")
        self.bm_sort.setText(f"Sort: {label.replace(' order', '')} ▾")

    def _set_bm_sort(self, key: str) -> None:
        """Select an Order-menu option (and tick it)."""
        act = self._bm_sort_actions.get(key)
        if act is None:
            return
        act.setChecked(True)
        self._bm_sort_key = key
        self._show_bm_sort()
        self._rebuild_bookmarks()

    def _bookmark_rows(self) -> list[tuple[int, Bookmark]]:
        """(original index, bookmark) after filter + sort — indices stay valid for Edit/Delete."""
        q = self.bm_filter.text().strip().lower()
        rows: list[tuple[int, Bookmark]] = []
        group = self.bm_shown
        for i, bm in enumerate(self.bookmarks):
            if group is not None and (bm.group or "") != group:
                continue
            if q:
                hay = " ".join((bm.name, bm.locus(), bm.note, bm.chrom)).lower()
                if q not in hay:
                    continue
            rows.append((i, bm))
        key = self._bm_sort_key or BM_SORT_ADDED
        if key == BM_SORT_NAME:
            rows.sort(key=lambda p: natural_key(p[1].name or p[1].locus()))
        elif key == BM_SORT_POSITION:
            rows.sort(key=lambda p: (natural_key(p[1].chrom), p[1].start, p[1].end))
        elif key == BM_SORT_COLOR:
            palette = {c.lower(): i for i, c in enumerate(BOOKMARK_COLORS)}

            def _color_key(p: tuple[int, Bookmark]) -> tuple:
                c = (p[1].color or "").lower()
                return (palette.get(c, len(palette)), c,
                        natural_key(p[1].name or p[1].locus()))

            rows.sort(key=_color_key)
        if group is None and self.bm_groups:
            # all groups shown: one block per group (in the groups' order), those
            # without a group last; the sort above holds inside each block
            order = {g: k for k, g in enumerate(self.bm_groups)}
            rows.sort(key=lambda p: order.get(p[1].group or "", len(order)))
        return rows

    _bm_current = None      # (index, key) of the bookmark clicked last: row highlighted

    def _bookmark_clicked(self, bm: Bookmark, row: "_ListRow", i: int) -> None:
        mods = getattr(row, "last_modifiers", Qt.KeyboardModifier.NoModifier)
        cmd = bool(mods & (Qt.KeyboardModifier.ControlModifier
                           | Qt.KeyboardModifier.MetaModifier))
        shift = bool(mods & Qt.KeyboardModifier.ShiftModifier)
        if shift and self._bm_anchor is not None:
            # Shift-click: every bookmark from the last one clicked to this one
            order = [k for k, _b in self._bookmark_rows()]
            if self._bm_anchor in order and i in order:
                a, b = sorted((order.index(self._bm_anchor), order.index(i)))
                self._bm_selected = set(order[a:b + 1])
                self._paint_bm_selection()
                return
        if cmd or shift:
            # Cmd-click: add or take away one bookmark; the view stays
            if not self._bm_selected and self._bm_current is not None:
                self._bm_selected = {self._bm_current[0]}
            self._bm_selected ^= {i}
            self._bm_anchor = i
            self._paint_bm_selection()
            return
        self._bm_selected = {i}
        self._bm_anchor = i
        self._bm_current = (i, _bm_key(bm))
        self._paint_bm_selection()
        self.goRequested.emit(bm.chrom, bm.start, bm.end, bm.name or bm.locus())

    def _paint_bm_selection(self) -> None:
        from shiboken6 import isValid

        for k in range(self.bm_box.count()):
            w = self.bm_box.itemAt(k).widget()
            if isinstance(w, _ListRow) and isValid(w):
                w.set_current(getattr(w, "bm_index", -1) in self._bm_selected)

    def select_bookmark(self, i: int) -> None:
        """Pick bookmark ``i`` in the list (light blue) and scroll it into view."""
        from shiboken6 import isValid

        if not 0 <= i < len(self.bookmarks):
            return
        self._bm_selected = {i}
        self._bm_anchor = i
        self._bm_current = (i, _bm_key(self.bookmarks[i]))
        self._paint_bm_selection()
        for k in range(self.bm_box.count()):
            w = self.bm_box.itemAt(k).widget()
            if isinstance(w, _ListRow) and isValid(w) and getattr(w, "bm_index", -1) == i:
                self.bm_scroll.ensureWidgetVisible(w)
                break

    def selected_bookmarks(self) -> list[int]:
        """Indices of the bookmarks picked in the list (the one clicked last when
        none were Cmd / Shift-clicked)."""
        if self._bm_selected:
            return sorted(self._bm_selected)
        return [self._bm_current[0]] if self._bm_current is not None else []

    def _rebuild_bookmarks(self) -> None:
        self._hide_track_tip()
        self._clear(self.bm_box)
        shown = self._bookmark_rows() if self.bookmarks else []
        # all groups shown: a small grey heading over each group's bookmarks
        headed = self.bm_shown is None and bool(self.bm_groups)
        n_heads = 0
        last = None
        for i, bm in shown:
            g = bm.group or ""
            if headed and g != last:
                last = g
                n = sum(1 for _k, b in shown if (b.group or "") == g)
                head = QLabel(f"{group_label(g)} ({n:,})", self.bm_scroll.widget())
                head.setObjectName("bmGroupHead")
                hf = _small_font(self.font())
                hf.setBold(True)
                head.setFont(hf)
                # the grey of the count above
                head.setStyleSheet(self.bm_count.styleSheet().rstrip(" ;")
                                   + "; padding: 4px 2px 0px 2px;")
                head.setMinimumWidth(0)
                head.setSizePolicy(QSizePolicy.Policy.Ignored,
                                   QSizePolicy.Policy.Fixed)
                head.setToolTip("")
                self.bm_box.addWidget(head)
                n_heads += 1
            title = bm.name or bm.locus()
            # Tip: name, then chromosome, then position (each on its own line).
            tip = [title, bm.chrom, bm.position()]
            # a bookmark with no name is its place: shown once, on one line
            row = _ListRow(title, bm.locus() if bm.name else "", "", bm.color,
                           parent=self.bm_scroll.widget(),
                           tip_lines=tip, name_first=True, show_note=False,
                           tip_delay_ms=0)
            row.bm_index = i
            row.clicked.connect(lambda b=bm, r=row, k=i: self._bookmark_clicked(b, r, k))
            row.set_current(i in self._bm_selected
                            or self._bm_current == (i, _bm_key(bm)))
            row.menuRequested.connect(lambda pos, k=i: self._bookmark_menu(k, pos))
            row.hoverText.connect(self._arm_track_tip)
            row.hoverLeft.connect(self._hide_track_tip)
            self.bm_box.addWidget(row)
        _fill_list_scroll(self.bm_scroll, len(shown) + n_heads, self._bm_fill,
                          self.bm_section.content)
        n = len(self.shown_bookmarks())
        word = "bookmark" if n == 1 else "bookmarks"
        self.bm_count.setText(f"{len(shown):,} of {n:,} {word}" if len(shown) != n
                              else f"{n:,} {word}")
        if not self.bookmarks:
            self.bm_empty.setText(
                "Press B to bookmark the place in view, with a note, or import a BED file from the Bookmarks menu.")
            self.bm_empty.setVisible(True)
        elif not n:
            self.bm_empty.setText("No bookmarks in this group yet.")
            self.bm_empty.setVisible(True)
        elif not shown:
            self.bm_empty.setText("No bookmarks match the filter.")
            self.bm_empty.setVisible(True)
        else:
            self.bm_empty.setVisible(False)

    def _bookmark_menu(self, k: int, pos) -> None:
        from editbrowser.widgets.common import menu_name

        if k in self._bm_selected and len(self._bm_selected) > 1:
            targets = sorted(self._bm_selected)     # right-click on a picked one: all
        else:
            targets = [k]
            self._bm_selected = {k}
            self._bm_anchor = k
            self._paint_bm_selection()
        menu = QMenu(self)
        bm = self.bookmarks[k]
        many = len(targets) > 1
        if not many:
            menu.addAction("Go there", lambda: self.goRequested.emit(
                bm.chrom, bm.start, bm.end, bm.name or bm.locus()))
            menu.addAction("Edit…", lambda: self.editBookmarkRequested.emit(k))
        move = menu.addMenu(f"Move {len(targets)} to group" if many else "Move to group")
        have = {self.bookmarks[i].group or "" for i in targets if 0 <= i < len(self.bookmarks)}
        for g in self.bm_groups:
            act = move.addAction(menu_name(move, g),
                                 lambda g_=g: self.moveBookmarksRequested.emit(targets, g_))
            act.setEnabled(have != {g})
        if self.bm_groups:
            act = move.addAction("No group",
                                 lambda: self.moveBookmarksRequested.emit(targets, ""))
            act.setEnabled(have != {""})
            move.addSeparator()
        move.addAction("New group…", lambda: self.newBookmarkGroupRequested.emit(targets))
        if many:
            menu.addAction(f"Delete {len(targets)} bookmarks",
                           lambda: self.deleteBookmarksRequested.emit(targets))
        else:
            menu.addAction("Delete", lambda: self.deleteBookmarkRequested.emit(k))
        menu.addSeparator()
        menu.addAction(self.import_action)
        menu.addAction(self.export_action)
        menu.exec(pos)

    # recent places are kept (for the session) but not shown
    def set_recent(self, recent: list[Place]) -> None:
        self.recent = list(recent)

    def refresh_recent(self) -> None:
        pass


def fill_bookmark_group_menu(menu, bookmarks, groups, shown, pick, menu_name) -> None:
    """"All groups", each group and "No group", with their counts; the one shown is
    ticked. ``pick(group)`` is called with None, a name or ""."""
    def add(text: str, group, n: int) -> None:
        act = menu.addAction(f"{text} ({n:,})", lambda g=group: pick(g))
        act.setCheckable(True)
        act.setChecked(shown == group)

    add("All groups", None, len(bookmarks))
    if groups:
        menu.addSeparator()
        for g in groups:
            add(menu_name(menu, g), g, sum(1 for b in bookmarks if b.group == g))
        loose = sum(1 for b in bookmarks if not b.group)
        if loose:
            add("No group", "", loose)


class ChromPicker(QFrame):
    """The sequence list under the chromosome chip: a filter box and one scrolling
    column, never taller than about 14 rows."""

    picked = Signal(str)

    def __init__(self, chroms: list[tuple[str, int]], current: str,
                 parent: QWidget | None = None) -> None:
        from PySide6.QtWidgets import QListWidget, QListWidgetItem

        super().__init__(parent, Qt.WindowType.Popup | Qt.WindowType.FramelessWindowHint)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        # a rounded card like the menus: only the card is painted, the window
        # around its corners stays transparent
        self.setAttribute(Qt.WidgetAttribute.WA_TranslucentBackground)
        self.setFrameShape(QFrame.Shape.NoFrame)
        pal = self.palette()
        base = pal.color(pal.ColorRole.Base)
        dark = base.lightness() < 128
        self._card = (QColor(base), QColor("#3a3f47" if dark else "#d5d9e0"))
        self.setStyleSheet(
            "QListWidget { border: none; background: transparent; }"
            "QListWidget::item { padding: 2px 6px; border-radius: 5px; }"
            "QListWidget::item:selected { background: #3d7be0; color: white; }"
            "QListWidget::item:hover:!selected { background: rgba(61, 123, 224, 40); }")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(8, 8, 8, 8)
        lay.setSpacing(4)
        self.filter = QLineEdit(self)
        self.filter.setPlaceholderText(f"Filter {len(chroms):,} sequences…")
        self.filter.setClearButtonEnabled(True)
        lay.addWidget(self.filter)
        self.list = QListWidget(self)
        self.list.setUniformItemSizes(True)
        mono = QFont(self.font())
        for name, n in chroms:
            it = QListWidgetItem(f"{name}   {n:,} bp")
            it.setData(Qt.ItemDataRole.UserRole, name)
            it.setFont(mono)
            self.list.addItem(it)
            if name == current:
                self.list.setCurrentItem(it)
        lay.addWidget(self.list)
        rows = min(14, max(3, len(chroms)))
        self.list.setFixedHeight(rows * (self.list.sizeHintForRow(0) or 20) + 6)
        self.setFixedWidth(max(240, self.list.sizeHintForColumn(0) + 40))
        self.filter.textChanged.connect(self._filter)
        self.filter.returnPressed.connect(self._pick_first)
        self.list.itemClicked.connect(self._pick)
        self.list.itemActivated.connect(self._pick)
        if self.list.currentItem() is not None:
            self.list.scrollToItem(self.list.currentItem(),
                                   self.list.ScrollHint.PositionAtCenter)
        self.filter.setFocus()

    def paintEvent(self, event) -> None:
        fill, edge = self._card
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setPen(QPen(edge, 1))
        p.setBrush(fill)
        p.drawRoundedRect(QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5), 10, 10)
        p.end()

    def _filter(self, text: str) -> None:
        q = text.strip().lower()
        for i in range(self.list.count()):
            it = self.list.item(i)
            it.setHidden(bool(q) and q not in str(it.data(Qt.ItemDataRole.UserRole)).lower())

    def _pick_first(self) -> None:
        for i in range(self.list.count()):
            it = self.list.item(i)
            if not it.isHidden():
                self._pick(it)
                return

    def _pick(self, item) -> None:
        self.picked.emit(str(item.data(Qt.ItemDataRole.UserRole)))
        self.close()


# ---------------------------------------------------------------- breadcrumb bar


_CHIP_CSS = """
QToolButton#navChip {{ border: 1px solid {line}; border-radius: 6px; padding: 0px 10px;
                       min-height: {h}px; max-height: {h}px; background: palette(base); }}
QToolButton#navChip:hover {{ border-color: #9aa3ad; }}
QToolButton#navChip[current="true"] {{ border: 1px solid #3d7be0; color: #2a62c9;
                                        background: {sel}; font-weight: 600; }}
QToolButton#navRound {{ border: 1px solid {line}; border-radius: {rr}px;
                        min-width: {rd}px; min-height: {rd}px; max-width: {rd}px;
                        max-height: {rd}px;
                        background: palette(base); }}
QToolButton#navRound:disabled {{ color: #b5bcc4; }}
QLabel#navSep {{ color: #9aa3ad; }}
QLineEdit#navPos {{ border: 1px solid {line}; border-radius: 6px; padding: 0px 8px;
                   min-height: {h}px; max-height: {h}px;
                   background: palette(base); }}
QLineEdit#navPos:focus {{ border-color: #3d7be0; }}
"""


class _LeftChip(QToolButton):
    """A chip whose text starts at the left (a tool button always centres it), at the
    same inset as the text in the position box beside it."""

    TEXT_INSET = 9          # the position box: 1 px border + 8 px padding

    def paintEvent(self, event) -> None:
        p = QStylePainter(self)
        opt = QStyleOptionToolButton()
        self.initStyleOption(opt)
        text = opt.text
        opt.text = ""
        p.drawComplexControl(QStyle.ComplexControl.CC_ToolButton, opt)   # the frame
        p.setPen(self.palette().color(self.foregroundRole()))
        p.drawText(self.rect().adjusted(self.TEXT_INSET, 0, -self.TEXT_INSET, 0),
                   Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignLeft, text)
        p.end()


class _ArrowButton(QToolButton):
    """A round Back / Forward button whose chevron is drawn at the exact centre
    (a font's ‹ › glyphs sit off-centre)."""

    def __init__(self, direction: int, parent=None) -> None:
        super().__init__(parent)
        self.direction = direction

    def paintEvent(self, event) -> None:
        super().paintEvent(event)       # the circle, from the style sheet
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        col = self.palette().color(self.foregroundRole())
        if not self.isEnabled():
            col = QColor("#b5bcc4")
        pen = QPen(col, 1.8)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        p.setPen(pen)
        cx, cy = self.width() / 2, self.height() / 2
        w, h = 2.6, 5.0                 # half width and half height of the chevron
        tip = cx + self.direction * w
        back = cx - self.direction * w
        p.drawPolyline([QPointF(back, cy - h), QPointF(tip, cy), QPointF(back, cy + h)])
        p.end()


class BreadcrumbBar(QWidget):
    """‹ › chr4 › 2.10–2.18 Mb › BLGH_03307: back / forward and where the view is.
    The chromosome chip lists the sequences, the range chip edits the position, the
    gene chip zooms to the gene in the middle of the view."""

    backRequested = Signal()
    forwardRequested = Signal()
    chromRequested = Signal(str)
    rangeClicked = Signal()
    positionEntered = Signal(str)       # the position box: Enter on chrom:start-end
    geneClicked = Signal()

    GENOME_W = 170
    CHROM_W = 110
    CHIP_H = 18                         # genome, sequence and position boxes (+ border)
    ROUND_D = 20                        # the round ‹ › buttons
    POS_W = 190                         # until the font is known (then POS_SAMPLE fits)
    POS_SAMPLE = "1,000,000,000-1,000,000,000"      # a region on a 1 Gbp chromosome

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        from editbrowser.widgets.track_item_popup import HoverTipBinder

        self._hints = HoverTipBinder(self)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(6)
        from PySide6.QtGui import QKeySequence

        # NativeText of Ctrl+[ is ⌘[ on macOS and Ctrl+[ elsewhere (the keys users expect)
        back_tip = QKeySequence("Ctrl+[").toString(QKeySequence.SequenceFormat.NativeText)
        fwd_tip = QKeySequence("Ctrl+]").toString(QKeySequence.SequenceFormat.NativeText)
        self.back = self._round("‹", f"Back ({back_tip})", self.backRequested)
        self.forward = self._round("›", f"Forward ({fwd_tip})", self.forwardRequested)
        lay.addWidget(self.back)
        lay.addWidget(self.forward)
        lay.addSpacing(4)
        # the genome (a drop-down the browser window fills), then the sequence: both
        # at a fixed width, long names shortened in the middle with …
        self.genome = self._chip("Genome: open another one, or one used before", left=True)
        self.genome.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        self.genome.setFixedWidth(self.GENOME_W)
        self.genome.setStyleSheet("QToolButton::menu-indicator { image: none; width: 0px; }")
        self.genome.setVisible(False)
        self.genome_sep = self._sep()
        self.genome_sep.setVisible(False)       # no › between the parts
        lay.addWidget(self.genome)
        lay.addWidget(self.genome_sep)
        self.chrom = self._chip("Sequence: pick another one", left=True)
        self.chrom.setFixedWidth(self.CHROM_W)
        self._chrom_name = ""
        self._genome_name = ""
        self.chrom.clicked.connect(self._open_picker)
        self.picker: ChromPicker | None = None
        # the region in view as chrom:start-end, typed over to go elsewhere; a fixed
        # width, and a long one keeps its end in sight (the start scrolls out)
        self.range = QLineEdit(self)
        self.range.setObjectName("navPos")
        self.range.setFixedWidth(self.POS_W)
        self._hints.bind(
            self.range,
            "The region in view on this sequence. Type a position, a "
            "region (1,710,785-1,710,959, or scaffold_9:… for another "
            "sequence) or a gene and press Enter.")
        self.range.returnPressed.connect(
            lambda: self.positionEntered.emit(self.range.text().strip()))
        self.range.editingFinished.connect(self._show_where)
        # the same font and height as the genome and sequence chips beside it
        self.range.setFont(self.chrom.font())
        self._where = ""
        self.gene = self._chip("The feature in the middle of the view: click to zoom to it")
        self.gene.clicked.connect(self.geneClicked)
        self.gene.setProperty("current", True)
        self.seps = [self._sep(), self._sep()]
        lay.addWidget(self.chrom)
        lay.addWidget(self.seps[0])
        lay.addWidget(self.range)
        lay.addWidget(self.seps[1])
        lay.addWidget(self.gene)
        self._chroms: list[tuple[str, int]] = []
        line = "#3a3f47" if self.palette().color(
            self.palette().ColorRole.Base).lightness() < 128 else "#d5d9e0"
        # boxes inside the border CHIP_H tall (qian 2026-12-14: lower than before)
        self.setStyleSheet(_CHIP_CSS.format(line=line, sel="rgba(61,123,224,0.10)",
                                            h=self.CHIP_H, rd=self.ROUND_D,
                                            rr=self.ROUND_D // 2 + 1))
        self.set_where("", 0, 0, "")
        self.set_history(False, False)

    def _round(self, text: str, tip: str, signal) -> QToolButton:
        b = _ArrowButton(-1 if text == "‹" else 1, self)
        b.setObjectName("navRound")
        self._hints.bind(b, tip)
        b.clicked.connect(signal)
        return b

    def _chip(self, tip: str, left: bool = False) -> QToolButton:
        b = _LeftChip(self) if left else QToolButton(self)
        b.setObjectName("navChip")
        self._hints.bind(b, tip)
        b.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        return b
    def _sep(self) -> QLabel:
        s = QLabel("›", self)
        s.setObjectName("navSep")
        return s

    def set_chroms(self, chroms: list[tuple[str, int]]) -> None:
        self._chroms = list(chroms)

    def _fit(self, button: QToolButton, text: str, width: int, suffix: str = "") -> None:
        """``text`` (+ suffix) shortened in the middle to fit a chip ``width`` wide."""
        room = width - 2 * _LeftChip.TEXT_INSET - 4 - \
            button.fontMetrics().horizontalAdvance(suffix)
        short = button.fontMetrics().elidedText(text, Qt.TextElideMode.ElideMiddle, room)
        button.setText(short + suffix)

    def set_genome(self, name: str, menu: QMenu | None = None) -> None:
        """Show the genome chip (``name``, a drop-down ``menu``) before the sequence."""
        self._genome_name = name
        if menu is not None:
            self.genome.setMenu(menu)
        self._fit(self.genome, name, self.genome.width() or self.GENOME_W)
        self._hints.set_lines(
            self.genome,
            f"Genome: {name}",
            "Click to open another one, or one used before")
        self.genome.setVisible(bool(name))

    def set_genome_width(self, width: int) -> None:
        """A narrow side: the genome chip shorter (its name shortened in the middle)."""
        width = int(width)
        if width != self.genome.width():
            self.genome.setFixedWidth(width)
            self._fit(self.genome, self._genome_name, width)

    def set_chrom_width(self, width: int) -> None:
        """A narrow side: the sequence chip shorter (its name shortened in the middle)."""
        width = int(width)
        if width != self.chrom.width():
            self.chrom.setFixedWidth(width)
            self._fit(self.chrom, self._chrom_name or ("Sequence" if getattr(self, "_empty", False) else "—"), width)

    def _open_picker(self) -> None:
        self.picker = ChromPicker(self._chroms, self._chrom_name, self)
        self.picker.picked.connect(self.chromRequested)
        self.picker.move(self.chrom.mapToGlobal(self.chrom.rect().bottomLeft()))
        self.picker.show()

    def _match_chip_font(self) -> None:
        """The position box uses the very font of the genome / sequence chips (on macOS a
        line edit's own font is larger than a tool button's)."""
        self.chrom.ensurePolished()
        f = QFont(self.chrom.font())
        f.setPointSizeF(f.pointSizeF())     # explicit, so the class font cannot win
        for w in (self.genome, self.chrom, self.range):
            if w.font() != f or not w.testAttribute(Qt.WidgetAttribute.WA_SetFont):
                w.setFont(f)
        # just wide enough for the longest likely region (1 Gbp chromosome), plus the
        # box's padding (8 px each side) and border; a longer one keeps its end in view
        width = QFontMetrics(f).horizontalAdvance(self.POS_SAMPLE) + 2 * 8 + 2 + 6
        if self.range.width() != width:
            self.range.setFixedWidth(width)

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self._match_chip_font()

    def set_where(self, chrom: str, a: int, b: int, gene: str) -> None:
        self._chrom_name = chrom
        self._fit(self.chrom, chrom or ("Sequence" if getattr(self, "_empty", False) else "—"),
                  self.chrom.width() or self.CHROM_W)
        if chrom:
            self._hints.set_lines(self.chrom, chrom, "Click to pick another sequence")
        else:
            self._hints.set_lines(self.chrom, "Sequence: pick another one")
        self.chrom.setVisible(bool(chrom))
        has_range = bool(chrom) and b > a
        self._where = f"{a + 1:,}-{b:,}" if has_range else ""
        self._match_chip_font()
        # as tall as the chips: their style sheet height plus the border (a chip's
        # sizeHint ignores max-height, so on macOS the box came out taller, qian)
        self.range.setFixedHeight(self.CHIP_H + 2)
        self._show_where()
        self.range.setVisible(has_range)
        for sep in self.seps:
            sep.setVisible(False)               # no › between the parts
        self.gene.setText(gene)
        self.gene.setVisible(False)             # no gene name after the position
        empty = getattr(self, "_empty", False)
        self.chrom.setEnabled(not empty)
        self.range.setEnabled(not empty)
        if empty:
            # no genome yet: the same boxes as with one, empty (qian)
            self._fit(self.chrom, "Sequence", self.chrom.width() or self.CHROM_W)
            self.chrom.setVisible(True)
            self.range.setPlaceholderText("Position")
            self.range.setVisible(True)

    def set_empty(self, on: bool) -> None:
        """No genome open: the sequence and position boxes stay, empty and grey."""
        self._empty = bool(on)
        self.set_where(self._chrom_name, 0, 0, "")

    def _show_where(self) -> None:
        """The region in view, unless it is being typed over; the end stays in sight."""
        if self.range.hasFocus():
            return
        self.range.setText(self._where)
        self.range.setCursorPosition(len(self._where))

    def set_history(self, can_back: bool, can_forward: bool) -> None:
        self.back.setEnabled(can_back)
        self.forward.setEnabled(can_forward)


# ---------------------------------------------------------------- bookmark dialog

# Same rounded field look as Find (figure 2).
_BM_DIALOG_QSS = f"""
QDialog#bookmarkDialog {{ background: palette(window); }}
QLabel#bmFieldLabel {{ color: palette(text); }}
QLineEdit#bmField {{
    border: 1px solid palette(midlight); border-radius: 6px;
    padding: 0px 8px; background: palette(base);
    min-height: {RAIL_FIELD_H}px; max-height: {RAIL_FIELD_H}px;
}}
QLineEdit#bmField:focus {{ border-color: #3d7be0; }}
QToolButton#bmAddColor {{
    border: 1px dashed palette(mid); border-radius: 10px;
    background: palette(base); color: palette(mid);
    padding: 0px; margin: 0px;
    font-size: 14px;
}}
QToolButton#bmAddColor:hover {{
    border-color: #3d7be0; color: #3d7be0; background: rgba(61, 123, 224, 0.08);
}}
"""


def _dialog_base():
    from editbrowser.widgets.dialogs import Dialog

    return Dialog


class BookmarkDialog(_dialog_base()):
    """Add / edit a bookmark, in the app's dialog look (widgets/dialogs.py)."""

    def __init__(self, bm: Bookmark, parent: QWidget | None = None, title: str = "Bookmark",
                 groups: list[str] | None = None) -> None:
        super().__init__(parent, title, width=440)
        self.setObjectName("bookmarkDialog")
        self.setModal(True)
        self.color = bm.color
        self._parsed: tuple[str, int, int] | None = None
        from editbrowser.widgets import rail_style as rs

        self.setStyleSheet(rs.RAIL_QSS + _BM_DIALOG_QSS)
        root = self.body

        form = QFormLayout()
        form.setContentsMargins(0, 0, 0, 0)
        form.setHorizontalSpacing(12)
        form.setVerticalSpacing(8)
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        form.setLabelAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)

        self.name = self._field(bm.name)
        self.name.selectAll()
        form.addRow(self._label("Name"), self.name)

        self.place = self._field(bm.locus())
        self.place.setPlaceholderText("e.g. scaffold_9:1,000-2,000")
        form.addRow(self._label("Position"), self.place)

        self.note = self._field(bm.note)
        self.note.setPlaceholderText("A note, e.g. exon 3 junction looks short")
        form.addRow(self._label("Note"), self.note)

        self._swatch_row = QHBoxLayout()
        self._swatch_row.setContentsMargins(0, 0, 0, 0)
        self._swatch_row.setSpacing(8)
        self._swatches: list[tuple[str, QToolButton]] = []
        colors = list(BOOKMARK_COLORS)
        if bm.color and bm.color not in colors:
            colors.append(bm.color)
        for c in colors:
            self._add_swatch(c, c == bm.color)
        self._add_color_btn = QToolButton(self)
        self._add_color_btn.setObjectName("bmAddColor")
        self._add_color_btn.setText("+")
        self._add_color_btn.setFixedSize(20, 20)
        self._add_color_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self._add_color_btn.setToolTip("Pick another colour")
        self._add_color_btn.clicked.connect(self._add_custom_color)
        self._swatch_row.addWidget(self._add_color_btn)
        self._swatch_row.addStretch(1)
        form.addRow(self._label("Colour"), self._swatch_row)
        self.group_box = None
        if groups is not None:
            # the group: none, one of the groups, or a new one
            self.group_box = rs.combo(self)
            self.group_box.addItem("No group", "")
            for g in bookmark_group_names([bm], groups):
                self.group_box.addItem(g, g)
            self.group_box.addItem("New group…", self._NEW_GROUP)
            i = self.group_box.findData(bm.group or "")
            self.group_box.setCurrentIndex(max(0, i))
            self._group_last = self.group_box.currentIndex()
            self.group_box.activated.connect(self._group_picked)
            form.addRow(self._label("Group"), self.group_box)
        root.addLayout(form)
        self.place_hint = self.hint("Position as chromosome:start-end, e.g. "
                                    "scaffold_9:1,000-2,000.")
        self.ok_cancel("Save" if title.startswith("Edit") else "Add")
        self._bm = bm

    _NEW_GROUP = "\x00new"

    def _group_picked(self, i: int) -> None:
        box = self.group_box
        if box.itemData(i) != self._NEW_GROUP:
            self._group_last = i
            return
        from editbrowser.widgets import dialogs

        name, ok = dialogs.ask_text(self, "New bookmark group", "Name of the group")
        name = " ".join(name.split())
        if not ok or not name:
            box.setCurrentIndex(self._group_last)
            return
        j = box.findData(name)
        if j < 0:
            j = box.count() - 1
            box.insertItem(j, name, name)
        box.setCurrentIndex(j)
        self._group_last = j

    def _label(self, text: str) -> QLabel:
        lab = QLabel(text, self)
        lab.setObjectName("bmFieldLabel")
        return lab

    def _field(self, text: str) -> QLineEdit:
        w = QLineEdit(text, self)
        w.setObjectName("bmField")
        w.setFixedHeight(RAIL_FIELD_H)
        return w

    def _add_swatch(self, color: str, selected: bool = False) -> QToolButton:
        b = QToolButton(self)
        b.setCheckable(True)
        b.setChecked(selected)
        b.setFixedSize(20, 20)
        b.setCursor(Qt.CursorShape.PointingHandCursor)
        b.setToolTip(color)
        self._style_swatch(b, color, selected)
        b.clicked.connect(lambda _c=False, c_=color: self._pick(c_))
        # Insert before the "+" button (and stretch).
        idx = self._swatch_row.indexOf(self._add_color_btn) if hasattr(self, "_add_color_btn") \
            else self._swatch_row.count()
        if idx < 0:
            idx = self._swatch_row.count()
        self._swatch_row.insertWidget(idx, b)
        self._swatches.append((color, b))
        return b

    @staticmethod
    def _style_swatch(btn: QToolButton, color: str, on: bool) -> None:
        ring = "#3d7be0" if on else "transparent"
        btn.setStyleSheet(
            f"QToolButton {{ background: {color}; border-radius: 10px;"
            f" border: 2px solid {ring}; padding: 0px; margin: 0px; }}")

    def _pick(self, color: str) -> None:
        self.color = color
        for c, b in self._swatches:
            on = c == color
            b.setChecked(on)
            self._style_swatch(b, c, on)

    def _add_custom_color(self) -> None:
        got = QColorDialog.getColor(QColor(self.color), self, "Colour")
        if not got.isValid():
            return
        color = got.name()
        for c, _b in self._swatches:
            if c.lower() == color.lower():
                self._pick(c)
                return
        self._add_swatch(color, selected=True)
        self._pick(color)

    def accept(self) -> None:
        from editbrowser.backends.genome_tracks import parse_locus

        locus = parse_locus(self.place.text())
        if locus is None or locus[1] < 1:
            self.place.setFocus()
            self.place.selectAll()
            self.place_hint.setText("Not a position. Write it as chromosome:start-end, "
                                    "e.g. scaffold_9:1,000-2,000.")
            self.place_hint.setStyleSheet("color: #c77700; font-size: 12px;")
            return
        chrom, start1, end1 = locus
        self._parsed = (chrom, start1 - 1, end1 if end1 > start1 else start1)
        super().accept()

    def result_bookmark(self) -> Bookmark:
        bm = self._bm
        chrom, start, end = self._parsed if self._parsed is not None else (
            bm.chrom, bm.start, bm.end)
        name = self.name.text().strip()
        group = bm.group
        if self.group_box is not None:
            g = self.group_box.currentData()
            group = g if isinstance(g, str) and g != self._NEW_GROUP else ""
        return Bookmark(name=name or f"{chrom}:{start + 1:,}", chrom=chrom,
                        start=start, end=end,
                        note=self.note.text().strip(), color=self.color, group=group)


def _field_grid(dlg, rows: list[tuple[str, QWidget]]) -> list[QLabel]:
    """Label + control rows of the import / export windows, in a grid with fixed
    row heights (a QFormLayout came out too short on macOS and its rows overlapped,
    qian 2026-12-14). Returns the labels."""
    from PySide6.QtWidgets import QGridLayout

    grid = QGridLayout()
    grid.setContentsMargins(0, 0, 0, 0)
    grid.setHorizontalSpacing(12)
    grid.setVerticalSpacing(8)
    grid.setColumnStretch(1, 1)
    labels = []
    for r, (text, w) in enumerate(rows):
        lab = QLabel(text, dlg)
        lab.setObjectName("bmFieldLabel")
        lab.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        w.setFixedHeight(RAIL_FIELD_H)
        w.setMinimumWidth(0)
        from editbrowser.widgets import rail_style as rs

        w.setFont(rs.small_font(dlg, 0))     # the body text size, as the buttons
        grid.addWidget(lab, r, 0)
        grid.addWidget(w, r, 1)
        labels.append(lab)
    dlg.body.addLayout(grid)
    return labels


class BookmarkExportDialog(_dialog_base()):
    """Export bookmarks to BED: all groups, one group or those without a group; the
    group shown on the Bookmarks tab is picked first."""

    ALL = "\x00all"

    def __init__(self, parent: QWidget | None, bookmarks: list[Bookmark],
                 groups: list[str], shown: str | None) -> None:
        super().__init__(parent, "Export bookmarks", width=420)
        self.setObjectName("bookmarkDialog")
        self.setModal(True)
        from editbrowser.widgets import rail_style as rs

        self.setStyleSheet(rs.RAIL_QSS + _BM_DIALOG_QSS)
        self.group_box = rs.combo(self)
        self.group_box.addItem(f"All groups ({len(bookmarks):,})", self.ALL)
        for g in groups:
            n = sum(1 for b in bookmarks if b.group == g)
            self.group_box.addItem(f"{g} ({n:,})", g)
            if not n:
                self._disable(self.group_box.count() - 1)
        loose = sum(1 for b in bookmarks if not b.group)
        if loose and groups:
            self.group_box.addItem(f"No group ({loose:,})", "")
        i = self.group_box.findData(self.ALL if shown is None else shown)
        if i < 0 or not self._enabled(i):
            i = 0
        self.group_box.setCurrentIndex(i)
        _field_grid(self, [("Group", self.group_box)])
        self.ok_cancel("Export")

    def _disable(self, i: int) -> None:
        item = self.group_box.model().item(i)
        if item is not None:
            item.setEnabled(False)          # an empty group: nothing to save

    def _enabled(self, i: int) -> bool:
        item = self.group_box.model().item(i)
        return item is None or item.isEnabled()

    def group(self) -> str | None:
        """None: all bookmarks; "": those without a group; else the group's name."""
        g = self.group_box.currentData()
        return None if g == self.ALL else (g if isinstance(g, str) else None)


class BookmarkImportDialog(_dialog_base()):
    """Import bookmarks from a BED file: which group they go into, a new group
    (named after the file, the name can be changed), one of the groups there are,
    or no group."""

    NEW = "\x00new"

    def __init__(self, parent: QWidget | None, file_name: str, count: int,
                 groups: list[str], skipped: int = 0) -> None:
        super().__init__(parent, "Import bookmarks", width=420)
        self.setObjectName("bookmarkDialog")
        self.setModal(True)
        from editbrowser.widgets import rail_style as rs

        self.setStyleSheet(rs.RAIL_QSS + _BM_DIALOG_QSS)
        word = "bookmark" if count == 1 else "bookmarks"
        line = f"{count:,} {word} in {file_name}"
        if skipped:
            line += f" ({skipped:,} line{'s' if skipped != 1 else ''} skipped)"
        self.text(line)
        stem = group_name_from_path(file_name)
        self.group_box = rs.combo(self)
        self.group_box.addItem("New group", self.NEW)
        for g in groups:
            self.group_box.addItem(g, g)
        self.group_box.addItem("No group", "")
        # always a new group first, with a name that is free (the same file again:
        # "name 2"); the groups there are stay in the list (qian 2026-12-14)
        self.group_box.setCurrentIndex(0)
        self.name = QLineEdit(free_group_name(stem, groups), self)
        self.name.setObjectName("bmField")
        self.name.selectAll()
        _lab, self.name_label = _field_grid(self, [("Group", self.group_box),
                                                   ("Name", self.name)])
        self.group_box.currentIndexChanged.connect(self._picked)
        self.ok_cancel("Import")
        self._picked()

    def _picked(self, *_a) -> None:
        new = self.group_box.currentData() == self.NEW
        self.name.setVisible(new)
        self.name_label.setVisible(new)
        if new:
            self.name.setFocus()
        if getattr(self, "_fitted", False):
            self.fit()                  # the Name row came or went: height again

    def accept(self) -> None:
        if self.group_box.currentData() == self.NEW and not " ".join(
                self.name.text().split()):
            self.name.setFocus()
            return
        super().accept()

    def group(self) -> str:
        """The group chosen: a name, or "" for no group."""
        g = self.group_box.currentData()
        if g == self.NEW:
            return " ".join(self.name.text().split())
        return g if isinstance(g, str) else ""
