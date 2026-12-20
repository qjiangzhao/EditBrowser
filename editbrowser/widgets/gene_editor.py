"""Editing gene models from the genome browser: the commands (context menu, Curation menu,
shortcuts) and the Gene editor section of the side panel.

``GeneEditor`` belongs to the ``ContigViewPanel``. The edits themselves are in
``backends/gene_models.py``; the drawing and the exon-edge drag are in
``genome_tracks_view.py``.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import (
    QAbstractListModel,
    QEvent,
    QItemSelection,
    QItemSelectionModel,
    QPersistentModelIndex,
    QModelIndex,
    QObject,
    QPoint,
    QPointF,
    QRectF,
    QSettings,
    QSize,
    Qt,
    QTimer,
    Signal,
)
from PySide6.QtGui import (
    QAction,
    QActionGroup,
    QBrush,
    QColor,
    QFont,
    QFontMetrics,
    QGuiApplication,
    QIcon,
    QKeySequence,
    QPainter,
    QPen,
    QPixmap,
)
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QListView,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QComboBox,
    QFrame,
    QLineEdit,
    QPlainTextEdit,
    QScrollArea,
    QSizePolicy,
    QStyle,
    QStyledItemDelegate,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt
from editbrowser.widgets import rail_style as rs
from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

SPLIT_MIN_INTRON = 40  # Split exon here: no shorter intron is proposed
NEW_GENE_BP = 300     # New gene here: this long, centred on the mouse
EXON_PX = 30          # Add exon here: an exon this wide on screen, to be dragged next
GAP_PX = 6            # an exon split at a point: an intron this wide, to be dragged next
VIEW_PAD = 0.15       # room around a gene jumped to, as a part of its length



def _online(t) -> bool:
    """Read from the web (no file on this computer to edit)."""
    try:
        from editbrowser.widgets import web_open as wo

        return bool(wo.track_url(t))
    except Exception:  # noqa: BLE001
        return False


def _web_ok(t) -> bool:
    """Not an online track, or one whose gene models can be edited once downloaded
    (not repeats, bands or UCSC database tables, qian 2026-12-10)."""
    try:
        from editbrowser.widgets import web_open as wo

        got = wo.web_gene_models(t)
    except Exception:  # noqa: BLE001
        return True
    return True if got is None else bool(got)


def _is_editable(t) -> bool:
    return bool(getattr(t, "editable", False))


class TextDialog(QDialog):
    """A box to paste text into."""

    def __init__(self, title: str, label: str, parent=None) -> None:
        super().__init__(parent)
        from editbrowser.widgets import dialogs

        self.setWindowTitle(title)
        self.resize(560, 360)
        box, foot, _c = dialogs.frame(self, title)        # the app's dialog look
        box.addWidget(QLabel(label, self))
        self.text = QPlainTextEdit(self)
        box.addWidget(self.text)
        foot.addStretch(1)
        for text, slot in (("Cancel", self.reject), ("OK", self.accept)):
            b = dialogs.footer_button(text, self)
            b.clicked.connect(slot)
            foot.addWidget(b)


def _tag_color(tag: str) -> str:
    from editbrowser.ui import palette

    return {"Approved": rs.GREEN, "Finished": rs.GREEN,
            "Needs review": palette.get("review"),
            "TBD": palette.get("tbd")}.get(tag, "#6b7480")


def _shift_text(s0: int, e0: int, s1: int, e1: int) -> str:
    """How far the reads' intron [s1, e1) is from the model's [s0, e0), in words."""
    parts = []
    for what, a, b in (("start", s0, s1), ("end", e0, e1)):
        if a != b:
            parts.append(f"{what} {abs(b - a):,} bp {'later' if b > a else 'earlier'}")
    return ("the reads' intron has its " + " and ".join(parts)) if parts else "the same"


def _issue_mark(kind: str) -> str:
    """A row's mark for a failing check: □ for an alternative (GC-AG / AT-AC) splice
    site, a red ✕ for the rest (qian 2026-11-20; editbrowser.ui.palette.MARKS)."""
    if kind == "marked":                # ⚠ marked a problem by hand (qian 2026-12-04)
        return "mark:marked"
    return "mark:star" if kind == "minor" else "mark:problem"


def _flag_marks(flag) -> tuple[bool, bool]:
    """(✕ problem, □ star) of a Flag: GC-AG / AT-AC sites are □, the rest ✕."""
    if flag is None:
        return False, False
    kinds = set(getattr(flag, "kinds", ()) or ())
    return bool(kinds - {"minor"}), "minor" in kinds


def _paint_dot_or_mark(p, value, x: float, y: float, size: float, ink) -> float:
    """``value`` is a colour (a dot) or ``mark:<kind>`` (a curation shape). Returns
    the width drawn."""
    if isinstance(value, str) and value.startswith("mark:"):
        from editbrowser.ui import palette

        return palette.draw_mark(p, value[5:], x, y, size, ink=ink)
    if value:
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(QColor(value))
        d = size * 0.8
        p.drawEllipse(QRectF(x + (size - d) / 2, y + (size - d) / 2, d, d))
    return size


_MINOR = "#5b2a86"          # GC–AG / AT–AC: alternative splice sites, violet (not red)
_KIND_COLOR = {"splice": "#d7191c", "minor": _MINOR, "reads": "#d7191c", "cds": "#d7191c",
               "marked": "#d7191c", "te": "#d7191c", "protein": "#d7191c"}


def _dot_icon(color: str, size: int = 8) -> QIcon:
    pm = QPixmap(size * 2, size * 2)
    pm.fill(QColor(0, 0, 0, 0))
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(QColor(color))
    p.drawEllipse(size // 2, size // 2, size, size)
    p.end()
    return QIcon(pm)


def _keys(text: str) -> str:
    """A shortcut as the system writes it: "Alt+A" is ⌥A and "Ctrl+S" ⌘S on macOS,
    unchanged elsewhere (the same text menus show)."""
    return QKeySequence(text).toString(QKeySequence.SequenceFormat.NativeText)


def _check_icon(color: str, size: int = 14) -> QIcon:
    """A small tick for the Approve button (the button itself stays grey)."""
    pm = QPixmap(size * 2, size * 2)
    pm.fill(QColor(0, 0, 0, 0))
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    pen = QPen(QColor(color), size * 0.28)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    p.setPen(pen)
    s = size * 2
    p.drawPolyline([QPointF(s * 0.2, s * 0.55), QPointF(s * 0.42, s * 0.76),
                    QPointF(s * 0.8, s * 0.28)])
    p.end()
    return QIcon(pm)


def short_issue(text: str, t=None) -> str:
    """A check's message in a few words for the panel ("Intron 2: GC-AG"); the full
    message goes in the hover card. Introns are counted 5' to 3' when ``t`` is given."""
    import re

    def intron_no(a: str) -> str:
        if t is None:
            return ""
        start = int(a.replace(",", "")) - 1
        introns = sorted(t.introns())
        k = next((i for i, (s, _e) in enumerate(introns) if s == start), None)
        if k is None:
            return ""
        return f" {len(introns) - k if t.strand == '-' else k + 1}"

    m = re.match(r"Intron ([\d,]+)–[\d,]+ is (\w+)…(\w+), not", text)
    if m:
        minor = " (alternative)" if gm.is_minor_site(m.group(2), m.group(3)) else ""
        return f"Intron{intron_no(m.group(1))}: {m.group(2)}-{m.group(3)}{minor}"
    m = re.match(r"Intron ([\d,]+)–[\d,]+ has weak read support", text)
    if m:
        return f"Intron{intron_no(m.group(1))}: reads splice elsewhere"
    m = re.match(r"Intron ([\d,]+)–[\d,]+ not in protein (\S+)", text)
    if m:
        return f"Intron{intron_no(m.group(1))}: not in protein {m.group(2)}"
    m = re.match(r"Intron ([\d,]+)–[\d,]+ has no read support", text)
    if m:
        return f"Intron{intron_no(m.group(1))}: no reads"
    m = re.match(r"Starts with (\w+), not ATG", text)
    if m:
        return f"Start codon: {m.group(1)}"
    m = re.match(r"Ends with (\w+), not a stop codon", text)
    if m:
        return f"No stop codon (ends {m.group(1)})"
    m = re.match(r"Stop codon inside the CDS \(codon ([\d,]+)\)", text)
    if m:
        return f"Early stop: codon {m.group(1)}"
    m = re.match(r"CDS is ([\d,]+) bp, not a whole number of codons", text)
    if m:
        return f"CDS not in codons ({m.group(1)} bp)"
    if text.startswith(gm.MARKED_PROBLEM):
        why = text[len(gm.MARKED_PROBLEM):].lstrip(": ")
        return "Problem: " + why if why else "Marked as a problem"
    return {"CDS does not follow the exons": "CDS off the exons",
            "mRNA without a CDS": "No CDS"}.get(text, text)


def _fit_list(w: QListWidget, most: int = 110) -> None:
    """A short list is as tall as its rows; a long one scrolls."""
    h = sum(w.sizeHintForRow(i) for i in range(w.count())) + 2
    w.setFixedHeight(max(0, min(most, h)) if w.count() else 0)


_DOT = Qt.ItemDataRole.UserRole + 2         # a warning row's dot colour
_SHOWN = Qt.ItemDataRole.UserRole + 3       # a suggestion whose grey preview is shown
_ISO_ROW = Qt.ItemDataRole.UserRole + 7     # the card's "Isoforms in the reads" row
_ISO_IDX = Qt.ItemDataRole.UserRole + 8     # an isoform row on the card: its index
_TAIL = Qt.ItemDataRole.UserRole + 9        # (mark, colour) drawn right of the text
_ADD = Qt.ItemDataRole.UserRole + 10        # the row has an "Add" link at its end
_OTHER_IDX = Qt.ItemDataRole.UserRole + 11  # another track's model on the card: its index
_OTHER_DOT = "#8a8f98"                      # its grey dot
CARD_ISO_MAX = 8                            # isoform rows on the card; then "N more"


class _DotRowDelegate(QStyledItemDelegate):
    """A warning or suggestion under the gene name: a dot level with the first line,
    the text wrapping under itself, the same gap between every row."""

    PAD = 2
    TEXT_X = 19

    def __init__(self, view: QListWidget) -> None:
        super().__init__(view)
        self.view = view

    ADD_TEXT = "Add"

    def _end_w(self, index) -> int:
        """Room the row keeps at its right end: its check mark and its Add link."""
        fm = QFontMetrics(self.view.font())
        w = 0
        tail = index.data(_TAIL) if index is not None else None
        if tail:
            w += fm.horizontalAdvance(tail[0]) + 8
        if index is not None and index.data(_ADD):
            w += fm.horizontalAdvance(self.ADD_TEXT) + 10
        return w

    def add_zone(self, rect) -> tuple[int, int]:
        """x from–to of a row's Add link, in the list's viewport."""
        fm = QFontMetrics(self.view.font())
        right = rect.right() - 4
        return right - fm.horizontalAdvance(self.ADD_TEXT) - 6, right + 4

    def _room(self, index=None) -> int:
        return max(40, self.view.viewport().width() - self.TEXT_X - 4 - self._end_w(index))

    def sizeHint(self, _option, index) -> QSize:  # noqa: N802
        from PySide6.QtCore import QRect

        fm = QFontMetrics(self.view.font())
        text = str(index.data(Qt.ItemDataRole.DisplayRole) or "")
        h = fm.boundingRect(QRect(0, 0, self._room(index), 10000),
                            int(Qt.TextFlag.TextWordWrap), text).height()
        return QSize(100, max(fm.height(), h) + 2 * self.PAD)

    def paint(self, p, option, index) -> None:
        p.save()
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        r = option.rect
        if index.data(_SHOWN):
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor(61, 123, 224, 46))       # its preview is on the track
            p.drawRoundedRect(QRectF(r), 5, 5)
        elif option.state & QStyle.StateFlag.State_MouseOver:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(option.palette.alternateBase())
            p.drawRoundedRect(QRectF(r), 5, 5)
        fm = QFontMetrics(self.view.font())
        top = r.top() + self.PAD
        color = index.data(_DOT)
        if color:
            _paint_dot_or_mark(p, color, r.left() + 5, top + (fm.height() - 10) / 2, 10,
                               option.palette.text().color())
        p.setFont(self.view.font())
        p.setPen(option.palette.text().color())
        p.drawText(QRectF(r.left() + self.TEXT_X, top, self._room(index), r.height()),
                   int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
                   | int(Qt.TextFlag.TextWordWrap),
                   str(index.data(Qt.ItemDataRole.DisplayRole) or ""))
        right = r.right() - 4
        if index.data(_ADD):
            a, _b = self.add_zone(r)
            p.setPen(QColor(rs.ACCENT))
            p.drawText(QRectF(a + 6, top, right - a - 6, fm.height()),
                       int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop),
                       self.ADD_TEXT)
            right = a - 4
        tail = index.data(_TAIL)
        if tail:
            p.setPen(QColor(tail[1]))
            w = fm.horizontalAdvance(tail[0])
            p.drawText(QRectF(right - w, top, w + 2, fm.height()),
                       int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignTop), tail[0])
        p.restore()


class ProgressBar(QWidget):
    """A thin bar of the genes checked so far; the numbers are in its hover card
    (``text`` keeps the one-line summary). A click steps through the genes not
    approved yet."""

    clicked = Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.done = 0
        self.total = 0
        self.confirmed = 0           # of the checked ones: confirmed by a manager
        self.text = ""
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setFixedHeight(8)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)

    def set_counts(self, done: int, total: int, confirmed: int | None = None) -> None:
        """``confirmed`` (in a team): how many a manager confirmed; the bar then has two
        levels, checked (light) and confirmed (full)."""
        pct = (100 * done / total) if total else 0
        shown = f"{pct:.0f}%" if pct >= 1 or not done else "<1%"
        text = f"Checked {done:,} of {total:,} genes; {shown}" if total else ""
        if text and confirmed is not None:
            text += f"; {confirmed:,} confirmed"
        confirmed = confirmed or 0
        if (done, total, text, confirmed) != (self.done, self.total, self.text,
                                              self.confirmed):
            self.done, self.total, self.text, self.confirmed = done, total, text, confirmed
            self.update()

    def mousePressEvent(self, e) -> None:          # noqa: N802
        if e.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit()

    def paintEvent(self, _e) -> None:              # noqa: N802
        if not self.total:
            return
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        y, h, w = 2, 4, self.width()
        track = QColor(rs.muted(self))
        track.setAlpha(60)
        p.setPen(Qt.PenStyle.NoPen)
        p.setBrush(track)
        p.drawRoundedRect(0, y, w, h, 2, 2)
        if self.done:
            green = QColor(rs.GREEN)
            if self.confirmed:
                green.setAlpha(110)        # checked, not confirmed yet: lighter
            p.setBrush(green)
            p.drawRoundedRect(0, y, max(h, int(w * self.done / self.total)), h, 2, 2)
        if self.confirmed:
            p.setBrush(QColor(rs.GREEN))
            p.drawRoundedRect(0, y, max(h, int(w * min(self.confirmed, self.total)
                                               / self.total)), h, 2, 2)
        p.end()


# what the list under the gene shows (and what ‹ › / Approve step through)
# (no "Needs review" any more, qian 2026-11-23: Later is gone; an old "Needs
# review" status in a file is simply not approved)
# "Unsure, new RNA data" and "Approved, new evidence" were taken off the menu (qian
# 2026-11-23: unclear); "To fix" is now "With problem"
# Unsure became the ✕ Problem button, so its list is With problem (qian 2026-11-23)
SHOW = (("All genes", "all"), ("With problem", "check"), ("Not approved", "open"))
# All genes first (qian 2026-11-23)
SHOW_NOUN = {"check": "with problems", "open": "not approved",
             "weak": "marked unsure", "all": "genes"}
WEAK_MODES = ("weak", "weak_new")

# Marked a problem by hand (the ✕ Problem button; was "Unsure" / "Weak evidence"),
# kept in the GFF3 on the transcript: curation_flag=problem; curation_reason=<why>
# (gm.curator_flag / gm.with_curator_flag; "unsure" is still read as a problem).
WEAK_KEY, WEAK_VALUE, WEAK_WITH = gm.FLAG_KEY, "problem", "unsure_with"
REASON_KEY = gm.FLAG_REASON
_OLD_WEAK = ("curation_evidence", "weak_evidence_with")     # written for a day


def is_weak(tr) -> bool:
    """Marked a problem by hand."""
    return gm.curator_flag(tr) == "problem"


def unsure_reason(tr) -> str:
    return gm.unescape(tr.attrs.get(REASON_KEY, "")) if is_weak(tr) else ""


def weak_new_rna(tr, now: set[str]) -> list[str]:
    """RNA tracks loaded now that were not when ``tr`` was marked unsure."""
    if not is_weak(tr):
        return []
    raw = tr.attrs.get(WEAK_WITH, tr.attrs.get(_OLD_WEAK[1], ""))
    used = set(filter(None, gm.unescape(raw).split(",")))
    return sorted(now - used)


def shown_tag(tag: str) -> str:
    """The status as shown: only Approved (and the old Finished) are statuses now;
    an old Needs review / TBD in a file reads as not reviewed (qian 2026-11-23)."""
    return tag if tag in ("Approved", "Finished") else ""
# the team's own lists (team_more.TEAM_SHOW): shown in a team only
from editbrowser.widgets.team_more import TEAM_SHOW  # noqa: E402

# My region and the blocks are WHERE (a scope), not WHICH genes: they combine with
# the lists above (qian: "To fix" inside one block)
SHOW += tuple((text, key) for text, key, _n in TEAM_SHOW if key != "mine")
SHOW_NOUN.update({key: noun for _t, key, noun in TEAM_SHOW})
SHOW_TEAM_KEYS = {key for _t, key, _n in TEAM_SHOW}
SCOPES = (("Whole genome", ""), ("My region", "mine"))


def _is_scope(key: str) -> bool:
    return key == "mine" or key.startswith("block:")


def _is_team_mode(key: str) -> bool:
    """A team list: Waiting for confirm, …, My region, or one block ("block:N")."""
    return key in SHOW_TEAM_KEYS or key.startswith("block:")


def _scope_noun(scope: str) -> str:
    if scope.startswith("block:"):
        return " in block " + scope[6:]
    return " in my region" if scope == "mine" else ""


def _scope_text(scope: str) -> str:
    if scope.startswith("block:"):
        return "Block " + scope[6:]
    return "My region" if scope == "mine" else ""


def _show_noun(key: str) -> str:
    if key.startswith("block:"):
        return "in block " + key[6:]
    return SHOW_NOUN.get(key, "genes")


def _show_text(key: str) -> str:
    if key.startswith("block:"):
        return "Block " + key[6:]
    return dict((k, t) for t, k in SHOW).get(key, key)
WEAK_COLOR = "#d1242f"        # red, as the ✕ it puts on the transcript
_TID = Qt.ItemDataRole.UserRole
_ROW = Qt.ItemDataRole.UserRole + 1


class GeneListModel(QAbstractListModel):
    """The rows of the gene list: (name, where, note, dot colour, note colour, tid,
    tip lines). A model, so tens of thousands of rows cost nothing to show."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.rows: list[tuple] = []

    def set_rows(self, rows: list[tuple]) -> None:
        self.beginResetModel()
        self.rows = rows
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()) -> int:  # noqa: N802
        return 0 if parent.isValid() else len(self.rows)

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid() or not 0 <= index.row() < len(self.rows):
            return None
        r = self.rows[index.row()]
        if role == Qt.ItemDataRole.DisplayRole:
            return r[0]
        if role == _TID:
            return r[5]
        if role == _ROW:
            return r
        if role == Qt.ItemDataRole.ToolTipRole:
            return "\n".join(r[6])
        return None

    def row_of(self, tid: str) -> int:
        return next((k for k, r in enumerate(self.rows) if r[5] == tid), -1)


class _GeneRowDelegate(QStyledItemDelegate):
    """Two lines per gene: a dot, the name in bold with the place on the right, and
    under it the first problem (or the status) in grey."""

    PAD = 4

    def __init__(self, view) -> None:
        super().__init__(view)
        self.view = view

    def _fonts(self):
        name = QFont(self.view.font())
        name.setWeight(QFont.Weight.DemiBold)
        small = rs.small_font(self.view)
        return name, small

    def sizeHint(self, _option, _index) -> QSize:  # noqa: N802
        name, small = self._fonts()
        h = QFontMetrics(name).height() + QFontMetrics(small).height() + 2 * self.PAD + 1
        return QSize(100, h)

    def paint(self, p, option, index) -> None:
        r = index.data(_ROW)
        if r is None:
            return
        name_text, where, note, dot, note_color, _tid, _tip = r
        rect = option.rect.adjusted(0, 1, 0, -1)
        p.save()
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        state = option.state
        if state & QStyle.StateFlag.State_Selected:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor(61, 123, 224, 46))
            p.drawRoundedRect(rect, 5, 5)
        elif state & QStyle.StateFlag.State_MouseOver:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(option.palette.alternateBase())
            p.drawRoundedRect(rect, 5, 5)
        name, small = self._fonts()
        fm, fs = QFontMetrics(name), QFontMetrics(small)
        x = rect.left() + 6
        y = rect.top() + self.PAD
        w = _paint_dot_or_mark(p, dot, x - 1, y + (fm.height() - 10) / 2, 10,
                               option.palette.text().color())
        x += max(13, w + 5)
        right = rect.right() - 6
        text_c = option.palette.text().color()
        muted = QColor(rs.muted(self.view))
        # the name has the whole row (the place is in the hover card); a name too
        # long for it loses its end, never its middle
        p.setFont(name)
        p.setPen(text_c)
        room = max(0, right - x)
        p.drawText(QRectF(x, y, room, fm.height()),
                   Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   fm.elidedText(name_text, Qt.TextElideMode.ElideRight, room + 4))
        p.setFont(small)
        p.setPen(QColor(note_color) if note_color else muted)
        y2 = y + fm.height()
        note, _tab, extra = note.partition("\t")      # extra: shown only when it fits
        p.drawText(QRectF(x, y2, right - x, fs.height()),
                   Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   fs.elidedText(note, Qt.TextElideMode.ElideRight, right - x))
        if extra:
            x2 = x + fs.horizontalAdvance(note + "   ")
            if x2 + fs.horizontalAdvance(extra) <= right:
                p.setPen(muted)
                p.drawText(QRectF(x2, y2, right - x2, fs.height()),
                           Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, extra)
        p.restore()


def _short_first(flag, t) -> str:
    """The list row's grey line: the first problem in short, and how many more."""
    if not flag.issues:
        return ""
    more = len(flag.issues) - 1
    return short_issue(flag.issues[0].text, t) + (f"  (+{more})" if more > 0 else "")



class _ClickLabel(QLabel):
    """A label that says when it is clicked (the card's newest comment line)."""

    clicked = Signal()

    def mouseReleaseEvent(self, e) -> None:  # noqa: N802
        super().mouseReleaseEvent(e)
        if e.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit()


class _NameTitle(QLabel):
    """The selected gene's name: the whole width, at most two lines; a name still
    too long loses its middle ("BLGH_07…mRNA-1"); the full name is in its hover card."""

    LINES = 2

    def __init__(self, *a) -> None:
        super().__init__(*a)
        self._parts = None

    def set_name(self, name: str, mark: str = "", color: str | None = None,
                 suffix: str = "") -> None:
        self._parts = (name, mark, color, suffix)
        self._render()

    def setText(self, text: str) -> None:  # noqa: N802
        self._parts = None
        super().setText(text)

    def resizeEvent(self, event) -> None:  # noqa: N802
        super().resizeEvent(event)
        try:
            if self._parts is not None:
                self._render()
        except Exception:            # Qt handlers must not raise
            pass

    def _render(self) -> None:
        import html
        import re

        name, mark, color, suffix = self._parts
        w = self.contentsRect().width()
        if w < 40:
            w = 260
        bold = QFont(self.font())
        bold.setBold(True)
        fm = QFontMetrics(bold)
        plain = QFontMetrics(self.font())
        lead = plain.horizontalAdvance(html.unescape(re.sub("<[^>]+>", "", mark)))
        room = self.LINES * w - lead - plain.horizontalAdvance(suffix) \
            - 3 * fm.averageCharWidth()
        shown = name
        if fm.horizontalAdvance(name) > room:
            shown = fm.elidedText(name, Qt.TextElideMode.ElideMiddle, max(40, room))
        # a break may fall anywhere in an ID (no spaces): zero-width spaces
        # (only when it needs a second line)
        sep = "\u200b" if fm.horizontalAdvance(shown) + lead > w else ""
        body = sep.join(html.escape(ch) for ch in shown)
        style = f" style='color:{color}'" if color else ""
        super().setText(f"{mark}<b{style}>{body}</b>{html.escape(suffix)}")


class _LeaveWatch(QObject):
    """Calls ``on_leave`` when the watched widget is left by the mouse."""

    def __init__(self, on_leave, parent=None) -> None:
        super().__init__(parent)
        self._on_leave = on_leave

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        if event.type() == QEvent.Type.Leave:
            self._on_leave()
        return False


class _WidthWatch(QObject):
    """Calls ``on_width`` (once, after the event) when a watched widget's width
    changes: wrapped rows need another height then (qian 2026-12-05: a wider side
    panel left a gap under the card's warnings)."""

    def __init__(self, on_width, parent=None) -> None:
        super().__init__(parent)
        self._on_width = on_width

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        if event.type() == QEvent.Type.Resize and \
                event.size().width() != event.oldSize().width():
            QTimer.singleShot(0, self._fire)
        return False

    def _fire(self) -> None:
        try:
            self._on_width()
        except Exception:                 # noqa: BLE001 - a Qt handler must not raise
            pass


class _OrfWatch(QObject):
    """Mouse presses on the track while ORFs are shown: a click elsewhere hides
    them, a double click on one makes it the CDS (``GeneEditor._orf_mouse``)."""

    def __init__(self, editor) -> None:
        super().__init__(editor)
        self._editor = editor

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        try:
            if event.type() in (QEvent.Type.MouseButtonPress,
                                QEvent.Type.MouseButtonDblClick):
                return self._editor._orf_mouse(event)
        except Exception:       # a Qt handler must not raise
            return False
        return False


def _ask_text(parent, title: str, label: str, text: str = "",
              width: int = 420) -> tuple[str, bool]:
    """QInputDialog.getText, but wide enough for a long ID (qian): at least
    ``width`` px, wider when the text needs it."""
    from editbrowser.widgets.dialogs import ask_text

    return ask_text(parent, title, label, text, width=width)

UNSURE_REASONS = (
    "RNA support is weak",
    "No reads for an intron",
    "Non-canonical splice site",
    "UTR ends uncertain",
    "Possible missing exon",
    "Possible extra exon",
    "Start or stop codon uncertain",
    "Maybe two genes, or part of another gene",
)


class UnsureDialog(QDialog):
    """Why a transcript is marked Unsure: a reason from a drop-down (its current
    warnings first, when it has any; else "RNA support is weak") and a text box to
    add to it or to write one's own (qian 2026-11-23)."""

    def __init__(self, parent=None, warnings: str = "") -> None:
        super().__init__(parent)
        # the Comment window's look (qian 2026-11-23): title and a grey line, the
        # rail's chevron combo, a rounded note box, small light grey buttons
        from editbrowser.widgets.team_live import _help_button, _help_frame

        self.setWindowTitle("Mark as a problem")
        self.resize(520, 300)
        # the window title says "Mark as a problem"; the heading asks why, so the
        # two are not the same words twice (qian 2026-11-24)
        body, foot, c = _help_frame(
            self, "Why is it a problem?",
            "Kept in the GFF3, to come back to with new RNA data.")
        # one field (qian 2026-11-23): pick a common reason from the list, or type
        # or change the text right there; no separate note
        self.reason = rs.combo(self)
        self.reason.setEditable(True)
        self.reason.setInsertPolicy(QComboBox.InsertPolicy.NoInsert)
        if warnings:
            self.reason.addItem(warnings)
        for r in UNSURE_REASONS:
            self.reason.addItem(r)
        self.reason.setCurrentIndex(0)
        self.reason.lineEdit().setPlaceholderText("Pick a reason, or write your own")
        self.reason.lineEdit().selectAll()
        body.addWidget(self.reason)
        body.addStretch(1)
        foot.addStretch(1)
        cancel = _help_button("Cancel", self, c)
        cancel.clicked.connect(self.reject)
        ok = _help_button("Mark", self, c)
        ok.clicked.connect(self.accept)
        foot.addWidget(cancel)
        foot.addWidget(ok)
        ok.setDefault(True)                # Return marks it
        self.resize(480, 170)
        self.reason.setFocus()

    def text(self) -> str:
        """The reason as picked or written."""
        return self.reason.currentText().strip()


def _ask_unsure(parent, warnings: str = "") -> tuple[str, bool]:
    d = UnsureDialog(parent, warnings)
    ok = d.exec() == QDialog.DialogCode.Accepted
    return d.text(), ok


class GeneList(QWidget):
    """The lower part of the Gene editor: a filter box, the count with "Show: … ▾",
    the progress bar, and the genes to fix (or another set), as tall as the page
    allows. Click a row to go to that gene."""

    def __init__(self, panel: "GenePanel") -> None:
        super().__init__(panel)
        from editbrowser.widgets.genome_navigator import _flat_sort_style, _search_icon

        self.panel = panel
        self.editor = panel.editor
        self.stale = True
        self._key = None
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)
        muted = rs.muted(self)
        self.search = QLineEdit(self)
        self.search.setPlaceholderText("Filter by name, ID or note…")
        self.search.setClearButtonEnabled(True)
        self.search.setFixedHeight(RAIL_FIELD_H)
        self.search.setFont(rs.small_font(self))
        self.search.addAction(_search_icon(muted), QLineEdit.ActionPosition.LeadingPosition)
        self.search.textChanged.connect(
            lambda _t: (self.fill(), self.editor.update_position()))
        box.addWidget(self.search)
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(4)
        self.count = QLabel("", self)
        self.count.setFont(rs.small_font(self))
        self.count.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.count.setMinimumWidth(0)
        self._hints = panel.hints
        panel.hints.bind(self.count, "")
        row.addWidget(self.count, 1)
        self.show_btn = QToolButton(self)
        self.show_btn.setObjectName("geneShowBtn")
        _flat_sort_style(self.show_btn, muted, rs.small_font(self))
        menu = QMenu(self.show_btn)
        # where, on top (qian): the whole genome, my region, or one block (in a
        # team); it combines with the list below, e.g. To fix in block 3
        self._scope_group = QActionGroup(menu)
        self._scope_group.setExclusionPolicy(
            QActionGroup.ExclusionPolicy.ExclusiveOptional)
        self._scope_actions = {}
        for text, key in SCOPES:
            act = menu.addAction(text)
            act.setCheckable(True)
            act.setData(key)
            self._scope_group.addAction(act)
            self._scope_actions[key] = act
        self._scope_group.triggered.connect(lambda a: self.set_scope(str(a.data())))
        # in a team with blocks: every block, its holder's mark at the right
        self._blocks_menu = menu.addMenu("Blocks")
        self._blocks_menu.menuAction().setVisible(False)
        self._scope_sep = menu.addSeparator()
        self._group = QActionGroup(menu)
        self._group.setExclusive(True)
        self._actions = {}
        for text, key in SHOW:
            act = menu.addAction(text)
            act.setCheckable(True)
            act.setData(key)
            self._group.addAction(act)
            self._actions[key] = act
        self._group.triggered.connect(lambda a: self.set_mode(str(a.data())))
        from editbrowser.widgets import gene_review as _gr

        menu.addSeparator()
        self.worst = menu.addAction("Worst problems first")
        self.worst.setCheckable(True)
        self.worst.setChecked(_gr.worst_first())
        self.worst.setToolTip("With problem: the genes with the most serious problems "
                              "first (broken protein, then splice sites and reads); › "
                              "goes on in that order")
        self.worst.toggled.connect(self.set_worst_first)
        menu.aboutToShow.connect(self._fill_blocks_menu)
        self.show_btn.setMenu(menu)
        panel.hints.bind(self.show_btn, "Which genes the list shows; Approve and › go on "
                         "to the next of them")
        row.addWidget(self.show_btn)
        self.key = QLabel("?", self)
        self.key.setFont(rs.small_font(self))
        self.key.setStyleSheet(f"color: {muted}; border: 1px solid {muted};"
                               " border-radius: 7px; padding: 0px 4px;")
        self.key.setCursor(Qt.CursorShape.WhatsThisCursor)
        self.key.hide()           # qian: no "?" here; the key is in the Curation menu
        box.addLayout(row)
        from editbrowser.widgets.busco_run import BuscoLine

        # "BUSCO 97.6%, 17 fragmented, 62 missing ›" (only after a BUSCO run)
        self.busco = BuscoLine(self.editor, self)
        box.addWidget(self.busco)
        self.progress = ProgressBar(self)
        box.addWidget(self.progress)
        self.model = GeneListModel(self)
        self.view = QListView(self)
        self.view.setModel(self.model)
        self.view.setItemDelegate(_GeneRowDelegate(self.view))
        self.view.setFrameShape(QFrame.Shape.NoFrame)
        self.view.setUniformItemSizes(True)
        self.view.setMouseTracking(True)
        self.view.setVerticalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
        self.view.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        # several genes at once (qian 2026-12-05): Shift-click a range, Cmd/Ctrl-click
        # one more; the right-click menu then acts on all of them
        self.view.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.view.setStyleSheet("QListView { background: transparent; border: none;"
                                " outline: 0; }")
        self.view.viewport().setAutoFillBackground(False)
        self.view.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        self.view.setFixedHeight(240)
        self.view.clicked.connect(self._picked)
        self.view.installEventFilter(self)
        self.view.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.view.customContextMenuRequested.connect(self._row_menu)
        self.view.activated.connect(self._picked)
        box.addWidget(self.view)
        self.empty = rs.note("", self)
        box.addWidget(self.empty)
        box.addStretch(1)       # room given beyond the rows stays under them, the
        self._outer = None      # search and count rows never move            # the rail page's scroll area (found when shown)
        mode = str(QSettings().value(_QUEUE_KEY, "check") or "check")
        scope = str(QSettings().value(_QUEUE_KEY + "_scope", "") or "")
        if _is_scope(mode):                  # saved before Where was its own choice
            mode, scope = "check", mode
        self._mode = mode if mode in SHOW_NOUN and not _is_scope(mode) else "check"
        if self._mode not in {k for _t, k in SHOW}:     # a list since taken away
            self._mode = "check"
        self._scope = scope if _is_scope(scope) else ""
        self._check_action()
        self._label_show()

    # ---- what is shown ------------------------------------------------------------

    def mode(self) -> str:
        return self._mode

    def scope(self) -> str:
        """Where the list looks: "" (whole genome), "mine" or "block:N"."""
        return self._scope

    def _check_action(self) -> None:
        act = self._actions.get(self._mode)
        if act is not None:
            act.setChecked(True)
        act = self._scope_actions.get(self._scope)
        if act is not None:
            act.setChecked(True)
        elif self._scope_group.checkedAction() is not None:
            self._scope_group.checkedAction().setChecked(False)   # a block

    def _fill_blocks_menu(self) -> None:
        team = getattr(self.editor, "team", None)
        t = self.editor.track()
        in_team = team is not None and t is not None and team.team_on(t)
        self._scope_sep.setVisible(in_team)
        for act in self._scope_actions.values():
            act.setVisible(in_team)

        def pick(key: str) -> None:
            self.set_scope(key)
            team.go_to_block_of_mode(key)

        ok = in_team and team.fill_show_blocks(self._blocks_menu, self._scope, pick)
        self._blocks_menu.menuAction().setVisible(bool(ok))
        if self._scope.startswith("block:") and not ok:
            self.set_scope("")                      # the team has no blocks now

    def set_worst_first(self, on: bool) -> None:
        from editbrowser.widgets import gene_review as _gr

        QSettings().setValue(_gr.WORST_FIRST_KEY, bool(on))
        if self.worst.isChecked() != bool(on):
            self.worst.setChecked(bool(on))
        self.fill()
        self.editor.update_position()

    def set_scope(self, scope: str) -> None:
        if scope and not _is_scope(scope):
            return
        changed = scope != self._scope
        self._scope = scope
        self._check_action()
        if not changed:
            return
        QSettings().setValue(_QUEUE_KEY + "_scope", scope)
        self._label_show()
        self.fill()
        self.editor.update_position()

    def set_mode(self, key: str) -> None:
        if _is_scope(key):
            self.set_scope(key)
            return
        if key not in SHOW_NOUN:
            return
        changed = key != self._mode
        self._mode = key
        self._check_action()
        if not changed:
            return
        QSettings().setValue(_QUEUE_KEY, key)
        self._label_show()
        self.fill()
        self.editor.update_position()

    def _label_show(self) -> None:
        where = _scope_text(self._scope)
        self.show_btn.setText("Show: " + _show_text(self._mode)
                              + (" (" + where + ")" if where else "") + " ▾")

    def _rows(self, t) -> list[tuple]:
        """The rows for the mode and the filter, along the genome."""
        review = self.editor.review
        q = self.search.text().strip().lower()
        # a search looks through every gene, whatever the list and the place (qian)
        mode = "all" if q or _is_team_mode(self._mode) else self._mode
        weak = mode if mode in WEAK_MODES else None
        if weak:
            mode = "all"
            from editbrowser.widgets import team_live as tl

            now = set(tl.evidence_names(self.editor.canvas))
        muted = rs.muted(self)
        rows = []

        def hit(g, tr, extra: str = "") -> bool:
            if not q:
                return True
            if q in tr.id.lower() or q in g.id.lower() or q in tr.name.lower() or \
                    q in g.name.lower() or q in extra.lower():
                return True
            return any(q in gm.unescape(v).lower() for v in tr.attrs.values())

        if mode == "check":
            for f in review.ordered():
                got = t.doc.find(f.tid) if f.tid in t.doc.tx_gene else None
                if got is None:
                    continue
                g, tr = got
                if not hit(g, tr, " ".join(i.text for i in f.issues)):
                    continue
                from editbrowser.ui import palette

                # the second line is the status, never the error (qian 2026-11-20);
                # the problems are in the tooltip and the selected gene's panel
                bad, star = _flag_marks(f)
                mk = palette.mark_kind(tr.tag, bad,
                                       isoforms=len(g.transcripts) > 1, star=star,
                                       marked=is_weak(tr))
                # the transcript's name, as in All genes (qian: the transcript is
                # enough; the filter still matches gene names and IDs)
                name = tr.name if tr.name != tr.id or tr.name != g.id else g.name
                tag = shown_tag(tr.tag)
                rows.append((name, f"{f.seqid}:{f.start + 1:,}",
                             tag or "Not reviewed",
                             "mark:" + mk, _tag_color(tag) if tag else "", f.tid,
                             [name, f"Gene: {g.name}", f"{f.seqid}:{f.start + 1:,}"]
                             + [i.text for i in f.issues]))
            return rows
        flagged = review.flags
        for g in self.editor._gene_order(t):
            for tr in g.transcripts:
                if mode == "open" and tr.tag in ("Approved", "Finished"):
                    continue
                if mode == "review" and tr.tag != "Needs review":
                    continue
                if weak and not (is_weak(tr) if weak == "weak" else weak_new_rna(tr, now)):
                    continue
                if not hit(g, tr):
                    continue
                flag = next((f for f in flagged.get(g.id, ()) if f.tid == tr.id), None)
                name = tr.name if tr.name != tr.id or tr.name != g.id else g.name
                where = f"{g.seqid}:{tr.start + 1:,}"
                from editbrowser.ui import palette

                # the mark says it all; the second line is the status (qian 2026-11-20)
                bad, star = _flag_marks(flag)
                mk = palette.mark_kind(tr.tag, bad,
                                       isoforms=len(g.transcripts) > 1, star=star,
                                       marked=is_weak(tr))
                dot = "mark:" + mk if mk != "none" else muted
                tag = shown_tag(tr.tag)
                note = tag or "Not reviewed"
                note_c = _tag_color(tag) if tag else ""
                tip = [name, f"Gene: {g.name}", where, note] + (
                    [i.text for i in flag.issues] if flag is not None else [])
                rows.append((name, where, note, dot, note_c, tr.id, tip))
        return rows

    def fill(self, force: bool = True) -> None:
        """Rebuild the rows (``force=False``: only when the track, the mode, the
        filter or the checks changed since the last time)."""
        t = self.editor.track()
        review = self.editor.review
        key = (id(t), id(t.doc) if t is not None else 0,
               t.revision if t is not None else 0, (self._mode, self._scope),
               self.search.text(), review.version, review.busy)
        if not force and key == self._key:
            self.select_current()
            return
        # the same list again (an edit, an approval): the rows stay where they were
        # on screen, the picked one included; a new list centres the picked gene
        same = self._key is not None and \
            (self._key[0], self._key[3], self._key[4]) == (key[0], key[3], key[4])
        bar = self.view.verticalScrollBar()
        keep = (bar.value(), self._screen_y_of_current()) if same else None
        self._key = key
        self.stale = False
        searching = bool(self.search.text().strip())
        rows = self.editor.team.list_rows(t, self._rows(t), "all" if searching
                                          else self._mode) if t is not None else []
        where = None if searching else self.editor.scope_genes(t)
        if where is not None:
            gene_of = t.doc.tx_gene
            rows = [r for r in rows if gene_of.get(r[5]) in where]
        if same and t is not None:
            rows = self._keep_picked(t, rows)
        chosen = self.selected_tids()            # several selected: kept after the
        self.model.set_rows(rows)                # rows are rebuilt (an approval)
        if keep is not None:
            self._keep_scroll = keep
        n = len(rows)
        if self._mode == "check" and review.busy and not n:
            pct = 100 * review.done // max(1, review.total)
            self.empty.setText(f"Checking every gene… {pct}%")
        elif not n and self.search.text().strip():
            self.empty.setText("No gene matches the filter.")
        elif not n:
            self.empty.setText({"check": "Every gene passes the checks.",
                                "open": "Every gene is approved.",
                                "review": "No gene is marked Needs review.",
                                "all": "No genes on this track."}.get(
                                    self._mode, "No gene in this list."))
        else:
            self.empty.setText("")
        self.empty.setVisible(bool(self.empty.text()))
        self.view.setVisible(n > 0)
        self.select_current()
        if len(chosen) > 1:
            self.select_tids(chosen)
        self.fit_height()

    def _keep_picked(self, t, rows: list[tuple]) -> list[tuple]:
        """The picked transcript stays in the list where it was, highlighted, after
        an edit that takes it out of the list (Approve in Not approved, Problem off
        in With problem; qian 2026-11-23). It goes once another gene is picked or
        the list changes."""
        try:
            got = t.primary()
            if got is None:
                return rows
            tid = got[1].id
            if any(r[5] == tid for r in rows):
                return rows
            old = self.model.rows
            k = next((i for i, r in enumerate(old) if r[5] == tid), None)
            if k is None:
                return rows
            fresh = self._row_for(t, tid) or old[k]
            out = list(rows)
            # at the place of the row that came after it, so nothing else moves
            after = old[k + 1][5] if k + 1 < len(old) else None
            at = next((i for i, r in enumerate(out) if r[5] == after), len(out))
            out.insert(at, fresh)
            return out
        except Exception:                 # noqa: BLE001 - never lose the list
            return rows

    def _row_for(self, t, tid: str):
        """One transcript's row as All genes shows it (with the team's words)."""
        g = t.doc.genes.get(t.doc.tx_gene.get(tid, ""))
        if g is None:
            return None
        tr = next((x for x in g.transcripts if x.id == tid), None)
        if tr is None:
            return None
        from editbrowser.ui import palette

        flag = next((f for f in self.editor.review.flags.get(g.id, ()) if f.tid == tid),
                    None)
        bad, star = _flag_marks(flag)
        mk = palette.mark_kind(tr.tag, bad, isoforms=len(g.transcripts) > 1, star=star,
                               marked=is_weak(tr))
        name = tr.name if tr.name != tr.id or tr.name != g.id else g.name
        where = f"{g.seqid}:{tr.start + 1:,}"
        tag = shown_tag(tr.tag)
        note = tag or "Not reviewed"
        row = (name, where, note, "mark:" + mk if mk != "none" else rs.muted(self),
               _tag_color(tag) if tag else "", tid,
               [name, f"Gene: {g.name}", where, note]
               + ([i.text for i in flag.issues] if flag is not None else []))
        got = self.editor.team.list_rows(t, [row], "all")
        return got[0] if got else row

    def _screen_y_of_current(self) -> int | None:
        """The picked row's top on the screen (None: not in view)."""
        idx = self.view.currentIndex()
        if not idx.isValid() or not self.view.isVisible():
            return None
        r = self.view.visualRect(idx)
        if r.isNull() or r.bottom() < 0 or r.top() > self.view.viewport().height():
            return None
        return self.view.viewport().mapToGlobal(r.topLeft()).y()

    _guard_until = 0.0

    def _guard(self, seconds: float = 1.2) -> None:
        """For a moment after a pick (or Approve), the picked row is kept whole."""
        import time

        self._guard_until = time.monotonic() + seconds

    def _shown_band(self) -> tuple[int, int]:
        """The part of the list's viewport one can see (top, bottom), in its own
        coordinates: the page around it may cut its bottom off (qian, fig 3)."""
        vp = self.view.viewport()
        top, bottom = 0, vp.height()
        area = self._scroll_area()
        if area is not None:
            a = area.viewport()
            y0 = vp.mapFrom(a, QPoint(0, 0)).y()
            top, bottom = max(top, y0), min(bottom, y0 + a.height())
        win = self.window()
        if win is not None:
            y0 = vp.mapFrom(win, QPoint(0, 0)).y()
            bottom = min(bottom, y0 + win.height())
        return top, bottom

    def _keep_whole(self, force: bool = False) -> None:
        """The picked row in full: hidden above, it comes to the top of the list;
        cut off below, it is scrolled up just enough to end at the list's bottom.
        Outside the moment after a pick, only a row cut in part is put right (the
        gene part above grew, as when a comment line came; qian 2026-11-23); a row
        scrolled out of sight on purpose stays there."""
        import time

        from shiboken6 import isValid

        if not isValid(self) or not isValid(self.view):
            return
        idx = self.view.currentIndex()
        if not idx.isValid() or not self.view.isVisible():
            return
        r = self.view.visualRect(idx)
        top, bottom = self._shown_band()
        if r.isNull() or bottom - top < r.height():
            return
        if not force and time.monotonic() > self._guard_until:
            cut = (r.top() < top < r.bottom()) or (r.top() < bottom < r.bottom())
            if not cut:
                return
        bar = self.view.verticalScrollBar()
        if r.top() < top:
            bar.setValue(bar.value() - (top - r.top()))
        elif r.bottom() > bottom:
            bar.setValue(bar.value() + (r.bottom() - bottom) + 1)

    # ---- several genes selected --------------------------------------------------

    _multi_primary = None     # the gene shown when several were selected

    def selected_tids(self) -> list[str]:
        """The transcripts of the selected rows, in list order."""
        rows = sorted(i.row() for i in self.view.selectionModel().selectedIndexes())
        out = []
        for k in rows:
            if 0 <= k < len(self.model.rows):
                out.append(self.model.rows[k][5])
        return out

    def select_tids(self, tids) -> None:
        """Select these rows again (those still in the list), the current one kept."""
        want = set(tids)
        sel = self.view.selectionModel()
        cur = self.view.currentIndex()
        pick = QItemSelection()
        for k, r in enumerate(self.model.rows):
            if r[5] in want:
                idx = self.model.index(k)
                pick.select(idx, idx)
        if pick.isEmpty():
            return
        sel.select(pick, QItemSelectionModel.SelectionFlag.ClearAndSelect)
        if cur.isValid():
            sel.setCurrentIndex(cur, QItemSelectionModel.SelectionFlag.NoUpdate)

    def _several(self) -> bool:
        """Several rows selected by the user, around the gene shown now: kept as
        they are when the list is refreshed."""
        tids = self.selected_tids()
        if len(tids) < 2:
            return False
        t = self.editor.track()
        got = t.primary() if t is not None else None
        tid = got[1].id if got is not None else None
        return tid in tids or (tid is not None and tid == self._multi_primary)

    @staticmethod
    def _adding_click() -> bool:
        """Shift or Cmd/Ctrl held: the click adds to the selection, it does not go
        to the gene."""
        from PySide6.QtWidgets import QApplication

        mods = QApplication.keyboardModifiers()
        return bool(mods & (Qt.KeyboardModifier.ShiftModifier
                            | Qt.KeyboardModifier.ControlModifier
                            | Qt.KeyboardModifier.MetaModifier))

    def select_current(self) -> None:
        """Highlight the selected transcript's row, if it is in the list."""
        t = self.editor.track()
        got = t.primary() if t is not None else None
        if self._several():
            return                  # several genes picked by hand: left as they are
        self._multi_primary = None
        k = self.model.row_of(got[1].id) if got is not None else -1
        sel = self.view.selectionModel()
        if k < 0:
            sel.clearSelection()
            return
        idx = self.model.index(k)
        keep = getattr(self, "_keep_scroll", None)
        self._keep_scroll = None
        if keep is not None and not sel.isSelected(idx):
            # rebuilt rows: select again and keep the picked row where it was on the
            # screen, even when the gene part above grew or shrank meanwhile
            sel.setCurrentIndex(idx, QItemSelectionModel.SelectionFlag.ClearAndSelect)
            from shiboken6 import isValid

            value, y0 = keep
            self.view.verticalScrollBar().setValue(value)

            def settle() -> None:
                if not isValid(self.view) or y0 is None:
                    return
                y1 = self._screen_y_of_current()
                if y1 is not None and y1 != y0:
                    bar = self.view.verticalScrollBar()
                    bar.setValue(bar.value() + (y1 - y0))
                self._keep_whole(force=True)
            self._guard()
            for ms in (0, 60, 200):     # the gene part above settles in steps
                QTimer.singleShot(ms, settle)
            return
        if not sel.isSelected(idx):
            sel.setCurrentIndex(idx, QItemSelectionModel.SelectionFlag.ClearAndSelect)
            # the picked gene in the middle of the list (again once the list has
            # its height: the gene part above may just have come or grown)
            centre = QAbstractItemView.ScrollHint.PositionAtCenter
            self.view.scrollTo(idx, centre)
            from shiboken6 import isValid

            QTimer.singleShot(0, lambda i=QPersistentModelIndex(idx):
                              i.isValid() and isValid(self.view) and self.view.scrollTo(
                                  self.model.index(i.row()), centre))

    def set_count(self, text: str, words: str = "") -> None:
        """The count over the list: only the number (qian), "3 / 120"; ``words`` (say
        "3 of 120 genes to fix in block 2") in its hover card."""
        if self.search.text().strip():
            n = self.model.rowCount()
            text = f"{n:,}"
            words = f"{n:,} match{'' if n == 1 else 'es'} in all genes"
        self.count.setText(text)
        hints = getattr(self, "_hints", None)
        if hints is not None:
            hints.set_lines(self.count, words or text)

    def _row_menu(self, pos) -> None:
        """Right-click on a gene of the list: it is selected, then what one does to
        it from the panel."""
        from PySide6.QtGui import QCursor

        index = self.view.indexAt(pos)
        tid = index.data(_TID) if index.isValid() else None
        if not tid:
            return
        e = self.editor
        many = self.selected_tids()
        if len(many) > 1 and tid in many:
            # a right-click on one of several selected rows: for all of them
            menu = QMenu(self.view)
            e.fill_many_menu(menu, many)
            menu.exec(QCursor.pos())
            return
        e.go_to_transcript(tid)
        e._update_actions()
        menu = QMenu(self.view)
        e._status_menu(menu)
        copy = menu.addMenu("Copy sequence")
        for label, kind in (("Genomic", "genomic"), ("cDNA (spliced)", "exon"),
                            ("CDS", "cds"), ("Protein", "protein")):
            copy.addAction(label, lambda k=kind: e.copy_sequence(k))
        e._add(menu, "", "rename")
        t = e.track()
        got = t.primary() if t is not None else None
        if got is not None:                   # in a team: Add comment… (qian)
            n = len(menu.actions())
            e.team.fill_comment_entries(menu, t, got[0].id)
            if len(menu.actions()) > n:
                menu.insertSeparator(menu.actions()[n])
        menu.exec(QCursor.pos())

    def _picked(self, index) -> None:
        tid = index.data(_TID)
        if tid and self._adding_click():
            # Shift / Cmd-click: only the selection grows; the gene shown stays
            t = self.editor.track()
            got = t.primary() if t is not None else None
            self._multi_primary = got[1].id if got is not None else None
            return
        if tid:
            # the clicked row stays where it is on screen, though the gene part
            # above the list grows or shrinks with the new gene (qian)
            rect = self.view.visualRect(index)
            self._anchor = (tid, self.view.viewport().mapToGlobal(rect.topLeft()).y())
            self._guard()
            self.editor.go_to_transcript(tid)
            self._keep_anchor()
            QTimer.singleShot(0, self._keep_anchor)
            QTimer.singleShot(400, self._drop_anchor)

    _anchor = None

    def _drop_anchor(self) -> None:
        self._anchor = None

    def _keep_anchor(self) -> None:
        """Scroll the list so the clicked row is back at its place on screen,
        or to the top of the list when that place is no longer visible."""
        from shiboken6 import isValid

        if self._anchor is None or not isValid(self) or not isValid(self.view):
            return
        tid, y0 = self._anchor
        k = self.model.row_of(tid)
        if k < 0:
            return
        rect = self.view.visualRect(self.model.index(k))
        y = self.view.viewport().mapToGlobal(rect.topLeft()).y()
        if y != y0:
            bar = self.view.verticalScrollBar()
            bar.setValue(bar.value() + (y - y0))
        # Keeping the place would hide the row (the gene info above grew over it,
        # or the window cuts it off): show it in full, at the top or the bottom
        self._keep_whole(force=True)

    # ---- as tall as the page allows ---------------------------------------------------

    def _scroll_area(self):
        from shiboken6 import isValid

        if self._outer is not None and not isValid(self._outer):
            self._outer = None          # the page went (a tab or window closed)
        if self._outer is None:
            w = self.parentWidget()
            while w is not None and not isinstance(w, QScrollArea):
                w = w.parentWidget()
            if w is not None:
                self._outer = w
                w.viewport().installEventFilter(self)
                if w.widget() is not None:
                    # any part of the page laid out again (the gene part above
                    # grew or shrank after the list was fitted): fit again
                    w.widget().installEventFilter(self)
        return self._outer

    def eventFilter(self, obj, event) -> bool:  # noqa: N802
        from shiboken6 import isValid

        if self._outer is not None and not isValid(self._outer):
            self._outer = None
        kind = event.type()
        if kind == QEvent.Type.Resize and self._outer is not None and \
                obj is self._outer.viewport():
            self._fit_later()
        elif kind == QEvent.Type.LayoutRequest and self._outer is not None and \
                obj is self._outer.widget():
            self._fit_later()
        elif kind == QEvent.Type.Move and obj is self.view:
            # what is above it came, went or changed height
            self._fit_later()
        return False

    def moveEvent(self, e) -> None:  # noqa: N802
        super().moveEvent(e)
        self._fit_later()          # the gene part above came, went or changed height
        # ... and the list moved on the screen: its rows stay put (scrolled the same
        # amount), so the gene just picked or approved is still under the mouse
        dy = e.pos().y() - e.oldPos().y()
        if dy and self.view.isVisible() and self.view.currentIndex().isValid():
            bar = self.view.verticalScrollBar()
            bar.setValue(bar.value() + dy)
            self._keep_whole()           # ... but never pushed out of sight

    def showEvent(self, e) -> None:  # noqa: N802
        super().showEvent(e)
        self._fit_later()

    _fit_queued = False

    def _fit_later(self) -> None:
        """fit_height once the page's pending layouts are done (one call for many)."""
        if not self._fit_queued:
            self._fit_queued = True
            QTimer.singleShot(0, self._fit_now)

    def _fit_now(self) -> None:
        # queued by a timer: the list, or the page around it, may be gone by now
        # (a tab or window closed). A Qt handler must never raise (PySide 6.12
        # can crash on it), so a deleted part just ends the fit.
        from shiboken6 import isValid

        if not isValid(self) or not isValid(self.view):
            return
        self._fit_queued = False
        try:
            self.fit_height()
            self._keep_anchor()             # after the list got its new height
            self._keep_whole()
        except RuntimeError:            # "Internal C++ object … already deleted"
            self._outer = None

    MIN_H = 200

    def fit_height(self) -> None:
        """The list takes the rest of the page's height: it ends where the page's
        visible content would otherwise end, measured on the page as laid out (the
        lowest shown widget, a stretch counts for nothing), so no blank band is
        left under it and the page does not scroll."""
        area = self._scroll_area()
        if area is None or area.widget() is None or not self.view.isVisible():
            return
        body = area.widget()
        lay = body.layout()
        if lay is not None:
            lay.activate()                    # positions after a part came or went
        top = self.view.mapTo(body, QPoint(0, 0)).y()
        end = top + self.view.height()
        win = body.window()
        for w in body.findChildren(QWidget):
            if not w.isVisible() or w.height() <= 0 or self.view.isAncestorOf(w) or \
                    w is self.view or w.isAncestorOf(self.view):
                continue
            if w.isWindow() or w.window() is not win:
                continue                      # a dialog, menu or hover card of the page
            if any(c.isVisible() for c in w.findChildren(QWidget)):
                continue                      # a container: its leaves count
            y = w.mapTo(body, QPoint(0, 0)).y()
            if y >= top:
                end = max(end, y + w.height())
        margin = lay.contentsMargins().bottom() if lay is not None else 0
        h = max(self.MIN_H, self.view.height() + area.viewport().height() - margin - end)
        if abs(h - self.view.height()) > 1:
            self.view.setFixedHeight(h)


class GeneDetails(QDialog):
    """Exons and history of the selected gene, from the right-click menu or ⋯:
    the exon table to type exact positions, and the gene's edits to revert to."""

    def __init__(self, panel: "GenePanel") -> None:
        super().__init__(panel)
        from editbrowser.widgets import dialogs

        self.setWindowTitle("Exons and history")
        self.setModal(False)
        self.resize(400, 460)
        box, foot, _c = dialogs.frame(self, "Exons and history")   # the dialog look
        self.title = self.findChild(QLabel, "dialogTitle")         # the gene's name
        close = dialogs.footer_button("Close", self)
        close.clicked.connect(self.close)
        foot.addStretch(1)
        foot.addWidget(close)
        box.addWidget(rs.subhead("Exons, 5′ to 3′ (double-click a start or end to type it)",
                                 self))
        self.exons = QTableWidget(0, 4, self)
        self.exons.setHorizontalHeaderLabels(["Start", "End", "bp", "Intron (reads)"])
        rs.flat_table(self.exons)
        self.exons.verticalHeader().setMinimumWidth(18)
        self.exons.horizontalHeader().setStretchLastSection(True)
        self.exons.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.exons.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        box.addWidget(self.exons, 2)
        hist = QHBoxLayout()
        hist.setSpacing(4)
        self.history_label = rs.subhead("History of this gene", self)
        hist.addWidget(self.history_label)
        hist.addStretch(1)
        self.revert = rs.button("Revert to before it", self, expand=False)
        self.revert.setObjectName("railButton")
        hist.addWidget(self.revert)
        box.addLayout(hist)
        self.history = QListWidget(self)
        rs.flat_list(self.history)
        box.addWidget(self.history, 1)
        self.empty = rs.note("", self)
        box.addWidget(self.empty)
        from editbrowser.widgets.genome_navigator import rail_button_qss

        self.setStyleSheet(rs.RAIL_QSS + rail_button_qss("railButton", "QPushButton"))


class CurateEmpty(QWidget):
    """The Curate page when no annotation is open for editing (qian 2026-11-24: it was
    blank): what Curate is for and a button per loaded annotation to edit. Grey rail
    buttons, no blue."""

    def __init__(self, editor: "GeneEditor", parent=None) -> None:
        super().__init__(parent)
        from editbrowser.widgets.help_dialogs import _colors

        self.editor = editor
        box = QVBoxLayout(self)
        box.setContentsMargins(0, 2, 0, 0)
        box.setSpacing(6)
        self.head = QLabel("Nothing to curate yet", self)
        f = QFont(rs.small_font(self))
        f.setBold(True)
        self.head.setFont(f)
        box.addWidget(self.head)
        self.note = QLabel("", self)
        self.note.setWordWrap(True)
        self.note.setFont(rs.small_font(self))
        self.note.setStyleSheet(f"color: {_colors(self)['muted'].name()};")
        box.addWidget(self.note)
        self.rows = QVBoxLayout()
        self.rows.setSpacing(4)
        box.addLayout(self.rows)
        box.addStretch(1)
        self._names: tuple = ()
        # qian 2026-12-09: the buttons drew in the native macOS look; use the side
        # panel's own button style (grey fill, grey edge), as GenePanel does
        from editbrowser.widgets.genome_navigator import rail_button_qss

        self.setStyleSheet(rs.RAIL_QSS + rail_button_qss("railButton", "QPushButton"))

    def _edit(self, path) -> None:
        try:
            tracks = self.editor.canvas.tracks
            i = next((k for k, t in enumerate(tracks) if t.path == path), None)
            if i is not None:
                self.editor.start_editing(i)
        except Exception:                 # noqa: BLE001
            pass

    def update_from(self, tracks) -> None:
        """One "Edit <annotation>" button per gene annotation loaded but not edited."""
        can = [t for t in tracks if t.kind == gt.KIND_ANNOTATION and not _is_editable(t)
               and getattr(t, "path", None) is not None and gm.can_edit(t.path)
               and _web_ok(t)]
        names = tuple((str(t.path), t.name) for t in can)
        if names == self._names:
            return
        self._names = names
        while self.rows.count():
            w = self.rows.takeAt(0).widget()
            if w is not None:
                w.deleteLater()
        for t in can:
            b = rs.button(f"Edit {t.name}", self, elide=True)
            b.setToolTip(f"Download {t.name} to this computer, then edit its gene "
                         "models on a copy" if _web_ok(t) is True and _online(t) else
                         f"Edit the gene models of {t.name} on a copy "
                         f"({gm.curated_path(t.path).name}); the file stays as it is")
            b.clicked.connect(lambda _c=False, path=t.path: self._edit(path))
            self.rows.addWidget(b)
        # qian 2026-11-24: no Open button, plain words
        self.note.setText(
            "Gene models are edited on a working copy; the original annotation file "
            "is never changed. Choose an annotation below to start." if can else
            "Load a GFF3 or GTF annotation track first.")


class GenePanel(QWidget):
    """The Gene editor section, two parts only: the selected gene (what it is, what
    fails, Approve / Later / ›) and under it the list of genes to fix (or another
    set), as tall as the page allows. Saving, undo, sequences and the
    colour key are in ⋯; exons and history in the gene's right-click menu."""

    def __init__(self, editor: "GeneEditor") -> None:
        super().__init__()
        from editbrowser.widgets.genome_navigator import rail_button_qss
        from editbrowser.widgets.track_item_popup import HoverTipBinder

        self.editor = editor
        self._filling = False
        self.hints = HoverTipBinder(self)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(6)

        # header (put into the section's title row by GeneEditor.attach):
        # "3 unsaved" (click to save) and ⋯
        self.unsaved = QToolButton(self)
        self.unsaved.setAutoRaise(True)
        self.unsaved.setCursor(Qt.CursorShape.PointingHandCursor)
        self.unsaved.setStyleSheet(
            f"QToolButton {{ color: {rs.ACCENT}; border: none; padding: 0px 2px; }}")
        self.unsaved.setStyleSheet(
            "QToolButton { color: palette(mid); border: none; padding: 0px 2px; }")
        self.unsaved.setText("Saved")
        self.hints.bind(self.unsaved, "Saved by itself")
        self.unsaved.hide()
        self._saved_timer = QTimer(self)
        self._saved_timer.setSingleShot(True)
        self._saved_timer.timeout.connect(self.unsaved.hide)
        self.legend = QLabel("", self)            # Curation menu > Colour key
        self.legend.hide()
        self._update_legend()

        # ---- the selected gene
        card = QWidget(self)
        box = QVBoxLayout(card)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(3)
        self.title = _NameTitle("", card)
        self.title.setWordWrap(True)
        self.title.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        tf = QFont(self.title.font())
        tf.setPointSizeF((tf.pointSizeF() or 12.0) + 1.5)
        self.title.setFont(tf)
        box.addWidget(self.title)       # the name has the whole width (qian)
        # in a team: whose gene this is (the holder of its block), or Not assigned
        self.owner_row = QWidget(card)
        orow = QHBoxLayout(self.owner_row)
        orow.setContentsMargins(0, 0, 0, 0)
        orow.setSpacing(5)
        self.owner_icon = QHBoxLayout()
        self.owner_icon.setContentsMargins(0, 0, 0, 0)
        orow.addLayout(self.owner_icon)
        self.owner_label = QLabel("", card)
        self.owner_label.setFont(rs.small_font(card, 1.5))   # a little smaller (qian)
        orow.addWidget(self.owner_label)
        orow.addStretch(1)
        self.owner_row.hide()
        box.addWidget(self.owner_row)
        # Approved / Needs review: under the name, on the left
        head = QHBoxLayout()
        head.setContentsMargins(0, 0, 0, 0)
        self.state_chip = rs.chip(card)
        head.addWidget(self.state_chip, 0)
        head.addStretch(1)
        self._head = head
        box.addLayout(head)
        # in a team, a second line under it: Confirmed ✓✓ and the manager
        head2 = QHBoxLayout()
        head2.setContentsMargins(0, 0, 0, 0)
        self.state_chip2 = rs.chip(card)
        head2.addWidget(self.state_chip2, 0)
        head2.addStretch(1)
        box.addLayout(head2)
        # Weak evidence goes here when it does not fit beside the status chip (the
        # chip was cut: "pproved Jiangzhao Qia", qian)
        self._head3 = QHBoxLayout()
        self._head3.setContentsMargins(0, 0, 0, 0)
        self._head3.addStretch(1)
        box.addLayout(self._head3)
        self.sub = QLabel("", card)
        self.sub.setWordWrap(True)
        self.sub.setFont(rs.small_font(card, 0.5))
        self.sub.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.sub.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.sub.hide()             # the place and size: in the name's hover card
        self.who = rs.note("", card)
        self.who.hide()
        self.issues = QListWidget(card)
        rs.flat_list(self.issues)
        self.issues.setItemDelegate(_DotRowDelegate(self.issues))
        self.issues.itemClicked.connect(self._go_to_issue)
        # double click on an intron's warning: take the "Improve intron" fix (qian)
        self.issues.itemDoubleClicked.connect(self._fix_issue)
        # each row has its own hover card (the full message): no second card for
        # the list as a whole, which showed on top of it (qian)
        warn = QVBoxLayout()
        warn.setSpacing(0)                 # the two lists read as one: even gaps
        warn.addWidget(self.issues)
        box.addLayout(warn)
        # in a team: comments on this gene, to the manager or the curator (qian
        # 2026-11-23: easy to find). "💬 Comment…" / "💬 2 comments", the newest open
        # one under it; a click shows them (reply, done) or writes a new one
        crow = QHBoxLayout()
        crow.setContentsMargins(0, 0, 0, 0)
        self.comment_btn = rs.link("💬 Comment…", card)
        self.comment_btn.clicked.connect(lambda: editor.team.comment_click(self))
        crow.addWidget(self.comment_btn, 0)
        crow.addStretch(1)
        box.addLayout(crow)
        self.comment_note = _ClickLabel("", card)
        self.comment_note.setWordWrap(True)
        self.comment_note.setFont(rs.small_font(card))
        self.comment_note.setStyleSheet(f"color: {rs.muted(card)};")
        self.comment_note.setCursor(Qt.CursorShape.PointingHandCursor)
        self.comment_note.setToolTip("Click to read the comments and reply")
        # the newest line, clicked: the gene's conversation, to reply (qian)
        self.comment_note.clicked.connect(lambda: editor.team.comment_click(self))
        self.comment_note.setSizePolicy(QSizePolicy.Policy.Ignored,
                                        QSizePolicy.Policy.Preferred)
        box.addWidget(self.comment_note)
        for w in (self.comment_btn, self.comment_note):
            w.hide()
        self.evidence = rs.note("", card)
        self.hints.bind(self.evidence, "Introns: read alignments that splice exactly "
                        "there. Edges: exon edges that other tracks or read introns share")
        self.evidence.hide()        # in the name's hover card too
        self.fixes = QListWidget(card)
        rs.flat_list(self.fixes)
        self.fixes.setItemDelegate(_DotRowDelegate(self.fixes))
        self.fixes.itemClicked.connect(self._preview_fix)
        self.fixes.itemDoubleClicked.connect(self._apply_fix)
        # an isoform row shows its isoform on the track while hovered; a double
        # click (or Add) adds it (qian 2026-11-24)
        self.fixes.setMouseTracking(True)
        self.fixes.itemEntered.connect(self._hover_fix)
        self._fix_leave = _LeaveWatch(self._hover_left, self)
        self.fixes.viewport().installEventFilter(self._fix_leave)
        self._fix_preview = None          # (track, transcript id) of a grey preview
        # the warnings' rows wrap: their lists fit again when the panel gets wider
        # or narrower (else a gap, or a scroll bar, is left under them)
        self._width_watch = _WidthWatch(self._fit_warnings, self)
        self.issues.installEventFilter(self._width_watch)
        self.fixes.installEventFilter(self._width_watch)
        # other tracks' models at this gene (Helixer, AUGUSTUS, …): hover shows one,
        # double-click puts it in place of the transcript, Alt+double-click adds it
        # as an isoform, right-click has every way (qian 2026-12-04)
        self._card_others = []
        self.fixes.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.fixes.customContextMenuRequested.connect(self._fixes_menu)
        warn.addWidget(self.fixes)
        box.addSpacing(3)
        decide = QHBoxLayout()
        decide.setSpacing(6)
        self.approve = rs.button("Approve", card)
        self.approve.setIcon(_check_icon(rs.GREEN))
        self.approve.setCheckable(True)
        # approved: a light green fill, "Approved"; a second click takes it back
        self.approve.setStyleSheet(
            "QPushButton#railButton:checked { background: rgba(46,160,67,0.16);"
            " border-color: rgba(46,160,67,0.55); }")
        self.hints.bind(self.approve, f"Status Approved ({_keys('Alt+A')})",
                        "Click again to take the approval back")
        self.approve.clicked.connect(lambda: editor.toggle_approve())
        # weak evidence (qian: in place of Later): approved or not, too little RNA
        # to be sure; to check again when new RNA data come
        self.weak = rs.button("✕ Problem", card)
        self.weak.setObjectName("railButton")
        self.weak.setCheckable(True)
        self.weak.setStyleSheet(
            "QPushButton#railButton:checked { background: rgba(209,36,47,0.10);"
            f" border-color: {WEAK_COLOR}; color: {WEAK_COLOR}; }}")
        self.hints.bind(self.weak, f"Problem ({_keys('Alt+U')})",
                        "Red when the transcript has a problem: the checks found one, "
                        "or you marked it. Click to mark it a problem (with a reason), "
                        "or, when red, to say it is not a problem. Kept in the GFF3 "
                        "(curation_flag); it can be approved too")
        self.weak.clicked.connect(lambda: editor.toggle_weak())
        self.review = self.weak            # the second button of the row
        # ‹ ›: round arrows as the browser's own Back / Forward
        self.back = self._round_arrow(-1, card)
        self.hints.bind(self.back, "Previous gene of the list below")
        self.back.clicked.connect(lambda: editor.step_queue(-1))
        self.skip = self._round_arrow(1, card)
        self.hints.bind(self.skip, "Next gene of the list below",
                        f"{_keys('Alt+J')}: next of all genes")
        self.skip.clicked.connect(lambda: editor.step_queue(1))
        # Approve carries a tick and may read "Approved": it gets the wider share
        decide.addWidget(self.approve, 3)
        decide.addWidget(self.weak, 2)
        decide.addSpacing(2)
        decide.addWidget(self.back)
        decide.addWidget(self.skip)
        box.insertLayout(0, decide)       # Approve / Later / ‹ › above the name
        box.insertSpacing(1, 4)
        outer.addWidget(card)
        self.card = card
        self.hints.bind(self.title, "")

        line = self.card_line = QFrame(self)
        line.setFrameShape(QFrame.Shape.HLine)
        line.setFixedHeight(1)
        line.setStyleSheet("QFrame { border: none; background: palette(midlight); }")
        outer.addWidget(line)

        # ---- the list
        self.list = GeneList(self)
        self._update_legend()
        outer.addWidget(self.list)
        self.progress = self.list.progress
        self.progress.clicked.connect(lambda: (self.set_queue("open"),
                                               editor.step_queue(1, "open")))
        self.position = self.list.count

        self.details = GeneDetails(self)
        self.exons = self.details.exons
        self.history = self.details.history
        self.history_label = self.details.history_label
        self.revert = self.details.revert
        self.revert.clicked.connect(self._revert)
        self.exons.cellChanged.connect(self._exon_typed)
        self.exons.itemSelectionChanged.connect(self._exon_picked)
        self.setStyleSheet(rs.RAIL_QSS + rail_button_qss("railButton", "QPushButton")
                           + rail_button_qss("railIcon"))

    # ---- the list ----------------------------------------------------------------

    def mode(self) -> str:
        return self.list.mode()

    def set_queue(self, key: str) -> None:
        self.list.set_mode(key)

    def review_changed(self) -> None:
        """The checks moved on (checked more genes, or after an edit)."""
        review = self.editor.review
        if review.busy:
            if self.list.mode() == "check":
                pct = 100 * review.done // max(1, review.total)
                self.list.count.setText(f"Checking… {pct}%")
            self.list.stale = True
            return
        self.list.fill(force=False)
        self.editor.update_position()

    # ---- in the Curation menu of the window -----------------------------------------

    def fill_gene_entries(self, menu: QMenu) -> None:
        """Curation › This gene: its exons and the history of its edits (in a team
        also its team history, from the window's Team history button)."""
        t = self.editor.track()
        act = menu.addAction("Exons and history…", self.show_details)
        act.setEnabled(t is not None and (t.primary() is not None or bool(t.genes_sel)))

    def fill_menu_entries(self, menu: QMenu) -> None:
        """What the panel adds to the Curation menu itself (qian 2026-11-30: no Checks
        submenu, no Colour key (Help has it) and no TE overlap entry; Export proteins…
        is in Export, see fill_export_entries). InterProScan domains were removed
        2026-12-14 (qian)."""
        kept = str(QSettings().value(_LOAD_MODE_KEY, "") or "")
        if kept in ("edit", "view"):
            # "Don't ask again" was ticked when an annotation was opened
            act = menu.addAction("Ask again before opening annotations",
                                 lambda: QSettings().remove(_LOAD_MODE_KEY))
            act.setToolTip("Annotations now open "
                           + ("for viewing and editing" if kept == "edit" else "for viewing only")
                           + " without asking")

    def fill_export_entries(self, menu: QMenu) -> None:
        """Curation › Export: the proteins (for BUSCO or other protein tools)."""
        t = self.editor.track()
        act = menu.addAction("Export proteins…", self.editor.export_proteins)
        act.setEnabled(t is not None)
        act.setToolTip("Every transcript with a CDS as a protein FASTA, named by "
                       "transcript ID, for example the input for BUSCO")
        # an edited repeat / satellite / TE annotation as plain features (was Tools ›
        # Export curated features…, qian 2026-11-30); only when one is open
        from editbrowser.backends import feature_curation as fc

        if any(getattr(x, "editable", False) and fc.is_wrapped(x.path)
               for x in getattr(self.editor.canvas, "tracks", [])):
            from editbrowser.widgets import analysis_tools as at

            win = self.editor.owner.window()
            act = menu.addAction("Export repeats as plain features…",
                                 lambda: at.export_plain_features(win))
            act.setToolTip("Save the edited repeat, satellite or TE annotation as "
                           "plain features, one line each")

    def show_key(self) -> None:
        from editbrowser.widgets import dialogs

        d = dialogs.Dialog(self, "Colour key", width=420)
        d.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        d.text(self.legend.text(), rich=True)
        d.button("Close", d.close, default=True)
        d.show()

    def show_details(self) -> None:
        self.details.show()
        self.details.raise_()
        self.details.activateWindow()

    def _update_legend(self) -> None:
        from editbrowser.ui import palette

        pairs = gm.format_splice_pairs(allowed_canonical_sites()).replace("…", "-")
        red, green, minor = palette.get("problem"), palette.get("approved"), _MINOR
        self.legend.setText(
            "The state is the shape; the colour only adds the verdict."
            f"<br><span style='color:{green}'>○</span> approved"
            f"; <span style='color:{red}'>✕</span> no read support, a splice site"
            " not canonical, a CDS problem or too much TE in the CDS" f"; <span style='color:{minor}'>□</span> alternative splice"
            " site (GC-AG / AT-AC) or UTR not right"
            f"; <span style='color:{red}'>⊗</span> approved although a check fails"
            "; △ the gene has other isoforms; grey dot: the rest"
            " (each turns into a green ○ once approved)"
            f"<br><br>Track: <span style='color:{red}'>▌</span> splice site not {pairs}"
            f"; <span style='color:{minor}'>▌</span> alternative splice site (GC-AG, AT-AC)"
            f"<br><span style='color:{red}'>- - -</span> dashed intron: no read spans it"
            " (shown when reads are loaded)"
            f"<br><span style='color:{palette.get('match')}'>▌</span> right splice edge"
            f" ({pairs}); <span style='color:{palette.get('match')}'>─</span> intron"
            " supported by reads"
            "<br>drag: ✓ junction reads or a sharp coverage step, ≈ annotation /"
            " isoform only, ✕ nothing there"
            "<br>the mark before a transcript name on the track is its state, as in the list")
        if hasattr(self, "list"):
            self.hints.bind(
                self.list.key, "Colour key",
                "List marks: ○ approved, ✕ no read support or a splice site not "
                "canonical, □ alternative splice site (GC-AG, AT-AC) or UTR not right, "
                "⊗ approved although a check still fails, "
                "△ the gene has other isoforms, grey dot = the rest",
                f"Track: red tick = splice site not {pairs}, violet = alternative site GC-AG / AT-AC "
                "(its bases beside it); "
                f"teal tick = right splice edge",
                "Track: teal intron line = reads splice there; red dashed = no read "
                "spans it (with reads loaded)",
                "A transcript name turns red when any check fails",
                compact=False)

    def ask_te_share(self) -> None:
        """The TE overlap setting: the share of the CDS TEs may cover (0 = off)."""
        try:
            now = round(100 * te_overlap_share())
            pct, ok = QInputDialog.getInt(
                self, "TE overlap",
                "✕ a transcript when TEs (RepeatMasker, or tracks set to\n"
                "Denote as TEs) cover at least this % of its CDS\n"
                "(its exons when it has no CDS). 0 turns the check off.\n"
                "Simple repeats and low complexity are not counted.",
                now, 0, 100, 5)
            if not ok or pct == now:
                return
            QSettings().setValue(_TE_SHARE_KEY, int(pct))
            self.editor.apply_canonical_sites()       # clears the cached checks
            self.editor.recheck()
            self.editor.refresh()
        except Exception:                 # noqa: BLE001 - a Qt handler must not raise
            pass

    def _preview_fix(self, item: QListWidgetItem) -> None:
        """One click on a suggestion from the reads: go there and, for a new isoform,
        draw it grey under the gene (a double click adds it)."""
        if item.data(_ISO_ROW):                  # the window with all of them
            self._clear_fix_preview()
            self.editor.assemble_isoforms()
            return
        if item.data(_OTHER_IDX) is not None:     # another track's model: show it
            self._show_other(item.data(_OTHER_IDX))
            return
        if self._iso_clicked(item):
            return
        fix = item.data(Qt.ItemDataRole.UserRole + 1)
        track = self.editor.track()
        got = track.primary() if track is not None else None
        if fix is None or got is None or fix.kind == "move":
            self._go_to_issue(item)
            self._clear_fix_preview()
            return
        g, t = got
        key = (track, t.id, (fix.start, fix.end))
        if self._fix_preview == key:            # clicked again: hide it
            self._clear_fix_preview()
            return
        self._go_to_issue(item)
        exons = gm.clip_to(t.exons, t.start, fix.start) + gm.clip_to(t.exons, fix.end, t.end)
        fetch = self.editor._fetch()
        orf = gm.best_orf(exons, t.strand, fetch) if fetch is not None else None
        cand = gm.IsoformCandidate("read-based", fix.text, exons, fix.reads, t.id, t.strand,
                                   (fix.start, fix.end),
                                   cds=list(orf[1]) if orf and orf[0] == t.strand else [])
        self.editor.canvas.set_isoform_preview(track, g.id, [cand])
        self._fix_preview = key
        self._mark_shown_fix()

    def _iso_item(self, k: int, cand) -> QListWidgetItem:
        """An isoform row: "Isoform 1: deletes intron 2 (12 reads, 12%)",
        the whole width (qian 2026-11-24: no ✓ / Add at its end; hover shows it, a
        double click adds it; its checks are in the hover card)."""
        detail = cand.text.split(": ", 1)[1] if ": " in cand.text else cand.text
        # "(12 reads, 12%)" like the warnings, no "·" (qian 2026-11-24)
        # the count of what is new in it (qian 2026-12-05: "new intron in exon 5
        # (319 reads, 46%)" read as the intron's support; it had 2 reads, 18%), as
        # the junction track shows it; the whole isoform's count stays on its track row
        own = getattr(cand, "own", None)
        n, pct = (own[0], own[1]) if own else (cand.reads, cand.share)
        item = QListWidgetItem(_dot_icon(rs.ACCENT), f"Isoform {k + 1}: {detail} "
                               f"({n:,} reads, {pct * 100:.0f}%)")
        item.setData(_DOT, "mark:isoform")
        item.setData(_ISO_IDX, k)
        cell = IsoformDialog._checks_item(cand)
        src = getattr(cand, "source", "") or ("assembled" if cand.kind == "read-based"
                                              else "one change")
        how = {"assembled": "Assembled from the reads (a whole isoform)",
               "one change": "This transcript with one change from the reads",
               "both": "This transcript with one change; the assembly finds it too"}
        lines = [f"{k + 1}. {cand.text}", how.get(src, src),
                 f"{len(gm.merge_intervals(cand.exons))} exons; {cand.reads:,} reads "
                 f"assigned to it; {cand.share * 100:.0f}% of the gene's reads"]
        if own:
            lines.insert(2, own[2])
        lines += getattr(cand, "known", [])
        if cell.toolTip():
            lines.append(cell.toolTip())
        lines.append("Hover to see it on the track; a double click adds it")
        item.setToolTip("\n".join(lines))
        return item

    def _iso_clicked(self, item: QListWidgetItem) -> bool:
        """An isoform row clicked: on its Add, add it; else show it on the track
        (clicked again: hide it). False when it is not an isoform row."""
        k = item.data(_ISO_IDX)
        if k is None:
            return False
        track = self.editor.track()
        got = track.primary() if track is not None else None
        if got is None or not 0 <= k < len(self._card_isos):
            return True
        g, t = got
        from PySide6.QtGui import QCursor

        rect = self.fixes.visualItemRect(item)
        x = self.fixes.viewport().mapFromGlobal(QCursor.pos()).x()
        a, b = self.fixes.itemDelegate().add_zone(rect)
        if item.data(_ADD) and rect.contains(rect.left() + 1, rect.top() + 1) and a <= x <= b \
                and getattr(self, "_add_hit", True):
            self._add_iso(k)
            return True
        self._show_iso(k)
        return True

    def _show_iso(self, k: int) -> None:
        """Isoform ``k`` of the card on the track (the others not)."""
        track = self.editor.track()
        got = track.primary() if track is not None else None
        if got is None or not 0 <= k < len(self._card_isos):
            return
        g, t = got
        key = (track, t.id, ("iso", k))
        if self._fix_preview == key:            # already shown
            return
        # only the clicked one on the track, in colour (qian 2026-11-23: the
        # others showed grey beside it), with its number from the card
        c = self.editor.canvas
        cand = self._card_isos[k]
        cand.number = k + 1
        c.set_isoform_preview(track, g.id, [cand])
        c.set_isoform_ticked(track, {0})
        self._fix_preview = key
        self._mark_shown_fix()

    def _hover_fix(self, item: QListWidgetItem) -> None:
        """The mouse on a row: an isoform row shows its isoform; another row hides
        an isoform shown by hovering."""
        try:
            o = item.data(_OTHER_IDX) if item is not None else None
            if o is not None:
                self._show_other(o)
                return
            k = item.data(_ISO_IDX) if item is not None else None
            if k is not None:
                self._show_iso(k)
            elif self._fix_preview is not None and \
                    isinstance(self._fix_preview[2], tuple) and \
                    self._fix_preview[2][:1] in (("iso",), ("other",)):
                self._clear_fix_preview()
        except Exception:                 # noqa: BLE001 - Qt handlers must not raise
            pass

    def _hover_left(self) -> None:
        """The mouse left the rows: the hovered isoform goes from the track."""
        try:
            if self._fix_preview is not None and \
                    isinstance(self._fix_preview[2], tuple) and \
                    self._fix_preview[2][:1] in (("iso",), ("other",)):
                self._clear_fix_preview()
        except Exception:                 # noqa: BLE001
            pass

    def _add_iso(self, k: int) -> None:
        track = self.editor.track()
        got = track.primary() if track is not None else None
        if got is None or not 0 <= k < len(self._card_isos):
            return
        self._clear_fix_preview()
        self.editor.add_isoforms(track, got[0], [self._card_isos[k]])

    def _other_rows(self, g, t, support, fetch) -> None:
        """Rows for the other tracks' models at this gene that score better than the
        transcript (other_models.rank): "Better model in AUGUSTUS: skips exon 3". Models
        that are the same, worse or a close call are not listed (qian 2026-12-05: many
        tracks made the card crowded)."""
        import sys

        self._card_others = []
        try:
            from editbrowser.backends import other_models as om

            c = self.editor.canvas
            m = c.model
            found = om.find(c.tracks, m.ref_id, g, t, support) if m is not None else []
            mine = om.rank(found, t, support,
                           canvas_protein_hits(c, g.start, g.end), fetch) if found else None
        except Exception:                 # noqa: BLE001 - never break the card
            return
        differ = [x for x in found if x.better]
        self._card_others = differ[:om.MAX_ROWS]
        alt_key = "Option" if sys.platform == "darwin" else "Alt"
        for k, x in enumerate(self._card_others):
            ev = x.score.words() if x.score is not None else ""
            if x.better:
                text = f"Better model in {x.source}: {x.diff}"
                dot = rs.ACCENT
            else:
                text = f"{x.source}: {x.diff}" + (f" ({ev})" if ev else "")
                dot = _OTHER_DOT
            item = QListWidgetItem(_dot_icon(dot), text)
            item.setData(_DOT, dot)
            item.setData(_OTHER_IDX, k)
            cds = sum(e - s for s, e in x.cds)
            size = f"{len(x.exons)} exon{'' if len(x.exons) == 1 else 's'}; " + (
                f"CDS {cds:,} bp; {max(0, cds // 3 - 1):,} aa" if x.cds else "no CDS")
            lines = [f"{x.tid} in {x.source}", size, f"Differs from {t.name}: {x.diff}"]
            if x.better:
                lines.append(f"Better: {x.better}")
            elif ev:
                lines.append(f"Evidence: {ev}")
                if mine is not None and mine.words():
                    lines.append(f"This transcript: {mine.words()}")
            lines += ["Hover to see it on the track",
                      f"Double-click: put it in place of {t.name}",
                      f"{alt_key}+double-click: add it as an isoform of {g.name}",
                      "Right-click: more ways to copy it"]
            item.setToolTip("\n".join(lines))
            self.fixes.addItem(item)
        more = len(differ) - len(self._card_others)
        if more > 0:
            item = QListWidgetItem(_dot_icon(_OTHER_DOT),
                                   f"{more} more model{'s' if more > 1 else ''} in other "
                                   "tracks")
            item.setData(_DOT, _OTHER_DOT)
            item.setToolTip("Right-click a model on its track to copy it")
            self.fixes.addItem(item)

    def _show_other(self, k: int) -> None:
        """Another track's model ``k`` drawn under the gene on the edit track."""
        track = self.editor.track()
        got = track.primary() if track is not None else None
        if got is None or not 0 <= k < len(self._card_others):
            return
        g, t = got
        key = (track, t.id, ("other", k))
        if self._fix_preview == key:            # already shown
            return
        x = self._card_others[k]
        cand = gm.IsoformCandidate("other model", x.diff, list(x.exons), 0, t.id,
                                   x.strand, cds=list(x.cds))
        cand.title = f"{x.source} {x.tid}"
        c = self.editor.canvas
        c.set_isoform_preview(track, g.id, [cand])
        c.set_isoform_ticked(track, {0})        # in colour, with its CDS
        self._fix_preview = key
        self._mark_shown_fix()

    def _apply_other(self, k: int, mode: str) -> None:
        """Copy another track's model ``k`` into the edit track: "replace_tx" (in
        place of the selected transcript), "isoform" (of its gene), "replace" (the
        whole gene by the model's gene) or "new" (its gene as a new gene)."""
        track = self.editor.track()
        got = track.primary() if track is not None else None
        if got is None or not 0 <= k < len(self._card_others):
            return
        from editbrowser.backends import other_models as om

        g, t = got
        x = self._card_others[k]
        self._clear_fix_preview()
        whole = om.gene_of(x)
        team = self.editor.team
        if mode == "replace_tx":
            team.copy_gene(x.track, whole, om.transcript_of(x), "replace_tx", t.id)
        elif mode == "isoform":
            team.copy_gene(x.track, whole, om.transcript_of(x), "isoform", g.id)
        elif mode == "replace":
            team.copy_gene(x.track, whole, None, "replace", g.id)
        else:
            team.copy_gene(x.track, whole, None, "new")

    def _fixes_menu(self, pos) -> None:
        """Right-click on another track's model on the card: every way to copy it."""
        try:
            item = self.fixes.itemAt(pos)
            k = item.data(_OTHER_IDX) if item is not None else None
            track = self.editor.track()
            got = track.primary() if track is not None else None
            if k is None or got is None or not 0 <= k < len(self._card_others):
                return
            from editbrowser.backends import other_models as om

            g, t = got
            x = self._card_others[k]
            self._show_other(k)
            whole = om.gene_of(x)
            n = len(whole.transcripts)
            menu = QMenu(self)
            menu.addAction(f"Put in place of {t.name}",
                           lambda: self._apply_other(k, "replace_tx"))
            menu.addAction(f"Add as an isoform of {g.name}",
                           lambda: self._apply_other(k, "isoform"))
            menu.addSeparator()
            whole_text = f"{x.source} gene {whole.id}" + (
                f" ({n} transcripts)" if n > 1 else "")
            menu.addAction(f"Replace gene {g.name} with {whole_text}",
                           lambda: self._apply_other(k, "replace"))
            menu.addAction(f"Copy {whole_text} as a new gene",
                           lambda: self._apply_other(k, "new"))
            menu.exec(self.fixes.viewport().mapToGlobal(pos))
        except Exception:                 # noqa: BLE001 - a Qt handler must not raise
            pass

    def _clear_fix_preview(self) -> None:
        if self._fix_preview is not None:
            self._fix_preview = None
            self.editor.canvas.set_isoform_preview(None)
            self._mark_shown_fix()

    def _mark_shown_fix(self) -> None:
        """The suggestion whose grey model is on the track gets a tinted row."""
        span = self._fix_preview[2] if self._fix_preview is not None else None
        for i in range(self.fixes.count()):
            it = self.fixes.item(i)
            fix = it.data(Qt.ItemDataRole.UserRole + 1)
            k = it.data(_ISO_IDX)
            it.setData(_SHOWN, bool(span and (
                (k is not None and span == ("iso", k))
                or (it.data(_OTHER_IDX) is not None
                    and span == ("other", it.data(_OTHER_IDX)))
                or (fix is not None and (fix.start, fix.end) == span))))

    def _apply_fix(self, item: QListWidgetItem) -> None:
        if item.data(_OTHER_IDX) is not None:
            # another track's model: in place of the transcript; with Alt, an isoform
            from PySide6.QtWidgets import QApplication as _QA

            alt = bool(_QA.keyboardModifiers() & Qt.KeyboardModifier.AltModifier)
            self._apply_other(item.data(_OTHER_IDX), "isoform" if alt else "replace_tx")
            return
        if item.data(_ISO_IDX) is not None:     # an isoform row: add it
            self._add_iso(item.data(_ISO_IDX))
            return
        self._clear_fix_preview()
        fix = item.data(Qt.ItemDataRole.UserRole + 1)
        track = self.editor.track()
        if fix is None or track is None or track.primary() is None:
            return
        if fix.kind == "move":
            self._apply_move(fix)
            return
        tid = track.primary()[1].id
        fetch = self.editor._fetch()
        if fix.kind == "move":
            self.editor.run(lambda: track.doc.set_intron(
                tid, fix.k, fix.start, fix.end, "Intron from reads", fetch=fetch), track)
        else:
            new = self.editor.run(lambda: track.doc.add_isoform_with_intron(
                tid, fix.start, fix.end, fetch=fetch), track)
            self.editor._select(track, new)

    # ---- the selected gene ---------------------------------------------------------

    def _place_weak(self) -> None:
        """The status chips are never cut; Unsure drops "· new RNA" when narrow."""
        from shiboken6 import isValid

        if not isValid(self) or not isValid(self.weak):
            return
        full = "✕ Problem"
        fm = self.weak.fontMetrics()
        if fm.horizontalAdvance(full) + 22 > self.weak.width():
            full = "Problem"
        if self.weak.text() != full:
            self.weak.setText(full)
        for c in (self.state_chip, self.state_chip2):
            c.setMinimumWidth(c.sizeHint().width() if c.text() else 0)

    def resizeEvent(self, e) -> None:  # noqa: N802
        super().resizeEvent(e)
        if getattr(self, "weak", None) is not None and self.weak.isVisibleTo(self):
            self._place_weak()

    def show_state(self, track, fetch, support) -> None:
        got = track.primary() if track is not None else None
        tid = got[1].id if got is not None else None
        if tid != getattr(self, "_focus_tid", None):
            self._focus_tid = tid
            self._focus_intron(None)             # another gene: no picked intron
        if self._fix_preview is not None:
            got = track.primary() if track is not None else None
            if track is not self._fix_preview[0] or got is None \
                    or got[1].id != self._fix_preview[1]:
                self._clear_fix_preview()        # another gene: its preview goes
        self._filling = True
        try:
            self._fill(track, fetch, support)
        finally:
            self._filling = False
        self.list.fill(force=False)
        # the gene part came, went or changed height: the list takes what is left
        self.list._fit_later()          # guarded: the page may close before it runs

    def _history_rows(self, track, gene_id: str) -> None:
        for k, edit in reversed(track.doc.gene_history(gene_id)):
            item = QListWidgetItem(f"{edit.time[11:16] or '—'}  {edit.label}")
            item.setToolTip(edit.time)
            item.setData(Qt.ItemDataRole.UserRole, k)
            self.history.addItem(item)

    def show_saved(self) -> None:
        """A grey "Saved" in the header for two seconds after an autosave."""
        self.unsaved.show()
        self._saved_timer.start(2000)

    def _fill(self, track, fetch, support) -> None:
        got = track.primary() if track is not None else None
        # edits save by themselves (GeneEditor._schedule_autosave): the header
        # only says "Saved" for a moment after each write
        if track is not None:
            self.hints.set_lines(self.unsaved, "Saved by itself",
                                 f"Every edit is written to {track.path.name} "
                                 "a moment after you make it")
        self.issues.clear()
        self._moves = {}
        self._prot_best = None
        self.exons.setRowCount(0)
        self.history.clear()
        self.fixes.clear()
        self.evidence.clear()
        self.who.clear()
        rs.set_chip(self.state_chip, "", "")
        rs.set_chip(self.state_chip2, "", "")
        self.owner_row.hide()
        for w in (self.comment_btn, self.comment_note):
            w.hide()
        gsel = track.doc.genes.get(track.genes_sel[0]) \
            if got is None and track is not None and track.genes_sel else None
        show = got is not None
        for w in (self.exons, self.approve, self.review, self.back, self.skip):
            w.setVisible(show)
        # nothing selected: no gene part at all, the list has the room
        self.card.setVisible(got is not None or gsel is not None)
        self.card_line.setVisible(self.card.isVisibleTo(self))
        if got is not None:
            self._history_rows(track, got[0].id)
        elif gsel is not None:
            self._history_rows(track, gsel.id)
        for w in (self.history_label, self.history, self.revert):
            w.setVisible(bool(self.history.count()))
        self.details.empty.setText("" if (got or gsel) else "No gene selected.")
        self.details.empty.setVisible(not (got or gsel))
        name = got[1].name if got else (gsel.name if gsel else "")
        self.details.title.setText(name)
        self.who.setVisible(False)
        if gsel is not None:
            self.issues.hide()
            self.fixes.hide()
            self.title.set_name(gsel.name, suffix=" (gene)")
            k = len(gsel.transcripts)
            self.hints.set_lines(
                self.title, gsel.name,
                f"{gsel.seqid}:{gsel.start + 1:,}–{gsel.end:,} ({gsel.strand})",
                f"{gsel.kind}, {k} transcript{'' if k == 1 else 's'}: "
                + ", ".join(x.name for x in gsel.transcripts), compact=False)
            return
        if got is None:
            self.title.setText("")
            self.issues.hide()
            self.fixes.hide()
            return
        g, t = got
        if shown_tag(t.tag):
            rs.set_chip(self.state_chip, t.tag, _tag_color(t.tag))
        approved = t.tag == "Approved"
        self.approve.setChecked(approved)
        self.approve.setText("Approved" if approved else "Approve")
        from editbrowser.widgets import team_live as tl

        self._place_weak()
        QTimer.singleShot(0, self._place_weak)       # once the row has its width
        self._place_weak()
        self.editor.team.dress_approve(self, g, t)     # in a team: ✓ / ✓✓, Confirm
        self.editor.team.dress_comments(self, g, t)    # in a team: 💬 Comment…
        cds = sum(e - s for s, e in t.cds)
        k = len(t.exons)
        size = f"{k} exon{'' if k == 1 else 's'}; " + (
            f"CDS {cds:,} bp; {cds // 3 - 1 if cds >= 3 else 0:,} aa" if t.cds else "no CDS")
        if t.name != g.name:
            size += f"; gene {g.name}"
        place = f"{g.seqid}:{t.start + 1:,}–{t.end:,} ({t.strand})"
        self.sub.setText(f"{place}\n{size}")
        who = gm.unescape(g.attrs.get("last_curator", ""))
        when = gm.unescape(g.attrs.get("last_edited", ""))
        if who:
            self.who.setText(f"Changed by {who}" + (f", {when}" if when else ""))
        others = [x for x in g.transcripts if x.id != t.id]
        span = (t.start, t.end)
        edges = self.editor.canvas.evidence_edges(*span, strand=t.strand)
        ev = gm.review(t, others, support, edges)
        self.evidence.setText(ev.text())
        self.hints.set_lines(self.title, t.name, place, size, self.who.text(),
                             ev.text(), compact=False)
        blue = _dot_icon(rs.ACCENT)
        # the isoforms the reads point to, a row each right on the card (qian
        # 2026-11-23: no window needed): the same list the Isoforms window shows,
        # assembled and one change together; a click shows one on the track, Add
        # (or a double click) adds it
        self._card_isos = []
        try:
            isos = self.editor.card_isoforms(track, g, t)
            if isos is None and support:   # no reads shown here: the junctions only
                moves = {(x.start, x.end) for x in ev.suggestions if x.kind == "move"}
                isos = [x for x in gm.predict_isoforms(g, support, None, base=t)
                        if x.junction not in moves]
        except Exception:                 # noqa: BLE001 - never break the card
            isos = []
        self._card_isos = list(isos or [])
        for k, cand in enumerate(self._card_isos[:CARD_ISO_MAX]):
            self.fixes.addItem(self._iso_item(k, cand))
        more = len(self._card_isos) - CARD_ISO_MAX
        if more > 0:
            item = QListWidgetItem(blue, f"{more} more › Show all")
            item.setData(_DOT, rs.ACCENT)
            item.setData(_ISO_ROW, True)
            item.setToolTip("Open them all in a window, with the reads to use")
            self.fixes.addItem(item)
        self._other_rows(g, t, support, fetch)   # other tracks' models here
        want = allowed_canonical_sites()
        prot = canvas_protein_hits(self.editor.canvas, t.start, t.end)
        raw = gm.check_transcript(t, fetch, support, allowed=want,
                                  te=canvas_te_hits(self.editor.canvas, t.start, t.end),
                                  te_share=te_overlap_share(), prot=prot,
                                  domains=canvas_domains(self.editor.canvas))
        raw = name_split_partner(t, g, prot, track, raw)
        from editbrowser.backends import protein_evidence

        # a ✕ protein line's double click adds the best protein's model as an isoform
        self._prot_best = (g.id, protein_evidence.best_match(t, prot or ()))
        line = protein_summary(t, prot)
        if line:
            self.evidence.setText(f"{self.evidence.text()}\n{line}")
        found = gm.with_curator_flag(t, raw)      # the curator's word on them
        # an intron the reads splice elsewhere: its fix goes on its own ✕ line
        # ("Intron 1: reads splice a–b (24 reads)"), not a second blue-dot line
        # (qian 2026-11-23: "they are the same thing")
        introns_now = t.introns()
        self._moves = {introns_now[x.k][0]: x for x in ev.suggestions
                       if x.kind == "move" and 0 <= x.k < len(introns_now)}
        warned = {i.pos for i in found if i.pos is not None}
        for fix in ev.suggestions:
            if fix.kind != "move":
                continue
            if 0 <= fix.k < len(introns_now) and introns_now[fix.k][0] in warned:
                continue
            item = QListWidgetItem(blue, fix.text)
            # △ is for a new isoform only; moving an intron of this transcript is
            # a plain blue dot (qian)
            move = fix.kind == "move"
            item.setData(_DOT, rs.ACCENT if move else "mark:isoform")
            item.setData(Qt.ItemDataRole.UserRole, fix.start)
            item.setData(Qt.ItemDataRole.UserRole + 1, fix)
            if move and 0 <= fix.k < len(t.introns()):
                s0, e0 = t.introns()[fix.k]
                item.setToolTip(f"{fix.text}\nThe model has {s0 + 1:,}–{e0:,}: "
                                f"{_shift_text(s0, e0, fix.start, fix.end)}\n"
                                "Click to go there, double-click to move the intron")
            else:
                item.setToolTip(f"{fix.text}\nClick to see it grey on the track, "
                                "double-click to add it")
            self.fixes.addItem(item)
        self.fixes.setVisible(self.fixes.count() > 0)
        self._mark_shown_fix()
        from editbrowser.widgets.gene_review import issue_kind

        # the ✕ Problem button: on while a ✕ problem is left (the checks' or marked)
        self.weak.setChecked(any(issue_kind(i.text) != "minor" for i in found))
        self.issues.setVisible(bool(found))
        for issue in found:
            if issue.text.startswith(gm.MARKED_PROBLEM):
                item = QListWidgetItem(_dot_icon(rs.RED), short_issue(issue.text, t))
                item.setData(_DOT, "mark:problem")
                item.setToolTip(issue.text + "\nKept in the GFF3 (curation_flag, "
                                "curation_reason). Click ✕ Problem to clear it")
                self.issues.addItem(item)
                continue
            text = short_issue(issue.text, t)
            fix = self._move_fix_for(issue.pos, t)
            tip = f"{issue.text}\nClick to go there"
            if fix is not None:
                head = text.split(":", 1)[0]
                text = (f"{head}: reads splice elsewhere at {fix.start + 1:,}–{fix.end:,} "
                        f"({fix.reads:,} reads, {round(100 * fix.share)}%)")
                s0, e0 = introns_now[fix.k]
                tip = (f"{issue.text}\nThe reads splice {fix.start + 1:,}–{fix.end:,} "
                       f"({fix.reads:,} reads, {round(100 * fix.share)}% of the reads "
                       f"splicing across this intron): {_shift_text(s0, e0, fix.start, fix.end)}"
                       "\nClick to go there, double-click to move the intron there")
            best = (getattr(self, "_prot_best", None) or (None, None))[1]
            if issue_kind(issue.text) == "protein" and best is not None:
                from editbrowser.backends import protein_evidence

                span = protein_evidence.cds_fix(t, best, fetch)
                if span is not None:
                    tip += (f"\nDouble-click to take the CDS from protein {best.protein}: "
                            f"{span[0] + 1:,}–{span[1]:,} (Undo takes it back)")
                else:
                    tip += (f"\nDouble-click to add protein {best.protein}'s model as "
                            "an isoform, to compare (Undo takes it back)")
            item = QListWidgetItem(_dot_icon(_KIND_COLOR[issue_kind(issue.text)]), text)
            item.setData(_DOT, _issue_mark(issue_kind(issue.text)))
            item.setToolTip(tip)
            item.setData(Qt.ItemDataRole.UserRole, issue.pos)
            self.issues.addItem(item)
        # track name is red on any failing check; mirror that in the panel title
        from editbrowser.ui import palette

        mark = {"approved": f"<span style='color:{palette.get('approved')}'>○</span> ",
                "approved_problem": f"<span style='color:{palette.get('problem')}'>⊗</span> ",
                "problem": f"<span style='color:{palette.get('problem')}'>✕</span> ",
                "star": f"<span style='color:{palette.get('minor')}'>□</span> ",
                "marked": f"<span style='color:{palette.WARN_FILL}'>⚠\ufe0e</span> ",
                "isoform": "△ "}.get(palette.mark_kind(
                    t.tag, any(issue_kind(i.text) != "minor" for i in found),
                    isoforms=len(g.transcripts) > 1, marked=is_weak(t),
                    star=any(issue_kind(i.text) == "minor" for i in found)), "")
        # approved / confirmed: green whatever the checks say; only an alternative
        # splice site: violet like its □; any other failing check: red (qian 2026-11-24)
        done = t.tag in ("Approved", "Finished", "Confirmed") \
            or g.id in self.editor.confirmed_genes(track)
        color = (palette.get("approved") if done else
                 palette.get("problem") if any(issue_kind(i.text) != "minor" for i in found)
                 else palette.get("minor") if found else None)
        self.title.set_name(t.name, mark=mark, color=color)
        sites = ({(x.start, x.end): x for x in gm.splice_sites(t, fetch, allowed=want)}
                 if fetch else {})
        parts = t.parts()
        # who made each exon as it is (git blame per exon; team projects only)
        team = getattr(self.editor, "team", None)
        try:
            authors = team.exon_authors(track, g.id, t.id) if team is not None else None
        except Exception:               # noqa: BLE001 (never in the way of the card)
            authors = None
        blame = bool(authors)
        self.exons.setColumnCount(5 if blame else 4)
        self.exons.setHorizontalHeaderLabels(
            ["Start", "End", "bp", "Intron (reads)"] + (["Changed by"] if blame else []))
        self.exons.setRowCount(len(parts))
        red = QBrush(QColor(rs.RED))
        for r, (s, e) in enumerate(parts):
            intron = None
            if r + 1 < len(parts):
                nxt = parts[r + 1]
                intron = (nxt[1], s) if t.strand == "-" else (e, nxt[0])
            text = ""
            bad = False
            if intron is not None:
                site = sites.get(intron)
                text = f"{site.donor}–{site.acceptor}" if site else f"{intron[1] - intron[0]:,}"
                bad = bool(site and not site.canonical)
                if support is not None:
                    reads = support.get(intron, 0)
                    text += f" ({reads:,})"
                    bad = bad or not reads
            for c, value in enumerate((f"{s + 1}", f"{e}", f"{e - s:,}", text)):
                item = QTableWidgetItem(value)
                if c >= 2:
                    item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                if c == 3 and bad:
                    item.setForeground(red)
                self.exons.setItem(r, c, item)
            if blame:
                who = authors.get((s, e))
                if who is None:
                    text, tip = "you, not saved", ("Changed since your last save point "
                                                  "(Sync or Make a save point records it)")
                else:
                    from editbrowser.widgets.team_ui import _day

                    text = f"{who[0]}, {_day(who[1])}" + (", start" if who[2] else "")
                    tip = (f"{who[0]} made this exon as it is, {who[1]}"
                           + (" (as it was when the team started)" if who[2] else ""))
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                item.setToolTip(tip)
                item.setForeground(QBrush(QColor(rs.muted(self))))
                self.exons.setItem(r, 4, item)
        self._fit_warnings()
        # wrapped rows know their height once laid out at the rail's width
        QTimer.singleShot(0, self._fit_warnings)
        if track.exon is not None:
            self.exons.selectRow(self._row_of(t, track.exon))

    def _round_arrow(self, direction: int, parent):
        """A round ‹ or › button drawn like the browser's Back / Forward."""
        from editbrowser.widgets.genome_navigator import _ArrowButton

        b = _ArrowButton(direction, parent)
        b.setObjectName("cardRound")
        b.setCursor(Qt.CursorShape.PointingHandCursor)
        b.setFixedSize(24, 24)
        line = "#3a3f47" if self.palette().color(
            self.palette().ColorRole.Base).lightness() < 128 else "#d5d9e0"
        b.setStyleSheet(
            f"QToolButton#cardRound {{ border: 1px solid {line}; border-radius: 12px;"
            " background: palette(base); }"
            "QToolButton#cardRound:hover { border-color: #3d7be0; }"
            "QToolButton#cardRound:pressed { background: palette(midlight); }")
        return b

    def _fit_warnings(self) -> None:
        """The warnings and the suggestions take up to half the page's height
        together before they scroll (qian)."""
        area = self.list._scroll_area()
        half = max(150, (area.viewport().height() if area is not None else 600) // 2)
        _fit_list(self.fixes, half)
        _fit_list(self.issues, max(60, half - self.fixes.height()))

    @staticmethod
    def _row_of(t, index: int) -> int:
        """Rows run 5'→3'; exon indices along the genome."""
        return len(t.exons) - 1 - index if t.strand == "-" else index

    def _revert(self) -> None:
        item = self.history.currentItem()
        track = self.editor.track()
        if item is None or track is None:
            return
        if track.genes_sel:
            gene = track.genes_sel[0]
        elif track.primary() is not None:
            gene = track.primary()[0].id
        else:
            return
        k = item.data(Qt.ItemDataRole.UserRole)
        self.editor.run(lambda: track.doc.revert_gene(gene, k), track)

    def _move_fix_for(self, pos, tr=None):
        """The reads' fix (a gm.Suggestion "move") for the intron starting at
        ``pos``, or None."""
        if pos is None:
            return None
        return getattr(self, "_moves", {}).get(int(pos))

    def _apply_move(self, fix) -> None:
        """Move the intron as the reads splice it."""
        self._clear_fix_preview()
        track = self.editor.track()
        if track is None or track.primary() is None:
            return
        tid = track.primary()[1].id
        fetch = self.editor._fetch()
        self.editor.run(lambda: track.doc.set_intron(
            tid, fix.k, fix.start, fix.end, "Intron from reads", fetch=fetch), track)

    def _fix_issue(self, item: QListWidgetItem) -> None:
        """Double click on a warning: an intron the reads splice elsewhere is moved
        there."""
        fix = self._move_fix_for(item.data(Qt.ItemDataRole.UserRole))
        if fix is not None:
            self._apply_move(fix)
            return
        from editbrowser.widgets.gene_review import issue_kind

        if issue_kind(item.toolTip().split("\n", 1)[0]) == "protein":
            if not self._protein_cds_fix():
                self._add_protein_isoform()

    def _protein_cds_fix(self) -> bool:
        """The CDS start / end taken from the best protein, when only they differ
        (the protein lies on this transcript's exons). False when there is no such fix."""
        from editbrowser.backends import protein_evidence

        _gid, hit = getattr(self, "_prot_best", None) or (None, None)
        track = self.editor.track()
        if hit is None or track is None or track.primary() is None:
            return False
        tr = track.primary()[1]
        fetch = self.editor._fetch()
        span = protein_evidence.cds_fix(tr, hit, fetch)
        if span is None:
            return False
        self.editor.run(lambda: track.doc.set_cds(tr.id, span[0], span[1]), track)
        return True

    def _add_protein_isoform(self) -> None:
        """The best protein's alignment, copied into the gene as a new isoform (its
        exons are the protein's CDS parts; no UTRs)."""
        gid, hit = getattr(self, "_prot_best", None) or (None, None)
        if hit is None or hit.source is None or gid is None:
            return
        from editbrowser.backends import gene_copy

        try:
            got = gene_copy.source_gene(hit.source, hit.item)
        except Exception:            # noqa: BLE001 - an odd file: nothing to copy
            got = None
        if got is None:
            return
        gene, tr = got
        self.editor.team.copy_gene(hit.source, gene, tr, "isoform", gid)

    def _go_to_issue(self, item: QListWidgetItem) -> None:
        pos = item.data(Qt.ItemDataRole.UserRole)
        self._focus_intron(pos)
        if pos is not None:
            self.editor.canvas.show_base(int(pos))

    def _focus_intron(self, pos) -> None:
        """An intron's warning clicked: its two edge lines on the track drawn twice
        as wide (any other warning, or another gene, clears it)."""
        canvas = self.editor.canvas
        edges: set = set()
        track = self.editor.track()
        got = track.primary() if track is not None else None
        if pos is not None and got is not None:
            for s, e in got[1].introns():
                if s == int(pos):
                    edges = {s, e}
                    break
        if edges != (getattr(canvas, "focus_edges", None) or set()):
            canvas.focus_edges = edges
            canvas.update()

    def _exon_typed(self, row: int, col: int) -> None:
        if self._filling or col > 1:
            return
        track = self.editor.track()
        if track is None or track.primary() is None:
            return
        _g, t = track.primary()
        text = self.exons.item(row, col).text().replace(",", "").strip()
        index = self._row_of(t, row)
        try:
            value = int(text)
        except ValueError:
            self.editor.refresh()
            return
        model = self.editor.canvas.model
        if model is not None and value > model.length:
            self.editor.refresh()
            return
        side = "start" if col == 0 else "end"
        fetch = self.editor._fetch()
        self.editor.run(lambda: track.doc.set_exon_edge(
            t.id, index, side, value - 1 if side == "start" else value,
            fetch=fetch), track)

    def _exon_picked(self) -> None:
        if self._filling:
            return
        track = self.editor.track()
        rows = self.exons.selectionModel().selectedRows()
        if track is None or track.primary() is None or not rows:
            return
        track.exon = self._row_of(track.primary()[1], rows[0].row())
        self.editor.canvas.viewport().update()


_QUEUE_KEY = "gene_editor/show"


_ISO_SKIP_KEY = "genes/isoform_reads_left_out"   # mapping files unticked in "Reads from"


def _iso_left_out() -> set[str]:
    """The mapping files unticked last time. QSettings gives back a one-item list as a
    plain string (and an empty one as None), so both are read as a list."""
    got = QSettings().value(_ISO_SKIP_KEY, [])
    if not got:
        return set()
    if isinstance(got, str):
        return {got}
    return {str(x) for x in got}


GOOD_COLOR = "#1a7f37"       # every check passes
MINOR_COLOR = "#5b2a86"      # only an alternative (GC-AG / AT-AC) splice site


def candidate_checks(cand, fetch, support, prot=None, domains=None,
                     base_ids=()) -> None:
    """Run a clicked transcript's checks on a predicted isoform: ``cand.issues`` (a
    list of gm.Issue), ``cand.checked_as`` (the transcript checked) and
    ``cand.introns_in_reads`` (None without reads). ``prot`` / ``domains``: the
    protein checks, an isoform judged by the domains of the transcript it is based on
    (else the first of ``base_ids`` that has some)."""
    tx = gm.Transcript("candidate", strand=cand.strand,
                       exons=gm.merge_intervals(cand.exons), cds=list(cand.cds or []))
    cand.checked_as = tx
    note = None
    for k in (getattr(cand, "based_on", None), *base_ids):
        if domains and k and k in domains:
            note = domains[k]
            break
    cand.issues = gm.check_transcript(tx, fetch, support, allowed=allowed_canonical_sites(),
                                      prot=prot,
                                      domains={"candidate": note} if note else None)
    cand.introns_in_reads = (None if support is None else
                             sum(1 for s, e in tx.introns() if gm.intron_supported(support, s, e)))


ONE_CHANGE_MAX = 10          # one-change isoforms listed with the assembled ones


def combined_isoforms(g, junctions: dict, cov, cov_start: int, base=None) -> list:
    """Every isoform the reads point to, in one list (qian 2026-11-23): the whole
    isoforms assembled from the reads, and the clicked transcript (``base``; else
    each transcript) with one change (a junction it lacks spliced in, or an intron
    the reads run through kept). Each gets ``source``: "assembled", "one change", or
    "both" when the two give the same introns (the one-change one is kept: its
    event says what differs). The best supported first."""
    import numpy as np

    assembled = gm.assemble_isoforms(g, junctions, cov, cov_start)
    arr = np.asarray(cov, dtype=float)

    def depth(a: int, b: int) -> float:
        seg = arr[max(0, a - cov_start):max(0, b - cov_start)]
        return float(seg.mean()) if len(seg) else 0.0

    one = gm.predict_isoforms(g, junctions, depth, base=base)[:ONE_CHANGE_MAX]

    def introns(c) -> tuple:
        ex = gm.merge_intervals(c.exons)
        return tuple((x[1], y[0]) for x, y in zip(ex, ex[1:]))

    out: dict[tuple, object] = {}
    for c in one:
        c.source = "one change"
        out.setdefault(introns(c), c)
    for c in assembled:
        key = introns(c)
        if key in out:
            out[key].source = "both"
            continue
        c.source = "assembled"
        out[key] = c
    return sorted(out.values(), key=lambda c: (-c.reads, -round(c.share, 3), c.text))


def _read_chains(canvas, g, chosen, limit: int = 300000) -> list:
    """The spliced reads over gene ``g`` already in memory (their extent and
    junctions), for the read links of the isoform assembly. A sample is enough:
    deep tiles hold a capped set of reads."""
    from editbrowser.backends import isoform_flow as fl

    m = canvas.model
    out: list = []
    if m is None:
        return out
    seen = 0
    for x in chosen:
        get = getattr(x, "fetch_loaded", None)
        try:
            items = get(m.ref_id, g.start, g.end) if get is not None \
                else x.fetch(m.ref_id, g.start, g.end)
        except Exception:                 # noqa: BLE001 - links are optional
            continue
        for it, _row in items or ():
            seen += 1
            if seen > limit:
                return out
            try:
                rb = it.ref_blocks
            except Exception:             # noqa: BLE001
                continue
            if len(rb) < 2:
                continue
            js = [(e0, s1) for (_s0, e0, _q0), (s1, _e1, _q1) in zip(rb, rb[1:])
                  if s1 - e0 >= gt.MIN_INTRON]
            if js:
                out.append(fl.read_chain(it.start, it.end, js))
    return out


def _guided(exons, guide) -> list:
    """``exons`` with their ends carried on along ``guide``'s exons: a first (last)
    exon that starts (ends) inside one of the guide's exons gets that exon's start
    (end) and the guide's exons before (after) it."""
    ex = [list(e) for e in exons]
    if guide is None or not ex:
        return [tuple(e) for e in ex]
    gex = sorted(guide.exons)
    s0 = ex[0][0]
    for k, (a, b) in enumerate(gex):
        if a <= s0 < b:
            ex[0][0] = a
            ex = [list(e) for e in gex[:k]] + ex
            break
    e0 = ex[-1][1]
    for k, (a, b) in enumerate(gex):
        if a < e0 <= b:
            ex[-1][1] = b
            ex = ex + [list(e) for e in gex[k + 1:]]
            break
    return [tuple(e) for e in ex]


def _through(cov, cov_start: int, s: int, e: int) -> int:
    """Reads that run through [s, e) unspliced: the median depth of its middle (a
    tenth trimmed off each end), as the junction track counts them."""
    import numpy as np

    pad = max(1, (e - s) // 10)
    a, b = (s + pad, e - pad) if e - pad > s + pad else (s, e)
    seg = np.asarray(cov, dtype=float)[max(0, a - cov_start):max(0, b - cov_start)]
    return max(0, int(round(float(np.median(seg))))) if len(seg) else 0


def own_support(g, exons, introns, junctions: dict, cov, cov_start: int):
    """The reads behind what an isoform adds, as the junction track counts them:
    ``(reads, share, line)`` for its weakest new junction (reads splicing it; share =
    reads / (reads + reads running through it)), or, when it has no new junction but
    keeps an intron, for the reads running through that intron. None otherwise
    (only its ends differ: its whole count says it)."""
    junctions = junctions or {}
    known = {i for t in g.transcripts for i in t.introns()}
    new = [k for k in introns if k not in known]
    if new:
        k = min(new, key=lambda x: junctions.get(x, 0))
        n = int(junctions.get(k, 0))
        u = _through(cov, cov_start, *k)
        share = n / (n + u) if n + u else 0.0
        word = "Its new intron" if len(new) == 1 else "Its weakest new intron"
        return n, share, (f"{word} ({k[0] + 1:,}–{k[1]:,}): {n:,} reads splice it, "
                          f"{share * 100:.0f}% of the reads there")
    kept = [(s, e) for t in g.transcripts for s, e in t.introns()
            if any(a <= s and e <= b for a, b in exons)]
    if kept:
        best = None
        for s, e in sorted(set(kept)):
            u = _through(cov, cov_start, s, e)
            # every read that splices across it, also where the reads splice a little
            # elsewhere than the model (qian 2026-12-05: "100%" when the model's
            # intron was 20 bp off the reads' one)
            n = sum(int(v) for (a, b), v in junctions.items() if a < e and b > s)
            share = u / (u + n) if u + n else 0.0
            if best is None or u < best[0]:
                best = (u, share, f"Intron {s + 1:,}–{e:,} kept: {u:,} reads run "
                                  f"through it, {share * 100:.0f}% of the reads there")
        return best
    return None


def flow_candidates(g, junctions: dict, cov, cov_start: int, chains=(),
                    base=None) -> list:
    """The isoforms the reads carry (``isoform_flow``: StringTie's logic), as
    candidates for the card and the Isoforms window, heaviest first. The annotated
    ones (the same introns as a transcript of the gene) are not offered, but their
    reads count in every share; one that differs from ``base`` only where the reads
    splice an intron of it a little elsewhere is that intron's fix, not an isoform."""
    from editbrowser.backends import isoform_flow as fl

    found = fl.flow_isoforms(g, junctions, cov, cov_start, chains,
                             annotated=[tuple(t.introns()) for t in g.transcripts])
    have = {tuple(t.introns()): t for t in g.transcripts}
    moves: dict = {}
    if base is not None:
        for x in gm.review(base, [], junctions, set()).suggestions:
            if x.kind == "move" and 0 <= x.k < len(base.introns()):
                moves[(x.start, x.end)] = base.introns()[x.k]
    known = [f"{have[x['introns']].name} (annotated): {int(round(x['reads'])):,} reads, "
             f"{x['share'] * 100:.0f}%" for x in found if x["introns"] in have]
    strand = g.strand if g.strand in "+-" else "+"
    out: list = []
    for k, x in enumerate(found):
        if x["introns"] in have:
            continue
        if base is not None and moves and \
                tuple(moves.get(i, i) for i in x["introns"]) == tuple(base.introns()):
            continue
        # reads that stop inside the gene: the ends taken from the transcript it
        # follows (StringTie's guides), so a fragment is never offered as a model
        guide = base
        if guide is None and g.transcripts:
            mine = set(x["introns"])
            guide = max(g.transcripts, key=lambda t: len(mine & set(t.introns())))
        exons = _guided(x["exons"], guide)
        introns = tuple((p[1], q[0]) for p, q in zip(exons, exons[1:]))
        if introns in have or any(gm.merge_intervals(c.exons) == exons for c in out):
            continue
        detail, closest = gm._against_annotation(g, exons, introns)
        reads = int(round(x["reads"]))
        cand = gm.IsoformCandidate("read-based", f"read-based: {detail}", exons, reads,
                                   closest, strand, None, share=x["share"])
        cand.source = "assembled"
        cand.label = f"{reads:,} reads, {x['share'] * 100:.0f}%"
        cand.known = known
        cand.own = own_support(g, exons, introns, junctions, cov, cov_start)
        out.append(cand)
    return out[:fl.MAX_ISOFORMS]


_TE_SHARE_KEY = "gene_editor/te_overlap_percent"
_LOAD_MODE_KEY = "gene_editor/load_mode"   # "edit" / "view": "Don't ask again" ticked


def te_overlap_share() -> float:
    """The share of a transcript's CDS that TEs may cover before the ✕ "Overlaps TE"
    check fires (QSettings, default 30%; 0 = off)."""
    try:
        pct = int(QSettings().value(_TE_SHARE_KEY, round(100 * gm.TE_OVERLAP_SHARE),
                                    type=int))
    except (TypeError, ValueError):
        pct = round(100 * gm.TE_OVERLAP_SHARE)
    return max(0, min(100, pct)) / 100


def canvas_protein_hits(canvas, start: int, end: int, seqid: str | None = None):
    """Proteins aligned over [start, end) in the protein tracks (miniprot GFF) on
    ``canvas``; None when there are none (the protein checks are off then)."""
    from editbrowser.backends import protein_evidence

    if seqid is None:
        m = getattr(canvas, "model", None)
        seqid = m.ref_id if m is not None else None
    try:
        return protein_evidence.protein_hits(getattr(canvas, "tracks", ()), seqid,
                                             start, end)
    except Exception:                 # noqa: BLE001 - a broken track only loses this check
        return None


def canvas_domains(canvas):
    """Transcript ID -> domain note from the open domain tracks (Curation › Protein
    domains…), or None when none is open."""
    from editbrowser.backends import protein_domains

    try:
        return protein_domains.notes(getattr(canvas, "tracks", ()))
    except Exception:                 # noqa: BLE001 - a broken file only loses this check
        return None


def name_split_partner(t, g, hits, track, issues):
    """The card's protein warnings naming the next gene when the best protein goes on
    into it ("… or gene split: it covers GeneB too")."""
    from editbrowser.backends import protein_evidence

    if not hits or track is None:
        return issues
    try:
        hit = protein_evidence.best_match(t, hits)
        if hit is None:
            return issues
        genes = [x for x in track.doc.genes_on(g.seqid)
                 if x is not None and x.id != g.id and x.start < hit.end and x.end > hit.start]
        name = protein_evidence.split_partner(t, hits, genes)
    except Exception:                 # noqa: BLE001 - never break the card
        return issues
    if not name:
        return issues
    return [gm.Issue(i.text.replace("or gene split)", f"or gene split: it covers {name} too)"),
                     i.pos) for i in issues]


def protein_summary(t, hits) -> str | None:
    """The card's protein line ("Protein P1: 96% of it aligned, …"), or None."""
    from editbrowser.backends import protein_evidence

    try:
        return protein_evidence.summary(t, hits)
    except Exception:                 # noqa: BLE001 - never break the card
        return None


def canvas_te_hits(canvas, start: int, end: int, seqid: str | None = None):
    """TE hits over [start, end) from the RepeatMasker tracks loaded on ``canvas``
    (None when there are none: the TE check is off then)."""
    if seqid is None:
        m = getattr(canvas, "model", None)
        seqid = m.ref_id if m is not None else None
    try:
        return gm.te_hits(getattr(canvas, "tracks", ()), seqid, start, end)
    except Exception:                 # noqa: BLE001 - a broken track only loses this check
        return None


def allowed_canonical_sites() -> frozenset:
    """GT–AG. The minor GC–AG and AT–AC always show with their own mark (□, a violet
    tick) as an alternative splice site, a warning, not an error (qian 2026-11-29:
    no Splice rules menu)."""
    return gm.resolve_canonical_sites()


class IsoformDialog(QDialog):
    """Whole isoforms assembled from the reads (no existing transcript to start from).
    The mapping tracks to read them from are chosen at the top (the list is worked out
    again on a change). Hovering a row lights its isoform up on the track; a click ticks
    it (again: unticks); the ticked ones are drawn in the normal colours and added."""

    hovered = Signal(object)        # row index, or None
    ticked = Signal(object)         # set of ticked row indexes
    refound = Signal(object)        # the new list, after the tracks changed

    def __init__(self, gene, found, parent=None, sources=(), compute=None,
                 chosen=None) -> None:
        super().__init__(parent)
        self.gene = gene
        self.compute = compute
        name = getattr(gene, "name", None) or gene.id
        self.setWindowTitle(f"Predict isoform from reads: {name}")
        from editbrowser.widgets import dialogs

        box, foot, _c = dialogs.frame(self, f"Predict isoform from reads: {name}")
        self.sources: list = []
        src_box = QVBoxLayout()
        src_box.setSpacing(0)
        src_list = QVBoxLayout()
        src_list.setSpacing(0)               # the track names close together
        src_list.setContentsMargins(0, 0, 0, 0)
        if len(sources) > 1:
            # one line per mapping track; a long file name is cut in the middle, so the
            # window keeps its width (at the bottom, over the buttons)
            src_box.addWidget(QLabel("Reads from:", self))
            for x in sources:
                name = self.fontMetrics().elidedText(x.name, Qt.TextElideMode.ElideMiddle,
                                                     480)
                b = QCheckBox(name, self)
                b.setChecked(chosen is None or x in chosen)
                b.setToolTip(str(getattr(x, "path", x.name)))
                b.toggled.connect(lambda _on: self._recompute())
                src_list.addWidget(b)
                self.sources.append((b, x))
        # nothing found (or no track ticked): a message in the middle, no empty table
        self.empty = QLabel("", self)
        self.empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.empty.setWordWrap(True)
        self.empty.setMinimumHeight(90)
        ef = QFont(self.empty.font())
        ef.setPointSizeF((ef.pointSizeF() or 12.0) + 1)
        self.empty.setFont(ef)
        self.empty.setStyleSheet("color: palette(placeholder-text);")
        box.addWidget(self.empty, 1)
        # "Isoform 1": the name it has on the card and on the track
        self.table = QTableWidget(0, 7, self)
        self.table.setHorizontalHeaderLabels(["Add", "Isoform", "Change", "Reads", "Share",
                                              "Exons", "Checks"])
        self.table.horizontalHeaderItem(1).setToolTip(
            "Its name on the card and on the track. Built from the reads the way "
            "StringTie does: splice graph, heaviest isoform first, junctions kept "
            "together only when reads link them, each read counted once")
        self.table.horizontalHeaderItem(2).setToolTip(
            "How it differs from the gene's closest transcript (exons and introns "
            "numbered 5′ to 3′)")
        self.table.horizontalHeaderItem(3).setToolTip(
            "Reads assigned to this isoform (each read counts for one isoform only): "
            "what its weakest junction or stretch carries once the heavier isoforms "
            "have taken theirs")
        self.table.horizontalHeaderItem(4).setToolTip(
            "Its share of the gene's reads: its reads out of the reads of all the "
            "isoforms found, the annotated ones included (so rows compare)")
        self.table.horizontalHeaderItem(5).setToolTip(
            "Exons of the whole predicted isoform")
        self.table.horizontalHeaderItem(6).setToolTip(
            "The checks a clicked transcript gets: splice sites, intron read support, "
            "start and stop codons. ✓ when all pass; hover a row for the details")
        self.table.verticalHeader().setVisible(False)
        # no cell or row lights up blue: a row's state is its tick, and the track
        self.table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setMouseTracking(True)
        self.table.cellEntered.connect(lambda r, _c: self._hover(r))
        self.table.viewport().installEventFilter(self)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        head.setHighlightSections(False)
        head.setSectionResizeMode(0, QHeaderView.ResizeMode.Fixed)
        self.table.setColumnWidth(0, 44)
        self.rh = self.table.fontMetrics().height() + 6
        self.table.verticalHeader().setDefaultSectionSize(self.rh)
        # a click on a row ticks it, a second click unticks it; a double click adds it
        self.table.cellClicked.connect(self._toggle)
        self.table.cellDoubleClicked.connect(self._add_row)
        box.addWidget(self.table, 1)
        self.hint = QLabel("Hover a row to see it on the track; click to tick; "
                           "double-click to add it", self)
        self.hint.setFont(rs.small_font(self))
        self.hint.setStyleSheet("color: palette(placeholder-text);")
        box.addWidget(self.hint)
        if self.sources:
            # many mapping tracks: their list scrolls, the window stays a sane height
            from PySide6.QtWidgets import QFrame, QScrollArea

            inner = QWidget(self)
            inner.setLayout(src_list)
            area = QScrollArea(self)
            area.setWidget(inner)
            area.setWidgetResizable(True)
            area.setFrameShape(QFrame.Shape.NoFrame)
            area.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            row_h = self.sources[0][0].sizeHint().height()
            area.setMaximumHeight(row_h * min(4, len(self.sources)) + 4)
            area.setMinimumHeight(row_h * min(4, len(self.sources)) + 4)
            src_box.addWidget(area)
        box.addLayout(src_box)
        # the dialog look's grey footer buttons (no blue default); Add only with
        # something ticked
        foot.addStretch(1)
        cancel = dialogs.footer_button("Cancel", self)
        cancel.clicked.connect(self.reject)
        self.add_button = dialogs.footer_button("Add isoform", self)
        self.add_button.clicked.connect(self.accept)
        for b in (cancel, self.add_button):
            b.setMinimumWidth(96)
            foot.addWidget(b)
        self.ticked.connect(lambda _rows: self._update_add())
        self._fill(found)
        extra = (24 + 22 * min(4, len(self.sources))) if self.sources else 0
        # at most this tall: the table scrolls (a vertical scroll bar) beyond it
        self.resize(720, min(520, 210 + extra + self.rh * max(2, len(found))))
        self.table.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)

    def _fill(self, found) -> None:
        self.found = list(found)
        self.ticks: list = []
        self._row = None
        self.table.setRowCount(0)
        self.table.setRowCount(len(self.found))
        for r, cand in enumerate(self.found):
            # the tick box in the middle of its column (a cell widget, so it centres)
            holder = QWidget(self)
            lay = QHBoxLayout(holder)
            lay.setContentsMargins(0, 0, 0, 0)
            lay.setAlignment(Qt.AlignmentFlag.AlignCenter)
            tick = QCheckBox(holder)
            tick.setFocusPolicy(Qt.FocusPolicy.NoFocus)
            lay.addWidget(tick)
            self.ticks.append(tick)
            # none ticked to start with: every one shows grey on the track, and the
            # curator ticks the ones to add (qian)
            tick.setChecked(False)
            tick.toggled.connect(lambda _on: self.ticked.emit(self.ticked_rows()))
            self.table.setCellWidget(r, 0, holder)
            # the event: what differs ("exon skipping: skips exon 3"; an assembled
            # one says it against the closest transcript)
            detail = cand.text.split(": ", 1)[1] if cand.kind == "read-based" and \
                ": " in cand.text else cand.text
            self.table.setItem(r, 1, QTableWidgetItem(f"Isoform {r + 1}"))
            event = QTableWidgetItem(detail)
            # which exon: numbered 5' to 3' along the transcript the event changes
            where = (f"junction {cand.junction[0] + 1:,}–{cand.junction[1]:,}"
                     if cand.junction else "")
            event.setToolTip(
                (f"{detail} — exons numbered 5'→3' in {cand.based_on}" if cand.based_on
                 else f"{detail} — built from the reads alone")
                + (f"\n{where}" if where else ""))
            self.table.setItem(r, 2, event)
            for col, text in ((3, f"{cand.reads:,}"), (4, f"{cand.share * 100:.0f}%"),
                              (5, str(len(gm.merge_intervals(cand.exons))))):
                cell = QTableWidgetItem(text)
                cell.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.table.setItem(r, col, cell)
            self.table.setItem(r, 6, self._checks_item(cand))
            self.table.setRowHeight(r, self.rh)
        if self.sources and not self.chosen_sources():
            text = "Choose at least one mapping track."
        elif not self.found:
            text = ("No other isoform in these reads.\n"
                    "They carry only the annotated transcripts. A new junction needs "
                    "at least 3 reads and 10% of the reads at its site; an intron kept "
                    "unspliced needs reads all along it.")
        else:
            text = ""
        self.empty.setText(text)
        self.empty.setVisible(bool(text))
        self.table.setVisible(not text)
        self.hint.setVisible(not text)
        self._update_add()

    def _update_add(self) -> None:
        """Add says how many it adds, and is off with none ticked."""
        n = len(self.ticked_rows())
        self.add_button.setEnabled(n > 0)
        self.add_button.setText("Add isoform" if n <= 1 else f"Add {n} isoforms")

    def _add_row(self, row: int, _col: int = 0) -> None:
        """A double click: that isoform (and any ticked) is added."""
        if 0 <= row < len(self.ticks):
            self.ticks[row].setChecked(True)
            self.accept()

    def chosen_sources(self) -> list:
        return [x for b, x in self.sources if b.isChecked()]

    @staticmethod
    def _checks_item(cand) -> QTableWidgetItem:
        """The Checks cell: ✓ when every check passes, else the first problem in short
        (and how many more), red (violet for only an alternative splice site); the
        hover lists every check, as the gene panel does for a clicked transcript."""
        issues = getattr(cand, "issues", None)
        tx = getattr(cand, "checked_as", None)
        item = QTableWidgetItem("")
        if issues is None:
            return item
        lines = []
        n_in = len(tx.introns()) if tx is not None else 0
        seen = getattr(cand, "introns_in_reads", None)
        if n_in and seen is not None:
            lines.append(f"Introns seen in the reads: {seen} / {n_in}")
        if not issues:
            item.setText("✓")
            item.setForeground(QColor(GOOD_COLOR))
            item.setToolTip("\n".join(lines + ["All checks pass"]))
            return item
        from editbrowser.widgets.gene_review import issue_kind

        kinds = {issue_kind(i.text) for i in issues}
        more = len(issues) - 1
        item.setText(("✕ " if kinds - {"minor"} else "□ ")
                     + short_issue(issues[0].text, tx) + (f"  (+{more})" if more > 0 else ""))
        item.setForeground(QColor(WEAK_COLOR if kinds - {"minor"} else MINOR_COLOR))
        lines += [f"{short_issue(i.text, tx)} — {i.text}" for i in issues]
        item.setToolTip("\n".join(lines))
        return item

    def _recompute(self) -> None:
        if self.compute is None:
            return
        from editbrowser.ui.busy_cursor import busy_cursor
        QGuiApplication.setOverrideCursor(busy_cursor())
        try:
            found = self.compute(self.chosen_sources())
        finally:
            QGuiApplication.restoreOverrideCursor()
        self._fill(found)
        self.refound.emit(self.found)

    def eventFilter(self, obj, event) -> bool:
        from PySide6.QtCore import QEvent

        if obj is self.table.viewport() and event.type() == QEvent.Type.Leave:
            self._hover(None)
        return False

    HOVER = QColor("#cfe2fa")        # the row under the mouse: a blue background

    def _hover(self, row) -> None:
        if row != self._row:
            for r, on in ((self._row, False), (row, True)):
                if r is None or not 0 <= r < len(self.found):
                    continue
                for col in range(1, self.table.columnCount()):
                    item = self.table.item(r, col)
                    if item is not None:
                        item.setBackground(self.HOVER if on else QBrush())
                holder = self.table.cellWidget(r, 0)
                if holder is not None:
                    holder.setStyleSheet("background: #cfe2fa;" if on else "")
            self._row = row
            self.hovered.emit(row)

    def _toggle(self, row: int, col: int, shift: bool | None = None) -> None:
        """A click ticks a row (again: unticks it); Shift-click sets every row from the
        last one clicked to this one the same way."""
        if col == 0:                        # the box itself toggles by itself
            return
        if shift is None:
            shift = bool(QGuiApplication.keyboardModifiers() & Qt.KeyboardModifier.ShiftModifier)
        on = not self.ticks[row].isChecked()
        last = getattr(self, "_last_click", None)
        rows = [row]
        if shift and last is not None and 0 <= last < len(self.ticks):
            lo, hi = sorted((last, row))
            rows = list(range(lo, hi + 1))
        for r in rows:
            self.ticks[r].setChecked(on)
        self._last_click = row

    def ticked_rows(self) -> set:
        return {r for r, b in enumerate(self.ticks) if b.isChecked()}

    def chosen(self) -> list:
        return [c for r, c in enumerate(self.found) if self.ticks[r].isChecked()]


class GeneEditor(QObject):
    def __init__(self, owner) -> None:
        super().__init__(owner)
        self.owner = owner
        self.canvas = owner.canvas
        from editbrowser.widgets.gene_review import GeneReview

        self.review = GeneReview(self)
        self.panel = GenePanel(self)
        self.review.changed.connect(self.panel.review_changed)
        self.section = None
        self.actions: dict[str, QAction] = {}
        self._orfs = None           # (track, transcript id, candidates) shown
        self._orf_watch = None
        self._make_actions()
        self.apply_canonical_sites()
        # the track writes "· Confirmed" and green names for these (qian 2026-11-24)
        self.canvas.confirmed_genes = self.confirmed_genes
        self.canvas.geneSelectionChanged.connect(self.refresh)
        from editbrowser.widgets.team_ui import TeamMenu

        self.team = TeamMenu(self)
        self.canvas.geneEdgeMoved.connect(self._edge_moved)
        # the card's isoforms follow the reads as they load (qian 2026-12-05: the card
        # was worked out once, at the click, often from reads still loading, so it
        # differed from the window opened later)
        self._iso_epochs = None
        self._iso_watch = QTimer(self.canvas)
        self._iso_watch.setInterval(1200)
        self._iso_watch.timeout.connect(self._card_isoforms_catch_up)
        self._iso_watch.start()

    def _card_isoforms_catch_up(self) -> None:
        """Once new reads have stopped arriving, work the card's isoforms out again;
        the card is redrawn only when they changed (never while a preview shows)."""
        try:
            c = self.canvas
            now = (getattr(c, "_tiles_epoch", 0), getattr(c, "_reads_epoch", 0))
            last, self._iso_epochs = self._iso_epochs, now
            if now != last or getattr(self, "_card_iso_epochs", None) == now:
                return                          # still loading, or nothing new
            p = self.panel
            track = self.track()
            got = track.primary() if track is not None else None
            if got is None or not p.isVisible() or p._fix_preview is not None:
                return
            g, t = got
            self._card_iso_epochs = now
            isos = self.card_isoforms(track, g, t)
            if isos is None:
                return
            shape = [tuple(gm.merge_intervals(x.exons)) for x in isos]
            if shape != [tuple(gm.merge_intervals(x.exons))
                         for x in getattr(p, "_card_isos", [])]:
                self.refresh()
        except Exception:                 # noqa: BLE001 - a Qt handler must never raise
            pass

    def attach_team(self, section) -> None:
        """The Team buttons in their own rail section, shown with an editing track."""
        from editbrowser.widgets.team_ui import TeamPanel

        self.team_section = section
        self.team_panel = TeamPanel(self.team)
        section.right.addWidget(self.team_panel.more)
        section.content.addWidget(self.team_panel)
        # Team has its own page: catch up when it comes in front
        from editbrowser.widgets.genome_navigator import NavigatorRail

        w = section.parentWidget()
        while w is not None and not isinstance(w, NavigatorRail):
            w = w.parentWidget()
        if w is not None:
            w.pageChanged.connect(lambda key: self.refresh() if key == "team" else None)

    def attach(self, section) -> None:
        """Show the editor in a section of the navigator rail. It takes the rail's width
        and never asks for more (the tables scroll instead)."""
        from PySide6.QtWidgets import QSizePolicy

        self.section = section
        p = self.panel
        ignored = QSizePolicy.Policy.Ignored
        for w in (p, p.card, p.list, p.list.view, p.list.search, p.issues, p.fixes,
                  p.sub, p.who, p.evidence):
            w.setSizePolicy(ignored, w.sizePolicy().verticalPolicy())
            w.setMinimumWidth(0)
        p.title.setMinimumWidth(1)      # a long name wraps, never widens the rail
        for b in (p.approve, p.review):
            b.setMinimumWidth(0)
            b.setSizePolicy(ignored, b.sizePolicy().verticalPolicy())
        # Approve never cuts its text ("Approved" with the tick): Later gives way
        fm = p.approve.fontMetrics()
        p.approve.setMinimumWidth(fm.horizontalAdvance("Approved") + 14 + 34)
        p.unsaved.setFont(section.head.font())
        p.unsaved.setFixedHeight(section.HEAD_H)
        section.right.addWidget(p.unsaved)
        section.content.addWidget(p)
        # no annotation open for editing: say what to do instead of a blank page
        self.empty = CurateEmpty(self, section.body)
        self.empty.setSizePolicy(ignored, self.empty.sizePolicy().verticalPolicy())
        section.content.addWidget(self.empty)
        self.empty.hide()

    # state ------------------------------------------------------------------

    def tracks(self) -> list:
        return [t for t in self.canvas.tracks if _is_editable(t)]

    def track(self):
        """The curated track the commands go to: the one with a selection, else the first."""
        tracks = self.tracks()
        return next((t for t in tracks if t.selected or t.genes_sel),
                    tracks[0] if tracks else None)

    def _fetch(self):
        return self.owner._reference_fetcher()

    def confirmed_genes(self, t=None) -> frozenset:
        """Gene IDs a manager confirmed (this version) on editing track ``t``, also the
        ones confirmed a moment ago and not yet recorded; empty outside a team."""
        try:
            team = getattr(self, "team", None)
            t = t or self.track()
            repo = team.repo(t) if team is not None and t is not None else None
            if repo is None or not repo.remote:
                return frozenset()
            got = set(team.approval(t, repo).get("confirmed", ()))
            got |= set(getattr(team, "_confirm_due", ()) or ())
            return frozenset(got)
        except Exception:                 # noqa: BLE001 - only the word and colour lost
            return frozenset()

    def apply_canonical_sites(self) -> None:
        """Push the Gene editor's allowed splice pairs onto the canvas and clear
        cached site / flag checks so green / red marks update."""
        want = allowed_canonical_sites()
        self.canvas.canonical_sites = want
        self.canvas.te_share = te_overlap_share()
        for t in self.tracks():
            t.__dict__.pop("_site_cache", None)
            t.__dict__.pop("_flag_cache", None)
        self.canvas._tracks_changed()

    def _here(self) -> int | None:
        """Where a command acts: the right-click, the marked region, or the view's middle."""
        c = self.canvas
        if getattr(c, "track_menu_bp", None) is not None:
            return c.track_menu_bp
        if c.region_sel is not None:
            return c.region_sel[0]
        span = c.visible_span() if c.model is not None else None
        return (span[0] + span[1]) // 2 if span else None

    def refresh(self) -> None:
        track = self.track()
        if self.section is not None:
            # with nothing to edit, the page says how to start (not blank, qian)
            self.section.holder.setVisible(True)
            self.panel.setVisible(track is not None)
            empty = getattr(self, "empty", None)
            if empty is not None:
                if track is None:
                    empty.update_from(self.canvas.tracks)
                empty.setVisible(track is None)
        team_section = getattr(self, "team_section", None)
        if team_section is not None:
            # always there in the genome browser: Join a team needs no editing track yet
            team_section.holder.setVisible(True)
            if team_section.body.isVisible():
                self.team_panel.refresh()
        self.team.badge_follows_track()     # no "Team (N)" outside a team
        if track is not None:
            # the blocks band shows from the start, not only once Team was opened
            self.team.ensure_blocks(track)
        support = None
        got = track.primary() if track is not None else None
        if got is not None and self.canvas.model is not None:
            support = self.canvas.read_introns(got[1].start, got[1].end,
                                              strand=got[1].strand)
        self.panel.show_state(track, self._fetch(), support)
        if track is not None and getattr(track, "hover_rows", None) is None:
            # the hover card of the editing track: who changed what in the gene
            track.hover_rows = lambda item, t=track: self.team.hover_rows(t, item)
            # one EditBrowser per edited file (a second window only warns)
            self.team.claim_edit(track.path)
        self._update_actions()
        self.review.schedule()
        self.update_position()
        self.update_progress()
        self._schedule_autosave()

    AUTOSAVE_MS = 1500

    def _schedule_autosave(self) -> None:
        """Edits are written to the curated GFF3 by themselves, once editing pauses
        for a moment (one write for a burst of edits, never while dragging)."""
        if not any(x.doc.unsaved for x in self.tracks()):
            return
        timer = getattr(self, "_autosave", None)
        if timer is None:
            timer = self._autosave = QTimer(self)
            timer.setSingleShot(True)
            timer.timeout.connect(self._autosave_now)
        timer.start(self.AUTOSAVE_MS)

    def _autosave_now(self) -> None:
        if getattr(self.canvas, "_gene_drag", None) is not None:
            self._autosave.start(self.AUTOSAVE_MS)      # still dragging an edge
            return
        if not any(x.doc.unsaved for x in self.tracks()):
            return
        self.save_all()                 # silently (qian: no "Saved" text)

    def run(self, change, track=None):
        """Do an edit; a refused one is explained and changes nothing."""
        track = track or self.track()
        try:
            result = change()
        except gm.EditError as exc:
            QMessageBox.information(self.owner, "Curate", str(exc))
            self.refresh()
            return None
        track.sync()
        self.canvas.gene_track_changed(track)
        self.refresh()
        return result

    def run_quiet(self, change, track):
        """Like ``run``, but a refused edit is raised, not shown (the caller tries
        another way)."""
        result = change()
        track.sync()
        self.canvas.gene_track_changed(track)
        self.refresh()
        return result

    def _edge_moved(self, i: int, tid: str, index: int, side: str, pos: int) -> None:
        t = self.canvas.tracks[i]
        fetch = self._fetch()
        self.run(lambda: t.doc.set_exon_edge(tid, index, side, pos, fetch=fetch), t)

    # starting and saving ------------------------------------------------------

    def start_editing(self, i: int) -> None:
        """Edit gene models: a working copy of the annotation opens as a new track, and
        the annotation stays as it is, to compare with."""
        if _online(self.canvas.tracks[i]):
            # an online track: download it first, then edit a copy of the download
            from editbrowser.widgets import web_open as wo

            if not self.team.one_edit_track(self.canvas.tracks[i].path):
                return
            wo.download_track(self.owner, i, then=self._edit_download,
                              intro=wo.EDIT_INTRO)
            return
        if not self.team.one_edit_track(self.canvas.tracks[i].path):
            return                               # only one track is edited at a time
        target = self._working_copy(self.canvas.tracks[i].path)
        if target is not None:
            self.owner._load_tracks([target], [{"editable": True}])

    def _edit_download(self, t, path: Path) -> None:
        """The online track ``t`` now downloaded to ``path``: it reads the download,
        and a working copy of it opens for editing under it."""
        try:
            tracks = self.canvas.tracks
            if t not in tracks:
                return
            i = tracks.index(t)
            st = {k: v for k, v in (t.settings or {}).items()
                  if k not in ("url", "index_url")}
            st.setdefault("label", t.name)
            target = self._working_copy(Path(path))
            self.owner._remove_tracks([i])
            paths, settings = [Path(path)], [st]
            if target is not None:
                paths.append(target)
                settings.append({"editable": True})
            self.owner._load_tracks(paths, settings, remember=True)
        except Exception as exc:  # noqa: BLE001 - a Qt slot must not raise
            QMessageBox.warning(self.owner, "Curate",
                                f"Could not open the download for editing.\n\n{exc}")

    def add_files(self, paths: list[Path]) -> None:
        """Files the user adds. A gene annotation can also open for editing: the normal
        track and, under it, the one to edit. Paths already present as a main track
        (not only as a splice-junction overlay) are skipped with a warning."""
        fresh, dup = self.owner._partition_new_tracks(list(paths))
        if dup:
            self.owner._warn_tracks_already_added(dup)
        if not fresh:
            return
        settings: list[dict] = []
        out: list[Path] = []
        for p in fresh:
            if gm.can_edit(p) and gm.is_working_copy(p):
                # a copy made for editing (its name says so, or its history database
                # is beside it) opens for editing at once (qian 2026-12-05)
                for path, how in self._open_working_copy(p):
                    out.append(path)
                    settings.append(how)
                continue
            out.append(p)
            settings.append({})
            if gm.has_gene_models(p) and self.ask_mode(p) and self.team.one_edit_track(p):
                target = self._working_copy(p)
                if target is not None:
                    out.append(target)
                    settings.append({"editable": True})
        self.owner._load_tracks(out, settings)

    def _open_working_copy(self, path: Path) -> list[tuple[Path, dict]]:
        """(file, track settings) to load for a working copy the user opened: itself,
        for editing. Only one track is edited at a time (else it opens to view), and a
        team's copy is never opened unasked (team.edit_copy: Edit a new copy opens
        the file to view and a new copy of it to edit; Cancel: view only)."""
        path = Path(path)
        if any(t.path == path for t in self.tracks()) or \
                not self.team.one_edit_track(path):
            return [(path, {})]
        target = self.team.edit_copy(path, path)
        if target is None:
            return [(path, {})]
        if Path(target) == path:
            return [(path, {"editable": True})]
        try:
            gm.start_curation(path, Path(target))
        except (gt.TrackError, OSError) as exc:
            QMessageBox.warning(self.owner, "Curate", str(exc))
            return [(path, {})]
        return [(path, {}), (Path(target), {"editable": True})]

    def ask_mode(self, path: Path) -> bool:
        """View only, or view and edit? Not asked again once "Don't ask again" was
        ticked (qian 2026-11-25): the button pressed then is used. Curation menu >
        Ask again before opening annotations brings the question back."""
        kept = str(QSettings().value(_LOAD_MODE_KEY, "") or "")
        if kept in ("edit", "view"):
            return kept == "edit"
        box = QMessageBox(self.owner)
        box.setWindowTitle("Load annotation")
        box.setText(f"Edit the gene models of {path.name}?")
        box.setInformativeText(f"Edits go to a copy, {gm.curated_path(path).name}. The "
                               "original file is not changed.")
        yes = box.addButton("View and edit", QMessageBox.ButtonRole.AcceptRole)
        box.addButton("View only", QMessageBox.ButtonRole.RejectRole)
        tick = QCheckBox("Don't ask again", box)
        box.setCheckBox(tick)
        box.exec()
        edit = box.clickedButton() is yes
        if tick.isChecked() and box.clickedButton() is not None:
            QSettings().setValue(_LOAD_MODE_KEY, "edit" if edit else "view")
        return edit

    def _working_copy(self, source: Path) -> Path | None:
        target = gm.curated_path(source)
        if any(t.path == target for t in self.tracks()):
            return None
        # a copy left by team work is not opened without asking (qian 2026-11-30)
        target = self.team.edit_copy(source, target)
        if target is None or any(t.path == target for t in self.tracks()):
            return None
        try:
            try:
                gm.start_curation(source, target)
            except OSError:
                name, _f = QFileDialog.getSaveFileName(
                    self.owner, "Where to keep the curated annotation", target.name,
                    "GFF3 (*.gff3)")
                if not name:
                    return None
                target = Path(name)
                gm.start_curation(source, target)
        except (gt.TrackError, OSError) as exc:
            QMessageBox.warning(self.owner, "Curate", str(exc))
            return None
        except Exception as exc:  # noqa: BLE001 - e.g. a damaged or partly read file
            QMessageBox.warning(self.owner, "Curate",
                                f"Could not read {Path(source).name} to make the copy "
                                f"to edit. The file may be damaged or incomplete.\n\n{exc}")
            return None
        return target

    def save_track(self, t) -> None:
        if not _is_editable(t) or not t.doc.unsaved:
            return
        try:
            t.doc.save()
            self.owner.fileWritten.emit(t.path)
        except OSError as exc:
            QMessageBox.warning(self.owner, "Curate",
                                f"Could not save {t.path.name}.\n\n{exc}\n\nYour edits "
                                f"are kept in {t.path.name}{gm.JOURNAL_SUFFIX}.")

    def save_all(self, tell: bool = False) -> None:
        for t in self.tracks():
            self.save_track(t)
        if tell:
            self.refresh()

    def save_as(self) -> None:
        t = self.track()
        if t is None:
            return
        name, _f = QFileDialog.getSaveFileName(self.owner, "Export curated annotation",
                                               str(t.path), "GFF3 (*.gff3)")
        if name:
            try:
                t.doc.save(Path(name))
            except OSError as exc:
                QMessageBox.warning(self.owner, "Curate", str(exc))

    def undo(self) -> None:
        t = self._track_with(lambda d: d.can_undo())
        if t is not None:
            self.run(t.doc.undo, t)

    def redo(self) -> None:
        t = self._track_with(lambda d: d.can_redo())
        if t is not None:
            self.run(t.doc.redo, t)

    def _track_with(self, test):
        t = self.track()
        if t is not None and test(t.doc):
            return t
        return next((x for x in self.tracks() if test(x.doc)), None)

    # commands -----------------------------------------------------------------

    def _selected(self):
        """(track, gene, transcript), or None after saying what is needed."""
        t = self.track()
        got = t.primary() if t is not None else None
        if got is None:
            QMessageBox.information(self.owner, "Curate",
                                    "Click a transcript on the editing track first.")
            return None
        return t, got[0], got[1]

    def _ask_range(self, title: str, around: int | None) -> tuple[int, int] | None:
        """The marked region, or a range typed in (1-based, as shown)."""
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            return c.region_sel
        bp = around if around is not None else 0
        text, ok = QInputDialog.getText(
            self.owner, title, "Start-end (or mark a region on the ruler first):",
            text=f"{bp + 1}-{bp + 100}")
        if not ok:
            return None
        try:
            a, b = (int(x.replace(",", "")) for x in text.replace("–", "-").split("-"))
        except ValueError:
            QMessageBox.information(self.owner, title, "Write it as start-end.")
            return None
        length = c.model.length if c.model is not None else max(a, b)
        return max(0, min(a, b) - 1), min(length, max(a, b))

    def _exon_index(self, t, tr) -> int | None:
        bp = getattr(self.canvas, "track_menu_bp", None)
        if bp is not None:
            hit = next((k for k, (s, e) in enumerate(tr.exons) if s <= bp < e), None)
            if hit is not None:
                return hit
        return t.exon

    def new_gene(self) -> None:
        t, m = self.track(), self.canvas.model
        if t is None or m is None:
            return
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            span = c.region_sel                       # a marked region: exactly that
        else:
            # no dialog: a gene of NEW_GENE_BP centred where the mouse is, to be shaped
            # by dragging (rename it from the menu)
            bp = self._here()
            if bp is None:
                return
            half = NEW_GENE_BP // 2
            a = max(0, bp - half)
            span = (a, min(m.length, a + NEW_GENE_BP))
        fetch = self._fetch()
        tid = self.run(lambda: t.doc.new_gene(t.seqid_for(m.ref_id), ".", [span],
                                              fetch=fetch), t)
        self._select(t, tid)

    def new_transcript(self) -> None:
        got = self._gene_target()
        if got is None:
            return
        t, g = got
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            span = c.region_sel                 # a marked region: exactly that
        else:
            span = (g.start, g.end)             # no dialog: the gene's whole span
        fetch = self._fetch()
        tid = self.run(lambda: t.doc.add_transcript(g.id, g.strand, [span],
                                                    label="New transcript", fetch=fetch), t)
        self._select(t, tid)

    def _gene_target(self):
        """(track, gene) the gene commands act on: a gene picked by its bar, or the gene
        of the selected transcript. None after saying what is needed."""
        t = self.track()
        if t is not None and t.genes_sel:
            g = t.doc.genes.get(t.genes_sel[0])
            if g is not None:
                return t, g
        got = t.primary() if t is not None else None
        if got is None:
            QMessageBox.information(self.owner, "Curate",
                                    "Click a gene or a transcript on the editing track first.")
            return None
        return t, got[0]

    def duplicate_gene(self) -> None:
        got = self._gene_target()
        if got is not None:
            t, g = got
            self._select(t, self.run(lambda: t.doc.duplicate_gene(g.id), t))

    def assemble_isoforms(self) -> None:
        """Whole isoforms of the gene from the reads alone (no transcript to start
        from): the paths of a splice graph of the expressed stretches and the well
        supported junctions; the curator ticks the ones to add."""
        got = self._gene_target()
        if got is None:
            return
        t, g = got
        got_tr = t.primary()
        base = got_tr[1] if got_tr is not None and got_tr[0].id == g.id else None
        self._isoform_window(t, g, g, self._iso_make(g, base))

    def _iso_make(self, g, base):
        """``make(tracks)``: every isoform the reads of those tracks point to (the
        card and the window use this one rule, so they always agree). A junction
        that moves one of ``base``'s introns is a fix on its ✕ line, not an isoform."""
        c = self.canvas

        def make(chosen) -> list:
            junctions = c.read_introns(g.start, g.end, only=chosen, strand=g.strand) or {}
            cov = c.depth_profile(g.start, g.end, only=chosen)
            if cov is None:
                return []
            found = flow_candidates(g, junctions, cov, g.start,
                                    _read_chains(c, g, chosen), base)
            if base is not None:
                moves = {(x.start, x.end) for x in gm.review(base, [], junctions,
                                                             set()).suggestions
                         if x.kind == "move"}
                found = [x for x in found if getattr(x, "source", "") == "assembled"
                         or x.junction not in moves]
            return found
        return make

    def _iso_sources(self, g) -> list:
        return [x for x in self.canvas.tracks if x.kind == gt.KIND_ALIGNMENT
                and not x.settings.get("hidden") and x.reads_visible(g.start, g.end)]

    def _iso_compute(self, g, make):
        """``compute(tracks)``: ``make``'s isoforms with their CDS and checks."""
        c = self.canvas
        fetch = self._fetch()

        def compute(chosen) -> list:
            if not chosen:
                return []
            found = make(chosen)
            if fetch is not None:              # the CDS each would get, shown on the track
                for cand in found:
                    best = gm.best_orf(gm.merge_intervals(cand.exons), cand.strand, fetch)
                    cand.cds = best[1] if best is not None else []
            # the checks a clicked transcript gets (splice sites, intron reads, CDS),
            # for the table's Checks column (qian)
            support = c.read_introns(g.start, g.end, strand=g.strand)
            # and the protein checks: an isoform that loses a domain says so
            prot = canvas_protein_hits(c, g.start, g.end)
            doms = canvas_domains(c)
            ids = [x.id for x in g.transcripts]
            for cand in found:
                candidate_checks(cand, fetch, support, prot=prot, domains=doms,
                                 base_ids=ids)
            return found
        return compute

    def card_isoforms(self, t, g, base):
        """The isoforms of the Isoforms window, for the card (worked out once per
        gene, transcript, reads and splice rules); None while no reads are shown
        over the gene."""
        sources = self._iso_sources(g)
        if not sources:
            return None
        left_out = _iso_left_out()
        chosen = [x for x in sources if str(x.path) not in left_out] or sources
        c = self.canvas
        key = (id(t), g.id, getattr(base, "id", None),
               tuple(tuple(x.exons) for x in g.transcripts),
               tuple(str(x.path) for x in chosen), getattr(c, "_tiles_epoch", 0),
               getattr(c, "_reads_epoch", 0), allowed_canonical_sites())
        hit = getattr(self, "_card_iso_cache", None)
        if hit is not None and hit[0] == key:
            return hit[1]
        found = self._iso_compute(g, self._iso_make(g, base))(chosen)
        self._card_iso_cache = (key, found)
        return found

    def add_isoforms(self, t, g, cands) -> None:
        fetch = self._fetch()
        last = None
        for cand in cands:
            note = f"Isoform from reads - {cand.kind} ({cand.reads:,} reads)"
            last = self.run(lambda cand=cand, note=note: t.doc.add_transcript(
                g.id, cand.strand, cand.exons, label="Isoform from reads", fetch=fetch,
                attrs={"Note": note}), t) or last
        self._select(t, last)

    def _isoform_window(self, t, g, named, make) -> None:
        """The review window for isoforms assembled from reads for gene ``g``
        (``make(tracks)`` lists them), with the previews on the track."""
        c = self.canvas
        sources = self._iso_sources(g)
        if not sources:
            QMessageBox.information(
                self.owner, "Predict isoform from reads",
                "No reads are shown over this gene.\n\nLoad a BAM or CRAM track and "
                "zoom in until its reads show, then try again.")
            return
        compute = self._iso_compute(g, make)

        # the mapping tracks ticked last time (by file); none of them here: all
        left_out = _iso_left_out()
        chosen = [x for x in sources if str(x.path) not in left_out] or sources
        found = compute(chosen)
        if not found and len(sources) == 1:
            QMessageBox.information(
                self.owner, "Predict isoform from reads",
                f"The reads show no other isoform of {named.name}.\n\nA new junction "
                f"needs at least {gm.ISOFORM_MIN_READS} reads and "
                f"{gm.ISOFORM_MIN_FRACTION:.0%} of the reads of the gene's strongest "
                "junction.")
            return
        dialog = IsoformDialog(named, found, self.owner, sources=sources, compute=compute,
                               chosen=chosen)

        def show(found) -> None:
            c.set_isoform_preview(t, g.id, found)
            c.set_isoform_ticked(t, dialog.ticked_rows())

        show(found)
        dialog.refound.connect(show)
        dialog.hovered.connect(lambda row: c.set_isoform_current(t, row))
        dialog.ticked.connect(lambda rows: c.set_isoform_ticked(t, rows))
        try:
            ok = dialog.exec() == QDialog.DialogCode.Accepted
        finally:
            c.set_isoform_preview(None)
            if dialog.sources:                 # remembered for the next assembly
                kept = dialog.chosen_sources()
                skip = (left_out - {str(x.path) for x in sources}) | {
                    str(x.path) for x in sources if x not in kept}
                QSettings().setValue(_ISO_SKIP_KEY, sorted(skip))
        if not ok:
            return
        self.add_isoforms(t, g, dialog.chosen())

    def copy_transcript(self) -> None:
        got = self._selected()
        if got is not None:
            t, _g, tr = got
            self._select(t, self.run(lambda: t.doc.copy_transcript(tr.id), t))

    def _select(self, t, tid) -> None:
        if tid:
            t.select(tid)
            self.reveal(t, tid)
            self.canvas.viewport().update()
            self.refresh()

    def reveal(self, t, tid: str) -> None:
        """A new transcript can land in a row below the track's height (a new isoform
        gets a row of its own): then the track opens to show every row here."""
        c = self.canvas
        if c.model is None or t not in c.tracks:
            return
        row = next((r for it, r in t.fetch(c.model.ref_id, 0, c.model.length)
                    if it.info.get("_tid") == tid), None)
        if row is not None and row >= c._shown_rows(t):
            c.expand_here(c.tracks.index(t))

    def rename_transcript(self) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        name, ok = _ask_text(self.owner, "Rename transcript", "Transcript ID:", tr.id)
        if not ok or not name.strip() or name.strip() == tr.id:
            return

        def change() -> None:
            t.doc.rename_transcript(tr.id, name)
            t.selected[0] = gm.clean_id(name)

        self.run(change, t)

    def rename_gene(self) -> None:
        got = self._gene_target()
        if got is None:
            return
        t, g = got
        name, ok = _ask_text(self.owner, "Rename gene", "Gene ID:", g.id)
        if ok and name.strip() and name.strip() != g.id:
            def change() -> None:
                t.doc.rename_gene(g.id, name)
                if t.genes_sel:
                    t.genes_sel = [gm.clean_id(name)]

            self.run(change, t)

    def set_type(self, label: str) -> None:
        got = self._gene_target()
        if got is not None:
            t, g = got
            self.run(lambda: t.doc.set_type(g.id, label), t)

    def match_exon(self, item, which: str) -> None:
        """Apollo's edge matching: the selected exon takes the 5' end, the 3' end or both
        ends of the evidence exon under the right-click."""
        got = self._selected()
        bp = getattr(self.canvas, "track_menu_bp", None)
        if got is None or bp is None:
            return
        t, _g, tr = got
        block = next(((s, e) for s, e, *_q in item.ref_blocks if s <= bp < e), None)
        if block is None or t.exon is None:
            return
        s, e = tr.exons[t.exon]
        five_is_start = tr.strand != "-"
        if which == "both":
            s, e = block
        elif (which == "5") == five_is_start:
            s = block[0]
        else:
            e = block[1]
        fetch = self._fetch()
        self.run(lambda: t.doc.set_exon(
            tr.id, t.exon, s, e, "Match exon to evidence", fetch=fetch), t)

    def toggle_approve(self) -> None:
        """Approve the selected transcript; on an approved one, take it back. It stays
        on the gene (‹ › move on)."""
        got = self._selected()
        if got is None:
            self.refresh()          # a click with nothing to act on: button as it was
            return
        t, g, tr = got
        if self.team.approve_click(t, g, tr):      # a manager confirms (✓✓)
            self.refresh()
            return
        tag = "" if tr.tag == "Approved" else "Approved"
        self.run(lambda: self.team.set_tag(t, tr.id, tag), t)
        self.team.after_approve(t, g.id, tag)

    def confirm_selected(self) -> None:
        """Status > Confirm: a manager confirms a gene a curator approved (✓✓)."""
        got = self._selected()
        if got is not None:
            t, g, tr = got
            if self.team.approve_click(t, g, tr):
                self.refresh()

    def return_selected(self) -> None:
        """Status > Return to the curator…: a manager sends the gene back."""
        if self.team.later_click():
            self.refresh()

    def _raw_checks(self, tr) -> list:
        """The checks' warnings on a transcript (gm.Issue), as a click shows them."""
        try:
            support = self.canvas.read_introns(tr.start, tr.end, strand=tr.strand)
            return gm.check_transcript(tr, self._fetch(), support,
                                       allowed=allowed_canonical_sites(),
                                       te=canvas_te_hits(self.canvas, tr.start, tr.end),
                                       te_share=te_overlap_share(),
                                       prot=canvas_protein_hits(self.canvas, tr.start,
                                                                tr.end),
                                       domains=canvas_domains(self.canvas))
        except Exception:                 # noqa: BLE001 - a Qt handler must not raise
            return []

    def _warnings_of(self, tr) -> list[str]:
        """The transcript's failing checks in short ("Intron 2: no reads")."""
        return [short_issue(i.text, tr) for i in self._raw_checks(tr)]

    def is_problem(self, tr) -> bool:
        """Whether the ✕ Problem button is on: a ✕ warning is left after the
        curator's word (marked by hand, or a check the curator did not clear)."""
        from editbrowser.widgets.gene_review import issue_kind

        return any(issue_kind(i.text) != "minor"
                   for i in gm.with_curator_flag(tr, self._raw_checks(tr)))

    def toggle_weak(self) -> None:
        """The ✕ Problem button (qian 2026-11-23: Unsure and the checks in one).
        Off → on: marked a problem by hand, with a reason (curation_flag=problem).
        On → off: not a problem; the checks' warnings shown now are taken as fine
        (curation_flag=ok, curation_accepted=their keys), so the ✕ goes although
        the checks still see them; a warning that comes later still shows."""
        got = self._selected()
        if got is None:
            self.refresh()
            return
        t, _g, tr = got
        on = not self.is_problem(tr)
        tids = [x for x in t.selected if x in t.doc.tx_gene] or [tr.id]
        why = ""
        if on:
            why, ok = _ask_unsure(self.owner, "; ".join(self._warnings_of(tr)))
            if not ok:
                # Cancel: nothing was marked, so the button goes back as it was (the
                # click had already checked it; qian 2026-11-24)
                self.refresh()
                return
            why = why.strip()
        raws = {tid: self._raw_checks(t.doc.find(tid)[1]) for tid in tids}

        def change(x) -> None:
            for k in (*_OLD_WEAK, WEAK_WITH, gm.FLAG_KEY, gm.FLAG_REASON,
                      gm.FLAG_ACCEPTED):
                x.attrs.pop(k, None)
            if on:
                x.attrs[gm.FLAG_KEY] = "problem"
                if why:
                    x.attrs[gm.FLAG_REASON] = gm.escape(why)
                return
            keys = sorted({gm.issue_key(i) for i in raws.get(x.id, ())})
            if keys:                     # the checks see something: say it is fine
                x.attrs[gm.FLAG_KEY] = "ok"
                x.attrs[gm.FLAG_ACCEPTED] = gm.escape(" ".join(keys))

        label = "Mark as a problem" if on else "Not a problem"

        def edit() -> None:
            for tid in tids:
                t.doc._in_transcript(label, tid, change)
        self.run(edit, t)

    def restore_original(self, gene_id: str) -> None:
        t = self.track()
        if t is not None:
            self.run(lambda: t.doc.restore_original(gene_id), t)

    # several transcripts at once (Shift / Cmd-click in the Curate list) -------------

    def fill_many_menu(self, menu: QMenu, tids: list[str]) -> None:
        """Right-click on several selected rows of the Curate list: their status, then
        copy, bookmark and export them all (qian 2026-12-05)."""
        t = self.track()
        if t is None:
            return
        tids = [x for x in tids if x in t.doc.tx_gene]
        if not tids:
            return
        txs = [t.doc.find(x)[1] for x in tids]
        n = len(tids)
        head = menu.addAction(f"{n:,} selected")
        head.setEnabled(False)
        menu.addSeparator()
        approved = sum(1 for x in txs if x.tag in self.DONE_TAGS)
        act = menu.addAction("Approve", lambda: self.tag_many(tids, "Approved"))
        act.setEnabled(approved < n)
        act = menu.addAction("Take back approval", lambda: self.tag_many(tids, ""))
        act.setEnabled(approved > 0)
        problems = sum(1 for x in txs if is_weak(x))
        act = menu.addAction("Mark as a problem…", lambda: self.problem_many(tids, True))
        act.setEnabled(problems < n)
        menu.addAction("Not a problem", lambda: self.problem_many(tids, False))
        act = menu.addAction("Clear status", lambda: self.clear_many(tids))
        act.setEnabled(any(x.tag or gm.FLAG_KEY in x.attrs for x in txs))
        menu.addSeparator()
        menu.addAction("Copy IDs", lambda: self.copy_ids_many(tids))
        copy = menu.addMenu("Copy sequences")
        for label, kind in (("Genomic", "genomic"), ("cDNA (spliced)", "exon"),
                            ("CDS", "cds"), ("Protein", "protein")):
            copy.addAction(label, lambda k=kind: self.copy_sequence_many(tids, k))
        menu.addAction("Add bookmarks", lambda: self.bookmark_many(tids))
        menu.addAction("Export as GFF3…", lambda: self.export_many(tids))

    def _edit_many(self, t, label: str, tids: list[str], change) -> None:
        """One edit (one Undo) that runs ``change(transcript)`` on every transcript."""
        by_gene: dict[str, set[str]] = {}
        for tid in tids:
            gid = t.doc.tx_gene.get(tid)
            if gid is not None:
                by_gene.setdefault(gid, set()).add(tid)
        if not by_gene:
            return

        def work_on(work) -> None:
            for gid, ids in by_gene.items():
                for x in work[gid].transcripts:
                    if x.id in ids:
                        change(x)
        self.run(lambda: t.doc._edit(label, list(by_gene), work_on), t)

    @staticmethod
    def _plural(n: int, word: str) -> str:
        return f"{n:,} {word}{'' if n == 1 else 's'}"

    def tag_many(self, tids: list[str], tag: str) -> None:
        """Approve (``tag`` "Approved") or take back the approval of all of them."""
        t = self.track()
        if t is None:
            return
        tids = [x for x in tids if x in t.doc.tx_gene and
                (t.doc.find(x)[1].tag in self.DONE_TAGS) != bool(tag)]
        if not tids:
            return
        change = self.team.tag_change(t, tag)
        what = self._plural(len(tids), "transcript")
        self._edit_many(t, f"Approve {what}" if tag else f"Take back approval of {what}",
                        tids, change)
        for gid in dict.fromkeys(t.doc.tx_gene.get(x) for x in tids):
            if gid is not None:
                self.team.after_approve(t, gid, tag)

    def problem_many(self, tids: list[str], on: bool) -> None:
        """Mark all of them a problem (one reason for all), or say none is one: their
        current warnings are taken as fine, as the ✕ Problem button does."""
        t = self.track()
        if t is None:
            return
        tids = [x for x in tids if x in t.doc.tx_gene]
        if not tids:
            return
        why = ""
        if on:
            why, ok = _ask_unsure(self.owner)
            if not ok:
                return
            why = why.strip()
        flags = {}
        if not on:
            for fl in self.review.flags.values():
                for f in fl:
                    flags[f.tid] = f.issues

        def change(x) -> None:
            # warnings taken as fine before stay so (the list's checks leave them out)
            took = set(gm.unescape(x.attrs.get(gm.FLAG_ACCEPTED, "")).split()) \
                if gm.curator_flag(x) == "ok" else set()
            for k in (*_OLD_WEAK, WEAK_WITH, gm.FLAG_KEY, gm.FLAG_REASON,
                      gm.FLAG_ACCEPTED):
                x.attrs.pop(k, None)
            if on:
                x.attrs[gm.FLAG_KEY] = "problem"
                if why:
                    x.attrs[gm.FLAG_REASON] = gm.escape(why)
                return
            keys = sorted(took | {gm.issue_key(i) for i in flags.get(x.id, ())
                                  if not i.text.startswith(gm.MARKED_PROBLEM)})
            if keys:
                x.attrs[gm.FLAG_KEY] = "ok"
                x.attrs[gm.FLAG_ACCEPTED] = gm.escape(" ".join(keys))

        what = self._plural(len(tids), "transcript")
        self._edit_many(t, f"Mark {what} as a problem" if on else
                        f"Not a problem: {what}", tids, change)

    def clear_many(self, tids: list[str]) -> None:
        """Clear status: not approved and no problem mark, for all of them."""
        t = self.track()
        if t is None:
            return
        tids = [x for x in tids if x in t.doc.tx_gene]
        if not tids:
            return
        untag = self.team.tag_change(t, "")

        def change(x) -> None:
            untag(x)
            for k in (*_OLD_WEAK, WEAK_WITH, gm.FLAG_KEY, gm.FLAG_REASON,
                      gm.FLAG_ACCEPTED):
                x.attrs.pop(k, None)
        self._edit_many(t, f"Clear status of {self._plural(len(tids), 'transcript')}",
                        tids, change)
        for gid in dict.fromkeys(t.doc.tx_gene.get(x) for x in tids):
            if gid is not None:
                self.team.after_approve(t, gid, "")

    def copy_ids_many(self, tids: list[str]) -> None:
        QGuiApplication.clipboard().setText("\n".join(tids) + "\n")

    def _fetch_for(self, t, seqid: str):
        """fetch(start, end) on the sequence ``seqid`` of the GFF (any sequence, not
        only the one shown), or None."""
        m = self.canvas.model
        if m is not None and t.seqid_for(m.ref_id) == seqid:
            return self._fetch()
        owner = self.owner
        fai = getattr(owner, "_fai", None) or {}
        path = owner._reference_fasta() if hasattr(owner, "_reference_fasta") else None
        if path is None:
            return None
        ref = seqid if seqid in fai else next(
            (r for r in fai if t.seqid_for(r) == seqid), None)
        entry = fai.get(ref) if ref is not None else None
        if entry is None:
            return None
        return lambda s, e: gt.fetch_sequence(path, entry, max(0, s), max(0, e))

    def copy_sequence_many(self, tids: list[str], kind: str) -> None:
        """All their sequences as one FASTA on the clipboard."""
        t = self.track()
        if t is None:
            return
        out, missing = [], 0
        fetchers: dict = {}
        for tid in tids:
            if tid not in t.doc.tx_gene:
                continue
            g, tr = t.doc.find(tid)
            if g.seqid not in fetchers:
                fetchers[g.seqid] = self._fetch_for(t, g.seqid)
            fetch = fetchers[g.seqid]
            if fetch is None:
                missing += 1
                continue
            try:
                if kind == "genomic":
                    seq = fetch(tr.start, tr.end)
                    seq = gm.reverse_complement(seq) if tr.strand == "-" else seq
                else:
                    seq = tr.protein(fetch) if kind == "protein" else \
                        tr.sequence(fetch, kind)
            except Exception:             # noqa: BLE001 - one bad model, the rest kept
                missing += 1
                continue
            if seq:
                out.append(f">{tr.id}\n{seq}\n")
        QGuiApplication.clipboard().setText("".join(out))
        if missing:
            QMessageBox.information(
                self.owner, "Copy sequences",
                f"Copied {self._plural(len(out), 'sequence')}. "
                f"{self._plural(missing, 'transcript')} had no sequence to copy.")

    def bookmark_many(self, tids: list[str]) -> None:
        """A bookmark for each of them, named after the transcript."""
        from editbrowser.widgets.genome_navigator import BOOKMARK_COLORS, Bookmark

        t = self.track()
        owner = self.owner
        marks = getattr(owner, "_bookmarks", None)
        if t is None or marks is None:
            return
        fai = getattr(owner, "_fai", None) or {}
        have = {(b.chrom, b.start, b.end) for b in marks}
        color = BOOKMARK_COLORS[len(marks) % len(BOOKMARK_COLORS)]
        added = 0
        for tid in tids:
            if tid not in t.doc.tx_gene:
                continue
            g, tr = t.doc.find(tid)
            ref = g.seqid if g.seqid in fai or not fai else next(
                (r for r in fai if t.seqid_for(r) == g.seqid), g.seqid)
            if (ref, tr.start, tr.end) in have:
                continue
            name = tr.name if tr.name != tr.id or tr.name != g.id else g.name
            marks.append(Bookmark(name=name or tr.id, chrom=ref, start=tr.start,
                                  end=tr.end, color=color))
            added += 1
        if added and hasattr(owner, "_nav_bookmarks_changed"):
            owner._nav_bookmarks_changed()

    def export_many(self, tids: list[str]) -> None:
        """Their genes (whole, with all transcripts) as a GFF3 file."""
        t = self.track()
        if t is None:
            return
        gids = list(dict.fromkeys(t.doc.tx_gene[x] for x in tids if x in t.doc.tx_gene))
        if not gids:
            return
        name, _f = QFileDialog.getSaveFileName(
            self.owner, "Export selected genes", f"selected_{len(gids)}_genes.gff3",
            "GFF3 (*.gff3)")
        if not name:
            return
        genes = sorted((t.doc.genes[x] for x in gids if x in t.doc.genes),
                       key=lambda g: (self._rank.get(g.seqid, 1 << 30)
                                      if isinstance(getattr(self, "_rank", None), dict)
                                      else 0, g.seqid, g.start))
        lines = ["##gff-version 3"]
        for g in genes:
            lines += g.raw if g.raw is not None else gm.gene_lines(g)
        try:
            Path(name).write_text("\n".join(lines) + "\n", encoding="utf-8")
        except OSError as exc:
            QMessageBox.warning(self.owner, "Curate", str(exc))

    def go_to_transcript(self, tid: str) -> None:
        t = self.track()
        if t is None or tid not in t.doc.tx_gene:
            return
        g, tr = t.doc.find(tid)
        c = self.canvas
        if not self._show_sequence_of(t, g.seqid):
            self.owner._goto.setText(f"{g.seqid}:{tr.start + 1}-{tr.end}")
            self.owner._go_to()
        pad = max(200, int((tr.end - tr.start) * VIEW_PAD))
        c.show_range(max(0, tr.start - pad), tr.end + pad)
        t.select(tid)
        c.viewport().update()
        self.refresh()

    def jump_edge(self, step: int) -> None:
        """[ and ]: the view centres on the next exon edge of the selected transcript."""
        t = self.track()
        got = t.primary() if t is not None else None
        span = self.canvas.visible_span()
        if got is None or span is None:
            return
        mid = (span[0] + span[1]) // 2
        edges = sorted({x for s, e in got[1].exons for x in (s, e)})
        nxt = [x for x in edges if x > mid + 1] if step > 0 else \
            [x for x in edges if x < mid - 1]
        if nxt:
            self.canvas.show_base(nxt[0] if step > 0 else nxt[-1])

    def jump_transcript(self, step: int) -> None:
        """{ and }: the next transcript along the sequence."""
        t, m = self.track(), self.canvas.model
        if t is None or m is None:
            return
        txs = sorted(((x.start, x.id) for g in t.doc.genes_on(t.seqid_for(m.ref_id))
                      for x in g.transcripts))
        got = t.primary()
        here = (got[1].start, got[1].id) if got else (self._anchor(t), "")
        later = [x for x in txs if x > here] if step > 0 else [x for x in txs if x < here]
        if later:
            self.go_to_transcript((later[0] if step > 0 else later[-1])[1])

    def set_tag(self, tag: str | None = None) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        if tag is None:
            tag, ok = _ask_text(self.owner, "Tag", "Tag:", tr.tag)
            if not ok:
                return
        self.run(lambda: t.doc.set_tag(tr.id, tag.strip()), t)

    def delete_transcript(self) -> None:
        """Delete the selected transcript, or all of them when several are selected."""
        got = self._selected()
        if got is not None:
            t, _g, tr = got
            tids = [x for x in t.selected if x in t.doc.tx_gene] or [tr.id]
            # a gene a manager confirmed loses its last transcript only by a manager
            whole = [gid for gid in {t.doc.tx_gene[x] for x in tids if x in t.doc.tx_gene}
                     if gid in t.doc.genes and
                     all(x.id in tids for x in t.doc.genes[gid].transcripts)]
            stop = self.team.protected(t, whole) if whole else []
            if stop:
                return self.team.say_protected(stop)
            self.run(lambda: t.doc.delete_transcripts(tids), t)

    def delete_gene(self) -> None:
        """Delete the gene, or every selected gene."""
        got = self._gene_target()
        if got is not None:
            t, g = got
            ids = [x for x in t.genes_sel if x in t.doc.genes] or [g.id]
            stop = self.team.protected(t, ids)     # confirmed genes: managers only
            if stop:
                return self.team.say_protected(stop)
            if len(ids) > 20 and QMessageBox.question(
                    self.owner, "Delete genes",
                    f"Delete {len(ids):,} genes at once?\n\nHistory > Undo brings them "
                    "back, and the next Sync shows them in its preview.") \
                    != QMessageBox.StandardButton.Yes:
                return                                  # a slip of the selection
            self.run(lambda: t.doc.delete_genes(ids), t)

    def flip_strand(self) -> None:
        got = self._selected()
        if got is not None:
            t, _g, tr = got
            fetch = self._fetch()
            self.run(lambda: t.doc.flip_strand(tr.id, fetch=fetch), t)

    def add_exon(self) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            span = c.region_sel                  # a marked region: exactly that
        else:
            bp = self._here()
            if bp is None:
                return
            if any(s <= bp < e for s, e in tr.exons):
                QMessageBox.information(self.owner, "Curate",
                                        "There is already an exon here.\n\nRight-click "
                                        "in an intron or outside the transcript.")
                return
            # a short exon at the mouse, kept clear of its neighbours; its edges are
            # then dragged into place
            half = max(5, int(EXON_PX / 2 / max(c.ppb, 1e-9)))
            lo = max([e + 1 for _s, e in tr.exons if e <= bp] + [0])
            hi = min([s - 1 for s, _e in tr.exons if s > bp]
                     + [c.model.length if c.model is not None else bp + half])
            span = (max(lo, bp - half), min(hi, bp + half))
            if span[1] <= span[0]:
                QMessageBox.information(self.owner, "Curate",
                                        "No room for an exon here.")
                return
        fetch = self._fetch()
        self.run(lambda: t.doc.add_exon(tr.id, *span, fetch=fetch), t)
        t.exon = next((k for k, (s, e) in enumerate(t.doc.find(tr.id)[1].exons)
                       if s <= span[0] < e), None)
        c.viewport().update()

    def delete_exon(self) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        k = self._exon_index(t, tr)
        if k is None:
            QMessageBox.information(self.owner, "Curate", "Click an exon first.")
            return
        fetch = self._fetch()
        self.run(lambda: t.doc.delete_exon(tr.id, k, fetch=fetch), t)

    SPLIT_WINDOW = 300     # Split exon here looks this far for its splice sites

    def split_exon(self) -> None:
        """Split the exon, never beyond it. No region marked: an intron near the click,
        within 300 bp (one the reads show first, else the best GT…AG; with neither, a
        short cut at the click to drag). A region marked: the intron is that region,
        its ends moved to splice sites within 50 bp of the region's ends (reads first,
        then GT…AG); with none there, exactly the region."""
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        c = self.canvas
        marked = c.region_sel if c.region_sel is not None and \
            c.region_sel[1] - c.region_sel[0] > 1 else None
        bp = self._here()
        if marked is not None and (bp is None or not marked[0] <= bp < marked[1]):
            bp = (marked[0] + marked[1]) // 2
        fetch = self._fetch()
        if bp is None:
            return
        if fetch is not None:
            w = self.SPLIT_WINDOW
            lo, hi = (marked[0] - w, marked[1] + w) if marked else (bp - w, bp + w)
            reads = c.read_introns(max(0, lo), hi, strand=tr.strand)
            try:
                self.run_quiet(lambda: t.doc.make_intron(
                    tr.id, bp, fetch, min_intron=SPLIT_MIN_INTRON, window=w, reads=reads,
                    span=marked), t)
                t.doc.done[-1].label = "Split exon"
                return
            except gm.EditError:
                pass                    # no splice sites near: a plain cut instead
        a, b = marked if marked is not None else (
            bp, bp + max(1, int(GAP_PX / max(c.ppb, 1e-9))))
        fetch = self._fetch()
        self.run(lambda: t.doc.split_exon(tr.id, a, b, fetch=fetch), t)

    def merge_exons(self) -> None:
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        k = self._exon_index(t, tr)
        if k is None:
            QMessageBox.information(self.owner, "Curate", "Click an exon first.")
            return
        fetch = self._fetch()
        self.run(lambda: t.doc.merge_exons(tr.id, k, fetch=fetch), t)

    IMPROVE_WINDOW = 50     # Improve intron looks this far from each current end

    def _intron_index(self, t, tr) -> int | None:
        """Intron under the click, or the one after the selected exon (before it if
        that exon is the last)."""
        bp = getattr(self.canvas, "track_menu_bp", None)
        if bp is not None:
            for k, (s, e) in enumerate(tr.introns()):
                if s <= bp < e:
                    return k
        k = self._exon_index(t, tr)
        if k is None:
            return None
        if k < len(tr.exons) - 1:
            return k
        return k - 1 if k > 0 else None

    def improve_intron(self) -> None:
        """Move the intron under the click (or after the selected exon) to strong
        nearby evidence — same idea as Split exon: reads first, else the best
        GT…AG within 50 bp of each end."""
        got = self._selected()
        if got is None:
            return
        t, _g, tr = got
        k = self._intron_index(t, tr)
        if k is None:
            QMessageBox.information(self.owner, "Curate",
                                    "Click an intron or an exon next to one first.")
            return
        fetch = self._fetch()
        if fetch is None:
            QMessageBox.information(self.owner, "Curate",
                                    "The reference sequence is not available.")
            return
        a, b = tr.introns()[k]
        w = self.IMPROVE_WINDOW
        reads = self.canvas.read_introns(max(0, a - w), b + w, strand=tr.strand)
        self.run(lambda: t.doc.improve_intron(
            tr.id, k, fetch, reads=reads, edge_window=w), t)

    def predict_cds(self) -> None:
        got = self._selected()
        fetch = self._fetch()
        if got is None:
            return
        if fetch is None:
            QMessageBox.information(self.owner, "Curate",
                                    "The reference sequence is not available.")
            return
        t, _g, tr = got
        self.run(lambda: t.doc.predict_cds(tr.id, fetch), t)

    def show_orfs(self) -> None:
        """The ORFs of the selected transcript (its spliced sequence, on its strand)
        drawn under it, longest first, the ORF thick on the transcript's exons. A
        click anywhere else hides them; a double click on one makes it the CDS."""
        got = self._selected()
        if got is None:
            return
        fetch = self._fetch()
        if fetch is None:
            QMessageBox.information(self.owner, "Show ORFs",
                                    "The reference sequence is not available.")
            return
        t, g, tr = got
        orfs = gm.transcript_orfs(tr, fetch, gm.ORF_MIN_AA)
        if not orfs:
            QMessageBox.information(
                self.owner, "Show ORFs",
                f"No ORF of at least {gm.ORF_MIN_AA} codons (ATG … stop) in the "
                f"spliced sequence of {tr.name or tr.id}.")
            return
        now = gm.merge_intervals(tr.cds) if tr.cds else None
        cands = []
        for k, (strand, cds, aa, done, frame) in enumerate(orfs):
            # only the ORF itself (RepeatViewer's look): the bars show at a glance
            # how long each one is
            c = gm.IsoformCandidate("ORF", "ORF", list(cds), 0, tr.id, strand,
                                    cds=list(cds))
            bits = [f"{aa:,} aa"]
            if tr.strand not in ("+", "-"):
                bits.append(f"{strand} strand")
            if not done:
                bits.append("no stop")
            if now is not None and strand == tr.strand and gm.merge_intervals(cds) == now:
                bits.append("the CDS now")
            c.title = f"ORF{k + 1}: " + "; ".join(bits)
            cands.append(c)
        self.hide_orfs()
        self.panel._fix_preview = None          # the previews are the ORFs now
        self.canvas.set_isoform_preview(t, g.id, cands)
        self.canvas.set_isoform_ticked(t, set(range(len(cands))))
        self._orfs = (t, tr.id, cands)
        if self._orf_watch is None:
            self._orf_watch = _OrfWatch(self)
            self.canvas.viewport().installEventFilter(self._orf_watch)

    def hide_orfs(self) -> None:
        """Take the ORFs off the track (not another preview shown since)."""
        shown, self._orfs = self._orfs, None
        if shown is None:
            return
        t, _tid, cands = shown
        mine = {id(c) for c in cands}
        if any(id(c) in mine for cs in getattr(t, "previews", {}).values() for c in cs):
            self.canvas.set_isoform_preview(None)

    def _orf_hit(self, event):
        """The ORF row under the mouse: its index, or None."""
        t = self._orfs[0]
        c = self.canvas
        found = c.track_items_at(QPointF(event.position()))
        if not found or found[0] >= len(c.tracks) or c.tracks[found[0]] is not t:
            return None
        for it in found[1]:
            k = it.info.get("_preview")
            if isinstance(k, int) and 0 <= k < len(self._orfs[2]):
                return k
        return None

    def _orf_mouse(self, event) -> bool:
        """A press on the track while ORFs show (True: the press is used here)."""
        if self._orfs is None:
            return False
        k = self._orf_hit(event)
        if k is None:
            self.hide_orfs()                     # a click anywhere else
            return False
        if event.button() != Qt.MouseButton.LeftButton:
            return False
        if event.type() == QEvent.Type.MouseButtonDblClick:
            self.use_orf(k)
        return True                              # a click on an ORF changes nothing

    def use_orf(self, k: int) -> None:
        """ORF ``k`` of those shown becomes the transcript's CDS (undoable)."""
        if self._orfs is None or not 0 <= k < len(self._orfs[2]):
            return
        t, tid, cands = self._orfs
        c = cands[k]
        self.hide_orfs()

        def change(tr) -> None:
            tr.strand = c.strand
            tr.cds = list(c.cds)
            tr.cds_phase = 0
            tr.kind = "mRNA"

        self.run(lambda: t.doc._in_transcript("Set CDS from ORF", tid, change), t)

    def set_cds_bound(self, which: str) -> None:
        got = self._selected()
        bp = self._here()
        if got is not None and bp is not None:
            t, _g, tr = got
            self.run(lambda: t.doc.set_cds_bound(tr.id, bp, which), t)

    def clear_cds(self) -> None:
        got = self._selected()
        if got is not None:
            t, _g, tr = got
            self.run(lambda: t.doc.clear_cds(tr.id), t)

    def split_transcript(self) -> None:
        got = self._selected()
        bp = self._here()
        if got is not None and bp is not None:
            t, _g, tr = got
            self.run(lambda: t.doc.split_transcript(tr.id, bp), t)

    def merge_transcripts(self) -> None:
        t = self.track()
        if t is not None:
            self.run(lambda: t.doc.merge_transcripts(list(t.selected)), t)

    def merge_genes(self) -> None:
        t = self.track()
        if t is not None:
            genes = list(t.genes_sel) or [t.doc.tx_gene[x] for x in t.selected]
            self.run(lambda: t.doc.merge_genes(genes), t)

    def copy_sequence(self, kind: str) -> None:
        got = self._selected()
        fetch = self._fetch()
        if got is None or fetch is None:
            return
        _t, _g, tr = got
        if kind == "genomic":
            seq = fetch(tr.start, tr.end)
            seq = gm.reverse_complement(seq) if tr.strand == "-" else seq
        else:
            seq = tr.protein(fetch) if kind == "protein" else tr.sequence(fetch, kind)
        QGuiApplication.clipboard().setText(f">{tr.id}\n{seq}\n")

    def copy_track_item_sequence(self, item, kind: str) -> None:
        """Clipboard FASTA for a normal GFF/BED feature (same kinds as Copy sequence)."""
        fetch = self._fetch()
        if fetch is None or item is None:
            return
        name = item.name or item.info.get("ID") or item.info.get("_tid") or "feature"
        if kind == "genomic":
            seq = fetch(item.start, item.end)
            seq = gm.reverse_complement(seq) if item.strand == "-" else seq
        else:
            parts = ([(s, e) for s, e in item.thick] if kind in ("cds", "protein")
                     else [(s, e) for s, e, *_q in (item.blocks or [])])
            if not parts and kind in ("cds", "protein"):
                return
            if not parts:
                parts = [(item.start, item.end)]
            seq = "".join(fetch(s, e) for s, e in sorted(parts))
            seq = gm.reverse_complement(seq) if item.strand == "-" else seq
            if kind == "protein":
                seq = gm.translate(seq)
        QGuiApplication.clipboard().setText(f">{name}\n{seq}\n")

    def _add_get_sequence_menu(self, menu: QMenu, item) -> None:
        """Copy sequence submenu on a normal GFF feature (mirrors the editing track)."""
        copy = menu.addMenu("Copy sequence")
        copy.addAction("Genomic",
                       lambda: self.copy_track_item_sequence(item, "genomic"))
        # Gene bars have no exons; transcripts get the same four options as editing
        if item.blocks or item.thick:
            for label, kind in (("cDNA (spliced)", "exon"), ("CDS", "cds"),
                                ("Protein", "protein")):
                copy.addAction(label,
                               lambda k=kind: self.copy_track_item_sequence(item, k))

    def _seq_rank(self, t) -> dict:
        """Sequence -> its place in the genome (the order of the sequence list), for
        stepping from one sequence to the next."""
        names = [str(self.owner._contig.itemData(i)) for i in range(self.owner._contig.count())] \
            if hasattr(self.owner, "_contig") else []
        rank = {n: i for i, n in enumerate(names)}
        out = {}
        for k, s in enumerate(t.doc.seqids()):
            r = rank.get(s)
            if r is None and names:
                m = gt.match_chrom(names, s)
                r = rank.get(m) if m else None
            out[s] = r if r is not None else len(names) + k
        return out

    def _gene_order(self, t) -> list:
        """Every gene of the track along the genome, sequence by sequence."""
        key = (id(t), id(t.doc), t.revision)
        if getattr(self, "_order_key", None) != key:
            rank = self._seq_rank(t)
            seqs = sorted(t.doc.seqids(), key=lambda s: rank.get(s, 1 << 30))
            self._order = [g for s in seqs for g in t.doc.genes_on(s)]
            self._order_index = {g.id: i for i, g in enumerate(self._order)}
            self._order_keys = [(rank.get(g.seqid, 1 << 30), g.start) for g in self._order]
            self._rank = rank
            self._order_key = key
            self._queues = {}
        return self._order

    def scope_genes(self, t) -> set[str] | None:
        """The genes of the chosen Where (my region, a block); None: everywhere."""
        scope = self.panel.list.scope()
        if t is None or not scope or not self.team.team_on(t):
            return None
        key = (id(t), t.revision, scope, id(getattr(self.team, "_claims", None)))
        if getattr(self, "_scope_memo", (None,))[0] != key:
            self._scope_memo = (key, self.team.mode_genes(t, scope))
        return self._scope_memo[1]

    def _queue(self, t, mode: str) -> list[int]:
        """Places in ``_gene_order`` of the genes ‹ › step through."""
        order = self._gene_order(t)
        scope = self.panel.list.scope() if self.team.team_on(t) else ""
        key = (mode, self.review.version if mode == "check" else
               t.revision if _is_team_mode(mode) or mode in WEAK_MODES else 0,
               len(self.canvas.tracks) if mode == "weak_new" else 0,
               scope, t.revision if scope else 0)
        got = self._queues.get(key)
        if got is None:
            if mode == "check":
                flagged = self.review.flags
                got = [i for i, g in enumerate(order) if g.id in flagged]
            elif mode == "open":
                done = ("Approved", "Finished")
                got = [i for i, g in enumerate(order)
                       if any(x.tag not in done for x in g.transcripts)]
            elif mode == "review":
                got = [i for i, g in enumerate(order)
                       if any(x.tag == "Needs review" for x in g.transcripts)]
            elif mode == "weak":
                got = [i for i, g in enumerate(order)
                       if any(is_weak(x) for x in g.transcripts)]
            elif mode == "weak_new":
                from editbrowser.widgets import team_live as tl

                now = set(tl.evidence_names(self.canvas))
                got = [i for i, g in enumerate(order)
                       if any(weak_new_rna(x, now) for x in g.transcripts)]
            elif _is_team_mode(mode):
                keep = self.team.mode_genes(t, mode)
                got = [i for i, g in enumerate(order) if g.id in keep]
            else:
                got = list(range(len(order)))
            where = self.scope_genes(t)
            if where is not None:
                got = [i for i in got if order[i].id in where]
            self._queues = {k: v for k, v in self._queues.items() if k[0] != mode}
            self._queues[key] = got
        return got

    def _current_place(self, t) -> float | None:
        """Where stepping starts: the selected gene, else the middle of the view."""
        order = self._gene_order(t)
        gid = t.genes_sel[0] if t.genes_sel else (t.primary()[0].id if t.primary() else None)
        if gid in self._order_index:
            return float(self._order_index[gid])
        m = self.canvas.model
        span = self.canvas.visible_span() if m is not None else None
        if m is None or span is None or not order:
            return None
        from bisect import bisect_left

        here = (self._rank.get(t.seqid_for(m.ref_id), -1), (span[0] + span[1]) // 2)
        return bisect_left(self._order_keys, here) - 0.5

    def step_queue(self, step: int, mode: str | None = None) -> bool:
        """‹ / ›: the previous or next gene of the list chosen in the panel (all genes,
        the ones to check, the ones not approved), across sequences."""
        from bisect import bisect_left, bisect_right

        t = self.track()
        if t is None:
            return False
        mode = mode or self.panel.mode()
        if mode == "check":
            self.review.schedule()
            self.review.finish_now()
            from editbrowser.widgets import gene_review as _gr

            if _gr.worst_first():                # the list's order, worst first
                ids = list(dict.fromkeys(t.doc.tx_gene[f.tid] for f in self.review.ordered()
                                         if f.tid in t.doc.tx_gene))
                got = t.primary()
                cur = got[0].id if got is not None else None
                k = ids.index(cur) + step if cur in ids else (0 if step > 0 else len(ids) - 1)
                if not ids or not 0 <= k < len(ids):
                    self.panel.list.count.setText("No more genes with problems" if step > 0
                                                  else "This is the first")
                    return False
                gid = ids[k]
                flags = sorted(self.review.flags.get(gid) or [], key=lambda f: -_gr.severity(f))
                self._show_gene(t, t.doc.genes[gid], flags[0].tid if flags else None)
                return True
        order = self._gene_order(t)
        queue = self._queue(t, mode)
        here = self._current_place(t)
        if here is None:
            k = 0 if step > 0 else len(queue) - 1
        elif step > 0:
            k = bisect_right(queue, here)
        else:
            k = bisect_left(queue, here) - 1
        if not queue or not 0 <= k < len(queue):
            last = {"check": "with problems", "open": "not approved",
                    "review": "to review"}.get(mode, "")
            self.panel.list.count.setText(
                ("No more genes" + (" " + last if last else "")) if step > 0
                else "This is the first")
            return False
        g = order[queue[k]]
        tid = None
        if mode == "check":
            flags = self.review.flags.get(g.id) or []
            tid = flags[0].tid if flags else None
        elif mode == "open":
            tid = next((x.id for x in g.transcripts
                        if x.tag not in ("Approved", "Finished")), None)
        elif mode == "review":
            tid = next((x.id for x in g.transcripts if x.tag == "Needs review"), None)
        self._show_gene(t, g, tid)
        return True

    def update_position(self) -> None:
        """The count over the list: "3 of 120 genes to fix" when the selected gene is
        in the list shown, else "120 genes to fix"."""
        t = self.track()
        p = self.panel
        if t is None:
            p.list.set_count("")
            return
        mode = p.mode()
        if mode == "check" and self.review.busy:
            pct = 100 * self.review.done // max(1, self.review.total)
            p.list.set_count(f"Checking… {pct}%")
            return
        queue = self._queue(t, mode)
        here = self._current_place(t)
        n = len(queue)
        noun = "genes" + ("" if mode == "all" else " " + _show_noun(mode)) \
            + (_scope_noun(p.list.scope()) if self.team.team_on(t) else "")
        if n == 1:
            noun = noun.replace("genes", "gene").replace("need ", "needs ")
        if here is not None and here == int(here):
            from bisect import bisect_left

            k = bisect_left(queue, int(here))
            if k < n and queue[k] == int(here):
                p.list.set_count(f"{k + 1:,} / {n:,}", f"{k + 1:,} of {n:,} {noun}")
                return
        p.list.set_count(f"{n:,}", f"{n:,} {noun}" if n else f"No {noun}")

    DONE_TAGS = ("Approved", "Finished")

    def progress_counts(self, t=None) -> dict:
        """Genes checked (every transcript Approved or Finished) out of all, who did
        them (the curator stamped on the gene), and the count the team started from."""
        t = t or self.track()
        if t is None:
            return {}
        key = (id(t.doc), t.revision)
        got = self._progress.get(key) if hasattr(self, "_progress") else None
        if got is None:
            done, by = 0, {}
            for g in t.doc.genes.values():
                if g.transcripts and all(x.tag in self.DONE_TAGS for x in g.transcripts):
                    done += 1
                    who = gm.unescape(g.attrs.get("last_curator", "")) or "no name"
                    by[who] = by.get(who, 0) + 1
            got = {"done": done, "total": len(t.doc.genes), "by": by}
            self._progress = {key: got}
        out = dict(got)
        start = self.team.start_count(t) if hasattr(self, "team") else None
        if start:
            out["start"] = start
            out["confirmed"] = self.team.confirmed_count(t)
        return out

    def update_progress(self) -> None:
        p = self.panel
        got = self.progress_counts()
        if not got:
            p.progress.set_counts(0, 0)
            p.progress.setVisible(False)
            return
        p.progress.setVisible(True)
        p.progress.set_counts(got["done"], got["total"], got.get("confirmed"))
        lines = [p.progress.text,
                 "A gene counts as checked when each of its transcripts is Approved "
                 "(or Finished). Click to step through the genes left."]
        if got.get("confirmed") is not None:
            lines.append(f"{got['confirmed']:,} are confirmed by a manager: those make "
                         "the team's official result.")
        if got.get("start"):
            lines.append(f"The team started with {got['start']:,} genes; "
                         f"there are {got['total']:,} now.")
        if got["by"]:
            lines.append("Checked by: " + ", ".join(
                f"{who} {n:,}" for who, n in sorted(got["by"].items(),
                                                    key=lambda kv: -kv[1])))
        p.hints.bind(p.progress, *lines)

    def check_picked(self, tid: str) -> None:
        """A gene to fix: go there, and let › continue down the To fix list."""
        self.panel.set_queue("check")
        self.go_to_transcript(tid)

    def recheck(self) -> None:
        self.review._key = None
        self.review.schedule()

    def _show_sequence_of(self, t, seqid: str) -> bool:
        """Bring the gene's sequence on screen (another chromosome / scaffold)."""
        c = self.canvas
        if c.model is not None and t.seqid_for(c.model.ref_id) == seqid:
            return True
        owner = self.owner
        names = [str(owner._contig.itemData(i)) for i in range(owner._contig.count())]
        name = seqid if seqid in names else gt.match_chrom(names, seqid)
        if not name:
            return False
        owner._contig.setCurrentIndex(names.index(name))
        return c.model is not None and t.seqid_for(c.model.ref_id) == seqid

    def _show_gene(self, t, g, tid: str | None = None) -> None:
        if not self._show_sequence_of(t, g.seqid):
            return
        tid = tid or g.transcripts[0].id
        tr = next((x for x in g.transcripts if x.id == tid), g.transcripts[0])
        a, b = (g.start, g.end) if tid == g.transcripts[0].id else (tr.start, tr.end)
        pad = max(200, int((b - a) * VIEW_PAD))
        self.canvas.show_range(max(0, a - pad), b + pad)
        t.select(tr.id)
        self.canvas.viewport().update()
        self.refresh()

    def _go_to_gene(self, t, g) -> None:
        self._show_gene(t, g)

    def _anchor(self, t) -> int:
        got = t.primary()
        if got is not None:
            return got[0].start
        span = self.canvas.visible_span()
        return span[0] if span else 0

    def next_gene(self, step: int = 1) -> None:
        self.step_queue(step, "all")

    def next_problem(self) -> None:
        """The next gene with something to look at, on any sequence."""
        self.step_queue(1, "check")

    # outside programs and sharing

    def _view_range(self) -> tuple[int, int] | None:
        c = self.canvas
        if c.region_sel is not None and c.region_sel[1] - c.region_sel[0] > 1:
            return c.region_sel
        return c.visible_span() if c.model is not None else None

    def paste_annotation(self) -> None:
        t = self.track()
        if t is None:
            return
        dialog = TextDialog("Paste GFF3 / GTF", "Gene models to add to the track:", self.owner)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            tids = self.run(lambda: t.doc.import_genes(dialog.text.toPlainText()), t)
            if tids:
                self._select(t, tids[0])

    def export_region(self) -> None:
        """The gene models of the view or the marked region, as a GFF3 to share."""
        t, m, span = self.track(), self.canvas.model, self._view_range()
        if t is None or m is None or span is None:
            return
        name, _f = QFileDialog.getSaveFileName(
            self.owner, "Export this region", f"{m.ref_id}_{span[0] + 1}-{span[1]}.gff3",
            "GFF3 (*.gff3)")
        if name:
            try:
                Path(name).write_text(t.doc.region_text(t.seqid_for(m.ref_id), *span),
                                      encoding="utf-8")
            except OSError as exc:
                QMessageBox.warning(self.owner, "Curate", str(exc))

    def add_evidence(self, item, as_isoform: bool) -> None:
        """A read or feature of another track as a transcript of the curated track."""
        t, m = self.track(), self.canvas.model
        if t is None or m is None:
            return
        blocks = gm.blocks_of(item)
        strand = item.strand if item.strand in ("+", "-") else "."
        got = t.primary()
        if as_isoform and got is not None:
            fetch = self._fetch()
            tid = self.run(lambda: t.doc.add_transcript(got[0].id, strand, blocks,
                                                        label="Transcript from evidence",
                                                        fetch=fetch), t)
        else:
            fetch = self._fetch()
            tid = self.run(lambda: t.doc.new_gene(t.seqid_for(m.ref_id), strand, blocks,
                                                  fetch=fetch,
                                                  label="Gene from evidence"), t)
        self._select(t, tid)

    # menus --------------------------------------------------------------------

    def export_proteins(self, path=None) -> Path | None:
        """Curation › Export › Export proteins…: the edit track's proteins as FASTA."""
        from editbrowser.backends import protein_domains

        t = self.track()
        if t is None:
            return None
        if path is None:
            start = str(Path(t.path).with_suffix("")) + ".proteins.fa"
            name, _f = QFileDialog.getSaveFileName(self.owner, "Export proteins", start,
                                                   "FASTA (*.fa *.faa *.fasta)")
            if not name:
                return None
            path = Path(name)
        from editbrowser.widgets.busco_run import fetch_of  # every sequence

        text, n = protein_domains.proteins_fasta(t.doc, self._fetch(), fetch_of(self, t))
        try:
            Path(path).write_text(text)
        except OSError as exc:
            QMessageBox.warning(self.owner, "Export proteins", f"Could not save it.\n\n{exc}")
            return None
        if path is not None and not getattr(self, "_quiet", False):
            QMessageBox.information(
                self.owner, "Export proteins",
                f"{n:,} proteins written to {Path(path).name}.")
        return Path(path)

    def check_busco(self, path=None, wait: bool = False):
        """Run BUSCO on the editing track (widgets/busco_run.py)."""
        from editbrowser.widgets import busco_run

        return busco_run.check_busco(self, path, wait=wait)

    def open_busco(self):
        """Tools › BUSCO…: the BUSCO window."""
        from editbrowser.widgets import busco_run

        return busco_run.open_window(self)

    def _make_actions(self) -> None:
        def act(key: str, text: str, slot, *keys) -> None:
            a = QAction(text, self.owner)
            a.triggered.connect(lambda _on=False: slot())
            if keys:
                a.setShortcuts([QKeySequence(k) for k in keys])
                a.setShortcutContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
                self.owner.addAction(a)
            self.actions[key] = a

        std = QKeySequence.StandardKey
        act("undo", "Undo", self.undo, std.Undo, "Alt+Z")
        act("redo", "Redo", self.redo, std.Redo)
        act("save", "Save curated annotation", lambda: self.save_all(tell=True), std.Save)
        act("save_as", "Export curated annotation…", self.save_as)
        act("next", "Next gene", self.next_gene, "Alt+J")
        act("prev", "Previous gene", lambda: self.next_gene(-1), "Alt+Shift+J")
        # "Next gene to look at" (Alt+K) is gone (qian 2026-11-25)
        act("new_gene", "New gene here", self.new_gene, "Alt+G")
        act("new", "New transcript in this gene", self.new_transcript, "Alt+N")
        act("copy", "Duplicate transcript", self.copy_transcript, "Alt+C")
        act("dup_gene", "Duplicate gene", self.duplicate_gene, "Alt+Shift+C")
        act("assemble", "Predict isoform from reads…", self.assemble_isoforms, "Alt+Shift+I")
        act("rename", "Rename transcript…", self.rename_transcript, "Alt+R")
        act("rename_gene", "Rename gene…", self.rename_gene)
        act("approve", "Approve", self.toggle_approve, "Alt+A")
        act("weak", "Problem…", self.toggle_weak, "Alt+U")
        act("confirm", "Confirm", self.confirm_selected)
        act("return", "Return to the curator…", self.return_selected)
        act("edge_next", "Next exon edge", lambda: self.jump_edge(1), "]")
        act("edge_prev", "Previous exon edge", lambda: self.jump_edge(-1), "[")
        act("tx_next", "Next transcript", lambda: self.jump_transcript(1), "}")
        act("tx_prev", "Previous transcript", lambda: self.jump_transcript(-1), "{")
        act("flip", "Switch strand", self.flip_strand)
        act("delete", "Delete transcript", self.delete_transcript, "Del")
        act("delete_gene", "Delete gene", self.delete_gene)
        act("split_t", "Split into two genes here", self.split_transcript)
        act("merge_t", "Merge selected transcripts", self.merge_transcripts)
        act("merge_g", "Put selected in one gene", self.merge_genes)
        act("add_exon", "Add exon here", self.add_exon, "Alt+X")
        act("del_exon", "Delete exon", self.delete_exon, "Alt+D")
        act("split_e", "Split exon here", self.split_exon, "Alt+I")
        act("merge_e", "Merge exon with the next", self.merge_exons)
        act("improve_i", "Improve intron", self.improve_intron, "Alt+Shift+N")
        act("predict", "Predict CDS (longest ORF)", self.predict_cds, "Alt+P")
        act("orfs", "Show ORFs", self.show_orfs, "Alt+O")
        act("cds_start", "CDS starts here", lambda: self.set_cds_bound("start"))
        act("cds_stop", "CDS ends here", lambda: self.set_cds_bound("stop"))
        act("cds_clear", "Remove CDS", self.clear_cds)
        act("paste", "Paste GFF3 / GTF…", self.paste_annotation)
        act("export", "Export this region…", self.export_region)
        self._update_actions()

    def _update_actions(self) -> None:
        t = self.track()
        doc = t.doc if t is not None else None
        picked = bool(t and t.selected)
        gene = bool(t and (t.selected or t.genes_sel))
        two = bool(t and len(t.selected) > 1)
        two_genes = bool(t and (len(t.genes_sel) > 1 or len(
            {t.doc.tx_gene.get(x) for x in t.selected}) > 1))
        a = self.actions
        undo = doc.done[-1].label if doc and doc.done else ""
        redo = doc.undone[-1].label if doc and doc.undone else ""
        # just Undo / Redo in the menus (qian 2026-12-14); the step is in the hover card
        a["undo"].setText("Undo")
        a["redo"].setText("Redo")
        a["undo"].setToolTip(f"Undo {undo}" if undo else "Nothing to undo")
        a["redo"].setToolTip(f"Redo {redo}" if redo else "Nothing to redo")
        a["undo"].setEnabled(bool(undo))
        a["redo"].setEnabled(bool(redo))
        a["save"].setEnabled(bool(doc and doc.unsaved))
        for key in ("save_as", "next", "prev", "new_gene",
                    "paste", "export"):
            a[key].setEnabled(doc is not None)
        for key in ("edge_next", "edge_prev", "approve", "weak"):
            a[key].setEnabled(picked)
        a["weak"].setCheckable(True)
        a["approve"].setCheckable(True)
        got = t.primary() if picked else None
        a["weak"].setChecked(bool(got and self.is_problem(got[1])))
        a["approve"].setChecked(bool(got and got[1].tag in self.DONE_TAGS))
        team = getattr(self, "team", None)
        in_team, can_confirm, can_return = team.confirm_state(t, got) \
            if team is not None else (False, False, False)
        a["confirm"].setVisible(in_team)
        a["confirm"].setEnabled(can_confirm)
        a["return"].setVisible(can_return)
        for key in ("tx_next", "tx_prev"):
            a[key].setEnabled(doc is not None)
        for key in ("copy", "rename", "flip", "delete", "split_t", "add_exon",
                    "del_exon",
                    "split_e", "merge_e", "improve_i", "predict", "orfs", "cds_start",
                    "cds_stop",
                    "cds_clear"):
            a[key].setEnabled(picked)
        for key in ("new", "dup_gene", "rename_gene", "delete_gene", "assemble"):
            a[key].setEnabled(gene)
        a["merge_t"].setEnabled(two)
        n_tx = len(t.selected) if t else 0
        a["delete"].setText(f"Delete {n_tx} transcripts" if n_tx > 1 else "Delete transcript")
        n_g = len(t.genes_sel) if t else 0
        a["delete_gene"].setText(f"Delete {n_g} genes" if n_g > 1 else "Delete gene")
        a["merge_g"].setEnabled(two_genes)

    _proxy = False      # True while a right-click menu is filled

    def _add(self, menu: QMenu, *keys: str) -> None:
        """The commands into a menu. The window's Curation menu gets the actions themselves
        (their shortcuts work there); a right-click menu gets plain copies that run them,
        so its submenus hold actions of their own (on macOS an action that is also in
        the native menu bar may not show in a pop-up submenu)."""
        from PySide6.QtGui import QKeySequence as _K

        for k in keys:
            if not k:
                menu.addSeparator()
                continue
            a = self.actions[k]
            if not self._proxy:
                menu.addAction(a)
                continue
            keys_text = a.shortcut().toString(_K.SequenceFormat.NativeText)
            b = menu.addAction(f"{a.text()}\t{keys_text}" if keys_text else a.text())
            b.setEnabled(a.isEnabled())
            b.setVisible(a.isVisible())
            if a.isCheckable():
                b.setCheckable(True)
                b.setChecked(a.isChecked())
            b.setToolTip(a.toolTip())
            b.triggered.connect(lambda _on=False, a=a: a.trigger())

    def _fill_commands(self, menu: QMenu) -> None:
        """The edits (Duplicate transcript / gene, the status and Next / Previous gene
        are once each in the Curation menu: qian 2026-11-29; the Information editor
        is gone: qian 2026-12-13)."""
        exon = menu.addMenu("Exon")
        self._add(exon, "add_exon", "del_exon", "split_e", "merge_e", "improve_i")
        cds = menu.addMenu("CDS")
        self._add(cds, "predict", "orfs", "", "cds_start", "cds_stop", "cds_clear")
        tr = menu.addMenu("Transcript")
        self._add(tr, "new", "copy", "rename", "flip", "", "split_t", "merge_t",
                  "", "delete")
        gene = menu.addMenu("Gene")
        self._add(gene, "new_gene", "assemble", "dup_gene", "rename_gene", "merge_g", "", "delete_gene")
        self._types_menu(gene)
        copy = menu.addMenu("Copy sequence")
        for label, kind in (("Genomic", "genomic"), ("cDNA (spliced)", "exon"),
                            ("CDS", "cds"), ("Protein", "protein")):
            copy.addAction(label, lambda k=kind: self.copy_sequence(k))
        self._add(menu, "", "paste")

    def _types_menu(self, menu: QMenu) -> None:
        """Change annotation type: the gene's type and its transcripts', ticked as now."""
        kinds = menu.addMenu("Change annotation type")
        t = self.track()
        got = None
        if t is not None:
            got = t.doc.genes.get(t.genes_sel[0]) if t.genes_sel else (
                t.primary()[0] if t.primary() else None)
        now = None
        if got is not None and got.transcripts:
            now = next((x[0] for x in gm.ANNOTATION_TYPES if x[1] == got.kind
                        and x[2] == got.transcripts[0].kind), None)
        for label, *_rest in gm.ANNOTATION_TYPES:
            act = kinds.addAction(label, lambda n=label: self.set_type(n))
            act.setCheckable(True)
            act.setChecked(label == now)
        kinds.setEnabled(got is not None)

    def _status_menu(self, menu: QMenu) -> None:
        self._status_entries(menu.addMenu("Status"))

    def _status_entries(self, tags: QMenu) -> None:
        """Approve and Unsure (both may be on), in a team Confirm (grey but
        for a manager on a gene a curator approved) and Return…, then Clear status.
        (Finished, TBD, Needs review and Other… are gone: qian 2026-11-23.)"""
        self._update_actions()
        self._add(tags, "approve", "weak", "confirm", "return", "")
        tags.addAction("Clear status", lambda: self.set_tag(""))

    def _go_menu(self, menu: QMenu) -> None:
        go = menu.addMenu("Go to")
        self._add(go, "edge_prev", "edge_next", "", "tx_prev", "tx_next", "", "prev", "next")

    def _fill_gene_menu(self, menu: QMenu) -> None:
        """Right-click on a gene's bar: what one does to a gene."""
        self._add(menu, "new", "assemble", "dup_gene", "rename_gene", "merge_g")
        self._types_menu(menu)
        menu.addSeparator()
        menu.addAction("Get genomic sequence", lambda: self.copy_gene_sequence())
        self._add(menu, "", "prev", "next")
        self._add(menu, "", "delete_gene")

    def _fill_transcript_menu(self, menu: QMenu) -> None:
        """Right-click on a transcript: what one does to a transcript."""
        self._add(menu, "copy", "assemble")
        # Exon and CDS commands straight in the menu, under a heading each (no submenus)
        menu.addSection("Exon")
        self._add(menu, "add_exon", "del_exon", "split_e", "merge_e", "improve_i")
        menu.addSection("CDS")
        self._add(menu, "predict", "orfs", "cds_start", "cds_stop", "cds_clear")
        menu.addSection("Transcript")
        self._add(menu, "rename", "flip", "split_t", "merge_t")
        self._types_menu(menu)
        self._status_menu(menu)
        copy = menu.addMenu("Copy sequence")
        for label, kind in (("Genomic", "genomic"), ("cDNA (spliced)", "exon"),
                            ("CDS", "cds"), ("Protein", "protein")):
            copy.addAction(label, lambda k=kind: self.copy_sequence(k))
        self._add(menu, "", "prev", "next")
        self._add(menu, "", "delete")

    def copy_gene_sequence(self) -> None:
        got = self._gene_target()
        fetch = self._fetch()
        if got is None or fetch is None:
            return
        _t, g = got
        seq = fetch(g.start, g.end)
        seq = gm.reverse_complement(seq) if g.strand == "-" else seq
        QGuiApplication.clipboard().setText(f">{g.id}\n{seq}\n")

    def fill_menu(self, menu: QMenu) -> None:
        """The Curation menu of the window (Genes and Curation merged, then put in
        groups, qian 2026-11-29): what is used most at the top (undo, the gene's
        status, Next / Previous), the edits (Exon, CDS, Transcript, Gene, Copy
        sequence; never hidden in an Edit submenu, qian 2026-11-30), then This gene,
        Checks, Save, Export and Team. The actions keep their shortcuts in a submenu too."""
        self.canvas.track_menu_bp = None
        self._update_actions()
        menu.clear()
        team = getattr(self, "team", None)
        in_team = False
        if team is not None:
            try:
                in_team = team.state()["repo"] is not None
            except Exception:  # noqa: BLE001 - only the export entries depend on it
                in_team = False
        # the way in: which annotation track to curate (Undo / Redo are in Edit,
        # the team in its own Team menu: qian 2026-12-13, plan "Menus and side panel")
        self._edit_models_menu(menu.addMenu("Edit gene models"))
        menu.addSeparator()
        if team is not None:
            team.fill_curation(menu, part="status")
        else:
            self._status_entries(menu)
        self._add(menu, "", "next", "prev")
        go = menu.addMenu("Go to")
        self._add(go, "edge_prev", "edge_next", "", "tx_prev", "tx_next")
        menu.addSeparator()
        self._fill_commands(menu)       # in the menu itself, not under Edit (qian 11-30)
        self._selection_entries(menu)   # Details…, Restore to original (were right-click only)
        menu.addSeparator()
        # the gene's comment and history in the menu itself (qian 2026-11-30: no
        # This gene submenu, no Exons and history)
        if team is not None:
            team.fill_curation(menu, part="notes")
            self._history_models_entry(menu, team)
        self.panel.fill_menu_entries(menu)
        menu.addSeparator()
        self._add(menu, "save")
        out = menu.addMenu("Export")
        if in_team:
            team.fill_curation(out, part="export")    # the one export of the whole
        else:
            self._add(out, "save_as")
        self._add(out, "export")
        out.addSeparator()
        self.panel.fill_export_entries(out)

    def _edit_models_menu(self, menu: QMenu) -> None:
        """Curate › Edit gene models: the annotation tracks that can be curated (the
        one being edited ticked), as each track's own menu offers."""
        menu.setToolTipsVisible(True)
        from editbrowser.widgets.common import menu_name

        n = 0
        for i, t in enumerate(self.canvas.tracks):
            # long names shortened in the middle, full name on hover (qian 2026-12-14)
            if _is_editable(t):
                act = menu.addAction(menu_name(menu, t.name))
                act.setToolTip(t.name)
                act.setCheckable(True)
                act.setChecked(True)
                act.setEnabled(False)
                n += 1
            elif t.kind == gt.KIND_ANNOTATION and gm.can_edit(t.path) and _web_ok(t):
                menu.addAction(menu_name(menu, t.name),
                               lambda i=i: self.start_editing(i)).setToolTip(t.name)
                n += 1
        if not n:
            menu.addAction("No annotation track (add a GFF3 or GTF)").setEnabled(False)

    def _selected_item(self):
        """(track index, the drawn item) of the selected transcript, or None."""
        t = self.track()
        got = t.primary() if t is not None else None
        if got is None or t not in self.canvas.tracks:
            return None
        g, tx = got
        m = self.canvas.model
        if m is None:
            return None
        try:
            for it, _row in t.fetch(m.ref_id, max(0, g.start - 1), g.end + 1):
                if it.info.get("_tid") == tx.id:
                    return self.canvas.tracks.index(t), it
        except Exception:  # noqa: BLE001 - no item: no Details
            return None
        return None

    def _selection_entries(self, menu: QMenu) -> None:
        """Details… and Restore to original of the selected gene, as on its right-click."""
        t = self.track()
        got = self._selected_item()
        menu.addSeparator()
        act = menu.addAction("Details…", lambda: self._details(*got) if got else None)
        act.setEnabled(got is not None)
        gid = None
        if t is not None:
            gid = t.genes_sel[0] if t.genes_sel else (
                t.primary()[0].id if t.primary() else None)
        act = menu.addAction("Restore to original",
                             lambda g=gid: self.restore_original(g) if g else None)
        act.setEnabled(bool(gid and t.doc.gene_history(gid)))
        act.setToolTip("The gene and its transcripts as the annotation had them")

    def _history_models_entry(self, menu: QMenu, team) -> None:
        """Show / Hide history models of the selected gene (qian 2026-11-30: in the
        Curation menu too, not only on the right-click); in a team."""
        t = self.track()
        got = t.primary() if t is not None else None
        gid = (t.genes_sel[0] if t.genes_sel else got[0].id if got else None) \
            if t is not None else None
        showing = bool(gid) and gid in t.__dict__.get("history_models", {})
        act = menu.addAction("Hide history models" if showing else "Show history models",
                             lambda: team.toggle_history_models(t, gid) if gid else None)
        act.setToolTip("The gene's earlier versions drawn under it in grey, each named "
                       "by its date and curator")
        act.setEnabled(bool(gid) and team.repo(t) is not None)

    def fill_track_entries(self, menu: QMenu, i: int) -> None:
        """The entries of a track's own menu."""
        t = self.canvas.tracks[i]
        if _is_editable(t):
            self._add(menu, "save", "")
        elif t.kind == gt.KIND_ANNOTATION and gm.can_edit(t.path) and _web_ok(t):
            menu.addAction("Edit gene models", lambda: self.start_editing(i))
            menu.addSeparator()
        self.team.fill_track_entries(menu, t)      # RNA tracks: Use for gene checks

    def fill_context_menu(self, menu: QMenu, i: int) -> bool:
        """A right-click in a track body. On a curated track the gene commands, with the
        track's own menu under them (True: the menu is complete); on another track, a
        read or feature with a curated track open can become a transcript."""
        self._proxy = True
        try:
            return self._fill_context_menu(menu, i)
        finally:
            self._proxy = False

    def _fill_context_menu(self, menu: QMenu, i: int) -> bool:
        c = self.canvas
        t = c.tracks[i]
        pos = getattr(c, "track_menu_pos", None)
        if getattr(c, "track_menu_bp", None) is None or pos is None:
            return False
        found = c.track_items_at(pos)
        hits = found[1] if found is not None else []
        if _is_editable(t):
            it = hits[0] if hits else None
            on_gene = it is not None and "_gid" in it.info
            if on_gene:
                if it.info["_gid"] not in t.genes_sel:
                    t.select_gene(it.info["_gid"])
            elif it is not None:
                tid = it.info.get("_tid")
                if tid is None and "_history" in it.info:
                    # an earlier version of the gene (Team: Show history models)
                    self.team.fill_history_menu(menu, t, it)
                    return True
                if tid is None:
                    return False               # a predicted isoform: no commands
                if tid not in t.selected:
                    exon = next((k for k, (s, e, _q) in enumerate(it.blocks)
                                 if s <= c.track_menu_bp < e), None)
                    t.select(tid, exon=exon)
            c.viewport().update()
            self.refresh()
            self._update_actions()
            if it is not None:
                menu.addAction("Details…", lambda: self._details(i, it))
                gid = it.info["_gid"] if on_gene else it.info.get("Parent")
                act = menu.addAction("Restore to original",
                                     lambda g=gid: self.restore_original(g))
                changed = bool(gid and t.doc.gene_history(gid))
                act.setEnabled(changed)
                act.setToolTip("The gene and its transcripts as the annotation had them "
                               "(a gene added since is removed)" if changed
                               else "Not changed since the annotation was opened")
                if gid and self.team.repo(t) is not None:
                    showing = gid in t.__dict__.get("history_models", {})
                    menu.addAction("Hide history models" if showing
                                   else "Show history models",
                                   lambda g=gid: self.team.toggle_history_models(t, g))
                self.team.fill_comment_entries(menu, t, gid)
                from editbrowser.widgets.synteny_view import fill_copy_menu

                fill_copy_menu(self, menu, t, it)     # two genomes linked: to the other
                menu.addSeparator()
            if on_gene:
                self._fill_gene_menu(menu)
            elif it is not None:
                self._fill_transcript_menu(menu)
            else:
                # empty space: what starts something new here
                self._add(menu, "new_gene", "", "paste")
                self._add(menu, "", "prev", "next")
            menu.addSeparator()
            self.team.fill_block_menu(menu, t)        # in a team: the block here
            self.owner._fill_track_menu(menu.addMenu("Track"), i)
            return True
        if t.kind == gt.KIND_ANNOTATION and hits:
            # another GFF: copy its gene into the edit track; a team block: comment
            self.team.fill_copy_entries(menu, t, hits[0])
            from editbrowser.widgets.synteny_view import fill_copy_menu

            fill_copy_menu(self, menu, t, hits[0])   # two genomes linked: to the other
            # Same Copy sequence as the editing track (genomic / cDNA / CDS / protein)
            self._add_get_sequence_menu(menu, hits[0])
            menu.addSeparator()
        # Reads / alignments can seed a new gene; a normal GFF is not offered as
        # "New gene from …" (Edit gene models is the way into curation).
        if hits and self.tracks() and t.kind != gt.KIND_ANNOTATION:
            it = hits[0]
            label = it.name or "this"
            menu.addAction(f"New gene from {label}", lambda: self.add_evidence(it, False))
            got = self.track().primary()
            if got is not None:
                menu.addAction(f"Add {label} to {got[0].name}",
                               lambda: self.add_evidence(it, True))
                on_block = any(s <= c.track_menu_bp < e for s, e, *_q in it.ref_blocks)
                if self.track().exon is not None and on_block:
                    match = menu.addMenu("Selected exon takes this exon's")
                    match.addAction("5′ end", lambda: self.match_exon(it, "5"))
                    match.addAction("3′ end", lambda: self.match_exon(it, "3"))
                    match.addAction("Both ends", lambda: self.match_exon(it, "both"))
            menu.addSeparator()
        return False

    def _details(self, i: int, item) -> None:
        from PySide6.QtGui import QCursor

        self.owner._show_track_item(i, item, QCursor.pos())
