"""Help menu windows: "Shortcuts" and "Colours, symbols and checks" (qian 2026-11-20;
the gene checks joined the colours 2026-12-14).

Both share one frame: a title with a search box on the right, a list of sections on
the left (a click scrolls there; scrolling moves the highlight) and rounded cards of
rows on the right. Shortcuts are drawn as key caps in the system's own notation
(⌘ ⌥ ⇧ on macOS, Ctrl / Alt / Shift elsewhere).

``SHORTCUTS`` lists every key and mouse gesture the app handles. It is kept in step
with the code by tests/test_help_dialogs.py, which scans the sources for shortcuts
(QAction / QShortcut keys and the key handlers of the tracks) and fails when one is
missing here.

The colour window reads its colours when it is built and again on every switch of
its scheme buttons: the scheme colours from ``editbrowser.ui.palette`` (Classic or
Colour-blind safe; the one in use is marked), the fixed read colours from
``alignment_style`` and the gene strand colours from the Display settings of the view
in front, so it always shows what is drawn."""

from __future__ import annotations

import sys

from PySide6.QtCore import QPointF, QRectF, QSize, Qt, QTimer, Signal
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetrics,
    QIcon,
    QKeySequence,
    QLinearGradient,
    QPainter,
    QPainterPath,
    QPen,
)
from PySide6.QtWidgets import (
    QButtonGroup,
    QDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QVBoxLayout,
    QWidget,
)

MAC = sys.platform == "darwin"

# --------------------------------------------------------------------------- data

# A shortcut is written portably: "Ctrl+Shift+E" (Ctrl is ⌘ on macOS, as in Qt),
# "std:Undo" for a QKeySequence.StandardKey, and the mouse words below. Several ways
# to do the same thing go in one tuple and show with "or" between them.
MOUSE_WORDS = {
    "Click": "Click", "Double-click": "Double-click", "Right-click": "Right-click",
    "Drag": "Drag", "Wheel": "Wheel", "Scroll": "Scroll", "Pinch": "Pinch",
    "Swipe": "Two-finger swipe", "Hold": "Hold",
}

# (section, when it works, [(what it does, (shortcut, …)), …])
# Sections follow the menu bar and the side tabs (qian 2026-12-14: easy to explore):
# keys first, the most used at the top; mouse actions in their own sections.
SHORTCUTS: list[tuple[str, str, list[tuple[str, tuple[str, ...]]]]] = [
    ("File", "Open, save and close", [
        ("Open genome…", ("std:Open",)),
        ("New tab", ("Ctrl+T",)),
        ("Open from the web…", ("Ctrl+Shift+O",)),
        ("Open copied web addresses (outside a text box)", ("std:Paste",)),
        ("Save session as…", ("std:SaveAs",)),
        ("Export image…", ("Ctrl+Shift+E",)),
        ("Close tab (the last tab closes the window)", ("std:Close",)),
        ("Close window", ("Ctrl+Shift+W",)),
    ]),
    ("Edit and find", "Undo, find and go to", [
        ("Undo", ("std:Undo", "Alt+Z")),
        ("Redo", ("std:Redo",)),
        ("Find a gene, ID or note", ("Ctrl+F",)),
        ("Find a sequence of bases", ("Ctrl+Shift+F",)),
        ("Go to a position, range or gene", ("Ctrl+L",)),
    ]),
    ("View", "Zoom, back and forward, the window", [
        ("Zoom in", ("std:ZoomIn", "Ctrl+=")),
        ("Zoom out", ("std:ZoomOut",)),
        ("Back to the previous view", ("Ctrl+[", "std:Back")),
        ("Forward to the next view", ("Ctrl+]", "std:Forward")),
        ("Split: the genome again on a new side", ("Ctrl+\\",)),
    ]),
    ("Side panel", "Its tabs, top to bottom", [
        ("Hide or show the side panel", ("Ctrl+0",)),
        ("Browse tab", ("Ctrl+1",)),
        ("Bookmarks tab", ("Ctrl+2",)),
        ("Curate tab", ("Ctrl+3",)),
        ("Team tab", ("Ctrl+4",)),
        ("Find tab", ("Ctrl+5",)),
        ("Display tab", ("Ctrl+6",)),
        ("Sessions tab", ("Ctrl+7",)),
        ("Fold the panel to its tabs, or open it (the tab in front)", ("Click",)),
        ("Next or previous tab (over the tabs)", ("Wheel",)),
    ]),
    ("Mouse on the tracks", "Zoom and move with the mouse or trackpad", [
        *([("Zoom in and out at the mouse", ("Wheel", "Pinch")),
           ("Zoom with a trackpad or a sideways wheel", ("Shift+Scroll", "Ctrl+Scroll")),
           ("Move along the sequence", ("Alt+Wheel", "Swipe"))] if MAC else
          [("Zoom in and out at the mouse", ("Ctrl+Wheel", "Pinch")),
           ("Scroll the tracks up and down", ("Wheel",)),
           ("Move along the sequence", ("Shift+Wheel", "Swipe"))]),
        ("Zoom in 2× around a spot", ("Double-click",)),
        ("Zoom to the bases (on the ruler)", ("Double-click",)),
        ("Back to the previous view, or zoom out (on the ruler)",
         ("Right-click", "Shift+Click")),
    ]),
    ("Regions and bookmarks", "Over the tracks", [
        ("Bookmark this view, or the marked region", ("B",)),
        ("Show a position line; drag to mark a region", ("Hold+S+Drag",)),
        ("Zoom to the marked region", ("S", "Return")),
        ("Clear the marked region or selection", ("Esc",)),
    ]),
    ("Tracks", "On the track names", [
        ("Track menu", ("Right-click",)),
        ("Select a track", ("Click",)),
        ("Add a track to the selection", ("Ctrl+Click",)),
        ("Select a range of tracks", ("Shift+Click",)),
        ("Move the selected tracks", ("Drag",)),
        ("Remove the selected tracks", ("Delete", "Backspace")),
        ("Fit the name column (on its edge)", ("Double-click",)),
    ]),
    # one Curate section (the two gene editing sections joined, qian 2026-12-14),
    # in the order of the Curate menu: step, mark, exon, CDS, transcript, gene, mouse
    ("Curate", "With an annotation track being edited", [
        ("Next gene", ("Alt+J",)),
        ("Previous gene", ("Alt+Shift+J",)),
        ("Next transcript", ("}",)),
        ("Previous transcript", ("{",)),
        ("Next exon edge", ("]",)),
        ("Previous exon edge", ("[",)),
        ("Approve", ("Alt+A",)),
        ("Problem…", ("Alt+U",)),
        ("Save curated annotation", ("std:Save",)),
        ("Add exon here", ("Alt+X",)),
        ("Delete exon", ("Alt+D",)),
        ("Split exon here", ("Alt+I",)),
        ("Improve intron", ("Alt+Shift+N",)),
        ("Predict CDS (longest ORF)", ("Alt+P",)),
        ("Show ORFs", ("Alt+O",)),
        ("New transcript in this gene", ("Alt+N",)),
        ("Duplicate transcript", ("Alt+C",)),
        ("Rename transcript…", ("Alt+R",)),
        ("Delete transcript", ("Del",)),
        ("New gene here", ("Alt+G",)),
        ("Duplicate gene", ("Alt+Shift+C",)),
        ("Predict isoform from reads…", ("Alt+Shift+I",)),
    ]),
    ("Curate with the mouse", "On the editing track and the Curate card", [
        ("Move an exon edge", ("Alt+Drag", "Ctrl+Drag")),
        ("Move an edge freely (no snapping)", ("Alt+Shift+Drag",)),
        ("Another track's model: put it in place of the transcript", ("Double-click",)),
        ("Another track's model: add it as an isoform", ("Alt+Double-click",)),
    ]),
    ("Lists and pop-ups", "Side panel lists and cards", [
        ("Tick a run of rows the same way", ("Shift+Click",)),
        ("Add a session to the selection", ("Ctrl+Click",)),
        ("Remove the selected sessions from the list", ("Delete", "Backspace")),
        ("Clear the selection, or close a pop-up card", ("Esc",)),
    ]),
    ("Help and settings", "Anywhere in the window", [
        ("Keyboard shortcuts (this window)", ("Ctrl+/",)),
        ("Settings", ("Ctrl+,",)),
    ]),
]

_MAC_MODS = {"Meta": "⌃", "Alt": "⌥", "Shift": "⇧", "Ctrl": "⌘"}
_MAC_ORDER = ("Meta", "Alt", "Shift", "Ctrl")         # ⌃ ⌥ ⇧ ⌘, Apple's order
_PC_ORDER = ("Ctrl", "Meta", "Alt", "Shift")
_KEY_NAMES_MAC = {"Return": "↩", "Esc": "esc", "Del": "⌦", "Delete": "⌫", "Backspace": "⌫",
                  "Left": "←", "Right": "→", "Up": "↑", "Down": "↓", "Space": "Space"}
_KEY_NAMES_PC = {"Del": "Delete", "Return": "Enter", "Left": "←", "Right": "→",
                 "Up": "↑", "Down": "↓"}


def _std_portable(name: str) -> str:
    key = getattr(QKeySequence.StandardKey, name, None)
    if key is None:
        return ""
    binds = QKeySequence.keyBindings(key)
    return binds[0].toString(QKeySequence.SequenceFormat.PortableText) if binds else ""


def _split(text: str) -> list[str]:
    """'Ctrl+Shift+E' → ['Ctrl', 'Shift', 'E']; 'Ctrl++' keeps its '+' key."""
    if text.endswith("++"):
        return [p for p in text[:-2].split("+") if p] + ["+"]
    return [p for p in text.split("+") if p] or [text]


def caps_for(shortcut: str, mac: bool | None = None) -> list[tuple[str, str]]:
    """The key caps of one shortcut: [(label, kind)], kind 'key' or 'mouse'.
    Empty when the platform has no binding (a standard key unbound here)."""
    mac = MAC if mac is None else mac
    if shortcut.startswith("std:"):
        shortcut = _std_portable(shortcut[4:])
        if not shortcut:
            return []
    parts = _split(shortcut)
    mods = [p for p in parts if p in _MAC_MODS]
    rest = [p for p in parts if p not in _MAC_MODS]
    order = _MAC_ORDER if mac else _PC_ORDER
    out: list[tuple[str, str]] = []
    for m in sorted(mods, key=order.index):
        out.append((_MAC_MODS[m] if mac else {"Meta": "Win"}.get(m, m), "key"))
    for r in rest:
        if r in MOUSE_WORDS:
            out.append((MOUSE_WORDS[r], "mouse"))
        else:
            names = _KEY_NAMES_MAC if mac else _KEY_NAMES_PC
            out.append((names.get(r, r.upper() if len(r) == 1 else r), "key"))
    return out


def shortcut_text(shortcut: str, mac: bool | None = None) -> str:
    """Plain text of a shortcut (searching and tests): '⇧⌘E' or 'Ctrl+Shift+E'."""
    mac = MAC if mac is None else mac
    caps = caps_for(shortcut, mac)
    if mac:
        mods = "".join(c for c, k in caps if c in _MAC_MODS.values())
        rest = " ".join(c for c, k in caps if c not in _MAC_MODS.values())
        return mods + rest
    return "+".join(c for c, _k in caps)


# ------------------------------------------------------------------------ look


def _colors(w: QWidget) -> dict[str, QColor]:
    pal = w.palette()
    win = pal.color(pal.ColorRole.Window)
    base = pal.color(pal.ColorRole.Base)
    text = pal.color(pal.ColorRole.WindowText)
    dark = win.lightness() < 128
    return {
        "dark": dark,
        "win": win,
        "base": base,
        "text": text,
        "muted": QColor("#9aa3ad" if dark else "#6b7480"),
        "edge": QColor("#3a3f47" if dark else "#dfe2e7"),
        "hair": QColor("#33373e" if dark else "#eceef1"),
        "cap": QColor("#3b4048" if dark else "#ffffff"),
        "cap_edge": QColor("#555b64" if dark else "#c9ced6"),
        "cap_shadow": QColor("#1f2227" if dark else "#b4bac3"),
        "mouse": QColor("#2e333a" if dark else "#eef1f5"),
        "pill": QColor("#454b54" if dark else "#dde1e7"),
        "side": win.lighter(108) if dark else win.darker(102),
    }


def _px_font(w: QWidget, px: float, weight: QFont.Weight = QFont.Weight.Normal) -> QFont:
    f = QFont(w.font())
    f.setPixelSize(int(round(px)))
    f.setWeight(weight)
    return f


class KeyCaps(QWidget):
    """One or more shortcuts as key caps: ⌘ ⇧ E   or   ⌥ Z."""

    GAP = 4
    CAP_H = 22

    def __init__(self, shortcuts: tuple[str, ...], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.groups = [c for c in (caps_for(s) for s in shortcuts) if c]
        # the same keys twice (a standard key equal to the one written out): once
        seen, uniq = set(), []
        for g in self.groups:
            k = tuple(g)
            if k not in seen:
                seen.add(k)
                uniq.append(g)
        self.groups = uniq
        self._font = _px_font(self, 12, QFont.Weight.Medium)
        self._small = _px_font(self, 11)
        self.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)

    def _cap_w(self, label: str, kind: str) -> float:
        fm = QFontMetrics(self._font if kind == "key" else self._small)
        return max(float(self.CAP_H), fm.horizontalAdvance(label) + (14 if kind == "key" else 16))

    def _layout(self) -> list[tuple[str, str, float, float]]:
        items: list[tuple[str, str, float, float]] = []
        x = 0.0
        fm_or = QFontMetrics(self._small)
        for gi, g in enumerate(self.groups):
            if gi:
                w = fm_or.horizontalAdvance("or") + 12
                items.append(("or", "or", x, w))
                x += w
            for ci, (label, kind) in enumerate(g):
                if ci and (kind == "mouse" or g[ci - 1][1] == "mouse" or not MAC):
                    w = fm_or.horizontalAdvance("+") + 6
                    items.append(("+", "plus", x, w))
                    x += w
                elif ci:
                    x += 3
                w = self._cap_w(label, kind)
                items.append((label, kind, x, w))
                x += w
        return items

    def sizeHint(self) -> QSize:  # noqa: N802
        items = self._layout()
        w = items[-1][2] + items[-1][3] if items else 0
        return QSize(int(w) + 2, self.CAP_H + 3)

    def paintEvent(self, _e) -> None:  # noqa: N802
        c = _colors(self)
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        h = float(self.CAP_H)
        for label, kind, x, w in self._layout():
            r = QRectF(x + 0.5, 0.5, w - 1, h - 1)
            if kind in ("or", "plus"):
                p.setFont(self._small)
                p.setPen(c["muted"])
                p.drawText(QRectF(x, 0, w, h), Qt.AlignmentFlag.AlignCenter, label)
                continue
            if kind == "key":
                # a key: white cap, grey edge, a deeper edge underneath
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(c["cap_shadow"])
                p.drawRoundedRect(r.translated(0, 1.5), 5, 5)
                p.setPen(QPen(c["cap_edge"], 1))
                p.setBrush(c["cap"])
                p.drawRoundedRect(r, 5, 5)
                p.setFont(self._font)
                p.setPen(c["text"])
            else:
                # a mouse gesture: a flat, light pill
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(c["mouse"])
                p.drawRoundedRect(r, h / 2, h / 2)
                p.setFont(self._small)
                p.setPen(c["muted"].darker(130) if not c["dark"] else c["text"])
            p.drawText(r, Qt.AlignmentFlag.AlignCenter, label)
        p.end()


class _Row(QWidget):
    """A row of a card: draws the hairline above it (not above the first one shown)."""

    def __init__(self, search: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.search = search.lower()
        self.line = False

    def paintEvent(self, _e) -> None:  # noqa: N802
        if self.line:
            p = QPainter(self)
            p.setPen(QPen(_colors(self)["hair"], 1))
            p.drawLine(QPointF(14, 0.5), QPointF(self.width() - 14, 0.5))
            p.end()


class _Card(QFrame):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.lay = QVBoxLayout(self)
        self.lay.setContentsMargins(0, 2, 0, 2)
        self.lay.setSpacing(0)
        self.rows: list[_Row] = []

    def add(self, row: _Row) -> None:
        self.rows.append(row)
        self.lay.addWidget(row)

    def paintEvent(self, _e) -> None:  # noqa: N802
        c = _colors(self)
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.setPen(QPen(c["edge"], 1))
        p.setBrush(c["base"])
        p.drawRoundedRect(QRectF(self.rect()).adjusted(0.5, 0.5, -0.5, -0.5), 10, 10)
        p.end()

    def refresh_lines(self) -> int:
        n = 0
        for r in self.rows:
            if not r.isHidden():
                r.line = n > 0
                n += 1
                r.update()
        return n


class _Section(QWidget):
    def __init__(self, title: str, note: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.title = title
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(6)
        head = QHBoxLayout()
        head.setContentsMargins(4, 0, 4, 0)
        t = QLabel(title, self)
        t.setFont(_px_font(self, 14, QFont.Weight.DemiBold))
        head.addWidget(t)
        head.addStretch(1)
        if note:
            n = QLabel(note, self)
            n.setFont(_px_font(self, 11))
            n.setStyleSheet(f"color: {_colors(self)['muted'].name()};")
            head.addWidget(n)
        lay.addLayout(head)
        self.card = _Card(self)
        lay.addWidget(self.card)

    def filter(self, words: list[str]) -> bool:
        any_on = False
        for r in self.card.rows:
            hay = r.search + " " + self.title.lower()
            on = all(w in hay for w in words)
            r.setHidden(not on)
            any_on = any_on or on
        self.setHidden(not any_on)
        self.card.refresh_lines()
        return any_on


def _search_icon(color: QColor) -> QIcon:
    from PySide6.QtGui import QPixmap

    pm = QPixmap(32, 32)
    pm.fill(Qt.GlobalColor.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    pen = QPen(color, 3.0)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    p.setPen(pen)
    p.drawEllipse(QRectF(7, 7, 13, 13))
    p.drawLine(QPointF(18.5, 18.5), QPointF(25, 25))
    p.end()
    return QIcon(pm)


class HelpWindow(QDialog):
    """The frame both Help windows share."""

    def __init__(self, title: str, subtitle: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.setModal(False)
        self.setSizeGripEnabled(True)
        c = _colors(self)
        self.sections: list[_Section] = []

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        # header: title + subtitle, the search box on the right
        header = QWidget(self)
        header.setObjectName("helpHeader")
        hl = QHBoxLayout(header)
        hl.setContentsMargins(22, 18, 22, 14)
        hl.setSpacing(16)
        titles = QVBoxLayout()
        titles.setSpacing(2)
        t = QLabel(title, header)
        t.setFont(_px_font(self, 20, QFont.Weight.DemiBold))
        titles.addWidget(t)
        self.subtitle = QLabel(subtitle, header)
        self.subtitle.setFont(_px_font(self, 12))
        self.subtitle.setStyleSheet(f"color: {c['muted'].name()};")
        titles.addWidget(self.subtitle)
        hl.addLayout(titles, 1)
        self.search = QLineEdit(header)
        self.search.setObjectName("helpSearch")
        self.search.setPlaceholderText("Search")
        self.search.setClearButtonEnabled(True)
        self.search.addAction(_search_icon(c["muted"]), QLineEdit.ActionPosition.LeadingPosition)
        self.search.setFixedWidth(240)
        self.search.setFixedHeight(30)
        self.search.setStyleSheet(
            f"QLineEdit#helpSearch {{ border: 1px solid {c['edge'].name()};"
            f" border-radius: 15px; padding: 0 10px 0 4px; background: {c['base'].name()};"
            f" font-size: 13px; }}"
            f"QLineEdit#helpSearch:focus {{ border-color: {c['cap_edge'].darker(115).name()}; }}")
        self.search.textChanged.connect(self._filter)
        hl.addWidget(self.search, 0, Qt.AlignmentFlag.AlignTop)
        outer.addWidget(header)

        line = QFrame(self)
        line.setFixedHeight(1)
        line.setStyleSheet(f"background: {c['edge'].name()};")
        outer.addWidget(line)

        body = QHBoxLayout()
        body.setContentsMargins(0, 0, 0, 0)
        body.setSpacing(0)
        # the sections, on the left
        self.nav = QListWidget(self)
        self.nav.setObjectName("helpNav")
        self.nav.setFixedWidth(212)
        self.nav.setFrameShape(QFrame.Shape.NoFrame)
        self.nav.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.nav.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.nav.setStyleSheet(
            f"QListWidget#helpNav {{ background: {c['side'].name()}; padding: 12px 10px;"
            f" outline: 0; font-size: 13px; }}"
            f"QListWidget#helpNav::item {{ padding: 6px 10px; border-radius: 6px;"
            f" color: {c['text'].name()}; margin: 1px 0; }}"
            f"QListWidget#helpNav::item:hover {{ background: {c['hair'].name()}; }}"
            f"QListWidget#helpNav::item:selected {{ background: {c['pill'].name()};"
            f" color: {c['text'].name()}; font-weight: 600; }}")
        self.nav.currentRowChanged.connect(self._go_to)
        body.addWidget(self.nav)
        # the cards, on the right
        self.scroll = QScrollArea(self)
        self.scroll.setObjectName("helpScroll")
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QFrame.Shape.NoFrame)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.page = QWidget(self.scroll)
        self.page.setObjectName("helpPage")
        self.page.setStyleSheet(f"QWidget#helpPage {{ background: {c['win'].name()}; }}")
        self.page_lay = QVBoxLayout(self.page)
        self.page_lay.setContentsMargins(22, 18, 22, 22)
        self.page_lay.setSpacing(22)
        self.empty = QLabel("Nothing matches your search.", self.page)
        self.empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.empty.setStyleSheet(f"color: {c['muted'].name()}; font-size: 13px;")
        self.empty.setHidden(True)
        self.page_lay.addWidget(self.empty)
        self.page_lay.addStretch(1)
        self.scroll.setWidget(self.page)
        self.scroll.verticalScrollBar().valueChanged.connect(self._sync_nav)
        body.addWidget(self.scroll, 1)
        outer.addLayout(body, 1)

        # footer: a note on the left, Close on the right (light grey, no blue)
        foot = QHBoxLayout()
        foot.setContentsMargins(22, 10, 16, 12)
        self.footer = QLabel("", self)
        self.footer.setWordWrap(True)
        self.footer.setFont(_px_font(self, 11))
        self.footer.setStyleSheet(f"color: {c['muted'].name()};")
        foot.addWidget(self.footer, 1)
        close = QPushButton("Close", self)
        close.setObjectName("helpClose")
        close.setAutoDefault(False)
        # as low as the Comment window's and the side panel's Sessions New / Save /
        # Load buttons (qian: 28 px was too tall)
        from editbrowser.widgets import rail_style as rs
        from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

        close.setFont(rs.small_font(self))
        close.setFixedHeight(RAIL_FIELD_H + 2)
        close.setMinimumWidth(72)
        close.setCursor(Qt.CursorShape.PointingHandCursor)
        close.setStyleSheet(_button_qss("helpClose", c).replace("border-radius: 6px",
                                                                "border-radius: 5px"))
        close.clicked.connect(self.close)
        foot.addWidget(close)
        top_line = QFrame(self)
        top_line.setFixedHeight(1)
        top_line.setStyleSheet(f"background: {c['edge'].name()};")
        outer.addWidget(top_line)
        outer.addLayout(foot)
        self._jumping = False

    # sections --------------------------------------------------------------

    def add_section(self, title: str, note: str = "") -> _Section:
        s = _Section(title, note, self.page)
        self.page_lay.insertWidget(self.page_lay.count() - 2, s)
        self.sections.append(s)
        QListWidgetItem(title, self.nav)
        if self.nav.currentRow() < 0:
            self.nav.blockSignals(True)
            self.nav.setCurrentRow(0)
            self.nav.blockSignals(False)
        return s

    def show_section(self, title: str) -> None:
        """Bring the section called ``title`` to the top (once the window is laid out)."""
        from PySide6.QtCore import QTimer

        rows = [i for i, s in enumerate(self.sections) if s.title == title]
        if not rows:
            return

        def go(row=rows[0]) -> None:
            try:
                self.nav.setCurrentRow(row)
                self._go_to(row)
            except RuntimeError:            # closed meanwhile
                pass

        go()
        QTimer.singleShot(0, go)

    def clear_sections(self) -> None:
        for s in self.sections:
            s.setParent(None)
            s.deleteLater()
        self.sections.clear()
        self.nav.blockSignals(True)
        self.nav.clear()
        self.nav.blockSignals(False)

    def _go_to(self, row: int) -> None:
        if self._jumping or not 0 <= row < len(self.sections):
            return
        s = self.sections[row]
        if s.isHidden():
            return
        self._jumping = True
        self.scroll.verticalScrollBar().setValue(max(0, s.y() - 14))
        self._jumping = False

    def _sync_nav(self, value: int) -> None:
        if self._jumping:
            return
        shown = [(i, s) for i, s in enumerate(self.sections) if not s.isHidden()]
        if not shown:
            return
        bar = self.scroll.verticalScrollBar()
        pick = shown[0][0]
        if value >= bar.maximum() and bar.maximum() > 0:
            pick = shown[-1][0]
        else:
            top = value + self.scroll.viewport().height() // 4   # the section in front
            for i, s in shown:
                if s.y() <= top:
                    pick = i
        if pick != self.nav.currentRow():
            self._jumping = True
            self.nav.setCurrentRow(pick)
            self._jumping = False

    def _filter(self, text: str) -> None:
        words = [w for w in text.lower().split() if w]
        shown = 0
        for i, s in enumerate(self.sections):
            on = s.filter(words)
            shown += on
            item = self.nav.item(i)
            if item is not None:
                item.setHidden(not on)
        self.empty.setHidden(shown > 0)
        self.scroll.verticalScrollBar().setValue(0)
        QTimer.singleShot(0, lambda: self._sync_nav(0))

    def finish(self) -> None:
        for s in self.sections:
            s.card.refresh_lines()

    def keyPressEvent(self, e) -> None:  # noqa: N802
        # typing anywhere searches
        if e.text() and e.text().isprintable() and not self.search.hasFocus() and \
                not e.modifiers() & ~Qt.KeyboardModifier.ShiftModifier:
            self.search.setFocus()
            self.search.insert(e.text())
            return
        super().keyPressEvent(e)


def _button_qss(name: str, c: dict) -> str:
    """Light grey fill and a grey edge, as every side-panel button (no blue)."""
    win = c["win"]
    fill = (win.lighter(125) if c["dark"] else win.lighter(106)).name()
    press = win.darker(105).name()
    edge = (win.lighter(160) if c["dark"] else win.darker(128)).name()
    # disabled: grey text and a softer edge, so it never looks clickable
    grey = (win.lighter(190) if c["dark"] else win.darker(165)).name()
    soft = (win.lighter(130) if c["dark"] else win.darker(112)).name()
    return (f"QPushButton#{name} {{ background: {fill}; color: palette(button-text);"
            f" border: 1px solid {edge}; border-radius: 6px; padding: 0px 14px; }}"
            f"QPushButton#{name}:hover {{ border-color: {win.darker(150).name()}; }}"
            f"QPushButton#{name}:pressed {{ background: {press}; }}"
            f"QPushButton#{name}:disabled {{ color: {grey}; border-color: {soft}; }}")


# --------------------------------------------------------------------- shortcuts


class ShortcutsWindow(HelpWindow):
    def __init__(self, parent: QWidget | None = None) -> None:
        mods = "⌘ Command, ⌥ Option, ⇧ Shift, ⌃ Control" if MAC else \
            "Every key and mouse gesture the browser knows"
        super().__init__("Keyboard shortcuts", mods, parent)
        self.setObjectName("ShortcutsWindow")
        c = _colors(self)
        for title, when, rows in SHORTCUTS:
            sec = self.add_section(title, when)
            for what, keys in rows:
                caps = KeyCaps(keys, sec.card)
                if not caps.groups:
                    caps.deleteLater()
                    continue
                text = " ".join(shortcut_text(k) for k in keys)
                row = _Row(f"{what} {text} {' '.join(keys)}", sec.card)
                rl = QHBoxLayout(row)
                rl.setContentsMargins(16, 9, 14, 9)
                rl.setSpacing(12)
                lab = QLabel(what, row)
                lab.setFont(_px_font(self, 13))
                lab.setWordWrap(True)
                lab.setMinimumWidth(120)
                lab.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
                lab.setStyleSheet(f"color: {c['text'].name()};")
                rl.addWidget(lab, 1)
                rl.addWidget(caps, 0, Qt.AlignmentFlag.AlignVCenter)
                sec.card.add(row)
        self.footer.setText("Pick a section on the left; the menus show the same keys "
                            "beside each command. Curate keys work while a track is "
                            "being edited. Type to search.")
        self.finish()
        self.resize(880, 680)


# ---------------------------------------------------------------- colours / symbols


class Swatch(QWidget):
    """A small picture of how a colour is used: fill, line, tick, arc, letter on a
    read, gradient, a set of chips, a curation mark, or a coloured glyph."""

    W, H = 72, 24

    def __init__(self, kind: str, colors, *, text: str = "", dashed: bool = False,
                 mark: str = "", scheme: str = "", parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.kind = kind
        self.colors = [QColor(x) for x in (colors if isinstance(colors, (list, tuple))
                                           else [colors])]
        self.text = text
        self.dashed = dashed
        self.mark = mark
        self.scheme = scheme
        self.setFixedSize(self.W, self.H)

    def paintEvent(self, _e) -> None:  # noqa: N802
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        c = _colors(self)
        w, h = float(self.W), float(self.H)
        col = self.colors[0] if self.colors else QColor("#999999")
        k = self.kind
        if k == "fill":
            p.setPen(QPen(col.darker(118), 1))
            p.setBrush(col)
            p.drawRoundedRect(QRectF(6.5, 6.5, w - 13, h - 13), 3, 3)
        elif k == "read":            # a read bar with an arrow tip (strand)
            rev = self.text == "-"
            path = QPainterPath()
            y0, y1 = 7.0, h - 7.0
            if rev:
                path.moveTo(10, (y0 + y1) / 2)
                path.lineTo(16, y0)
                path.lineTo(w - 6, y0)
                path.lineTo(w - 6, y1)
                path.lineTo(16, y1)
            else:
                path.moveTo(6, y0)
                path.lineTo(w - 16, y0)
                path.lineTo(w - 10, (y0 + y1) / 2)
                path.lineTo(w - 16, y1)
                path.lineTo(6, y1)
            path.closeSubpath()
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(col)
            p.drawPath(path)
        elif k == "gene":            # an exon – intron – exon model, in the colour
            p.setPen(QPen(col, 1.4))
            p.drawLine(QPointF(24, h / 2), QPointF(w - 24, h / 2))
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(col)
            p.drawRect(QRectF(6, 7, 18, h - 14))
            p.drawRect(QRectF(w - 24, 7, 18, h - 14))
            if self.text == "frame":
                pen = QPen(col, 1.4, Qt.PenStyle.DashLine)
                p.setPen(pen)
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.drawRect(QRectF(3.5, 4.5, w - 7, h - 9))
        elif k == "line":
            pen = QPen(col, 2.0 if not self.text else float(self.text))
            if self.dashed:
                pen.setStyle(Qt.PenStyle.DashLine)
            pen.setCapStyle(Qt.PenCapStyle.FlatCap)
            p.setPen(pen)
            p.drawLine(QPointF(8, h / 2), QPointF(w - 8, h / 2))
        elif k == "double":          # two thin lines (MAF: bases that do not align)
            p.setPen(QPen(col, 1.0))
            p.drawLine(QPointF(8, h / 2 - 2), QPointF(w - 8, h / 2 - 2))
            p.drawLine(QPointF(8, h / 2 + 1), QPointF(w - 8, h / 2 + 1))
        elif k == "intron":          # exon – (coloured intron line) – exon
            grey = QColor("#9aa0a8")
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(grey)
            p.drawRect(QRectF(6, 7, 16, h - 14))
            p.drawRect(QRectF(w - 22, 7, 16, h - 14))
            pen = QPen(col, 1.8)
            if self.dashed:
                pen.setStyle(Qt.PenStyle.DashLine)
            p.setPen(pen)
            p.drawLine(QPointF(22, h / 2), QPointF(w - 22, h / 2))
        elif k == "tick":            # a splice-site tick at the end of an exon
            grey = QColor("#9aa0a8")
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(grey)
            p.drawRect(QRectF(10, 7, w / 2 - 10, h - 14))
            p.setBrush(col)
            p.drawRect(QRectF(w / 2 - 1, 4, 3, h - 8))
            p.setPen(QPen(grey, 1.2))
            p.drawLine(QPointF(w / 2 + 2, h / 2), QPointF(w - 8, h / 2))
        elif k == "arc":             # a junction arc
            pen = QPen(col, 2.0)
            p.setPen(pen)
            p.setBrush(Qt.BrushStyle.NoBrush)
            path = QPainterPath(QPointF(8, h - 5))
            path.cubicTo(QPointF(18, 1), QPointF(w - 18, 1), QPointF(w - 8, h - 5))
            p.drawPath(path)
        elif k == "base":            # a mismatch: the base's colour on a read
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor("#d7d7d7") if not c["dark"] else QColor("#5a5f66"))
            p.drawRect(QRectF(6, 6, w - 12, h - 12))
            p.setBrush(col)
            p.drawRect(QRectF(w / 2 - 7, 4, 14, h - 8))
            f = _px_font(self, 11, QFont.Weight.Bold)
            p.setFont(f)
            p.setPen(QColor("#ffffff") if col.lightness() < 150 else QColor("#000000"))
            p.drawText(QRectF(w / 2 - 7, 4, 14, h - 8), Qt.AlignmentFlag.AlignCenter,
                       self.text)
        elif k == "insertion":       # the I-beam drawn over reads
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor("#d7d7d7") if not c["dark"] else QColor("#5a5f66"))
            p.drawRect(QRectF(6, 7, w - 12, h - 14))
            p.setBrush(col)
            p.drawRect(QRectF(w / 2 - 1.5, 3, 3, h - 6))
            p.drawRect(QRectF(w / 2 - 5, 3, 10, 2.5))
            p.drawRect(QRectF(w / 2 - 5, h - 5.5, 10, 2.5))
        elif k == "clip":            # a soft clip end cap
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor("#d7d7d7") if not c["dark"] else QColor("#5a5f66"))
            p.drawRect(QRectF(6, 7, w - 16, h - 14))
            p.setBrush(col)
            p.drawRect(QRectF(w - 13, 5, 3, h - 10))
        elif k == "coverage":
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(col)
            path = QPainterPath(QPointF(6, h - 4))
            for i, v in enumerate((0.3, 0.5, 0.45, 0.8, 0.9, 0.7, 0.75, 0.4, 0.35, 0.55)):
                x = 6 + i * (w - 12) / 9
                path.lineTo(x, h - 4 - v * (h - 8))
            path.lineTo(w - 6, h - 4)
            path.closeSubpath()
            p.drawPath(path)
        elif k == "gradient":
            g = QLinearGradient(QPointF(6, 0), QPointF(w - 6, 0))
            n = max(1, len(self.colors) - 1)
            for i, cc in enumerate(self.colors):
                g.setColorAt(i / n, cc)
            p.setPen(QPen(c["edge"], 1))
            p.setBrush(g)
            p.drawRoundedRect(QRectF(6.5, 6.5, w - 13, h - 13), 3, 3)
        elif k == "chips":
            n = len(self.colors)
            cw = min(12.0, (w - 8) / max(1, n) - 2)
            x = (w - n * (cw + 2) + 2) / 2
            for cc in self.colors:
                p.setPen(QPen(cc.darker(118), 1))
                p.setBrush(cc)
                p.drawRoundedRect(QRectF(x + 0.5, h / 2 - cw / 2 + 0.5, cw - 1, cw - 1), 2, 2)
                x += cw + 2
        elif k == "mark":
            from editbrowser.ui import palette

            size = 13.0
            old = palette._current
            palette._current = self.scheme or old    # draw in the scheme shown
            try:
                mw = palette.mark_width(self.mark, size)
                palette.draw_mark(p, self.mark, (w - mw) / 2, (h - size) / 2, size,
                                  ink=c["text"])
            finally:
                palette._current = old
        elif k == "glyph":
            p.setFont(_px_font(self, 16, QFont.Weight.Bold))
            p.setPen(col)
            p.drawText(QRectF(0, 0, w, h), Qt.AlignmentFlag.AlignCenter, self.text)
        p.end()


def _hexes(colors) -> str:
    cs = colors if isinstance(colors, (list, tuple)) else [colors]
    out = [QColor(x).name() for x in cs]
    return out[0] if len(out) == 1 else (f"{out[0]} → {out[-1]}" if len(out) <= 3
                                         else f"{len(out)} colours")


class ColourSchemeWindow(HelpWindow):
    """What every colour and symbol means, in the scheme in use (or the other one)."""

    schemeShown = Signal(str)

    def __init__(self, parent: QWidget | None = None, gene_colors: tuple[str, str] | None = None
                 ) -> None:
        super().__init__("Colours, symbols and checks",
                         "What each colour, mark and gene check in the browser means",
                         parent)
        self.setObjectName("ColourSchemeWindow")
        from editbrowser.ui import palette

        self.gene_colors = gene_colors
        c = _colors(self)
        # Classic | Colour-blind safe: a segmented switch under the title (only what
        # is shown here; the scheme itself is chosen in Display > Colours)
        seg = QWidget(self)
        sl = QHBoxLayout(seg)
        sl.setContentsMargins(22, 0, 22, 12)
        sl.setSpacing(0)
        self.scheme_buttons = QButtonGroup(self)
        self.scheme_buttons.setExclusive(True)
        n = len(palette.SCHEMES)
        for i, (key, label) in enumerate(palette.SCHEMES):
            b = QPushButton(self._scheme_label(key, label), seg)
            b.setObjectName(f"seg{i}")
            b.setCheckable(True)
            b.setAutoDefault(False)
            from editbrowser.widgets.genome_navigator import RAIL_FIELD_H

            b.setFixedHeight(RAIL_FIELD_H + 2)     # as low as the Close button
            b.setProperty("scheme", key)
            fm = QFontMetrics(_px_font(self, 12, QFont.Weight.DemiBold))
            b.setMinimumWidth(fm.horizontalAdvance(f"{label} (in use)") + 40)
            left = "5px" if i == 0 else "0px"
            right = "5px" if i == n - 1 else "0px"
            b.setStyleSheet(
                f"QPushButton#seg{i} {{ border: 1px solid {c['edge'].darker(110).name()};"
                f" {'border-left: none;' if i else ''}"
                f" border-top-left-radius: {left}; border-bottom-left-radius: {left};"
                f" border-top-right-radius: {right}; border-bottom-right-radius: {right};"
                f" background: {c['base'].name()}; padding: 0 16px; font-size: 12px;"
                f" color: {c['muted'].name()}; }}"
                f"QPushButton#seg{i}:checked {{ background: {c['pill'].name()};"
                f" color: {c['text'].name()}; font-weight: 600; }}")
            self.scheme_buttons.addButton(b, i)
            sl.addWidget(b)
        sl.addStretch(1)
        lay: QVBoxLayout = self.layout()
        lay.insertWidget(1, seg)
        self.scheme_buttons.idClicked.connect(
            lambda i: self.show_scheme(palette.SCHEMES[i][0]))
        self.show_scheme(palette.current())
        self.resize(880, 720)

    @staticmethod
    def _scheme_label(key: str, label: str) -> str:
        from editbrowser.ui import palette

        return f"{label} (in use)" if key == palette.current() else label

    def show_scheme(self, name: str) -> None:
        from editbrowser.ui import palette

        self.scheme = name
        for i, (key, label) in enumerate(palette.SCHEMES):
            b = self.scheme_buttons.button(i)
            b.setText(self._scheme_label(key, label))
            b.setChecked(key == name)
        keep = self.search.text()
        self.clear_sections()
        self._build(name)
        _add_check_sections(self, name)        # the gene checks (qian 2026-12-14)
        self.finish()
        if keep:
            self._filter(keep)
        in_use = dict(palette.SCHEMES).get(palette.current(), palette.current())
        self.footer.setText(
            f"In use: {in_use}. Choose the scheme in Display › Colours; dark mode is in "
            "Settings (⌘,). Read colours are the same in both schemes and in dark mode. "
            "Gene checks: ✕ a problem; □ worth a look; △ a predicted isoform (exons and "
            "introns counted 5′ to 3′ in the closest transcript).")
        self.schemeShown.emit(name)

    def _row(self, sec: _Section, swatch: Swatch, name: str, what: str, colors) -> None:
        c = _colors(self)
        hexes = _hexes(colors) if colors else ""
        row = _Row(f"{name} {what} {hexes}", sec.card)
        rl = QHBoxLayout(row)
        rl.setContentsMargins(12, 7, 16, 7)
        rl.setSpacing(12)
        swatch.setParent(row)
        rl.addWidget(swatch, 0, Qt.AlignmentFlag.AlignVCenter)
        texts = QVBoxLayout()
        texts.setSpacing(1)
        t = QLabel(name, row)
        t.setFont(_px_font(self, 13, QFont.Weight.Medium))
        texts.addWidget(t)
        if what:
            d = QLabel(what, row)
            d.setWordWrap(True)
            d.setFont(_px_font(self, 11.5))
            d.setStyleSheet(f"color: {c['muted'].name()};")
            texts.addWidget(d)
        rl.addLayout(texts, 1)
        if hexes:
            hx = QLabel(hexes, row)
            mono = QFont("Menlo" if MAC else "Monospace")
            mono.setStyleHint(QFont.StyleHint.Monospace)
            mono.setPixelSize(11)
            hx.setFont(mono)
            hx.setStyleSheet(f"color: {c['muted'].name()};")
            hx.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            rl.addWidget(hx, 0, Qt.AlignmentFlag.AlignVCenter | Qt.AlignmentFlag.AlignRight)
        sec.card.add(row)

    def _build(self, name: str) -> None:
        from editbrowser.backends import alignment_style as al
        from editbrowser.backends import te_classes
        from editbrowser.ui import palette
        from editbrowser.widgets import genome_tracks_view as tv

        pal = palette.colors(name)
        live = name == palette.current()
        S = Swatch

        def add(sec, kind, colors, title, what, **kw):
            self._row(sec, S(kind, colors, scheme=name, **kw), title, what,
                      colors if kind not in ("mark",) else None)

        # curation symbols ------------------------------------------------------
        sec = self.add_section("Curation symbols", "Curate list and gene names")
        marks = [   # qian 2026-11-20: every mark turns into the green ○ once approved
            ("marked", "Marked as a problem before",
             "A curator marked this transcript a problem by hand (✕ Problem), for "
             "example in an earlier round. Kept in the GFF3, so it shows again when "
             "the file is opened. Click ✕ Problem to clear it."),
            ("isoform", "Has isoforms",
             "The gene has other transcripts. Becomes a green ○ when approved."),
            ("problem", "No read support, splice site not right or too much TE",
             "An intron no read spans, a splice site that is neither GT-AG nor GC-AG / "
             "AT-AC, a CDS / start / stop problem, RepeatMasker TEs covering 30% or "
             "more of the CDS, or another check that fails (a BUSCO gene). "
             "Becomes a green ○ when approved."),
            ("star", "Alternative splice site or UTR not right",
             "A GC-AG or AT-AC splice site, or the UTR not right. Becomes a green ○ "
             "when approved."),
            ("none", "The rest",
             "Every other transcript: not reviewed, needs review or TBD. Becomes a "
             "green ○ when approved."),
            ("approved", "Approved", "The transcript was checked and approved."),
            ("approved_problem", "Approved, but a check still fails",
             "A red ✕ in the green ○: the automatic check fails, also when an edit "
             "after the approval made it fail."),
        ]
        for kind, title, what in marks:
            self._row(sec, S("mark", [], mark=kind, scheme=name), title, what, None)
        sec = self.add_section("Dragging an exon edge", "Label next to the edge")
        add(sec, "glyph", pal["match"], "Supported",
            "Junction reads or a sharp coverage step are there.", text="✓")
        add(sec, "glyph", pal["evidence"], "Annotation only",
            "Snapped to another annotation or isoform; no reads.", text="≈")
        add(sec, "glyph", pal["problem"], "Nothing there", "No evidence at this edge.",
            text="✕")

        # genes ---------------------------------------------------------------
        sec = self.add_section("Genes", "The curated track")
        fwd, rev = self.gene_colors or (pal["gene_fwd"], pal["gene_rev"])
        add(sec, "gene", fwd, "+ strand gene", "Set in Display; the same in both schemes.")
        add(sec, "gene", rev, "− strand gene", "Set in Display; the same in both schemes.")
        add(sec, "gene", pal["selected"], "Selected gene", "Dashed frame.", text="frame")
        add(sec, "gene", tv.PREVIEW_GREY, "Predicted isoform",
            "From the reads, not added yet.")
        add(sec, "tick", pal["match"], "Right splice edge",
            "The intron starts / ends with an allowed pair (GT-AG).")
        add(sec, "tick", pal["problem"], "Wrong splice site",
            "Not an allowed pair; its bases are written beside it.")
        add(sec, "tick", pal["minor"], "Alternative splice site", "GC-AG or AT-AC.")
        add(sec, "intron", pal["match"], "Intron supported by reads",
            "Junction reads splice exactly there.")
        add(sec, "intron", pal["problem"], "Intron without reads",
            "No read spans it (shown when reads are loaded).", dashed=True)
        add(sec, "glyph", pal["problem"], "Name in red", "Any check of the transcript fails.",
            text="Name")

        # reads ---------------------------------------------------------------
        sec = self.add_section("Reads", "Same in both schemes")
        add(sec, "read", al.FWD, "Forward read", "Colour by strand (the default).", text="+")
        add(sec, "read", al.REV, "Reverse read", "Colour by strand (the default).", text="-")
        add(sec, "read", al.NEUTRAL, "No colour / expected",
            "No colour mode, or a pair as expected.", text="+")
        add(sec, "read", al.LARGER, "Farther apart", "Mates farther apart than expected.",
            text="+")
        add(sec, "read", al.SMALLER, "Closer", "Mates closer than expected.", text="+")
        add(sec, "read", al.OUTWARD, "Outward pair (RL)",
            "The reads point away from each other.", text="+")
        add(sec, "read", al.SAME_STRAND, "Same strand pair (LL / RR)",
            "Both mates on one strand.", text="+")
        add(sec, "read", al.MATE_UNMAPPED, "Mate unmapped", "Only one read of the pair maps.",
            text="+")
        add(sec, "gradient", [al._mix(al.MAPQ_LOW, al.MAPQ_HIGH, t) for t in (0, 0.5, 1)],
            "Mapping quality", "MAPQ 0 pale → 60 blue.")
        add(sec, "gradient", [al._mix(al.IDENTITY_LOW, al.IDENTITY_HIGH, t)
                              for t in (0, 0.5, 1)],
            "Identity", "≤ 80 % salmon → 100 % grey.")
        add(sec, "chips", list(al.CATEGORY), "Groups, samples, libraries, tags",
            "One colour per value; the hover card names it.")

        # bases and marks -------------------------------------------------------
        sec = self.add_section("Bases and marks", "Mismatches, indels and coverage")
        bases = pal["bases"]
        full = {"A": "Adenine", "C": "Cytosine", "G": "Guanine", "T": "Thymine"}
        for b in "ACGT":
            add(sec, "base", bases[b], f"{b} ({full[b]})",
                "A read base that differs from the reference.", text=b)
        add(sec, "base", bases["N"], "N (Unknown)", "An unknown or ambiguous base.", text="N")
        ins = pal["insertion"] if not live else tv._INS.name()
        add(sec, "insertion", ins, "Insertion", "Bases in the read, not in the reference.")
        add(sec, "line", tv._DEL_LINE, "Deletion or splice gap",
            "Reference bases missing from the read, or spliced over (RNA).", text="3")
        add(sec, "clip", pal["clip"], "Soft clip", "Read bases that do not align (end cap).")
        add(sec, "coverage", tv._COV_FILL, "Coverage", "Read depth along the sequence.")

        # junctions -----------------------------------------------------------------
        sec = self.add_section("Splice junctions", "Junction track arcs")
        j = pal["junctions"]
        add(sec, "arc", j[0], "+ strand junction", "From reads with an XS / ts of +.")
        add(sec, "arc", j[1], "− strand junction", "From reads with an XS / ts of −.")
        add(sec, "arc", j[2], "Strand unknown", "No strand tag on the reads.")

        # genome alignments (MAF) ------------------------------------------------
        sec = self.add_section("Genome alignments (MAF)", "One row per aligned species")
        add(sec, "gradient", ["#c3c9d1", "#7c8794", "#2f3b4c"], "Aligned",
            "Darker for higher identity to the reference: 60 % or less pale, 100 % dark.")
        add(sec, "line", "#7d8590", "No bases",
            "The species has no bases here: a gap inside an alignment.", text="1")
        add(sec, "double", "#7d8590", "Bases that do not align",
            "The sides align, the bases between them do not.")
        add(sec, "base", bases["T"], "Different base",
            "A species base that differs from the reference.", text="T")
        add(sec, "insertion", ins, "Insertion",
            "Bases in the species, not in the reference.")

        # repeats ---------------------------------------------------------------
        sec = self.add_section("Repeats (TE classes)", "RepeatMasker and TE tracks")
        te = pal["te"]
        what = {
            "LTR": "LTR retrotransposons (Ty1/copia, Ty3/gypsy …)",
            "LINE": "Long interspersed elements", "SINE": "Short interspersed elements",
            "Other_non-LTR": "Other non-LTR retrotransposons (DIRS, PLE …)",
            "DNA": "DNA transposons (TIR)", "MITE": "Miniature inverted-repeat elements",
            "Helitron": "Rolling-circle transposons", "Unknown": "Unclassified repeats",
            "simple_repeat": "Simple and low-complexity repeats",
            "Non-TE": "rRNA, satellites and other non-TE repeats",
        }
        for cat in te_classes.TE_CATEGORY_ORDER:
            if cat in te:
                add(sec, "fill", te[cat], cat.replace("_", " "), what.get(cat, ""))

        # bookmarks, team, alignment view ----------------------------------------
        sec = self.add_section("Bookmarks and Team", "Side panel")
        add(sec, "chips", list(pal["bookmarks"]), "Bookmark colours",
            "Pick one per bookmark (right-click a bookmark).")
        add(sec, "chips", list(pal["team"]), "Team gene blocks",
            "One colour per curator's block.")
        # (no contig / MSA identity colours: EditBrowser does not open .rvmap results)


# ------------------------------------------------------------------- opening them


def show_shortcuts(owner: QWidget) -> ShortcutsWindow:
    """Open (or bring forward) the window's Shortcuts window."""
    w = getattr(owner, "_shortcuts_window", None)
    if w is None:
        w = ShortcutsWindow(owner)
        owner._shortcuts_window = w
    w.show()
    w.raise_()
    w.activateWindow()
    return w


def show_colour_scheme(owner: QWidget, gene_colors: tuple[str, str] | None = None
                       ) -> ColourSchemeWindow:
    """Open the Colours, symbols and checks window, built again each time so it shows
    the scheme and gene colours in use now."""
    old = getattr(owner, "_colour_window", None)
    pos = None
    if old is not None:
        try:
            pos = old.pos() if old.isVisible() else None
            old.close()
            old.deleteLater()
        except RuntimeError:            # already deleted
            pass
    w = ColourSchemeWindow(owner, gene_colors)
    owner._colour_window = w
    if pos is not None:
        w.move(pos)
    w.show()
    w.raise_()
    w.activateWindow()
    return w


def _add_check_sections(self, name: str) -> None:
    """The gene checks: what every warning line and isoform row of the Curate card
    means. In the Colours, symbols and checks window, after the colours (qian
    2026-12-14: one Help window, was Gene checks on its own)."""
    sec = self.add_section("Intron checks", "Warning lines on the Curate card; "
                           "introns are numbered 5′ to 3′")
    checks = [
        ("problem", "Intron 2: CT-AC",
         "Splice site not allowed: the intron does not start and end with an "
         "allowed pair (GT…AG; GC…AG and AT…AC show as alternative)."),
        ("star", "Intron 2: GC-AG (alternative)",
         "A rare but real splice site (GC…AG or AT…AC), marked □ in the list and "
         "with a violet tick on the track. Worth a look, not an error."),
        ("problem", "Intron 2: no reads",
         "RNA reads are loaded, but no read splices exactly this intron."),
        ("problem", "Intron 2: reads splice elsewhere",
         "A few reads splice exactly here, but a junction overlapping it has more "
         "than five times as many (this one has under 20% of them)."),
        ("problem", "Intron 2: reads splice elsewhere at 1,201–1,410 (24 reads, 92%)",
         "The same, when the reads' intron lies within the two exons around it: "
         "it says where they splice, with their reads and their share of all "
         "reads splicing across the intron. A double click moves the intron there."),
    ]
    for kind, title, what in checks:
        ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                    title, what, None)
    sec = self.add_section("CDS checks", "Need the genome sequence")
    checks = [
        ("problem", "Start codon: CTG", "The CDS does not start with ATG."),
        ("problem", "No stop codon (ends ACA)",
         "The CDS does not end with TAA, TAG or TGA."),
        ("problem", "Early stop: codon 19", "A stop codon inside the CDS."),
        ("problem", "CDS not in codons (1,000 bp)",
         "The CDS length is not a multiple of 3."),
        ("problem", "CDS off the exons", "The CDS runs outside the exons."),
        ("problem", "mRNA without a CDS", "An mRNA that has no CDS."),
        ("problem", "Problem: why",
         "Marked a problem by hand with ✕ Problem (kept in the GFF3)."),
    ]
    for kind, title, what in checks:
        ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                    title, what, None)
    sec = self.add_section("TE checks", "Need a RepeatMasker .out track, or a track "
                           "set to Denote as TEs (right-click its name)")
    checks = [
        ("problem", "Overlaps TE: 45% of CDS (LTR/Ty3_gypsy)",
         "TEs cover at least 30% of the CDS (of the exons when there "
         "is no CDS): the model may be a transposon gene. Named after the TE type "
         "covering most of it. Simple repeats and low complexity do not count."),
    ]
    for kind, title, what in checks:
        ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                    title, what, None)
    sec = self.add_section("Protein checks", "Need a protein track (miniprot "
                           "--gff); compared with the best protein on the strand")
    checks = [
        ("problem", "Protein P1 starts 20 aa earlier (start missing, or gene split)",
         "The protein aligns on past the 5′ end of the CDS: the start codon may "
         "be too late, a first exon missing, or the gene cut in two."),
        ("problem", "Protein P1 goes on 20 aa further (end missing, or gene split)",
         "The same at the 3′ end."),
        ("problem", "CDS starts 33 aa before protein P1 (start too early?)",
         "The whole protein aligns, from its first amino acid, but the CDS starts "
         "earlier. Also at the 3′ end: ‘CDS goes on … past the end of protein’."),
        ("problem", "Protein P1 splices 1,201–1,400; the model does not",
         "An intron in the protein's alignment that the model lacks."),
        ("problem", "Intron 1,201–1,400 not in protein P1",
         "An intron of the model inside the protein's alignment that the protein "
         "does not have."),
        ("problem", "Proteins PA and PB match separate parts: maybe two genes",
         "Two different proteins each cover a separate part of the CDS: the model "
         "may be two genes joined."),
        ("problem", "BUSCO Ornithine aminotransferase (10024at147548) fragmented: "
         "the protein matches 210 of about 450 aa",
         "After a BUSCO run (Tools › BUSCO…): this conserved "
         "single-copy "
         "gene's protein is much shorter than in related species (BUSCO's own "
         "rule, shorter than the mean less 2 standard deviations). A start, an end "
         "or an exon may be missing, or the gene is cut in two."),
        ("problem", "BUSCO … (…): protein 900 aa, about 450 expected (two genes "
         "joined?)",
         "The protein is far longer than this BUSCO gene usually is (twice as "
         "long, and 6 standard deviations more): it may be two genes joined."),
        ("problem", "BUSCO … (…): the same protein is also in GeneB",
         "A single-copy gene found complete in two genes: a duplicated model, or a "
         "real second copy."),
        ("problem", "BUSCO … (…) matches the genome here, but not this protein "
         "(wrong exons or frame?)",
         "After Find missing genes in the BUSCO window: a missing BUSCO gene "
         "matches the genome inside this gene, but its protein does not: an exon "
         "may be missing or wrong, or the frame is off."),
        ("problem", "BUSCO … (…) lost: the protein no longer matches it",
         "The protein was a BUSCO gene, and after the edits it no longer reaches "
         "BUSCO's score (a frame shift, a wrong exon). Edited proteins are searched "
         "with their BUSCO gene again."),
    ]
    for kind, title, what in checks:
        ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                    title, what, None)
    sec = self.add_section("Predicted isoforms", "Isoform N: what differs (reads of what is new, share)")
    rows = [
        ("isoform", "skips exon 3",
         "Exon 3 is spliced out: the reads join exon 2 to exon 4."),
        ("isoform", "deletes intron 2",
         "Intron 2 is not spliced: the reads run through it, so this isoform has "
         "no intron 2 (exons 2 and 3 are one)."),
        ("isoform", "other splice site of intron 2",
         "Intron 2 starts or ends elsewhere, so an exon next to it is longer or "
         "shorter. Junctions that fit no kind here show as \"N new splice "
         "junctions\"."),
        ("isoform", "new exon in intron 2",
         "An extra exon inside intron 2."),
        ("isoform", "new intron in exon 3",
         "A part of exon 3 is spliced out."),
        ("isoform", "other start or end",
         "Spliced the same inside, but it starts or ends elsewhere (also another "
         "first or last exon)."),
    ]
    for kind, title, what in rows:
        ColourSchemeWindow._row(self, sec, Swatch("mark", [], mark=kind, scheme=name),
                                title, what, None)

CHECK_SECTIONS = ("Intron checks", "CDS checks", "TE checks", "Protein checks",
                  "Predicted isoforms")


def show_gene_checks(owner: QWidget, gene_colors: tuple[str, str] | None = None
                     ) -> "ColourSchemeWindow":
    """The Colours, symbols and checks window, at its gene checks."""
    w = show_colour_scheme(owner, gene_colors)
    w.show_section(CHECK_SECTIONS[0])
    return w


# ------------------------------------------------------------------------ manual

# Manual topics: (title, note, [(step title, text), ...]). Kept simple (qian
# 2026-12-14): three how-to topics, then questions and answers. A new topic or
# question is one more entry here; every entry is searched.
MANUAL = [
    ("Import files", "Open a genome, then add tracks", [
        ("1. Open a genome",
         "File › Open genome… (⌘O) and pick a FASTA (.fa, .fasta, .fna, .fa.gz) or "
         ".2bit file. You can also drop the file on the window. Each genome opens in "
         "its own tab."),
        ("2. Add tracks",
         "Tracks › Add tracks… and pick one or more files: gene models (GFF3, GTF, "
         "BED), reads (BAM, CRAM), coverage (bigWig, bedGraph), variants (VCF), "
         "peaks, repeats (RepeatMasker .out) and more. Dropping files on the window "
         "works too."),
        ("3. From the web",
         "File › Open from the web… (⇧⌘O): on its Genome tab a web address, a "
         "GenArk accession or a UCSC link, or a common genome in one click; on "
         "its Tracks tab track addresses. Only the "
         "parts you look at are downloaded."),
        ("4. Save your work",
         "File › Save session as… (⇧⌘S) keeps the genome, tracks, place and "
         "bookmarks, as an EditBrowser session (.ebsession). Pick IGV or JBrowse 2 in "
         "its dialog to save one those programs open. Open it again from the "
         "Sessions tab (⌘7) or File › Open session…."),
    ]),
    ("Curate gene models", "Fix genes on the editing track", [
        ("1. Start editing",
         "Curate › Edit gene models and pick the annotation track. Your edits go to "
         "a copy beside it (<name>.eb_curated.gff3); the original file is never "
         "changed. Load RNA-seq BAMs and protein alignments too: they are the "
         "evidence the checks use."),
        ("2. Find the genes to fix",
         "The Curate tab (⌘3) lists the genes. Show: With problem lists the ones "
         "with a failed check. Next gene (⌥J) and Previous gene (⇧⌥J) step through "
         "them. Help › Colours, symbols and checks explains every mark and warning."),
        ("3. Edit",
         "Click a transcript to select it. Drag an exon edge to move it. Use the "
         "Curate menu or a right-click to add, delete or split exons, set the CDS "
         "(Predict CDS, ⌥P), add a transcript or a gene, or add an isoform the "
         "reads suggest (△ rows on the card). Undo (⌘Z) takes any step back."),
        ("4. Mark it done",
         "Approve (⌥A) when the gene is right, or Problem… (⌥U) with a note. "
         "Save curated annotation (⌘S) saves the copy, and Curate › Export writes "
         "a GFF3 to share."),
    ]),
    ("Work as a team", "Several curators on one annotation", [
        ("1. Start the team",
         "The manager opens the annotation and chooses Team › Start a team "
         "project…. It makes a shared file in a shared folder (Dropbox or a network "
         "drive) and a list of member names."),
        ("2. Join",
         "Each member chooses Team › Join a team…, picks the shared file, their "
         "name and their own local folder. Every member needs their own folder, "
         "even on the same computer."),
        ("3. Take a block",
         "Genes are shared out in blocks. On the Team tab (⌘4), take a block and "
         "curate its genes as usual. Anyone may edit any gene; outside your block "
         "you get a warning."),
        ("4. Sync",
         "Team › Sync shares your changes and brings in everyone else's. Nothing "
         "moves between Syncs, so Sync when you start and when you stop. Team › "
         "Undo last Sync takes the last one back."),
        ("5. Confirm",
         "A curator approves a gene (✓). A manager confirms it (✓✓): that is the "
         "team's result. Team › History and Progress show who did what."),
    ]),
    ("Q&A: files and views", "Short answers", [
        ("Which genome files can I open?",
         "FASTA (an index is made beside it the first time), FASTA packed with "
         "bgzip, .2bit and GenBank (.gb, .gbk, .gbff). A FASTA packed with plain "
         "gzip is copied once as bgzip, so it can be read by position."),
        ("Can I open very large annotation files?",
         "Yes. A GFF3, GTF or BED packed with bgzip and indexed with tabix (.tbi or "
         ".csi beside it) is read one sequence at a time. bigBed and bigGenePred "
         "files are read the same way."),
        ("How do I open a genome from UCSC or a track hub?",
         "File › Open from the web… and paste the hub.txt address, a GenArk "
         "accession (GCA_…) or a UCSC browser link. Tracks › Browse online tracks… "
         "lists the tracks UCSC has for that genome."),
        ("Where is the web cache and can I clear it?",
         "Cache… in Open from the web shows its size and sets the limit (20 "
         "GB at first). Clear removes the pieces; they are fetched again when needed."),
        ("How do I open files on a server or cluster?",
         "In File › Open from the web…, under Your own "
         "server, pick or type a server you reach with ssh (a Host in your "
         "~/.ssh/config, or name@address) and click Browse files… to pick the "
         "files; or type an address such as "
         "sftp://myserver/~/data/sample.bam. Your ssh keys and settings are used; "
         "a password or code is asked in a window. Tick Remember password to keep "
         "the password in your Keychain (or the system's password store); codes "
         "are never kept, and Forget it in Browse files… removes a saved one. "
         "Only the parts "
         "you look at are read, so keep the index (.bai, .tbi, .fai) beside the "
         "file. The files are read only."),
        ("Can IGV or JBrowse open my session?",
         "Yes, if you save it for them: in File › Save session as…, choose IGV "
         "session (.xml) or JBrowse 2 session (.jbrowse, opened by JBrowse Desktop "
         "with File › Open). They show the genome, the place and the tracks they "
         "can read; files from the web and formats they cannot read are left out. "
         "The file still keeps everything EditBrowser needs, so it opens here with "
         "nothing lost. Open session… also opens sessions saved by IGV (.xml), "
         "JBrowse 2 (.jbrowse, config.json, exported .json) and UCSC (a saved "
         "settings file). UCSC cannot be offered as a save choice: it reads only "
         "files on the web, never files on your computer."),
        ("How do I group bookmarks?",
         "Bookmarks › Manage bookmarks… (or Manage on the Bookmarks tab) lists the "
         "groups: make, rename and delete them, and drag bookmarks onto a group. On "
         "the tab, pick bookmarks (Cmd- or Shift-click), right-click › Move to group. Group: All ▾ (or Bookmarks › Show group) shows one group. "
         "Import from BED and Export to BED ask which group: a new one named after "
         "the file, a group you have, all groups or no group."),
        ("How do I save a picture?",
         "File › Export image… (⇧⌘E) saves the view as PNG, PDF or SVG. Exported "
         "pictures are always light, even in dark mode."),
        ("How do I save pictures of many regions?",
         "File › Batch snapshots…, or Bookmarks › Export bookmarks to pictures…. List "
         "the regions (positions, gene names or a BED file); each one is saved as a "
         "picture, and Also make a page adds index.html to flip through them."),
        ("How do I compare two genomes?",
         "Align them with minimap2 to a PAF file, open both genomes, View › Split "
         "into two sides, then View › Synteny ribbons from PAF…."),
        ("Can I show a whole-genome alignment (MAF)?",
         "Yes. Add the .maf file as a track. It shows one row per species and is "
         "indexed the first time."),
        ("How do I switch to dark mode?",
         "Display tab › Theme, View › Appearance, or Settings (⌘,). Settings also "
         "sets the background colour."),
        ("Where are the read limits?",
         "Display tab (⌘6) › Reads, and Settings › Reads: Reads up to, Max reads and "
         "the sizes for marks on reads. Scroll wait is in Settings."),
        ("Where is a command?",
         "Every command is in the menu bar with its key. Each side tab has a menu "
         "of the same name, and Help › Shortcuts (⌘/) lists every key."),
    ]),
    ("Q&A: gene curation", "Short answers", [
        ("Which files does the gene editor make?",
         "Beside the annotation: <name>.eb_curated.gff3, your edit copy, and "
         "<file>_history_db.sqlite, which keeps every edit. Keep the two together. "
         "A team also has <team>_team_history_db.sqlite in the shared folder. "
         "Copies made before 21 Dec 2026 (<name>.gb_curated.gff3) still open and "
         "keep their name."),
        ("What do the marks and warnings mean?",
         "Help › Colours, symbols and checks lists every mark (○ approved, ✕ "
         "problem, □ worth a look, △ isoform from reads) and every check."),
        ("How are isoforms predicted from reads?",
         "As StringTie does: the reads' splice junctions build a graph and the "
         "best-supported paths become isoforms. Kept introns need reads all along "
         "them, more than unspliced pre-mRNA gives. Curate › Gene › Predict isoform "
         "from reads… (⌥⇧I) shows them in a table."),
        ("How do I check genes against proteins?",
         "Align proteins of a related species with miniprot (--gff) and add the "
         "result as a track. A gene that disagrees with its best protein gets a ✕ "
         "line; double-click it to take the CDS or an isoform from the protein."),
        ("Can I check genes with BUSCO?",
         "Yes. Tools › BUSCO… runs or opens a BUSCO run and marks fragmented, "
         "duplicated or missing genes."),
        ("How do I undo a change made long ago?",
         "Curate › History of this gene… lists every change; Restore to original "
         "puts the gene back as it was in the file."),
        ("Can I edit genes from GenBank or bigBed files?",
         "Yes. Their gene models are written to a GFF3 edit copy, and edits go there."),
    ]),
    ("Q&A: team work", "Questions curators and managers ask", [
        ("Two members change the same gene at the same time. What happens?",
         "Nothing is lost. At Sync, changes to different parts of the gene are both "
         "kept. Only when both changed the same part differently is it a Sync "
         "conflict."),
        ("What is a Sync conflict and who solves it?",
         "Both versions are shown in the gene as separate transcripts (\"Sync "
         "conflict: Anna's version\"). Anyone can solve it: keep one and delete the "
         "other, or Ask a manager. Curate › Show: Sync conflicts lists them all."),
        ("The same member works on two computers at once?",
         "Each computer has its own copy, and they merge at Sync like two members. "
         "Sync on one computer before you start on the other."),
        ("A member deleted many genes and synced. What now?",
         "Right after it, Team › Undo last Sync takes it back. Later, a manager "
         "opens Team › History, picks the save point before that Sync and restores "
         "the whole team to it. Confirmed genes can only be deleted by a manager."),
        ("Are my edits shared before I approve them?",
         "Yes. Sync shares every change, approved or not, with its status."),
        ("What is the difference between Approve and Confirm?",
         "A curator approves a gene (✓); a manager confirms it (✓✓), the team's "
         "official result. A changed transcript needs approving again."),
        ("Two members take the same block?",
         "The first one keeps it; the other is told it is taken."),
        ("How do I see who changed a gene?",
         "Hover the gene, or Curate › History of this gene…. The Curation report "
         "shows every change with pictures before and after."),
        ("How do I read the lines in History?",
         "Newest at the top. Each dot is a save point in its member's colour; the "
         "line under it goes to the save point it was built on. Hollow dots are "
         "your changes not synced yet."),
        ("What does it mean when a line splits in two?",
         "Two members (or two computers) started from the same copy and worked at "
         "the same time."),
        ("And when two lines join again?",
         "A Sync took both in: the dot where they meet is that Sync."),
        ("Restore: my copy or the whole team?",
         "A save point not synced yet restores only your copy. A synced one brings "
         "the whole team back; only a manager can do that, after a warning. A "
         "restore never deletes anything, so it can be undone the same way."),
        ("I work offline, or Dropbox made a \"conflicted copy\"?",
         "Work as usual and Sync when the shared folder is back. A Dropbox "
         "conflicted copy is moved into a folder next to the shared file; nothing "
         "is lost."),
        ("The shared file was moved or deleted?",
         "Sync says Shared file not found. Find it… points to its new place; Make a "
         "new one from my copy… rebuilds it from your copy."),
        ("I already curated some genes alone, then start a team. What happens?",
         "Nothing is lost. Your copy, with every edit and status, is the team's "
         "starting version, and you become the manager."),
        ("Two people on one computer?",
         "Each member needs their own local folder. Use Team › Switch member…."),
    ]),
]


class ManualWindow(HelpWindow):
    """Help › Manual: how to do things, one topic per entry of ``MANUAL`` (the
    list on the left), searchable like the other Help windows."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("Manual", "How to do things in EditBrowser", parent)
        self.setObjectName("ManualWindow")
        self.nav.setFixedWidth(250)         # topic names are longer than section names
        c = _colors(self)
        for title, note, steps in MANUAL:
            sec = self.add_section(title, note)
            for name, what in steps:
                row = _Row(f"{name} {what}", sec.card)
                rl = QVBoxLayout(row)
                rl.setContentsMargins(16, 8, 16, 8)
                rl.setSpacing(1)
                t = QLabel(name, row)
                t.setFont(_px_font(self, 13, QFont.Weight.Medium))
                rl.addWidget(t)
                d = QLabel(what, row)
                d.setWordWrap(True)
                d.setFont(_px_font(self, 11.5))
                d.setStyleSheet(f"color: {c['muted'].name()};")
                rl.addWidget(d)
                sec.card.add(row)
        self.footer.setText("Pick a topic on the left. Type to search.")
        self.finish()
        self.resize(880, 680)


def show_manual(owner: QWidget) -> ManualWindow:
    """Open the Manual (one at a time)."""
    old = getattr(owner, "_manual_window", None)
    try:
        if old is not None and old.isVisible():
            old.raise_()
            old.activateWindow()
            return old
    except RuntimeError:                # already deleted
        pass
    w = ManualWindow(owner)
    owner._manual_window = w
    w.show()
    w.raise_()
    w.activateWindow()
    return w
