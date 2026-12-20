"""The dot plot window: a region of the genome against itself.

Forward matches are drawn in the text colour, reverse-complement matches in red.
A click moves the genome view to that base; a dragged box zooms the genome view
to the bases it spans across (as in RepeatViewer). The plot follows the genome
view by itself: it is drawn again shortly after the view moves.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import QColor, QImage, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QFrame,
    QHBoxLayout,
    QLabel,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from editbrowser.backends import dotplot as dp

MAX_REGION = 2_000_000        # bases plotted at most (a longer region: zoom in first)
REVERSE_COLOR = "#d1495b"
PLOT_CELLS = 700              # cells along each side of the picture


def counts_image(fwd: np.ndarray, rev: np.ndarray | None, ink: QColor,
                 rev_ink: QColor) -> QImage:
    """The two count pictures as one transparent image: darker where more words
    match (on a log scale, so a single match still shows)."""
    h, w = fwd.shape
    rgba = np.zeros((h, w, 4), dtype=np.uint8)

    def lay(counts: np.ndarray, color: QColor) -> None:
        top = float(counts.max()) if counts.size else 0.0
        if top <= 0:
            return
        level = np.log1p(counts) / np.log1p(top)
        alpha = np.where(counts > 0, 90 + 165 * level, 0).astype(np.uint8)
        on = alpha > rgba[..., 3]
        rgba[on, 0], rgba[on, 1], rgba[on, 2] = color.red(), color.green(), color.blue()
        rgba[on, 3] = alpha[on]

    lay(fwd, ink)
    if rev is not None:
        lay(rev, rev_ink)
    img = QImage(rgba.tobytes(), w, h, 4 * w, QImage.Format.Format_RGBA8888)
    return img.copy()                     # own its bytes


class DotPlotCanvas(QWidget):
    """The picture with its two axes. ``clicked(x_bp, y_bp)``, ``hovered(x_bp, y_bp)``,
    ``boxed(x0, x1, y0, y1)`` for a box dragged on the picture (bases, ends excluded)."""

    clicked = Signal(int, int)
    hovered = Signal(int, int)
    boxed = Signal(int, int, int, int)
    back = Signal()               # right-click: the view before
    DRAG_MIN = 4                  # pixels moved before a press becomes a box
    MARGIN_L, MARGIN_T, MARGIN_R, MARGIN_B = 78, 12, 14, 30

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumSize(360, 320)
        self.setMouseTracking(True)
        self.start = 0
        self.end = 0
        self.image: QImage | None = None
        self.message = "Nothing plotted yet."
        self._press: QPointF | None = None
        self._drag: QPointF | None = None
        self.setCursor(Qt.CursorShape.CrossCursor)

    def set_counts(self, fwd: np.ndarray, rev: np.ndarray | None, start: int,
                   end: int) -> None:
        pal = self.palette()
        self.image = counts_image(fwd, rev, pal.color(pal.ColorRole.WindowText),
                                  QColor(REVERSE_COLOR))
        self.start, self.end = int(start), int(end)
        self.message = ""
        self.update()

    def set_message(self, text: str) -> None:
        self.image = None
        self.message = text
        self.update()

    def plot_rect(self) -> QRectF:
        side = min(self.width() - self.MARGIN_L - self.MARGIN_R,
                   self.height() - self.MARGIN_T - self.MARGIN_B)
        return QRectF(self.MARGIN_L, self.MARGIN_T, max(10, side), max(10, side))

    def bp_at(self, pos: QPointF) -> tuple[int, int] | None:
        """The bases (x, y) under a point of the widget, None outside the picture."""
        r = self.plot_rect()
        if self.image is None or not r.contains(pos) or self.end <= self.start:
            return None
        span = self.end - self.start
        x = self.start + int((pos.x() - r.left()) / r.width() * span)
        y = self.start + int((pos.y() - r.top()) / r.height() * span)
        return (min(self.end - 1, max(self.start, x)), min(self.end - 1, max(self.start, y)))

    @staticmethod
    def _ticks(a: int, b: int, n: int = 5) -> list[int]:
        span = max(1, b - a)
        raw = span / n
        mag = 10 ** int(np.floor(np.log10(raw))) if raw >= 1 else 1
        step = next((m * mag for m in (1, 2, 5, 10) if m * mag >= raw), 10 * mag)
        first = ((a + step - 1) // step) * step
        return list(range(int(first), b + 1, int(step)))

    def paintEvent(self, _event) -> None:          # noqa: N802 (Qt name)
        p = QPainter(self)
        pal = self.palette()
        text = pal.color(pal.ColorRole.WindowText)
        mid = pal.color(pal.ColorRole.Mid)
        r = self.plot_rect()
        p.fillRect(r, pal.color(pal.ColorRole.Base))
        if self.image is None:
            p.setPen(text)
            p.drawText(r, Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
                       self.message)
        else:
            p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform, False)
            p.drawImage(r, self.image)
            p.setPen(QPen(mid, 1))
            fm = p.fontMetrics()
            span = max(1, self.end - self.start)
            for t in self._ticks(self.start, self.end):
                f = (t - self.start) / span
                x = r.left() + f * r.width()
                y = r.top() + f * r.height()
                p.setPen(QPen(mid, 1))
                p.drawLine(QPointF(x, r.bottom()), QPointF(x, r.bottom() + 4))
                p.drawLine(QPointF(r.left() - 4, y), QPointF(r.left(), y))
                p.setPen(text)
                label = f"{t:,}"
                wlab = fm.horizontalAdvance(label)
                if x - wlab / 2 >= r.left() - 30 and x + wlab / 2 <= self.width():
                    p.drawText(QPointF(x - wlab / 2, r.bottom() + 6 + fm.ascent()), label)
                p.drawText(QPointF(r.left() - 8 - wlab, y + fm.ascent() / 2 - 1), label)
        p.setPen(QPen(mid, 1))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawRect(r)
        box = self._box()
        if box is not None:
            sel = QColor("#3d7be0")
            fill = QColor(sel)
            fill.setAlpha(40)
            p.setPen(QPen(sel, 1))
            p.setBrush(fill)
            p.drawRect(box)
        p.end()

    def _box(self) -> QRectF | None:
        """The dragged box, kept inside the picture; None while not dragging."""
        if self._press is None or self._drag is None:
            return None
        r = self.plot_rect()
        a, b = self._press, self._drag
        if abs(a.x() - b.x()) < self.DRAG_MIN and abs(a.y() - b.y()) < self.DRAG_MIN:
            return None
        return QRectF(a, b).normalized().intersected(r)

    def mouseMoveEvent(self, event) -> None:       # noqa: N802 (Qt name)
        if self._press is not None:
            self._drag = event.position()
            self.update()
        at = self.bp_at(event.position())
        if at is not None:
            self.hovered.emit(*at)

    def mousePressEvent(self, event) -> None:      # noqa: N802 (Qt name)
        if event.button() == Qt.MouseButton.RightButton and self.image is not None:
            self.back.emit()
            return
        if event.button() == Qt.MouseButton.LeftButton and \
                self.bp_at(event.position()) is not None:
            self._press = event.position()
            self._drag = None

    def mouseReleaseEvent(self, event) -> None:    # noqa: N802 (Qt name)
        if event.button() != Qt.MouseButton.LeftButton or self._press is None:
            return
        box = self._box()
        press = self._press
        self._press = self._drag = None
        self.update()
        if box is None:                    # a click: go to that base
            at = self.bp_at(press)
            if at is not None:
                self.clicked.emit(*at)
            return
        eps = 0.01                         # the box edge itself is inside the picture
        a = self.bp_at(QPointF(box.left() + eps, box.top() + eps))
        b = self.bp_at(QPointF(box.right() - eps, box.bottom() - eps))
        if a is not None and b is not None:
            self.boxed.emit(a[0], b[0] + 1, a[1], b[1] + 1)


_CARD_QSS = ("QFrame#dotplotCard { border: 1px solid palette(midlight); border-radius: 8px;"
             " background: palette(base); }")
_HINT = "Drag a box to zoom in, right-click to go back, click a dot to go there."
_COLOURS_TIP = ("Forward matches are in the text colour, reverse-complement matches "
                "in red.")
MAX_BACK = 50                 # zoom steps remembered for Back
_ARROW_QSS = ("QToolButton { border: 1px solid palette(midlight); border-radius: 13px;"
              " min-width: 24px; min-height: 24px; max-width: 24px; max-height: 24px;"
              " background: palette(base); }"
              "QToolButton:hover { border-color: #9aa3ad; }")
REPLOT_MS = 400               # wait after the genome view moves before plotting again


def _base():
    from editbrowser.widgets.dialogs import Dialog

    return Dialog


class DotPlotDialog(_base()):
    """Tools > Dot plot of the view. ``source()`` gives (name, start, end, sequence)
    of the region to plot (the selection, or what the genome view shows); ``go(bp)``
    moves the genome view, ``zoom(start, end)`` zooms it to a range. The plot
    follows the genome view: call ``view_moved()`` when it moves. In the app's
    dialog look (widgets/dialogs.py)."""

    def __init__(self, source, go, parent: QWidget | None = None, zoom=None) -> None:
        super().__init__(parent, "Dot plot", width=0)
        self.setModal(False)
        self._source = source
        self._go = go
        self._zoom = zoom
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(REPLOT_MS)
        self._timer.timeout.connect(self._follow_view)
        self.region: tuple[str, int, int] | None = None
        self._seq = ""
        self._back: list[tuple[str, int, int]] = []    # the regions before each box zoom
        self._fwd: list[tuple[str, int, int]] = []     # the regions Back left
        row = QHBoxLayout()
        row.setSpacing(8)
        row.addWidget(QLabel("Word", self))
        self.word = QSpinBox(self)
        self.word.setRange(dp.MIN_WORD, dp.MAX_WORD)
        self.word.setSuffix(" bp")
        self.word.setToolTip("Bases that must be alike for a dot. Longer: fewer chance "
                             "dots, but diverged repeats fade.")
        self._own_word = False           # the user set the word: keep it for new regions
        self.word.valueChanged.connect(self._word_changed)
        row.addWidget(self.word)
        row.addSpacing(12)
        self.both = QCheckBox("Reverse strand too", self)
        self.both.setChecked(True)
        self.both.toggled.connect(lambda _on: self._replot())
        row.addWidget(self.both)
        row.addStretch(1)
        self.body.addLayout(row)
        self.where = QLabel("", self)
        f = self.where.font()
        f.setBold(True)
        self.where.setFont(f)
        self.body.addWidget(self.where)
        card = QFrame(self)
        card.setObjectName("dotplotCard")
        card.setStyleSheet(_CARD_QSS)
        inner = QVBoxLayout(card)
        inner.setContentsMargins(4, 8, 8, 4)
        self.canvas = DotPlotCanvas(card)
        card.setToolTip(_COLOURS_TIP)
        inner.addWidget(self.canvas)
        self.body.addWidget(card, 1)
        self.status = self.hint(_HINT)
        self.canvas.hovered.connect(self._on_hover)
        self.canvas.clicked.connect(self._on_click)
        self.canvas.boxed.connect(self._on_box)
        self.canvas.back.connect(self.go_back)
        from editbrowser.widgets.genome_navigator import _ArrowButton

        self.back_btn = _ArrowButton(-1, self)
        self.fwd_btn = _ArrowButton(1, self)
        for b, tip, slot in ((self.back_btn, "Back\nThe view before the last zoom (or "
                              "right-click the plot)", self.go_back),
                             (self.fwd_btn, "Forward\nThe view Back left", self.go_forward)):
            b.setStyleSheet(_ARROW_QSS)
            b.setToolTip(tip)
            b.setCursor(Qt.CursorShape.PointingHandCursor)
            b.clicked.connect(slot)
            b.setVisible(zoom is not None)
        self.foot.insertWidget(0, self.fwd_btn)
        self.foot.insertWidget(0, self.back_btn)
        self.foot.insertSpacing(1, 2)
        self._sync_steps()
        self.button("Close", self.close, default=True)
        self.resize(640, 760)

    def _step(self, src: list, dst: list) -> None:
        """Go to the last view of ``src`` (on this sequence); the view left goes on
        ``dst``."""
        if self._zoom is None or self.region is None:
            return
        name = self.region[0]
        while src:
            prev = src.pop()
            if prev[0] == name and prev != self.region:
                dst.append(self.region)
                self._sync_steps()
                self._zoom(prev[1], prev[2])
                return
        self._sync_steps()

    def go_back(self) -> None:
        """The view before the last box zoom."""
        self._step(self._back, self._fwd)

    def go_forward(self) -> None:
        """The view Back left."""
        self._step(self._fwd, self._back)

    def _sync_steps(self) -> None:
        self.back_btn.setEnabled(bool(self._back))
        self.fwd_btn.setEnabled(bool(self._fwd))

    def view_moved(self) -> None:
        """The genome view moved or its selection changed: plot again soon."""
        if self.isVisible():
            self._timer.start()

    def _follow_view(self) -> None:
        got = self._source()
        if got is None or self.region is None or got[:3] != self.region:
            self.plot_view(got)

    def plot_view(self, got=None) -> None:
        """Plot the selected region, or what the genome view shows now."""
        got = got if got is not None else self._source()
        if got is None:
            self.canvas.set_message("No sequence is open.")
            self.where.setText("")
            return
        name, start, end, seq = got
        self.region = (name, start, end)
        self.where.setText(f"{name}:{start + 1:,}-{end:,} ({end - start:,} bp)")
        if end - start > MAX_REGION:
            self._seq = ""
            self.canvas.set_message(
                f"This region is {end - start:,} bp. The largest plotted is "
                f"{MAX_REGION:,} bp. Zoom in or select a part of the genome view.")
            return
        if not seq:
            self._seq = ""
            self.canvas.set_message("The bases of this region could not be read.")
            return
        self._seq = seq
        if not self._own_word:
            self.word.blockSignals(True)
            self.word.setValue(dp.suggested_word(len(seq)))
            self.word.blockSignals(False)
        self._replot()

    def _word_changed(self, _v: int) -> None:
        self._own_word = True
        self._replot()

    def _replot(self) -> None:
        if not self._seq or self.region is None:
            return
        _name, start, end = self.region
        from editbrowser.ui.busy_cursor import busy_cursor
        QApplication.setOverrideCursor(busy_cursor())
        try:
            fwd, rev = dp.dot_counts(self._seq, word=self.word.value(), size=PLOT_CELLS,
                                     both_strands=self.both.isChecked())
        finally:
            QApplication.restoreOverrideCursor()
        if len(self._seq) < self.word.value():
            self.canvas.set_message("The region is shorter than the word.")
            return
        self.canvas.set_counts(fwd, rev, start, end)

    def _on_hover(self, x: int, y: int) -> None:
        self.status.setText(f"Across {x + 1:,}, down {y + 1:,} ({abs(x - y):,} bp "
                            "apart)")

    def _on_click(self, x: int, _y: int) -> None:
        self._go(x)

    def _on_box(self, x0: int, x1: int, _y0: int, _y1: int) -> None:
        """Zoom the genome view to the bases the box spans across (the plot then
        follows it). Zoom out goes back."""
        if self._zoom is not None and x1 - x0 > 1:
            if self.region is not None:
                self._back = (self._back + [self.region])[-MAX_BACK:]
                self._fwd = []
            self._sync_steps()
            self._zoom(x0, x1)
        else:
            self._go(x0)
