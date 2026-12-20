"""Tools > Genome overview: every main sequence as a bar, drawn to scale, with a
strip under it for each chosen track (features per bin, signal, methylation). A
click goes to that place.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QImage, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QPushButton,
    QScrollArea,
    QVBoxLayout,
    QWidget,
    QWidgetAction,
)

from editbrowser.backends import overview as ov

TRACK_COLORS = ("#2e6fb7", "#d1495b", "#3a9a5c", "#c98a1b", "#7d5ba6", "#1b9e9e")
MAX_TRACKS = 6


def natural_key(name: str):
    """chr1, chr2 ... chr10 (numbers as numbers), not chr1, chr10, chr11 ... chr2."""
    import re

    return [(0, int(x), "") if x.isdigit() else (1, 0, x.lower())
            for x in re.split(r"(\d+)", str(name)) if x]


def _fmt_len(n: int) -> str:
    if n >= 1_000_000:
        return f"{n / 1e6:.1f} Mb"
    if n >= 1_000:
        return f"{n / 1e3:.1f} kb"
    return f"{n} bp"


class OverviewCanvas(QWidget):
    """The bars and strips. ``clicked(sequence, bp)``, ``hovered(text)``."""

    clicked = Signal(str, int)
    hovered = Signal(str)
    LABEL_W, BAR_H, STRIP_H, GAP = 150, 12, 9, 12

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMouseTracking(True)
        self.sequences: list[tuple[str, int]] = []
        self.strips: list[tuple[str, QColor, dict[str, np.ndarray]]] = []   # name, colour, shades
        self.view: tuple[str, int, int] | None = None
        # name -> chromosome bands (cytobands) when the genome has band data
        self.bands_of = lambda _name: None

    def set_data(self, sequences, strips, view) -> None:
        self.sequences, self.strips, self.view = list(sequences), list(strips), view
        self.setMinimumHeight(self._row_h() * max(1, len(self.sequences)) + 16)
        self.update()

    def _row_h(self) -> int:
        return self.BAR_H + self.STRIP_H * len(self.strips) + self.GAP

    def _longest(self) -> int:
        return max([length for _n, length in self.sequences] or [1])

    def _bar(self, row: int) -> QRectF:
        _name, length = self.sequences[row]
        full = max(20, self.width() - self.LABEL_W - 16)
        return QRectF(self.LABEL_W, 8 + row * self._row_h(),
                      max(2.0, full * length / self._longest()), self.BAR_H)

    def place_at(self, pos: QPointF) -> tuple[str, int] | None:
        row = int((pos.y() - 8) // self._row_h()) if self._row_h() else -1
        if not 0 <= row < len(self.sequences):
            return None
        bar = self._bar(row)
        if not bar.left() <= pos.x() <= bar.right():
            return None
        name, length = self.sequences[row]
        bp = int((pos.x() - bar.left()) / bar.width() * length)
        return name, min(length - 1, max(0, bp))

    def paintEvent(self, _event) -> None:
        p = QPainter(self)
        pal = self.palette()
        text, mid = pal.color(pal.ColorRole.WindowText), pal.color(pal.ColorRole.Mid)
        fm = p.fontMetrics()
        for row, (name, length) in enumerate(self.sequences):
            bar = self._bar(row)
            p.setPen(text)
            label = fm.elidedText(name, Qt.TextElideMode.ElideMiddle, self.LABEL_W - 70)
            p.drawText(QPointF(4, bar.top() + fm.ascent() - 1), label)
            p.setPen(mid)
            size = _fmt_len(length)
            p.drawText(QPointF(self.LABEL_W - 8 - fm.horizontalAdvance(size),
                               bar.top() + fm.ascent() - 1), size)
            try:
                bands = self.bands_of(name)
            except Exception:  # noqa: BLE001 - a plain bar instead
                bands = None
            if bands:
                self._paint_ideogram(p, bar, bands, length, QColor(mid))
            else:
                p.setPen(QPen(mid, 1))
                p.setBrush(pal.color(pal.ColorRole.Base))
                p.drawRoundedRect(bar, 4, 4)
            if self.view is not None and self.view[0] == name:
                # a thin red line where the genome view is, never a filled bar
                # (qian 2026-11-27: a wide view turned the whole sequence pink)
                mid_bp = (self.view[1] + self.view[2]) / 2
                x = bar.left() + mid_bp / length * bar.width()
                # blue, as the view box on the genome view's bar: red is the
                # centromere now (qian 2026-12-14)
                from editbrowser.ui import palette as _pal

                p.setPen(QPen(QColor(_pal.pick("#1f6fd6", "#5ea2ff")), 2))
                p.drawLine(QPointF(x, bar.top() - 3), QPointF(x, bar.bottom() + 3))
            for k, (_tname, color, values) in enumerate(self.strips):
                arr = values.get(name)
                if arr is None or not len(arr):
                    continue
                rgba = np.zeros((1, len(arr), 4), dtype=np.uint8)
                rgba[0, :, 0], rgba[0, :, 1], rgba[0, :, 2] = (color.red(), color.green(),
                                                             color.blue())
                rgba[0, :, 3] = np.where(np.isfinite(arr), 25 + 230 * np.nan_to_num(arr), 0)
                img = QImage(rgba.tobytes(), len(arr), 1, 4 * len(arr),
                             QImage.Format.Format_RGBA8888).copy()
                p.drawImage(QRectF(bar.left(), bar.bottom() + 1 + k * self.STRIP_H,
                                   bar.width(), self.STRIP_H - 1), img)
        p.end()

    def _paint_ideogram(self, p: QPainter, bar: QRectF, bands, length: int,
                        outline: QColor) -> None:
        """The chromosome as the genome view's overview bar draws it (qian
        2026-12-14): its bands in greys inside the rounded bar, and the centromere
        as two red triangles where the bar is pinched."""
        from PySide6.QtGui import QPainterPath, QPolygonF

        from editbrowser.ui import palette as _pal
        from editbrowser.widgets.contig_view import ContigOverview

        page = self.palette().color(self.palette().ColorRole.Base)    # the card
        red = QColor(_pal.pick("#c8372d", "#e0574c"))
        sc = bar.width() / max(1, length)
        shape = QPainterPath()
        shape.addRoundedRect(bar, bar.height() / 2, bar.height() / 2)
        p.save()
        p.setClipPath(shape)
        acen = []
        for s, e, name, stain in bands:
            a, b = bar.left() + s * sc, bar.left() + e * sc
            r = QRectF(a, bar.top(), max(0.6, b - a), bar.height())
            if stain == "acen":
                acen.append((r, name))
                continue
            light, dark = ContigOverview.BAND_INK.get(stain, ContigOverview.BAND_INK["gneg"])
            ink = QColor(_pal.pick(light, dark))
            if stain == "stalk":
                p.fillRect(r, page)
                p.fillRect(r.adjusted(0, bar.height() * 0.3, 0, -bar.height() * 0.3), ink)
                continue
            p.fillRect(r, ink)
        p.restore()
        p.setPen(QPen(outline, 1.0))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawPath(shape)
        if acen:
            lo = min(r.left() for r, _n in acen)
            hi = max(r.right() for r, _n in acen)
            p.fillRect(QRectF(lo, bar.top() - 1.5, hi - lo, bar.height() + 3), page)
            for r, name in acen:
                p_arm = str(name).lower().startswith("p")
                tip_x = r.right() if p_arm else r.left()
                base_x = r.left() if p_arm else r.right()
                tri = QPolygonF([QPointF(base_x, bar.top()), QPointF(tip_x, bar.center().y()),
                                 QPointF(base_x, bar.bottom())])
                p.setBrush(red)
                p.setPen(QPen(red.darker(130), 0.8))
                p.drawPolygon(tri)
        p.setBrush(Qt.BrushStyle.NoBrush)

    def mouseMoveEvent(self, event) -> None:
        at = self.place_at(event.position())
        self.hovered.emit(f"{at[0]}:{at[1] + 1:,}" if at else "")

    def mousePressEvent(self, event) -> None:
        at = self.place_at(event.position())
        if at is not None and event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit(*at)


def _base():
    from editbrowser.widgets.dialogs import Dialog

    return Dialog


_NO_ARROW_QSS = "QPushButton::menu-indicator { image: none; width: 0px; }"
_CARD_QSS = ("QFrame#overviewCard { border: 1px solid palette(midlight); border-radius: 8px;"
             " background: palette(base); }")


class OverviewDialog(_base()):
    """``chroms()`` -> [(name, length)], ``tracks()`` -> [(key, name, colour or None)],
    ``density(key, name, length, bins)`` -> values or None, ``view()`` -> (name,
    start, end) of the genome view, ``go(name, bp)`` moves it. In the app's dialog
    look (widgets/dialogs.py, qian 2026-11-27): title band, rounded cards, grey
    hints, grey footer buttons."""

    def __init__(self, chroms, tracks, density, view, go, parent: QWidget | None = None) -> None:
        from PySide6.QtWidgets import QFrame


        super().__init__(parent, "Genome overview", width=0)
        self.setModal(False)
        self._chroms, self._tracks, self._density = chroms, tracks, density
        self._view, self._go = view, go
        # one column: a slim row of choices above the bars, which get the full
        # width (qian 2026-11-27: a side list split the window in two)
        top = QHBoxLayout()
        top.setSpacing(8)
        head = QLabel("Shade by", self)
        top.addWidget(head)
        self.track_list = QListWidget(self)
        # no style sheet on the list: with one Qt draws the tick boxes black
        self.track_list.setFrameShape(QFrame.Shape.NoFrame)
        self.track_list.setSpacing(2)
        self.track_list.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.track_list.setWordWrap(True)          # long track names wrap, full name on hover
        self.track_list.setTextElideMode(Qt.TextElideMode.ElideMiddle)
        self.track_list.itemChanged.connect(lambda _it: self._changed())
        self.track_list.setFixedWidth(340)
        from editbrowser.widgets.dialogs import restyle

        self.tracks_btn = QPushButton("", self)
        restyle(self.tracks_btn, self.c)
        self.tracks_btn.setStyleSheet(self.tracks_btn.styleSheet() + _NO_ARROW_QSS)
        self.tracks_btn.setToolTip(f"Tick up to {MAX_TRACKS} tracks")
        menu = QMenu(self.tracks_btn)
        holder = QWidgetAction(menu)
        holder.setDefaultWidget(self.track_list)
        menu.addAction(holder)
        menu.aboutToShow.connect(self._fit_list)
        self.tracks_btn.setMenu(menu)
        top.addWidget(self.tracks_btn)
        top.addStretch(1)
        self.all_seqs = QCheckBox("Small sequences too", self)
        self.all_seqs.setToolTip("Also draw sequences that hold less than half a percent "
                                 f"of the genome ({ov.MAX_SEQUENCES} rows at most)")
        self.all_seqs.toggled.connect(lambda _on: self.refresh())
        top.addWidget(self.all_seqs)
        self.body.addLayout(top)
        self.legend = QLabel("", self)
        self.legend.setWordWrap(True)
        self.legend.setTextFormat(Qt.TextFormat.RichText)
        self.body.addWidget(self.legend)
        # the bars, in a card
        self.canvas = OverviewCanvas(self)
        bars = QFrame(self)
        bars.setObjectName("overviewCard")
        bars.setStyleSheet(_CARD_QSS)
        inner = QVBoxLayout(bars)
        inner.setContentsMargins(2, 2, 2, 2)
        scroll = QScrollArea(bars)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setStyleSheet("QScrollArea { background: transparent; }")
        scroll.viewport().setAutoFillBackground(False)
        self.canvas.setAutoFillBackground(False)
        scroll.setWidget(self.canvas)
        inner.addWidget(scroll)
        self.body.addWidget(bars, 1)
        self.status = self.hint("Click a place to go there.")
        self.canvas.hovered.connect(lambda t: self.status.setText(t or "Click a place "
                                                                  "to go there."))
        self.canvas.clicked.connect(lambda name, bp: self._go(name, bp))
        self.update_btn = self.button("Update", self.reload, left=True)
        self.update_btn.setToolTip("List the tracks again and redraw (after tracks were "
                                   "added or removed)")
        self.button("Close", self.close, default=True)
        self._filling = False
        self.canvas.bands_of = self._bands_of
        # a UCSC genome's bands come from the web in the background: draw them then
        from editbrowser.backends import cytobands
        from editbrowser.widgets.contig_view import _BandsReady

        self._bands_ready = _BandsReady(self)
        self._bands_ready.ready.connect(self.canvas.update)
        cytobands.on_fetched(self._bands_ready.emit_ready)
        self.resize(820, 640)

    def _bands_of(self, name: str):
        """The bands of sequence ``name`` of the genome in the window, or None."""
        from editbrowser.backends import cytobands

        panel = getattr(self.parent(), "panel", None)
        sess = getattr(panel, "_session", None)
        ref = sess.get("reference") if isinstance(sess, dict) else None
        if not ref:
            return None
        bands, aliases = cytobands.for_reference(ref)
        return cytobands.bands_of(bands, aliases, name)

    def reload(self) -> None:
        """The tracks may have changed: list them again (the ticked ones stay
        ticked; nothing ticked yet: the first two)."""
        ticked = {self.track_list.item(i).data(Qt.ItemDataRole.UserRole)
                  for i in range(self.track_list.count())
                  if self.track_list.item(i).checkState() == Qt.CheckState.Checked}
        first = self.track_list.count() == 0
        self._filling = True
        self.track_list.clear()
        for k, (key, name, _color) in enumerate(self._tracks()):
            it = QListWidgetItem(name)
            it.setData(Qt.ItemDataRole.UserRole, key)
            it.setToolTip(name)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            on = (k < 2) if first else key in ticked
            it.setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
            self.track_list.addItem(it)
        self._filling = False
        self.refresh()

    def _changed(self) -> None:
        if not self._filling:
            self.refresh()

    def _fit_list(self) -> None:
        """The pop-up list as tall as its rows (scrolls past about 12)."""
        from PySide6.QtCore import QRect

        lw = self.track_list
        fm = lw.fontMetrics()
        room = QRect(0, 0, lw.width() - 44, 10_000)     # minus the tick box and scroll bar
        h = 0
        for i in range(lw.count()):
            text_h = fm.boundingRect(room, Qt.TextFlag.TextWordWrap, lw.item(i).text()).height()
            h += max(lw.sizeHintForRow(i), text_h + 4) + 2 * lw.spacing()
        lw.setFixedHeight(max(28, min(h + 6, 360)))

    def _name_button(self) -> None:
        n = len(self.chosen())
        total = self.track_list.count()
        self.tracks_btn.setText(f"{n} of {total} tracks  \u25be" if total else
                                "No tracks  \u25be")

    def chosen(self) -> list[tuple[object, str, QColor]]:
        info = {key: (name, color) for key, name, color in self._tracks()}
        out = []
        for i in range(self.track_list.count()):
            it = self.track_list.item(i)
            key = it.data(Qt.ItemDataRole.UserRole)
            if it.checkState() == Qt.CheckState.Checked and key in info:
                name, color = info[key]
                out.append((key, name, QColor(color or TRACK_COLORS[len(out) % len(TRACK_COLORS)])))
        return out[:MAX_TRACKS]

    def refresh(self) -> None:
        seqs = ov.main_sequences(self._chroms(), everything=self.all_seqs.isChecked())
        seqs.sort(key=lambda c: natural_key(c[0]))     # chr1, chr2 ... chr10 (qian)
        longest = max([length for _n, length in seqs] or [1])
        strips = []
        from editbrowser.ui.busy_cursor import busy_cursor
        QApplication.setOverrideCursor(busy_cursor())
        try:
            for key, name, color in self.chosen():
                rows = {n: self._density(key, n, length, ov.bins_for(length, longest))
                        for n, length in seqs}
                strips.append((name, color, ov.shades(rows)))
        finally:
            QApplication.restoreOverrideCursor()
        self.canvas.set_data(seqs, strips, self._view())
        self._name_button()
        total = len([c for c in self._chroms() if c[1] > 0])
        note = f"{len(seqs)} of {total:,} sequences" if len(seqs) < total else \
            f"{len(seqs)} sequences"
        swatches = "  ".join(f'<span style="color:{c.name()}">■</span> {n}'
                             for n, c, _v in strips)
        self.legend.setText(f"{note}, to scale. {swatches}" if strips else
                            f"{note}, to scale. Tick a track to shade the bars by it.")
