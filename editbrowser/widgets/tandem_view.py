"""Tools > Tandem repeat in the view: the monomers of a satellite array, each
monomer's identity to the consensus, and the higher-order repeat if there is one.

Developer: Abdullah Yusuf
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QGuiApplication, QPainter, QPen
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from editbrowser.backends import tandem as td

LOW_COLOR, HIGH_COLOR = QColor("#d1495b"), QColor("#2e6fb7")
# dark mode: the same hues, lighter, so the bars read on the dark card
_LOW_DARK, _HIGH_DARK = QColor("#e8707f"), QColor("#5b9be0")
AXIS_W = 40                   # room for the "100 %" labels left of a chart


def _ends() -> tuple[QColor, QColor]:
    from editbrowser.ui import palette

    return (palette.pick(LOW_COLOR, _LOW_DARK), palette.pick(HIGH_COLOR, _HIGH_DARK))


def identity_color(value: float, low: float) -> QColor:
    """Red at the lowest identity of the array, blue at 100 %."""
    lo, hi = _ends()
    f = 0.0 if low >= 1.0 else max(0.0, min(1.0, (value - low) / (1.0 - low)))
    return QColor(round(lo.red() + f * (hi.red() - lo.red())),
                  round(lo.green() + f * (hi.green() - lo.green())),
                  round(lo.blue() + f * (hi.blue() - lo.blue())))


def _muted(w: QWidget) -> QColor:
    from editbrowser.ui import palette

    return QColor(palette.pick("#6b7480", "#9aa3ad"))


def _axis(p: QPainter, w: QWidget, a: QRectF, low: float) -> None:
    """The y labels (100 % and the floor) in small grey text, a faint line at
    100 % and the base line."""
    from editbrowser.widgets import rail_style as rs

    pal = w.palette()
    p.setFont(rs.small_font(w, 2))
    fm = p.fontMetrics()
    p.setPen(_muted(w))
    for text, y in (("100 %", a.top() + fm.ascent() / 2 - 1),
                    (f"{100 * low:.0f} %", a.bottom())):
        p.drawText(QPointF(a.left() - 6 - fm.horizontalAdvance(text), y), text)
    faint = QColor(pal.color(pal.ColorRole.Mid))
    faint.setAlpha(90)
    p.setPen(QPen(faint, 1, Qt.PenStyle.DashLine))
    p.drawLine(QPointF(a.left(), a.top()), QPointF(a.right(), a.top()))
    p.setPen(QPen(pal.color(pal.ColorRole.Mid), 1))
    p.drawLine(QPointF(a.left(), a.bottom() + 0.5), QPointF(a.right(), a.bottom() + 0.5))


class IdentityStrip(QWidget):
    """One bar per monomer along the array: its height and colour are the monomer's
    identity to the consensus. ``clicked(index)``, ``hovered(index)``."""

    clicked = Signal(int)
    hovered = Signal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(90)
        self.setMouseTracking(True)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.result: td.TandemResult | None = None

    def set_result(self, result: td.TandemResult | None) -> None:
        self.result = result
        self.update()

    def _area(self) -> QRectF:
        return QRectF(AXIS_W, 8, max(10, self.width() - AXIS_W - 8),
                      max(10, self.height() - 16))

    def _floor(self) -> float:
        r = self.result
        low = float(np.min(r.identity)) if r is not None and len(r.identity) else 0.0
        return min(low, 0.9)                      # the axis starts at 90 % or lower

    def index_at(self, x: float) -> int | None:
        r = self.result
        if r is None or r.copies == 0:
            return None
        a = self._area()
        span = max(1, r.array_end - r.array_start)
        bp = r.array_start + (x - a.left()) / a.width() * span
        if bp < r.array_start or bp >= r.array_end:
            return None
        return int(min(r.copies - 1, max(0, np.searchsorted(r.bounds, bp, side="right") - 1)))

    def paintEvent(self, _event) -> None:          # noqa: N802 (Qt name)
        p = QPainter(self)
        a = self._area()
        r = self.result
        if r is not None and r.copies:
            low = self._floor()
            span = max(1, r.array_end - r.array_start)
            p.setPen(Qt.PenStyle.NoPen)
            for (s, e), ident in zip(r.monomers(), r.identity.tolist()):
                x0 = a.left() + (s - r.array_start) / span * a.width()
                x1 = a.left() + (e - r.array_start) / span * a.width()
                h = a.height() * max(0.03, (ident - low) / max(1e-9, 1.0 - low))
                p.setBrush(identity_color(ident, float(np.min(r.identity))))
                p.drawRect(QRectF(x0, a.bottom() - h, max(1.0, x1 - x0 - 0.5), h))
            _axis(p, self, a, low)
        p.end()

    def mouseMoveEvent(self, event) -> None:       # noqa: N802 (Qt name)
        i = self.index_at(event.position().x())
        if i is not None:
            self.hovered.emit(i)

    def mousePressEvent(self, event) -> None:      # noqa: N802 (Qt name)
        i = self.index_at(event.position().x())
        if i is not None and event.button() == Qt.MouseButton.LeftButton:
            self.clicked.emit(i)


class LagChart(QWidget):
    """Mean identity between monomers 1, 2, 3… apart. A higher-order repeat of k
    monomers stands out as bars at k, 2k, 3k. ``hovered(lag)``."""

    hovered = Signal(int)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setMinimumHeight(90)
        self.setMouseTracking(True)
        self.profile = np.zeros(0)
        self.hor: int | None = None

    def set_profile(self, profile: np.ndarray, hor: int | None) -> None:
        self.profile, self.hor = np.asarray(profile, dtype=float), hor
        self.update()

    def _area(self) -> QRectF:
        return QRectF(AXIS_W, 8, max(10, self.width() - AXIS_W - 8),
                      max(10, self.height() - 26))

    def _shown(self) -> tuple[np.ndarray, np.ndarray, int]:
        vals = self.profile[1:] if len(self.profile) > 1 else np.zeros(0)
        ok = np.isfinite(vals)
        n = int(np.flatnonzero(ok)[-1]) + 1 if ok.any() else 0
        return vals, ok, n

    def lag_at(self, x: float) -> int | None:
        vals, ok, n = self._shown()
        a = self._area()
        if not n or not a.left() <= x < a.right():
            return None
        k = int((x - a.left()) / (a.width() / n))
        return k + 1 if 0 <= k < n and ok[k] else None

    def paintEvent(self, _event) -> None:          # noqa: N802 (Qt name)
        from editbrowser.widgets import rail_style as rs

        p = QPainter(self)
        a = self._area()
        vals, ok, n = self._shown()
        if n:
            low = min(0.9, float(np.nanmin(vals)) - 0.02)
            w = a.width() / n
            hi = _ends()[1]
            from editbrowser.ui import palette

            other = QColor(palette.pick("#c9ced6", "#5d636c"))
            p.setFont(rs.small_font(self, 2))
            fm = p.fontMetrics()
            for k in range(n):
                if not ok[k]:
                    continue
                lag = k + 1
                h = a.height() * max(0.02, (vals[k] - low) / max(1e-9, 1.0 - low))
                on = self.hor is not None and lag % self.hor == 0
                p.setPen(Qt.PenStyle.NoPen)
                p.setBrush(hi if on else other)
                p.drawRect(QRectF(a.left() + k * w + 0.5, a.bottom() - h, max(1.0, w - 1), h))
                if lag == 1 or on or (self.hor is None and lag % 5 == 0):
                    p.setPen(_muted(self))
                    lab = str(lag)
                    p.drawText(QPointF(a.left() + k * w + (w - fm.horizontalAdvance(lab)) / 2,
                                       a.bottom() + fm.ascent() + 4), lab)
            _axis(p, self, a, low)
        p.end()

    def mouseMoveEvent(self, event) -> None:       # noqa: N802 (Qt name)
        lag = self.lag_at(event.position().x())
        if lag is not None:
            self.hovered.emit(lag)


def summary_text(r: td.TandemResult) -> str:
    mean = 100 * float(np.mean(r.identity)) if len(r.identity) else 0.0
    parts = [f"Monomer {r.period:,} bp", f"{r.copies:,} copies",
             f"array {r.array_end - r.array_start:,} bp",
             f"mean identity {mean:.1f} %"]
    if r.hor:
        parts.append(f"higher-order repeat of {r.hor} monomers ({r.hor * r.period:,} bp)")
    else:
        parts.append("no higher-order repeat")
    return ", ".join(parts)


_CARD_QSS = ("QFrame#tandemCard { border: 1px solid palette(midlight); border-radius: 8px;"
             " background: palette(base); }")
_TEXT_QSS = ("QPlainTextEdit { border: 1px solid palette(midlight); border-radius: 8px;"
             " background: palette(base); padding: 4px 6px; }")
_HINT = "Click a bar to select that monomer in the genome view."
_STRIP_TIP = ("Each bar is one monomer, in order along the array. Its height and colour "
              "show its identity to the consensus: blue is close, red is far.")
_LAG_TIP = ("Mean identity between monomers 1, 2, 3 and more apart. Tall blue bars every "
            "k monomers mean a higher-order repeat of k monomers.")
EMPTY_H = 0                   # the window's height with nothing found: as it needs
RESULT_H = 620                # at least this tall when there are charts to show


def _base():
    from editbrowser.widgets.dialogs import Dialog

    return Dialog


class TandemDialog(_base()):
    """``source()`` gives (name, start, end, sequence) of the region; ``go(a, b)``
    shows a range of the sequence in the genome view. In the app's dialog look
    (widgets/dialogs.py): title band, rounded cards, grey hints, grey buttons."""

    def __init__(self, source, go, parent: QWidget | None = None) -> None:
        from PySide6.QtGui import QFontDatabase
        from PySide6.QtWidgets import QFrame

        from editbrowser.widgets.dialogs import restyle

        super().__init__(parent, "Tandem repeat", width=0)
        self.setModal(False)
        self._source, self._go = source, go
        self.region: tuple[str, int, int] | None = None
        self.result: td.TandemResult | None = None
        row = QHBoxLayout()
        row.setSpacing(10)
        self.refresh = QPushButton("Analyse the view", self)
        restyle(self.refresh, self.c)
        self.refresh.setToolTip("Look for a tandem repeat in the selected region, or in "
                                "what the genome view shows now")
        self.refresh.clicked.connect(self.analyse_view)
        row.addWidget(self.refresh)
        self.where = QLabel("", self)
        f = self.where.font()
        f.setBold(True)
        self.where.setFont(f)
        self.where.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        row.addWidget(self.where, 1)
        self.body.addLayout(row)
        self.summary = QLabel("", self)
        self.summary.setWordWrap(True)
        self.summary.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.body.addWidget(self.summary)

        # the results: hidden while there is nothing to show
        self.results = QWidget(self)
        res = QVBoxLayout(self.results)
        res.setContentsMargins(0, 0, 0, 0)
        res.setSpacing(6)

        def card(title: str, tip: str, chart: QWidget) -> None:
            head = self.heading(title, layout=res)
            head.setToolTip(tip)
            box = QFrame(self.results)
            box.setObjectName("tandemCard")
            box.setStyleSheet(_CARD_QSS)
            box.setToolTip(tip)
            inner = QVBoxLayout(box)
            inner.setContentsMargins(6, 6, 10, 6)
            inner.addWidget(chart)
            res.addWidget(box, 1)

        self.strip = IdentityStrip(self.results)
        card("Identity to the consensus", _STRIP_TIP, self.strip)
        self.lags = LagChart(self.results)
        card("Identity by distance", _LAG_TIP, self.lags)
        self.cons_head = self.heading("Consensus monomer", layout=res)
        self.consensus = QPlainTextEdit(self.results)
        self.consensus.setReadOnly(True)
        self.consensus.setStyleSheet(_TEXT_QSS)
        mono = QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont)
        mono.setPointSizeF(self.font().pointSizeF())
        self.consensus.setFont(mono)
        self.consensus.setMaximumHeight(96)
        res.addWidget(self.consensus)
        self.body.addWidget(self.results, 1)
        self.status = self.hint(_HINT)

        # left of the footer, Copy then Save (each is put in front)
        self.save = self.button("Save monomers as BED…", self.save_bed, left=True)
        self.copy = self.button("Copy consensus", left=True)
        self.copy.clicked.connect(
            lambda: QGuiApplication.clipboard().setText(self.consensus.toPlainText()))
        self.button("Close", self.close, default=True)
        self.strip.hovered.connect(self._on_hover)
        self.strip.clicked.connect(self._on_click)
        self.lags.hovered.connect(self._on_lag)
        self._show(None, "")
        self.resize(760, RESULT_H)

    def _show(self, result: td.TandemResult | None, message: str) -> None:
        self.result = result
        self.strip.set_result(result)
        self.lags.set_profile(result.lag_identity if result else np.zeros(0),
                              result.hor if result else None)
        self.summary.setText(summary_text(result) if result else message)
        self.summary.setVisible(bool(result) or bool(message))
        self.consensus.setPlainText(result.consensus if result else "")
        if result is not None:
            self.cons_head.setText(f"Consensus monomer ({len(result.consensus):,} bp)")
        has = result is not None
        for w in (self.results, self.status, self.copy, self.save):
            w.setVisible(has)
        self.copy.setEnabled(has)
        self.save.setEnabled(has)
        self.status.setText(_HINT)
        self._fit_to_content(has)

    def _fit_to_content(self, has: bool) -> None:
        """Nothing found: the window shrinks to its few lines (no empty boxes);
        a result: tall enough for the two charts."""
        lay = self.layout()
        lay.activate()
        if has:
            self.setMinimumHeight(0)
            if self.height() < RESULT_H:
                self.resize(self.width(), RESULT_H)
        else:
            self.resize(self.width(), lay.sizeHint().height())

    def analyse_view(self) -> None:
        got = self._source()
        if got is None:
            self.region = None
            self.where.setText("")
            self._show(None, "No sequence is open.")
            return
        name, start, end, seq = got
        self.region = (name, start, end)
        self.where.setText(f"{name}:{start + 1:,}-{end:,} ({end - start:,} bp)")
        if end - start > td.MAX_REGION:
            self._show(None, f"This region is {end - start:,} bp. The longest analysed is "
                             f"{td.MAX_REGION:,} bp: zoom in or select the array.")
            return
        if not seq:
            self._show(None, "The bases of this region could not be read.")
            return
        from editbrowser.ui.busy_cursor import busy_cursor
        QApplication.setOverrideCursor(busy_cursor())
        try:
            result = td.analyse(seq)
        except td.TandemError as exc:
            self._show(None, str(exc))
            return
        finally:
            QApplication.restoreOverrideCursor()
        self._show(result, "")

    def _monomer(self, i: int) -> tuple[int, int] | None:
        if self.result is None or self.region is None or not 0 <= i < self.result.copies:
            return None
        s, e = self.result.monomers()[i]
        return self.region[1] + s, self.region[1] + e

    def _on_hover(self, i: int) -> None:
        at = self._monomer(i)
        if at is not None:
            self.status.setText(
                f"Monomer {i + 1} of {self.result.copies:,}: {at[0] + 1:,}-{at[1]:,} "
                f"({at[1] - at[0]:,} bp), {100 * float(self.result.identity[i]):.1f} % "
                "identity")

    def _on_lag(self, lag: int) -> None:
        r = self.result
        if r is None or lag >= len(r.lag_identity):
            return
        v = float(r.lag_identity[lag])
        if np.isfinite(v):
            self.status.setText(f"Monomers {lag} apart ({lag * r.period:,} bp): "
                                f"{100 * v:.1f} % identity")

    def _on_click(self, i: int) -> None:
        at = self._monomer(i)
        if at is not None:
            self._go(*at)

    def save_bed(self) -> None:
        if self.result is None or self.region is None:
            return
        name, start, _end = self.region
        path, _ = QFileDialog.getSaveFileName(
            self, "Save the monomers", f"{name}_{start + 1}_monomers.bed",
            "BED (*.bed);;All files (*)")
        if not path:
            return
        try:
            Path(path).write_text(td.monomers_as_bed(self.result, name, start),
                                  encoding="utf-8")
        except OSError as exc:
            QMessageBox.warning(self, "Save BED", f"Could not write {path}:\n{exc}")
