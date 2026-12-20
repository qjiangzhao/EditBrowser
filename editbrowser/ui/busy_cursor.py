"""The app's own "please wait" cursor.

Qt's WaitCursor / BusyCursor on macOS is an old black-and-white pie bitmap that
looks out of place next to the rest of the app. ``busy_cursor()`` is a small
blue ring on a white disc instead (the app's accent blue, soft shadow), drawn
sharp at the screen's pixel ratio; ``busy()`` sets it for a ``with`` block.
"""

from __future__ import annotations

from contextlib import contextmanager

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QCursor, QGuiApplication, QPainter, QPen, QPixmap

SIZE = 24                    # logical px of the cursor picture
ACCENT = "#3d7be0"           # rail_style.ACCENT, the app's blue

_cache: dict[float, QCursor] = {}


def _ratio() -> float:
    app = QGuiApplication.instance()
    screen = app.primaryScreen() if app is not None else None
    return max(1.0, float(screen.devicePixelRatio())) if screen is not None else 1.0


def busy_pixmap(ratio: float = 1.0) -> QPixmap:
    """The picture: a white disc with a soft shadow, a light grey track and a
    blue three-quarter arc with round ends."""
    px = QPixmap(int(round(SIZE * ratio)), int(round(SIZE * ratio)))
    px.setDevicePixelRatio(ratio)
    px.fill(Qt.GlobalColor.transparent)
    p = QPainter(px)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    c = QPointF(SIZE / 2, SIZE / 2)
    # soft shadow, a few faint rings slightly below the disc
    p.setPen(Qt.PenStyle.NoPen)
    for i, a in enumerate((26, 18, 10)):
        r = 9.0 + i * 0.9
        p.setBrush(QColor(0, 0, 0, a))
        p.drawEllipse(QPointF(c.x(), c.y() + 0.8), r, r)
    p.setBrush(QColor("#ffffff"))
    p.setPen(QPen(QColor(0, 0, 0, 40), 0.8))
    p.drawEllipse(c, 9.0, 9.0)
    ring = QRectF(c.x() - 5.6, c.y() - 5.6, 11.2, 11.2)
    track = QPen(QColor("#dfe4ec"), 2.4)
    p.setPen(track)
    p.setBrush(Qt.BrushStyle.NoBrush)
    p.drawEllipse(ring)
    arc = QPen(QColor(ACCENT), 2.4)
    arc.setCapStyle(Qt.PenCapStyle.RoundCap)
    p.setPen(arc)
    p.drawArc(ring, 90 * 16, -270 * 16)      # from 12 o'clock, clockwise
    p.end()
    return px


def busy_cursor() -> QCursor:
    """The app's waiting cursor (hot spot in the middle)."""
    ratio = _ratio()
    cur = _cache.get(ratio)
    if cur is None:
        cur = QCursor(busy_pixmap(ratio), SIZE // 2, SIZE // 2)
        _cache[ratio] = cur
    return cur


@contextmanager
def busy():
    """``with busy(): ...`` shows the waiting cursor for the block."""
    QGuiApplication.setOverrideCursor(busy_cursor())
    try:
        yield
    finally:
        QGuiApplication.restoreOverrideCursor()
