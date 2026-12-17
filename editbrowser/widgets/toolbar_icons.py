"""Small line icons for the browser's top bar (Select, Fit, Mark, Copy position,
Export image, Dot plot), in the style of RepeatViewer's Preview toolbar.

The icons are painted, not loaded, in the palette's button text colour, so they
follow light and dark mode and stay sharp at any screen scale (Retina). The
Select and Fit drawings are copied from RepeatViewer (widgets/preview_controls.py).
"""

from __future__ import annotations

from PySide6.QtCore import QPointF, QRectF, QSize, Qt
from PySide6.QtGui import (
    QColor,
    QGuiApplication,
    QIcon,
    QIconEngine,
    QPainter,
    QPainterPath,
    QPalette,
    QPen,
    QPixmap,
)
from PySide6.QtWidgets import QPushButton, QSizePolicy

GLYPHS = ("select", "fit", "mark", "copy_pos", "image", "dotplot", "split", "web",
          "done")


def draw_toolbar_glyph(painter: QPainter, glyph: str, rect: QRectF, color: QColor) -> None:
    """Paint a 16 x 16 design line icon into ``rect``."""
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    painter.translate(rect.x(), rect.y())
    painter.scale(rect.width() / 16.0, rect.height() / 16.0)
    pen = QPen(color, 1.4)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    painter.setPen(pen)
    painter.setBrush(Qt.BrushStyle.NoBrush)
    g = glyph
    if g == "select":
        # range brackets with a double arrow: zoom to the marked region
        painter.drawLine(QPointF(1.5, 3), QPointF(1.5, 13))
        painter.drawLine(QPointF(14.5, 3), QPointF(14.5, 13))
        painter.drawLine(QPointF(4, 8), QPointF(12, 8))
        arrows = QPainterPath()
        arrows.moveTo(6.5, 5.5)
        arrows.lineTo(4, 8)
        arrows.lineTo(6.5, 10.5)
        arrows.moveTo(9.5, 5.5)
        arrows.lineTo(12, 8)
        arrows.lineTo(9.5, 10.5)
        painter.drawPath(arrows)
    elif g == "fit":
        # four corners pushed out to the edges: everything in view
        corners = QPainterPath()
        corners.moveTo(1.5, 5.5)
        corners.lineTo(1.5, 1.5)
        corners.lineTo(5.5, 1.5)
        corners.moveTo(10.5, 1.5)
        corners.lineTo(14.5, 1.5)
        corners.lineTo(14.5, 5.5)
        corners.moveTo(14.5, 10.5)
        corners.lineTo(14.5, 14.5)
        corners.lineTo(10.5, 14.5)
        corners.moveTo(5.5, 14.5)
        corners.lineTo(1.5, 14.5)
        corners.lineTo(1.5, 10.5)
        painter.drawPath(corners)
        painter.drawRect(QRectF(5, 6, 6, 4))
    elif g == "mark":
        # bookmark ribbon with a plus: add a bookmark
        ribbon = QPainterPath()
        ribbon.moveTo(3.5, 2.5)
        ribbon.quadTo(3.5, 1.5, 4.5, 1.5)
        ribbon.lineTo(11.5, 1.5)
        ribbon.quadTo(12.5, 1.5, 12.5, 2.5)
        ribbon.lineTo(12.5, 14.5)
        ribbon.lineTo(8, 11)
        ribbon.lineTo(3.5, 14.5)
        ribbon.closeSubpath()
        painter.drawPath(ribbon)
        painter.drawLine(QPointF(8, 4.5), QPointF(8, 8.5))
        painter.drawLine(QPointF(6, 6.5), QPointF(10, 6.5))
    elif g == "copy_pos":
        # two sheets (copy); the front one holds a position line with end ticks
        back = QPainterPath()
        back.moveTo(4.5, 3.5)
        back.lineTo(4.5, 2.5)
        back.quadTo(4.5, 1.5, 5.5, 1.5)
        back.lineTo(13.5, 1.5)
        back.quadTo(14.5, 1.5, 14.5, 2.5)
        back.lineTo(14.5, 9.5)
        back.quadTo(14.5, 10.5, 13.5, 10.5)
        back.lineTo(12.5, 10.5)
        painter.drawPath(back)
        painter.drawRoundedRect(QRectF(1.5, 5.5, 10, 9), 1.2, 1.2)
        painter.drawLine(QPointF(4, 10), QPointF(9, 10))
        painter.drawLine(QPointF(4, 8.5), QPointF(4, 11.5))
        painter.drawLine(QPointF(9, 8.5), QPointF(9, 11.5))
    elif g == "image":
        # a picture: frame, hills and a sun
        painter.drawRoundedRect(QRectF(1.5, 2.5, 13, 11), 1.5, 1.5)
        hills = QPainterPath()
        hills.moveTo(2, 12)
        hills.lineTo(6, 7.5)
        hills.lineTo(9, 10.5)
        hills.lineTo(10.8, 8.8)
        hills.lineTo(14, 12)
        painter.drawPath(hills)
        painter.drawEllipse(QPointF(10.8, 5.6), 1.3, 1.3)
    elif g == "dotplot":
        # a dot plot: a frame, the main diagonal of dots and a shorter parallel run
        # above it (a repeat)
        painter.drawRoundedRect(QRectF(1.5, 1.5, 13, 13), 1.5, 1.5)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(color)
        for x, y in ((4.3, 4.3), (6.4, 6.4), (8.5, 8.5), (10.6, 10.6), (12.0, 12.0),
                     (8.5, 4.3), (10.6, 6.4)):
            painter.drawEllipse(QPointF(x, y), 0.95, 0.95)
    elif g == "split":
        # RepeatViewer's split icon: a window with a line across the top and one down
        # the middle (qian 2026-12-16)
        painter.drawRoundedRect(QRectF(1, 2, 14, 12), 1.5, 1.5)
        painter.drawLine(QPointF(8, 2), QPointF(8, 14))
        painter.drawLine(QPointF(1, 5), QPointF(15, 5))
    elif g == "web":
        # a globe: Open from the web (genomes and tracks by address, or from your
        # own server; qian 2026-12-17)
        painter.drawEllipse(QRectF(1.5, 1.5, 13, 13))
        painter.drawEllipse(QRectF(5, 1.5, 6, 13))
        painter.drawLine(QPointF(1.8, 8), QPointF(14.2, 8))
        painter.drawLine(QPointF(3, 4.6), QPointF(13, 4.6))
        painter.drawLine(QPointF(3, 11.4), QPointF(13, 11.4))
    elif g == "done":
        # a tick: shown for a moment after Copy position
        tick = QPainterPath()
        tick.moveTo(2.5, 8.5)
        tick.lineTo(6.5, 12.5)
        tick.lineTo(13.5, 3.5)
        painter.drawPath(tick)
    painter.restore()


class _GlyphIconEngine(QIconEngine):
    """QIcon that paints a glyph in the palette's button text colour."""

    def __init__(self, glyph: str) -> None:
        super().__init__()
        self._glyph = glyph

    @staticmethod
    def _color(mode) -> QColor:
        pal = QGuiApplication.palette()
        group = (QPalette.ColorGroup.Disabled if mode == QIcon.Mode.Disabled
                 else QPalette.ColorGroup.Active)
        return pal.color(group, QPalette.ColorRole.ButtonText)

    def paint(self, painter, rect, mode, state) -> None:  # noqa: N802
        draw_toolbar_glyph(painter, self._glyph, QRectF(rect), self._color(mode))

    def pixmap(self, size, mode, state):  # noqa: N802
        return self.scaledPixmap(size, mode, state, 1.0)

    def scaledPixmap(self, size, mode, state, scale):  # noqa: N802
        scale = max(1.0, float(scale))
        pm = QPixmap(int(size.width() * scale), int(size.height() * scale))
        pm.setDevicePixelRatio(scale)
        pm.fill(Qt.GlobalColor.transparent)
        p = QPainter(pm)
        draw_toolbar_glyph(p, self._glyph, QRectF(0, 0, size.width(), size.height()),
                           self._color(mode))
        p.end()
        return pm

    def clone(self) -> "_GlyphIconEngine":
        return _GlyphIconEngine(self._glyph)


def toolbar_glyph_icon(glyph: str) -> QIcon:
    return QIcon(_GlyphIconEngine(glyph))


def style_icon_button(btn: QPushButton, height: int) -> None:
    """The compact toolbar button look (grey edge, rounded) as a small icon square:
    a little wider than tall, like RepeatViewer's (26 x 20)."""
    h = max(16, int(height))
    btn.setFixedSize(h + 6, h)
    side = max(12, min(16, h - 6))
    btn.setIconSize(QSize(side, side))
    btn.setStyleSheet(
        "QPushButton { border: 1px solid palette(mid); border-radius: 4px;"
        " background: palette(base); padding: 0px; margin: 0px;"
        f" min-height: {h}px; max-height: {h}px; }}"
        "QPushButton:hover { background: palette(midlight); }"
        "QPushButton:pressed { background: palette(mid); }"
    )


def make_icon_button(parent, glyph: str, name: str, tip: str, height: int) -> QPushButton:
    """An icon-only top-bar button. ``name`` is its accessible name and the bold first
    line of its hover card; ``tip`` the lines under it."""
    btn = QPushButton(parent)
    btn.setIcon(toolbar_glyph_icon(glyph))
    btn.setAccessibleName(name)
    btn.setProperty("toolbarIconName", name)
    btn.setProperty("toolbarGlyph", glyph)
    btn.setToolTip(f"{name}\n{tip}" if tip else name)
    btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
    btn.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
    style_icon_button(btn, height)
    return btn
