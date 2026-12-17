"""Small line icons for the side panel's tabs (Browse, Bookmarks, Curate, ...).

Drawn on the same 16 x 16 grid and with the same round 1.4 pen as the top bar's
icons (toolbar_icons.py), so the two sets look like one family. They are painted
in a colour the caller gives (the tab's text colour, white on the tab in front),
so they follow light and dark mode and stay sharp on Retina screens.
"""

from __future__ import annotations

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPen

# tab name (lower case) -> glyph; a tab with no entry gets no icon
TAB_GLYPHS = {
    "browse": "browse",
    "bookmarks": "bookmarks",
    "curate": "curate",
    "team": "team",
    "find": "find",
    "display": "display",
    "sessions": "sessions",
    "online": "online",
}


# one soft colour per icon (light window, dark window); the shapes already tell the
# tabs apart, so the colour only helps and the Colour-blind safe scheme needs no other
# set. On the blue tab in front the icon is white (qian 2026-12-17).
TAB_COLORS = {
    "browse": ("#1f8a8a", "#5cc8c8"),      # teal
    "bookmarks": ("#d9534f", "#f07a76"),   # red, as the bookmark dots
    "curate": ("#c98200", "#f0b44a"),      # amber, as the track being edited
    "team": ("#7a5bd3", "#ab98f2"),        # violet
    "find": ("#2f7bd0", "#6aa8ef"),        # blue
    "display": ("#3a9a4a", "#6cc77a"),     # green
    "sessions": ("#c2508a", "#ea8cbc"),    # pink
    "online": ("#2f7bd0", "#6aa8ef"),      # blue
}


def tab_color(glyph: str, dark: bool, fallback: QColor) -> QColor:
    """The icon's colour on a tab that is not in front."""
    pair = TAB_COLORS.get(glyph)
    return QColor(pair[1] if dark else pair[0]) if pair else QColor(fallback)


def tab_glyph(name: str) -> str:
    return TAB_GLYPHS.get(str(name).strip().lower(), "")


def draw_tab_glyph(painter: QPainter, glyph: str, rect: QRectF, color: QColor) -> None:
    """Paint a side tab icon into ``rect`` (any size; drawn on a 16 x 16 grid)."""
    if not glyph:
        return
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
    painter.translate(rect.x(), rect.y())
    painter.scale(rect.width() / 16.0, rect.height() / 16.0)
    pen = QPen(color, 1.5)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    painter.setPen(pen)
    painter.setBrush(Qt.BrushStyle.NoBrush)
    g = glyph
    if g == "browse":
        # a compass: find your way round the genome and its tracks
        painter.drawEllipse(QPointF(8, 8), 6.5, 6.5)
        needle = QPainterPath()
        needle.moveTo(10.8, 5.2)
        needle.lineTo(9.0, 9.0)
        needle.lineTo(5.2, 10.8)
        needle.lineTo(7.0, 7.0)
        needle.closeSubpath()
        painter.setBrush(color)
        painter.drawPath(needle)
        painter.setBrush(Qt.BrushStyle.NoBrush)
    elif g == "bookmarks":
        # a bookmark ribbon (the top bar's Mark without its plus)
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
    elif g == "curate":
        # a pencil: edit gene models
        body = QPainterPath()
        body.moveTo(10.5, 2.5)
        body.lineTo(13.5, 5.5)
        body.lineTo(5.0, 14.0)
        body.lineTo(1.5, 14.5)
        body.lineTo(2.0, 11.0)
        body.closeSubpath()
        painter.drawPath(body)
        painter.drawLine(QPointF(8.8, 4.2), QPointF(11.8, 7.2))
    elif g == "team":
        # two people, one in front of the other
        painter.drawEllipse(QPointF(11.0, 4.2), 2.1, 2.1)
        back = QPainterPath()
        back.moveTo(11.0, 8.2)
        back.quadTo(14.8, 8.2, 14.8, 12.0)
        painter.drawPath(back)
        painter.drawEllipse(QPointF(5.8, 6.2), 2.5, 2.5)
        front = QPainterPath()
        front.moveTo(1.2, 14.8)
        front.quadTo(1.2, 10.4, 5.8, 10.4)
        front.quadTo(10.4, 10.4, 10.4, 14.8)
        painter.drawPath(front)
    elif g == "find":
        # a magnifier
        painter.drawEllipse(QPointF(6.8, 6.8), 4.6, 4.6)
        painter.drawLine(QPointF(10.2, 10.2), QPointF(14.5, 14.5))
    elif g == "display":
        # sliders: how tracks are drawn
        for y, x in ((3.5, 10.0), (8.0, 5.0), (12.5, 11.0)):
            painter.drawLine(QPointF(1.5, y), QPointF(14.5, y))
            painter.setBrush(color)
            painter.drawEllipse(QPointF(x, y), 1.9, 1.9)
            painter.setBrush(Qt.BrushStyle.NoBrush)
    elif g == "sessions":
        # a folder: saved views
        f = QPainterPath()
        f.moveTo(1.5, 4.0)
        f.quadTo(1.5, 2.5, 3.0, 2.5)
        f.lineTo(6.0, 2.5)
        f.lineTo(7.5, 4.5)
        f.lineTo(13.0, 4.5)
        f.quadTo(14.5, 4.5, 14.5, 6.0)
        f.lineTo(14.5, 12.5)
        f.quadTo(14.5, 14.0, 13.0, 14.0)
        f.lineTo(3.0, 14.0)
        f.quadTo(1.5, 14.0, 1.5, 12.5)
        f.closeSubpath()
        painter.drawPath(f)
        painter.drawLine(QPointF(1.5, 7.0), QPointF(14.5, 7.0))
    elif g == "online":
        # a globe (as the top bar's Open from the web)
        painter.drawEllipse(QRectF(1.5, 1.5, 13, 13))
        painter.drawEllipse(QRectF(5, 1.5, 6, 13))
        painter.drawLine(QPointF(1.8, 8), QPointF(14.2, 8))
    painter.restore()
