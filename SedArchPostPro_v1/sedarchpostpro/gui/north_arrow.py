"""
north_arrow.py  –  Small north arrow overlay (QPainter), used by the 3-D
view and the plan view.

North is map north of the model grid: the grid is turned GridModel.
grid_rotation degrees clockwise from it (the grid convergence of a map
projection is not known and not applied).
"""

from __future__ import annotations

import math

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QPainter, QPen, QPolygonF


def draw_north_arrow(p, cx: float, cy: float, dx: float, dy: float,
                     size: float = 34.0) -> None:
    """Small north arrow centred at (cx, cy), pointing along the screen
    direction (dx, dy) (y down): half-dark arrowhead and an N."""
    ln = math.hypot(dx, dy)
    if ln < 1e-9:
        dx, dy, ln = 0.0, -1.0, 1.0
    ux, uy = dx / ln, dy / ln            # towards north
    vx, vy = -uy, ux                     # across
    h = size / 2
    tip = QPointF(cx + ux * h, cy + uy * h)
    tail = QPointF(cx - ux * h * 0.55, cy - uy * h * 0.55)
    left = QPointF(cx + vx * h * 0.42 - ux * h * 0.2,
                   cy + vy * h * 0.42 - uy * h * 0.2)
    right = QPointF(cx - vx * h * 0.42 - ux * h * 0.2,
                    cy - vy * h * 0.42 - uy * h * 0.2)
    p.save()
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(Qt.PenStyle.NoPen)
    p.setBrush(QColor(240, 242, 245, 200))
    p.drawEllipse(QPointF(cx, cy), h + 9, h + 9)
    p.setPen(QPen(QColor(30, 30, 40), 1.2))
    p.setBrush(QColor(30, 30, 40))
    p.drawPolygon(QPolygonF([tip, left, tail]))
    p.setBrush(QColor(255, 255, 255))
    p.drawPolygon(QPolygonF([tip, tail, right]))
    p.setFont(QFont("Arial", 9, QFont.Weight.Bold))
    lx, ly = cx + ux * (h + 1), cy + uy * (h + 1)
    p.setPen(QColor(20, 20, 30))
    # N just beyond the tip
    p.drawText(QRectF(lx + ux * 6 - 8, ly + uy * 6 - 8, 16, 16),
               Qt.AlignmentFlag.AlignCenter, "N")
    p.restore()
