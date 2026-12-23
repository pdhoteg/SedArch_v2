"""
sea_level_panel.py  –  Sea-level curve panel for SedArchPostPro.

Renders a time-series line chart of sea level vs. timestep using QPainter.
Clicking on the chart jumps to that timestep.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal, QRect, QPoint
from PySide6.QtGui import (
    QColor, QFont, QPainter, QPen, QBrush, QPainterPath, QFontMetrics,
)
from PySide6.QtWidgets import QWidget, QSizePolicy

from ..model.data_model import GridModel


# Chart colours (light theme)
_COL_BG        = QColor(248, 250, 252)
_COL_GRID      = QColor(210, 215, 220)
_COL_AXIS      = QColor(100, 100, 110)
_COL_CURVE     = QColor(30,  120, 220)      # blue line
_COL_FILL      = QColor(30,  120, 220, 40)  # semi-transparent fill under curve
_COL_MARKER    = QColor(210, 50,  50)       # red vertical cursor
_COL_LABEL     = QColor(60,  60,  70)
_COL_TITLE     = QColor(20,  20,  30)
_COL_HIGHLIGHT = QColor(220, 140, 20, 230)  # dot at current step


class SeaLevelPanel(QWidget):
    """Widget that draws a sea-level vs. time chart with an interactive cursor."""

    stepClicked = Signal(int)   # emitted when user clicks a timestep

    # margins (px) around the plot area
    _ML = 58   # left  (y-axis labels)
    _MR = 14   # right
    _MT = 28   # top   (title)
    _MB = 36   # bottom (x-axis labels)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._model: GridModel | None = None
        self._current_step: int = 0
        self._sea_levels: list[float] = []
        self._times: list[float] = []

        self.setMinimumHeight(120)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self.setMouseTracking(True)
        self._hover_step: int | None = None

    # ── public API ────────────────────────────────────────────────────────────

    def set_model(self, model: GridModel):
        self._model = model
        self._sea_levels = [ts.sea_level for ts in model.time_steps]
        self._times      = [ts.time      for ts in model.time_steps]
        self._current_step = 0
        self.update()

    def set_step(self, step: int):
        if step != self._current_step:
            self._current_step = step
            self.update()

    # ── painting ──────────────────────────────────────────────────────────────

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)

        W, H = self.width(), self.height()
        p.fillRect(0, 0, W, H, _COL_BG)

        if not self._sea_levels or len(self._sea_levels) < 2:
            p.setPen(_COL_AXIS)
            p.drawText(QRect(0, 0, W, H), Qt.AlignmentFlag.AlignCenter,
                       "No sea-level data")
            p.end()
            return

        ml, mr, mt, mb = self._ML, self._MR, self._MT, self._MB
        pw = W - ml - mr    # plot width
        ph = H - mt - mb    # plot height

        if pw < 10 or ph < 10:
            p.end()
            return

        sl = self._sea_levels
        n  = len(sl)
        sl_min = min(sl)
        sl_max = max(sl)
        sl_range = sl_max - sl_min or 1.0

        # Add 10 % padding above/below
        pad = sl_range * 0.10
        y_lo = sl_min - pad
        y_hi = sl_max + pad
        y_range = y_hi - y_lo

        def px_x(i: int) -> float:
            return ml + (i / (n - 1)) * pw

        def px_y(v: float) -> float:
            return mt + ph - ((v - y_lo) / y_range) * ph

        # ── title ──────────────────────────────────────────────────────────
        font_title = QFont()
        font_title.setPointSize(9)
        font_title.setBold(True)
        p.setFont(font_title)
        p.setPen(_COL_TITLE)
        p.drawText(QRect(ml, 4, pw, mt - 4),
                   Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   "Sea Level Curve")

        # ── y-axis grid + labels ──────────────────────────────────────────
        font_sm = QFont()
        font_sm.setPointSize(8)
        p.setFont(font_sm)

        n_yticks = max(2, min(6, ph // 30))
        for i in range(n_yticks + 1):
            v = y_lo + (i / n_yticks) * y_range
            gy = px_y(v)
            # grid line
            p.setPen(QPen(_COL_GRID, 1, Qt.PenStyle.DotLine))
            p.drawLine(int(ml), int(gy), int(W - mr), int(gy))
            # label
            p.setPen(_COL_LABEL)
            lbl = f"{v:.0f} m"
            p.drawText(QRect(0, int(gy) - 10, ml - 4, 20),
                       Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                       lbl)

        # ── x-axis labels ────────────────────────────────────────────────
        n_xticks = max(2, min(8, pw // 50))
        for i in range(n_xticks + 1):
            idx = round(i / n_xticks * (n - 1))
            gx = px_x(idx)
            p.setPen(QPen(_COL_GRID, 1, Qt.PenStyle.DotLine))
            p.drawLine(int(gx), mt, int(gx), mt + ph)
            p.setPen(_COL_LABEL)
            t_val = self._times[idx] if self._times else idx
            lbl = f"{t_val:.0f}"
            p.drawText(QRect(int(gx) - 25, H - mb + 4, 50, mb - 8),
                       Qt.AlignmentFlag.AlignCenter, lbl)

        # x-axis unit label
        p.setPen(_COL_AXIS)
        p.drawText(QRect(W - mr - 40, H - mb + 4, 40, mb - 8),
                   Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter,
                   "t")

        # ── axis borders ─────────────────────────────────────────────────
        p.setPen(QPen(_COL_AXIS, 1))
        p.drawRect(ml, mt, pw, ph)

        # ── filled area under curve ───────────────────────────────────────
        zero_y = px_y(y_lo)   # bottom of plot area acts as baseline
        path_fill = QPainterPath()
        path_fill.moveTo(px_x(0), zero_y)
        for i in range(n):
            path_fill.lineTo(px_x(i), px_y(sl[i]))
        path_fill.lineTo(px_x(n - 1), zero_y)
        path_fill.closeSubpath()
        p.setBrush(QBrush(_COL_FILL))
        p.setPen(Qt.PenStyle.NoPen)
        p.drawPath(path_fill)

        # ── curve line ───────────────────────────────────────────────────
        path_line = QPainterPath()
        path_line.moveTo(px_x(0), px_y(sl[0]))
        for i in range(1, n):
            path_line.lineTo(px_x(i), px_y(sl[i]))
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.setPen(QPen(_COL_CURVE, 2))
        p.drawPath(path_line)

        # ── hover step indicator ──────────────────────────────────────────
        if self._hover_step is not None and self._hover_step != self._current_step:
            hx = px_x(self._hover_step)
            p.setPen(QPen(QColor(180, 180, 180, 120), 1, Qt.PenStyle.DashLine))
            p.drawLine(int(hx), mt, int(hx), mt + ph)

        # ── current-step cursor ───────────────────────────────────────────
        cs = self._current_step
        cx = px_x(cs)
        p.setPen(QPen(_COL_MARKER, 2))
        p.drawLine(int(cx), mt, int(cx), mt + ph)

        # dot at curve intersection
        cy = px_y(sl[cs])
        p.setBrush(QBrush(_COL_HIGHLIGHT))
        p.setPen(QPen(_COL_MARKER, 1))
        p.drawEllipse(QPoint(int(cx), int(cy)), 5, 5)

        # value label next to dot
        lbl_text = f"{sl[cs]:.1f} m"
        lx = int(cx) + 8
        if lx + 55 > W - mr:
            lx = int(cx) - 63
        p.setPen(_COL_HIGHLIGHT)
        font_val = QFont()
        font_val.setPointSize(8)
        font_val.setBold(True)
        p.setFont(font_val)
        p.drawText(QRect(lx, int(cy) - 10, 60, 20),
                   Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                   lbl_text)

        p.end()

    # ── mouse interaction ─────────────────────────────────────────────────────

    def _step_at(self, mouse_x: int) -> int | None:
        if not self._sea_levels or len(self._sea_levels) < 2:
            return None
        n  = len(self._sea_levels)
        pw = self.width() - self._ML - self._MR
        if pw <= 0:
            return None
        frac = (mouse_x - self._ML) / pw
        idx  = round(frac * (n - 1))
        return max(0, min(n - 1, idx))

    def mouseMoveEvent(self, event):
        step = self._step_at(event.position().x())
        if step != self._hover_step:
            self._hover_step = step
            self.update()

    def leaveEvent(self, event):
        self._hover_step = None
        self.update()

    def mousePressEvent(self, event):
        if event.button() == Qt.MouseButton.LeftButton:
            step = self._step_at(event.position().x())
            if step is not None:
                self.stepClicked.emit(step)
