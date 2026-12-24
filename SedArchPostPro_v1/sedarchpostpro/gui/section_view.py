"""
section_view.py  –  2-D cross-section panels for XY / XZ / YZ slices.

XY  : plan view (top-down), colour = lithology at current timestep surface.
XZ  : vertical section at fixed Y row — X horizontal, Z vertical.
YZ  : vertical section at fixed X col — Y horizontal, Z vertical.

All sections show stacked geological layers up to the current timestep.
"""

from __future__ import annotations

import math
import numpy as np

from PySide6.QtCore import Qt, QPointF, QRectF
from PySide6.QtGui import (
    QImage, QPainter, QColor, QPen, QFont, QPixmap, QPolygonF,
)
from PySide6.QtWidgets import (
    QHBoxLayout, QLabel, QSizePolicy, QSlider, QVBoxLayout, QWidget,
)

from ..model.data_model import GridModel
from .north_arrow import draw_north_arrow
from . import colouring
from .colouring import ColorSpec


# ── margins reserved for axis labels ──────────────────────────────────────────
_ML = 46   # left  (Z labels)
_MB = 28   # bottom (X/Y labels)
_MT = 18   # top
_MR = 8    # right

_BG = (245, 247, 250, 255)   # background RGBA


class SectionView(QWidget):
    """GPU-free 2-D cross-section rendered via numpy + QPainter."""

    def __init__(self, section_type: str, parent=None):
        super().__init__(parent)
        assert section_type in ("XY", "XZ", "YZ")
        self._stype        = section_type
        self._model: GridModel | None = None
        self._sed_colors:  list[tuple] = []
        self._current_step = 0
        self._slice_idx    = 0        # row for XZ, col for YZ
        self._v_exag       = 2.0
        self._lith_cache:  dict[int, np.ndarray] = {}   # ts_idx → (ny, nx, 3)
        self._color_spec   = ColorSpec()
        self._pixmap:      QPixmap | None = None
        self.show_strati_lines = True
        # XY Z-depth slider state
        self._z_val  = 0.0
        self._z_min  = 0.0
        self._z_max  = 1.0

        self._build_ui()
        self.setMinimumSize(220, 160)
        self.setSizePolicy(QSizePolicy.Policy.Expanding,
                           QSizePolicy.Policy.Expanding)

    # ── public API ────────────────────────────────────────────────────────────

    def set_model(self, model: GridModel, sed_colors: list[tuple]):
        self._model       = model
        self._sed_colors  = sed_colors
        self._color_spec  = ColorSpec(colouring.default_mode(model))
        self._lith_cache.clear()
        if self._stype == "XZ":
            self._slice_idx = model.ny // 2
            if self._slice_slider:
                self._slice_slider.setRange(0, model.ny)
                self._slice_slider.setValue(self._slice_idx)
        elif self._stype == "YZ":
            self._slice_idx = model.nx // 2
            if self._slice_slider:
                self._slice_slider.setRange(0, model.nx)
                self._slice_slider.setValue(self._slice_idx)
        elif self._stype == "XY":
            _, _, self._z_min, self._z_max = model.get_extent()
            self._z_val = self._z_max   # start at top surface
            if hasattr(self, "_z_slider"):
                self._z_slider.blockSignals(True)
                self._z_slider.setValue(1000)
                self._z_slider.blockSignals(False)
                self._z_lbl.setText(f"Z: {self._z_val:.0f} m")
                single = model.nsteps == 1
                self._z_lbl.setVisible(not single)
                self._z_slider.setVisible(not single)
        self._rebuild()

    def refresh_geometry(self):
        """The surfaces of the model changed (elevation / depth / flat)."""
        if self._model is None:
            return
        self._lith_cache.clear()
        if self._stype == "XY":
            _, _, self._z_min, self._z_max = self._model.get_extent()
            self._z_val = self._z_max
        self._rebuild()

    def set_step(self, step: int):
        self._current_step = step
        self._rebuild()

    def set_sed_colors(self, colors: list[tuple]):
        self._sed_colors = colors
        self._lith_cache.clear()
        self._rebuild()

    def set_color_spec(self, spec: ColorSpec):
        self._color_spec = spec.copy()
        self._lith_cache.clear()
        self._rebuild()

    def set_v_exag(self, v: float):
        self._v_exag = v
        self._rebuild()

    def set_show_strati_lines(self, val: bool):
        self.show_strati_lines = val
        self.update()

    # ── UI ────────────────────────────────────────────────────────────────────

    def _build_ui(self):
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)

        # Control row: Z-depth slider for XY, row/col slider for XZ/YZ
        self._slice_slider: QSlider | None = None
        ctrl = QWidget()
        row  = QHBoxLayout(ctrl)
        row.setContentsMargins(4, 2, 4, 0)
        if self._stype == "XY":
            self._z_lbl = QLabel("Z: 0 m")
            self._z_lbl.setFixedWidth(80)
            self._z_slider = QSlider(Qt.Orientation.Horizontal)
            self._z_slider.setRange(0, 1000)
            self._z_slider.setValue(1000)
            self._z_slider.valueChanged.connect(self._on_z_slice)
            row.addWidget(self._z_lbl)
            row.addWidget(self._z_slider)
        else:
            axis = "Y row" if self._stype == "XZ" else "X col"
            self._slice_lbl = QLabel(f"{axis}: 0")
            self._slice_lbl.setFixedWidth(72)
            self._slice_slider = QSlider(Qt.Orientation.Horizontal)
            self._slice_slider.setRange(0, 0)
            self._slice_slider.valueChanged.connect(self._on_slice)
            row.addWidget(self._slice_lbl)
            row.addWidget(self._slice_slider)
        ctrl.setFixedHeight(24)
        lay.addStretch(1)
        lay.addWidget(ctrl)

    # ── slots ─────────────────────────────────────────────────────────────────

    def _on_slice(self, val: int):
        self._slice_idx = val
        axis = "Y row" if self._stype == "XZ" else "X col"
        self._slice_lbl.setText(f"{axis}: {val}")
        self._rebuild()

    def _on_z_slice(self, val: int):
        frac = val / 1000.0
        self._z_val = self._z_min + frac * (self._z_max - self._z_min)
        self._z_lbl.setText(f"Z: {self._z_val:.0f} m")
        self._rebuild()

    # ── resize ────────────────────────────────────────────────────────────────

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._rebuild()

    # ── rendering ─────────────────────────────────────────────────────────────

    def _img_rect(self) -> tuple[int, int, int, int]:
        """Return (x0, y0, W, H) of the image area inside the axis margins."""
        w = max(self.width()  - _ML - _MR, 8)
        h = max(self.height() - _MT - _MB - 24, 8)
        return _ML, _MT, w, h

    def _rebuild(self):
        if not self._model:
            self.update()
            return
        x0, y0, W, H = self._img_rect()
        if self._stype == "XY":
            img = self._render_xy(W, H)
        elif self._stype == "XZ":
            img = self._render_xz(W, H)
        else:
            img = self._render_yz(W, H)

        if img is not None:
            self._pixmap = QPixmap.fromImage(img)
        self.update()

    # ── QPainter paintEvent ───────────────────────────────────────────────────

    def paintEvent(self, event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)

        # Light background for whole widget
        painter.fillRect(self.rect(), QColor(245, 247, 250))

        if not self._model:
            painter.setPen(QColor(120, 120, 130))
            painter.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter,
                             "No model loaded")
            painter.end()
            return

        x0, y0, W, H = self._img_rect()

        # Draw image
        if self._pixmap:
            painter.drawPixmap(x0, y0, W, H, self._pixmap)

        # Border
        painter.setPen(QPen(QColor(160, 160, 170), 1))
        painter.drawRect(QRectF(x0, y0, W, H))

        # Strati lines overlay
        self._draw_strati_lines(painter, x0, y0, W, H)

        # Axis labels
        self._draw_axes(painter, x0, y0, W, H)

        # North arrow on the plan view (top-right corner of the map)
        if self._stype == "XY":
            nx, ny = self._model.north_xy()
            s = max(16.0, min(26.0, min(W, H) * 0.18))
            draw_north_arrow(painter, x0 + W - s / 2 - 12, y0 + s / 2 + 12,
                             nx, -ny, s)

        painter.end()

    def _draw_strati_lines(self, p: QPainter, x0, y0, W, H):
        """Draw grey surface-boundary lines for each visible layer."""
        if not self.show_strati_lines or not self._model:
            return
        m    = self._model
        ve   = self._v_exag
        step = min(self._current_step, m.nsteps - 1)
        pen  = QPen(QColor(140, 140, 140), 1)
        p.setPen(pen)

        if self._stype == "XY":
            # Perimeter boundary of the full grid extent in plan view
            p.drawRect(QRectF(x0 + 1, y0 + 1, W - 2, H - 2))

        else:
            _, _, zmin, zmax = m.get_extent()
            zmin_e  = zmin * ve
            zmax_e  = zmax * ve
            z_range = max(zmax_e - zmin_e, 1.0)

            if self._stype == "XZ":
                row    = min(self._slice_idx, m.ny)
                n_nodes = m.nx + 1
                def _profile(ts_idx):
                    return surfaces[ts_idx][row, :]   # (nx_n,)
            else:  # YZ
                col    = min(self._slice_idx, m.nx)
                n_nodes = m.ny + 1
                def _profile(ts_idx):
                    return surfaces[ts_idx][:, col]   # (ny_n,)

            surfaces = m.view_surfaces(step)
            for i in range(step + 1):
                profile = _profile(i)
                pts = QPolygonF()
                for j in range(n_nodes):
                    px = x0 + j * (W - 1) / max(n_nodes - 1, 1)
                    z  = float(profile[j]) * ve
                    py = y0 + (zmax_e - z) / z_range * H
                    pts.append(QPointF(px, py))
                p.drawPolyline(pts)

    def _draw_axes(self, p: QPainter, x0, y0, W, H):
        m   = self._model
        ve  = self._v_exag
        _, _, zmin, zmax = m.get_extent()
        font = QFont("Arial", 7)
        p.setFont(font)
        p.setPen(QColor(50, 50, 60))

        if self._stype == "XY":
            # bottom: X (metres)
            tx = m.nx * m.cell_side
            for frac in [0.0, 0.25, 0.5, 0.75, 1.0]:
                px = x0 + int(frac * W)
                lbl = f"{frac * tx / 1000:.1f} km"
                p.drawText(QRectF(px - 28, y0 + H + 3, 56, 14),
                           Qt.AlignmentFlag.AlignHCenter, lbl)
            # left: Y
            ty = m.ny * m.cell_side
            for frac in [0.0, 0.5, 1.0]:
                py = y0 + int(frac * H)
                lbl = f"{(1 - frac) * ty / 1000:.1f}"
                p.drawText(QRectF(x0 - _ML, py - 7, _ML - 3, 14),
                           Qt.AlignmentFlag.AlignRight, lbl)
            # title
            step = min(self._current_step, m.nsteps - 1)
            t    = m.time_steps[step].time
            p.setPen(QColor(20, 20, 30))
            p.setFont(QFont("Arial", 8, QFont.Weight.Bold))
            p.drawText(QRectF(x0, y0 - _MT, W, _MT),
                       Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter,
                       "XY  map of the surface" if m.nsteps == 1 else
                       f"XY  Z={self._z_val:.0f} m  T={t:.0f}")

        else:
            # Vertical Z axis (left)
            zmin_e, zmax_e = zmin * ve, zmax * ve
            z_range = max(zmax_e - zmin_e, 1.0)
            for frac in [0.0, 0.25, 0.5, 0.75, 1.0]:
                z  = zmax_e - frac * z_range
                py = y0 + int(frac * H)
                lbl = f"{m.z_label(z / ve):.0f}m"
                p.drawText(QRectF(x0 - _ML, py - 7, _ML - 3, 14),
                           Qt.AlignmentFlag.AlignRight, lbl)
                # tick
                p.setPen(QPen(QColor(160, 160, 170), 1))
                p.drawLine(x0, py, x0 + 4, py)
                p.setPen(QColor(50, 50, 60))

            # Horizontal axis (bottom)
            if self._stype == "XZ":
                total = m.nx * m.cell_side
                axis_lbl = "X (km)"
            else:
                total = m.ny * m.cell_side
                axis_lbl = "Y (km)"
            for frac in [0.0, 0.25, 0.5, 0.75, 1.0]:
                px  = x0 + int(frac * W)
                lbl = f"{frac * total / 1000:.1f}"
                p.drawText(QRectF(px - 22, y0 + H + 3, 44, 14),
                           Qt.AlignmentFlag.AlignHCenter, lbl)
            p.drawText(QRectF(x0, y0 + H + 14, W, 14),
                       Qt.AlignmentFlag.AlignHCenter, axis_lbl)

            # Title
            step   = min(self._current_step, m.nsteps - 1)
            t      = m.time_steps[step].time
            sl     = m.time_steps[step].sea_level
            p.setPen(QColor(20, 20, 30))
            p.setFont(QFont("Arial", 8, QFont.Weight.Bold))
            where = (f"XZ  Y-row={self._slice_idx}" if self._stype == "XZ"
                     else f"YZ  X-col={self._slice_idx}")
            if m.has_sea:
                title = f"{where}  T={t:.0f}  SL={sl:.1f}m"
            elif m.z_display == "depth":
                title = f"{where}  (depth, m)"
            else:
                title = where
            p.drawText(QRectF(x0, y0 - _MT, W, _MT),
                       Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignVCenter,
                       title)

            # Sea-level line
            sl_e = sl * ve
            if m.has_sea and zmin_e <= sl_e <= zmax_e:
                py_sl = y0 + int((zmax_e - sl_e) / z_range * H)
                p.setPen(QPen(QColor(80, 160, 255, 180), 1,
                              Qt.PenStyle.DashLine))
                p.drawLine(x0, py_sl, x0 + W, py_sl)

    # ── colour helpers ────────────────────────────────────────────────────────

    def _lith_array(self, ts_idx: int) -> np.ndarray:
        """(ny_n, nx_n, 3) uint8 node colours of the colour mode, cached per timestep."""
        if ts_idx in self._lith_cache:
            return self._lith_cache[ts_idx]

        m = self._model
        rgb = colouring.node_rgb(m, ts_idx, self._color_spec,
                                 self._sed_colors)
        arr = (np.clip(rgb, 0, 1) * 255).astype(np.uint8)
        self._lith_cache[ts_idx] = arr
        return arr

    # ── section renderers ─────────────────────────────────────────────────────

    def _render_xy(self, W: int, H: int) -> QImage | None:
        """Horizontal slice at self._z_val — shows lithology at that elevation.
        A model of one surface is shown as a map of it (its colours)."""
        m        = self._model
        if m.nsteps == 1:
            return self._to_qimage(self._lith_array(0), W, H)
        step     = min(self._current_step, m.nsteps - 1)
        n_layers = step + 1
        z        = self._z_val

        # Stack tops for all layers up to current step: (n_layers, ny_n, nx_n)
        tops = np.stack([z.astype(np.float32)
                         for z in m.view_surfaces(step)], axis=0)

        # Bottoms: layer 0 starts at global zmin; layer i starts at top of i-1
        _, _, z_floor, _ = m.get_extent()
        bottoms      = np.empty_like(tops)
        bottoms[0]   = z_floor
        bottoms[1:]  = tops[:-1]

        # covered[i, row, col] = True if layer i contains elevation z
        covered = (z >= bottoms) & (z < tops)           # (n_layers, ny_n, nx_n)

        ny_n, nx_n = tops.shape[1], tops.shape[2]
        img_rgb = np.full((ny_n, nx_n, 3), 30, dtype=np.uint8)   # dark bg

        for i in range(n_layers):
            mask = covered[i]
            if not mask.any():
                continue
            lc = self._lith_array(i)                    # (ny_n, nx_n, 3)
            img_rgb[mask] = lc[mask]

        return self._to_qimage(img_rgb, W, H)

    @staticmethod
    def _to_qimage(img_rgb: np.ndarray, W: int, H: int) -> QImage:
        """(ny, nx, 3) uint8 map, south row first, as an image W x H with
        north at the top."""
        ny_n, nx_n = img_rgb.shape[:2]
        buf = np.empty((ny_n, nx_n, 4), dtype=np.uint8)
        buf[:, :, :3] = img_rgb[::-1]       # north (last row) at the top
        buf[:, :,  3] = 255
        qimg = QImage(buf.tobytes(), nx_n, ny_n, nx_n * 4,
                      QImage.Format.Format_RGBA8888)
        return qimg.scaled(W, H,
                           Qt.AspectRatioMode.IgnoreAspectRatio,
                           Qt.TransformationMode.SmoothTransformation)

    def _render_xz(self, W: int, H: int) -> QImage | None:
        """XZ vertical section at a fixed Y row."""
        m    = self._model
        row  = min(self._slice_idx, m.ny)
        step = min(self._current_step, m.nsteps - 1)
        nx_n = m.nx + 1
        return self._render_vertical(W, H, step, nx_n, axis="x", fixed=row)

    def _render_yz(self, W: int, H: int) -> QImage | None:
        """YZ vertical section at a fixed X column."""
        m    = self._model
        col  = min(self._slice_idx, m.nx)
        step = min(self._current_step, m.nsteps - 1)
        ny_n = m.ny + 1
        return self._render_vertical(W, H, step, ny_n, axis="y", fixed=col)

    def _render_vertical(self, W, H, step, n_nodes,
                         axis: str, fixed: int) -> QImage | None:
        """Generic vertical cross-section renderer (vectorised numpy)."""
        m  = self._model
        ve = self._v_exag
        _, _, zmin, zmax = m.get_extent()

        zmin_e  = zmin * ve
        zmax_e  = zmax * ve
        z_range = max(zmax_e - zmin_e, 1.0)
        n_layers = step + 1

        # ── Gather per-layer arrays along the fixed slice ─────────────────
        surfaces = m.view_surfaces(step)

        def _get_row(ts_idx):
            rgb = self._lith_array(ts_idx)
            top = surfaces[ts_idx]
            if axis == "x":
                return rgb[fixed, :, :], top[fixed, :] * ve
            else:
                return rgb[:, fixed, :], top[:, fixed] * ve

        layer_colors = []   # each (n_nodes, 3)
        layer_ztops  = []   # each (n_nodes,)
        for i in range(n_layers):
            lc, zt = _get_row(i)
            layer_colors.append(lc)
            layer_ztops.append(zt)

        lc_arr   = np.stack(layer_colors, axis=0)              # (n_layers, n_nodes, 3)
        zt_arr   = np.stack(layer_ztops,  axis=0)              # (n_layers, n_nodes)
        zb_arr   = np.vstack([
            np.full((1, n_nodes), zmin_e, dtype=np.float32),
            zt_arr[:-1],
        ])                                                      # (n_layers, n_nodes)

        # ── Pixel grid ────────────────────────────────────────────────────
        py_1d = np.arange(H, dtype=np.float32)
        px_1d = np.arange(W, dtype=np.float32)
        PY, PX = np.meshgrid(py_1d, px_1d, indexing="ij")      # (H, W)

        # map pixel-X → node index
        j_arr = (PX * (n_nodes - 1) / max(W - 1, 1)).astype(np.int32).clip(0, n_nodes - 1)

        # map pixel-Y → elevation
        z_px = zmax_e - PY / H * z_range                        # (H, W)

        # ── Vectorised layer assignment ───────────────────────────────────
        # zt_arr[:, j_arr] → (n_layers, H, W)
        zt_px = zt_arr[:, j_arr]                                 # (n_layers, H, W)
        zb_px = zb_arr[:, j_arr]

        # mask[i, py, px] = True if layer i covers that pixel elevation
        covered = (z_px[None] >= zb_px) & (z_px[None] < zt_px)  # (n_layers, H, W)

        # Build output image
        img_arr = np.full((H, W, 4), _BG, dtype=np.uint8)

        for i in range(n_layers):
            mask = covered[i]                                    # (H, W)
            if not mask.any():
                continue
            lc = lc_arr[i, j_arr]                               # (H, W, 3)
            img_arr[:, :, :3][mask] = lc[mask]
            img_arr[:, :,  3][mask] = 255

        # Grey out pixels not covered by any layer (no data / air above surface)
        no_data = ~covered.any(axis=0)                          # (H, W)
        img_arr[no_data] = (90, 90, 90, 255)

        raw = img_arr.tobytes()
        return QImage(raw, W, H, W * 4, QImage.Format.Format_RGBA8888)
