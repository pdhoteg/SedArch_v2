"""
settings_panel.py  –  Left-hand control panel for SedArchPostPro.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox, QGroupBox, QHBoxLayout, QLabel, QPushButton,
    QScrollArea, QSlider, QSpinBox, QVBoxLayout, QWidget,
    QComboBox, QFrame, QDoubleSpinBox, QGridLayout,
)

from ..model.data_model import GridModel
from . import colouring
from .colouring import ColorSpec


class SettingsPanel(QWidget):
    # Signals emitted when user changes controls
    stepChanged        = Signal(int)
    allLayersChanged   = Signal(bool)
    layerAnimToggled   = Signal(bool)  # layer player — start/stop
    seaLevelChanged    = Signal(bool)
    wireframeChanged   = Signal(bool)
    gridChanged        = Signal(bool)
    bboxChanged        = Signal(bool)
    extBboxChanged     = Signal(bool)
    stratiLinesChanged = Signal(bool)
    alphaChanged       = Signal(float)
    vExagChanged       = Signal(float)
    resetCamera        = Signal()
    animToggled        = Signal(bool)   # True = start, False = stop
    colorSpecChanged   = Signal(object) # colouring.ColorSpec
    surfaceDisplayChanged = Signal(str) # "elevation" | "depth" | "flat"

    def __init__(self, parent=None):
        super().__init__(parent)
        self._model: GridModel | None = None
        self._anim_running = False
        self._build_ui()
        self.setFixedWidth(240)

    # ── public API ────────────────────────────────────────────────────────────

    def set_model(self, model: GridModel | None):
        self._model = model
        if model is None:
            return
        n = model.nsteps

        self._step_slider.setRange(0, max(0, n - 1))
        self._step_slider.setValue(0)
        self._step_spin.setRange(0, max(0, n - 1))
        self._step_spin.setValue(0)
        self._layer_slider.setRange(0, max(0, n - 1))
        self._layer_slider.setValue(0)
        self._update_layer_label(0, n)

        # Populate sequence label
        self._update_step_label(0)
        self._info_title.setText(f"<b>{model.title}</b>")
        self._info_grid.setText(f"Grid: {model.nx} × {model.ny} cells")
        self._info_cell.setText(f"Cell: {model.cell_side:.0f} m")
        if model.sed_diameters:
            diam_str = "  ".join(f"SED{i+1}: {d:g} mm"
                                 for i, d in enumerate(model.sed_diameters))
            self._info_seds.setText(f"Seds ({model.nsed}):\n{diam_str}")
        else:
            self._info_seds.setText(f"Sediments: {model.nsed}")
        self._info_steps.setText(f"Timesteps: {n}")
        self._fill_color_modes(model)
        one = model.surface_values is not None
        self._show_row.setVisible(one)
        if one:
            self._cmb_show.blockSignals(True)
            self._cmb_show.setCurrentIndex(
                max(0, self._cmb_show.findData(model.z_display)))
            self._cmb_show.blockSignals(False)
        self._chk_sea.setEnabled(model.has_sea)
        self._chk_sea.setChecked(model.has_sea)
        self._alpha_slider.setValue(100 if n == 1 else 85)
        self._update_extent()

    def _update_extent(self):
        model = self._model
        tx, ty, zmin, zmax = model.get_extent()
        if model.z_display == "depth":
            zmin, zmax = model.z_label(zmax), model.z_label(zmin)
        self._info_extent.setText(
            f"Extent: {tx/1000:.1f} × {ty/1000:.1f} km\n"
            f"{model.z_axis_name}: {zmin:.0f} – {zmax:.0f} m"
        )

    def surface_display_set(self):
        """The model's surface is shown another way: update the extent."""
        if self._model is not None:
            self._update_extent()

    def set_step(self, step: int):
        """Called externally (e.g. by animation timer) to advance slider."""
        self._step_slider.setValue(step)

    def set_layer(self, layer: int):
        """Called externally (e.g. by layer animation timer) to advance layer slider.
        Drives _on_layer_changed which syncs the timestep slider too."""
        self._layer_slider.setValue(layer)

    # ── UI builder ────────────────────────────────────────────────────────────

    def _build_ui(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)
        root.setSpacing(8)

        # ── Model info ────────────────────────────────────────────────────
        info_box = QGroupBox("Model Info")
        info_lay = QVBoxLayout(info_box)
        info_lay.setSpacing(2)
        self._info_title  = QLabel("(no file)")
        self._info_title.setWordWrap(True)
        self._info_grid   = QLabel()
        self._info_cell   = QLabel()
        self._info_seds   = QLabel()
        self._info_seds.setWordWrap(True)
        self._info_steps  = QLabel()
        self._info_extent = QLabel()
        self._info_extent.setWordWrap(True)
        for lbl in (self._info_title, self._info_grid, self._info_cell,
                    self._info_seds, self._info_steps, self._info_extent):
            info_lay.addWidget(lbl)
        root.addWidget(info_box)

        # ── Timestep ──────────────────────────────────────────────────────
        ts_box = QGroupBox("Timestep")
        ts_lay = QVBoxLayout(ts_box)

        self._step_label = QLabel("Step 0")
        self._step_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        ts_lay.addWidget(self._step_label)

        self._step_slider = QSlider(Qt.Orientation.Horizontal)
        self._step_slider.setRange(0, 0)
        self._step_slider.valueChanged.connect(self._on_step_changed)
        ts_lay.addWidget(self._step_slider)

        spin_row = QHBoxLayout()
        spin_row.addWidget(QLabel("Index:"))
        self._step_spin = QSpinBox()
        self._step_spin.setRange(0, 0)
        self._step_spin.valueChanged.connect(self._step_slider.setValue)
        spin_row.addWidget(self._step_spin)
        ts_lay.addLayout(spin_row)

        # Animation controls
        anim_row = QHBoxLayout()
        self._btn_play = QPushButton("▶ Play")
        self._btn_play.setCheckable(True)
        self._btn_play.toggled.connect(self._on_anim_toggled)
        self._btn_rew  = QPushButton("⏮")
        self._btn_rew.clicked.connect(lambda: self._step_slider.setValue(0))
        anim_row.addWidget(self._btn_rew)
        anim_row.addWidget(self._btn_play)
        ts_lay.addLayout(anim_row)

        root.addWidget(ts_box)

        # ── Layers ────────────────────────────────────────────────────────
        lay_box = QGroupBox("Layers")
        lay_lay = QVBoxLayout(lay_box)

        self._chk_all_layers = QCheckBox("Show all layers")
        self._chk_all_layers.setChecked(True)
        self._chk_all_layers.toggled.connect(self.allLayersChanged)
        lay_lay.addWidget(self._chk_all_layers)

        self._layer_label = QLabel("Layer 1 / 1")
        self._layer_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        lay_lay.addWidget(self._layer_label)

        self._layer_slider = QSlider(Qt.Orientation.Horizontal)
        self._layer_slider.setRange(0, 0)
        self._layer_slider.valueChanged.connect(self._on_layer_changed)
        lay_lay.addWidget(self._layer_slider)

        layer_anim_row = QHBoxLayout()
        self._btn_layer_rew = QPushButton("⏮")
        self._btn_layer_rew.clicked.connect(lambda: self._layer_slider.setValue(0))
        self._btn_layer_play = QPushButton("▶ Play")
        self._btn_layer_play.setCheckable(True)
        self._btn_layer_play.toggled.connect(self._on_layer_anim_toggled)
        self._btn_layer_end = QPushButton("⏭")
        self._btn_layer_end.clicked.connect(
            lambda: self._layer_slider.setValue(self._layer_slider.maximum())
        )
        layer_anim_row.addWidget(self._btn_layer_rew)
        layer_anim_row.addWidget(self._btn_layer_play)
        layer_anim_row.addWidget(self._btn_layer_end)
        lay_lay.addLayout(layer_anim_row)

        root.addWidget(lay_box)

        # ── Display options ───────────────────────────────────────────────
        disp_box = QGroupBox("Display")
        disp_lay = QVBoxLayout(disp_box)

        # Values of one imported surface: shown up, down or flat
        self._show_row = QWidget()
        show_lay = QHBoxLayout(self._show_row)
        show_lay.setContentsMargins(0, 0, 0, 0)
        show_lay.addWidget(QLabel("Show as:"))
        self._cmb_show = QComboBox()
        from ..model.surface_import import DISPLAYS
        for key, text in DISPLAYS:
            self._cmb_show.addItem(text, key)
        self._cmb_show.setToolTip(
            "Elevation: the values up.  Depth: the values down, the axes "
            "count depth positive downwards.  Flat map: no relief.\n"
            "The colours stay those of the values.")
        self._cmb_show.currentIndexChanged.connect(
            lambda _i: self.surfaceDisplayChanged.emit(
                self._cmb_show.currentData()))
        show_lay.addWidget(self._cmb_show, 1)
        disp_lay.addWidget(self._show_row)
        self._show_row.setVisible(False)

        self._chk_sea = QCheckBox("Sea level plane")
        self._chk_sea.setChecked(True)
        self._chk_sea.toggled.connect(self.seaLevelChanged)
        disp_lay.addWidget(self._chk_sea)

        self._chk_wire = QCheckBox("Wireframe overlay")
        self._chk_wire.setChecked(False)
        self._chk_wire.toggled.connect(self.wireframeChanged)
        disp_lay.addWidget(self._chk_wire)

        self._chk_grid = QCheckBox("Grid lines")
        self._chk_grid.setChecked(True)
        self._chk_grid.toggled.connect(self.gridChanged)
        disp_lay.addWidget(self._chk_grid)

        self._chk_bbox = QCheckBox("Inner frame")
        self._chk_bbox.setChecked(True)
        self._chk_bbox.toggled.connect(self.bboxChanged)
        disp_lay.addWidget(self._chk_bbox)

        self._chk_ext_bbox = QCheckBox("Outer frame")
        self._chk_ext_bbox.setChecked(True)
        self._chk_ext_bbox.toggled.connect(self.extBboxChanged)
        disp_lay.addWidget(self._chk_ext_bbox)

        self._chk_strati = QCheckBox("Strati Lines")
        self._chk_strati.setChecked(True)
        self._chk_strati.toggled.connect(self.stratiLinesChanged)
        disp_lay.addWidget(self._chk_strati)

        # Alpha slider
        alpha_row = QHBoxLayout()
        alpha_row.addWidget(QLabel("Opacity:"))
        self._alpha_slider = QSlider(Qt.Orientation.Horizontal)
        self._alpha_slider.setRange(10, 100)
        self._alpha_slider.setValue(85)
        self._alpha_slider.valueChanged.connect(
            lambda v: self.alphaChanged.emit(v / 100.0)
        )
        alpha_row.addWidget(self._alpha_slider)
        disp_lay.addLayout(alpha_row)

        # Vertical exaggeration slider
        vex_row = QHBoxLayout()
        self._vex_label = QLabel("V.Exag: 2×")
        vex_row.addWidget(self._vex_label)
        self._vex_slider = QSlider(Qt.Orientation.Horizontal)
        self._vex_slider.setRange(1, 100)  # 1× – 100×
        self._vex_slider.setValue(2)
        self._vex_slider.valueChanged.connect(self._on_vexag)
        vex_row.addWidget(self._vex_slider)
        disp_lay.addLayout(vex_row)

        root.addWidget(disp_box)

        # ── Colour ────────────────────────────────────────────────────────
        col_box = QGroupBox("Colour")
        col_lay = QGridLayout(col_box)
        col_lay.setContentsMargins(6, 6, 6, 6)
        col_lay.addWidget(QLabel("By:"), 0, 0)
        self._cmb_mode = QComboBox()
        self._cmb_mode.setSizeAdjustPolicy(
            QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self._cmb_mode.setMinimumContentsLength(10)
        col_lay.addWidget(self._cmb_mode, 0, 1, 1, 3)
        col_lay.addWidget(QLabel("Map:"), 1, 0)
        self._cmb_cmap = QComboBox()
        self._cmb_cmap.addItems(list(colouring.COLORMAPS))
        col_lay.addWidget(self._cmb_cmap, 1, 1, 1, 2)
        self._chk_rev = QCheckBox("Rev.")
        self._chk_rev.setToolTip("Reverse the colour map")
        col_lay.addWidget(self._chk_rev, 1, 3)
        self._chk_auto = QCheckBox("Auto range")
        self._chk_auto.setChecked(True)
        col_lay.addWidget(self._chk_auto, 2, 0, 1, 4)
        self._spin_min = QDoubleSpinBox()
        self._spin_max = QDoubleSpinBox()
        for sp in (self._spin_min, self._spin_max):
            sp.setRange(-1e12, 1e12)
            sp.setDecimals(4)
            sp.setKeyboardTracking(False)
            sp.setEnabled(False)
        col_lay.addWidget(QLabel("Min:"), 3, 0)
        col_lay.addWidget(self._spin_min, 3, 1)
        col_lay.addWidget(QLabel("Max:"), 3, 2)
        col_lay.addWidget(self._spin_max, 3, 3)
        self._cmb_mode.currentIndexChanged.connect(self._on_mode_changed)
        self._cmb_cmap.currentIndexChanged.connect(self._emit_color)
        self._chk_rev.toggled.connect(self._emit_color)
        self._chk_auto.toggled.connect(self._on_auto_toggled)
        self._spin_min.valueChanged.connect(self._emit_color)
        self._spin_max.valueChanged.connect(self._emit_color)
        root.addWidget(col_box)

        # ── Camera ────────────────────────────────────────────────────────
        cam_box = QGroupBox("Camera")
        cam_lay = QVBoxLayout(cam_box)
        self._btn_reset = QPushButton("Reset view  [R]")
        self._btn_reset.clicked.connect(self.resetCamera)
        cam_lay.addWidget(self._btn_reset)

        hint = QLabel(
            "Left-drag: orbit\n"
            "Mid-drag / scroll: zoom\n"
            "Right-drag: pan Z\n"
            "W: wireframe  A: all layers\n"
            "S: sea level  R: reset"
        )
        hint.setStyleSheet("color: #666; font-size: 10px;")
        cam_lay.addWidget(hint)
        root.addWidget(cam_box)

        root.addStretch()

    # ── colour ────────────────────────────────────────────────────────────────

    def _fill_color_modes(self, model: GridModel):
        """List what the model can be coloured by; select its default."""
        self._cmb_mode.blockSignals(True)
        self._cmb_mode.clear()
        modes = colouring.available_modes(model)
        for mode, label in modes:
            self._cmb_mode.addItem(label, mode)
        default = colouring.default_mode(model)
        idx = max(0, [m for m, _ in modes].index(default)
                  if default in dict(modes) else 0)
        self._cmb_mode.setCurrentIndex(idx)
        self._cmb_mode.blockSignals(False)
        self._chk_auto.blockSignals(True)
        self._chk_auto.setChecked(True)
        self._chk_auto.blockSignals(False)
        self._sync_range()

    def _sync_range(self):
        """Show the data range of the mode in the min / max boxes."""
        lith = self._cmb_mode.currentData() in (None, "lithcolor")
        for w in (self._cmb_cmap, self._chk_rev, self._chk_auto):
            w.setEnabled(not lith)
        auto = self._chk_auto.isChecked()
        for sp in (self._spin_min, self._spin_max):
            sp.setEnabled(not lith and not auto)
        if self._model is None or lith or not auto:
            return
        lo, hi = colouring.value_range(self._model, self._cmb_mode.currentData())
        for sp, v in ((self._spin_min, lo), (self._spin_max, hi)):
            sp.blockSignals(True)
            sp.setValue(v)
            sp.blockSignals(False)

    def _on_mode_changed(self, _idx):
        self._chk_auto.blockSignals(True)
        self._chk_auto.setChecked(True)
        self._chk_auto.blockSignals(False)
        self._sync_range()
        self._emit_color()

    def _on_auto_toggled(self, _checked):
        self._sync_range()
        self._emit_color()

    def color_spec(self) -> ColorSpec:
        auto = self._chk_auto.isChecked()
        return ColorSpec(self._cmb_mode.currentData() or "lithcolor",
                         self._cmb_cmap.currentText(), self._chk_rev.isChecked(),
                         None if auto else self._spin_min.value(),
                         None if auto else self._spin_max.value())

    def _emit_color(self, *_):
        if self._model is not None:
            self.colorSpecChanged.emit(self.color_spec())

    # ── slots ─────────────────────────────────────────────────────────────────

    def _on_step_changed(self, val: int):
        self._step_spin.blockSignals(True)
        self._step_spin.setValue(val)
        self._step_spin.blockSignals(False)
        # Keep layer slider in sync
        self._layer_slider.blockSignals(True)
        self._layer_slider.setValue(val)
        self._layer_slider.blockSignals(False)
        n = self._layer_slider.maximum() + 1
        self._update_layer_label(val, n)
        self._update_step_label(val)
        self.stepChanged.emit(val)

    def _update_step_label(self, val: int):
        if self._model and self._model.time_steps:
            ts = self._model.time_steps[val]
            self._step_label.setText(
                f"Step {val}  |  T = {ts.time:.0f}  |  SL = {ts.sea_level:.1f} m"
            )
        else:
            self._step_label.setText(f"Step {val}")

    def _on_vexag(self, val: int):
        self._vex_label.setText(f"V.Exag: {val}×")
        self.vExagChanged.emit(float(val))

    def _on_anim_toggled(self, checked: bool):
        self._anim_running = checked
        self._btn_play.setText("⏸ Pause" if checked else "▶ Play")
        self.animToggled.emit(checked)

    def _on_layer_changed(self, val: int):
        # Keep timestep slider in sync
        self._step_slider.blockSignals(True)
        self._step_slider.setValue(val)
        self._step_slider.blockSignals(False)
        self._step_spin.blockSignals(True)
        self._step_spin.setValue(val)
        self._step_spin.blockSignals(False)
        self._update_step_label(val)
        n = self._layer_slider.maximum() + 1
        self._update_layer_label(val, n)
        self.stepChanged.emit(val)   # drives current_step in gl_view

    def _update_layer_label(self, val: int, total: int):
        self._layer_label.setText(f"Layer {val + 1} / {max(total, 1)}")

    def _on_layer_anim_toggled(self, checked: bool):
        self._btn_layer_play.setText("⏸ Pause" if checked else "▶ Play")
        self.layerAnimToggled.emit(checked)
