"""
main_window.py  –  SedArchPostPro main window: the 3D viewer (with the
sections and the sea-level curve) and the Post-Processing tab.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, QTimer, QSettings
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QDialog, QDialogButtonBox, QDockWidget,
    QDoubleSpinBox, QFileDialog, QFormLayout, QHBoxLayout,
    QLabel, QLineEdit, QMainWindow, QMenu, QRadioButton, QScrollArea,
    QStatusBar, QTabWidget, QWidget,
)

from .gl_view import GLView
from .section_view import SectionView
from .settings_panel import SettingsPanel
from .sea_level_panel import SeaLevelPanel
from ..model.grid_parser import GridParser, GridParseError, NeedKeywords
from ..model import keyword_map
from .keyword_dialog import KeywordDialog
from ..model import surface_import
from ..model import hdf5_model
from ..model.surface_import import SurfaceError


APP_TITLE = "SedArchPostPro"


class MainWindow(QMainWindow):
    def __init__(self, filepath: str | None = None, workdir: str = "",
                 tool: str = ""):
        super().__init__()
        self.setWindowTitle(APP_TITLE)
        self.resize(1440, 900)

        # ── Central layout: 3D viewer and Post-Processing tabs ──────────────────────
        central = QWidget()
        self._tabs = QTabWidget()
        self._tabs.setDocumentMode(True)
        self._tabs.addTab(central, "3D Viewer")
        from .tools_panel import ToolsWorkspace
        self._tools = ToolsWorkspace(workdir, tool)
        self._tabs.addTab(self._tools, "Post-Processing")
        self.setCentralWidget(self._tabs)
        layout = QHBoxLayout(central)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)

        self._panel = SettingsPanel()
        self._gl    = GLView()

        panel_scroll = QScrollArea()
        panel_scroll.setWidget(self._panel)
        panel_scroll.setWidgetResizable(True)
        panel_scroll.setHorizontalScrollBarPolicy(
            Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        panel_scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        panel_scroll.setFixedWidth(self._panel.width() + 16)
        layout.addWidget(panel_scroll)
        layout.addWidget(self._gl, stretch=1)

        # ── Status bar ────────────────────────────────────────────────────
        self._status = QStatusBar()
        self.setStatusBar(self._status)
        self._tools.message.connect(lambda t: self._status.showMessage(t, 15000))
        self._tools.showInViewer.connect(self._show_in_viewer)
        self._tabs.currentChanged.connect(self._tab_changed)
        self._hidden_docks: list = []
        self._status.showMessage("Open a SedArch result (.grid, .gridb), run file (.toml) or surface (X Y Z, IRAP, Surfer, ESRI, ZMAP+, HDF5) to begin.")

        # ── Recent files (persisted via QSettings) ────────────────────────
        self._MAX_RECENT = 10
        settings = QSettings()
        self._recent_files: list[str] = list(
            settings.value("recentFiles", []) or []
        )

        # ── Menu bar ──────────────────────────────────────────────────────
        self._build_menu()

        # ── Animation timers ──────────────────────────────────────────────
        self._anim_timer = QTimer(self)
        self._anim_timer.setInterval(600)   # ~1.7 fps animation
        self._anim_timer.timeout.connect(self._anim_tick)

        self._layer_anim_timer = QTimer(self)
        self._layer_anim_timer.setInterval(600)
        self._layer_anim_timer.timeout.connect(self._layer_anim_tick)

        # ── Wire signals ──────────────────────────────────────────────────
        p, g = self._panel, self._gl
        p.stepChanged.connect(g.set_current_step)
        p.allLayersChanged.connect(g.set_show_all_layers)
        p.seaLevelChanged.connect(g.set_show_sea_level)
        p.wireframeChanged.connect(g.set_wireframe)
        p.alphaChanged.connect(g.set_layer_alpha)
        p.vExagChanged.connect(g.set_v_exag)
        p.gridChanged.connect(g.set_show_grid)
        p.bboxChanged.connect(g.set_show_bbox)
        p.extBboxChanged.connect(g.set_show_ext_bbox)
        p.stratiLinesChanged.connect(g.set_show_strati_lines)
        p.resetCamera.connect(g.reset_camera)
        p.animToggled.connect(self._on_anim_toggled)
        p.layerAnimToggled.connect(self._on_layer_anim_toggled)

        # The legend is a movable overlay inside the 3D view (gl_view._draw_legend)
        # Colour picks in gl_view emit sedColorsChanged → update section views
        g.sedColorsChanged.connect(self._on_sed_colors_changed)

        # ── Sea-level curve dock ───────────────────────────────────────────
        self._sea_panel = SeaLevelPanel()
        dock_sl = QDockWidget("Sea Level Curve", self)
        dock_sl.setWidget(self._sea_panel)
        dock_sl.setMinimumSize(200, 120)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock_sl)
        p.stepChanged.connect(self._sea_panel.set_step)
        self._sea_panel.stepClicked.connect(p.set_step)

        # ── Cross-section panels ───────────────────────────────────────────
        self._sec_xy = SectionView("XY")
        self._sec_xz = SectionView("XZ")
        self._sec_yz = SectionView("YZ")

        dock_xy = QDockWidget("XY – Plan View", self)
        dock_xy.setWidget(self._sec_xy)
        dock_xy.setMinimumHeight(160)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock_xy)

        dock_xz = QDockWidget("XZ – Section (W-E)", self)
        dock_xz.setWidget(self._sec_xz)
        dock_xz.setMinimumHeight(160)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock_xz)

        dock_yz = QDockWidget("YZ – Section (S-N)", self)
        dock_yz.setWidget(self._sec_yz)
        dock_yz.setMinimumHeight(160)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock_yz)

        # Wire step + v_exag changes into section views
        p.stepChanged.connect(self._sec_xy.set_step)
        p.stepChanged.connect(self._sec_xz.set_step)
        p.stepChanged.connect(self._sec_yz.set_step)
        p.vExagChanged.connect(self._sec_xz.set_v_exag)
        p.vExagChanged.connect(self._sec_yz.set_v_exag)
        p.stratiLinesChanged.connect(self._sec_xy.set_show_strati_lines)
        p.stratiLinesChanged.connect(self._sec_xz.set_show_strati_lines)
        p.stratiLinesChanged.connect(self._sec_yz.set_show_strati_lines)
        p.colorSpecChanged.connect(g.set_color_spec)
        for sec in (self._sec_xy, self._sec_xz, self._sec_yz):
            p.colorSpecChanged.connect(sec.set_color_spec)
        p.surfaceDisplayChanged.connect(self._set_surface_display)
        self._docks = [dock_sl, dock_xy, dock_xz, dock_yz]

        # ── Load initial file ─────────────────────────────────────────────
        if filepath:
            self._load_file(filepath)

    # ── File loading ──────────────────────────────────────────────────────────

    def _load_file(self, path: str, ask_keywords: bool = False):
        self._status.showMessage(f"Loading {Path(path).name} …")
        QApplication.processEvents()
        try:
            if ask_keywords:
                model = self._load_with_keywords(path)
            elif (surface_import.is_surface_file(path)
                    and not keyword_map.is_keyword_text(path)):
                model = self._import_surface(path)
            else:
                model = self._load_keyword_file(path)
            if model is None:
                self._status.showMessage("Loading cancelled.")
                return
        except (GridParseError, SurfaceError) as e:
            self._status.showMessage(f"Error: {e}")
            return

        self._gl.set_model(model)
        self._panel.set_model(model)
        self._sea_panel.set_model(model)

        sed_colors = self._gl._sed_colors
        self._sec_xy.set_model(model, sed_colors)
        self._sec_xz.set_model(model, sed_colors)
        self._sec_yz.set_model(model, sed_colors)

        tx, ty, zmin, zmax = model.get_extent()
        self._status.showMessage(
            f"Loaded: {model.title}  |  "
            f"{model.nx}×{model.ny} cells @ {model.cell_side:.0f} m  |  "
            f"{model.nsteps} timesteps  |  "
            f"Z: {zmin:.0f}–{zmax:.0f} m"
        )
        if model.source_info:
            self._status.showMessage(self._status.currentMessage()
                                     + f"  |  {model.source_info}")
        self.setWindowTitle(f"{APP_TITLE} – {Path(path).name}")
        self._add_recent(path)
        if Path(path).suffix.lower() in (".grid", ".gridb"):
            self._tools.use_input(str(Path(path).resolve()))

    # ── Menu ──────────────────────────────────────────────────────────────────

    def _build_menu(self):
        mb = self.menuBar()

        # File
        file_menu = mb.addMenu("&File")

        act_open = QAction("&Open…", self)
        act_open.setShortcut(QKeySequence.StandardKey.Open)
        act_open.triggered.connect(self._open_dialog)
        file_menu.addAction(act_open)

        act_open_kw = QAction("Open with &Keywords…", self)
        act_open_kw.setShortcut("Ctrl+Shift+O")
        act_open_kw.setStatusTip("Open a KEYWORD = value file, saying which "
                                 "keyword holds the surfaces, times, ...")
        act_open_kw.triggered.connect(self._open_with_keywords_dialog)
        file_menu.addAction(act_open_kw)

        # Recent submenu
        self._recent_menu = QMenu("Open &Recent", self)
        file_menu.addMenu(self._recent_menu)
        self._rebuild_recent_menu()

        file_menu.addSeparator()

        exp_menu = file_menu.addMenu("&Export")
        for label, kind in (("&GPM HDF5…", "gpm"), ("&ParaView / NetCDF…", "paraview"),
                            ("&QGIS GeoTIFF…", "geotiff"),
                            ("&CSV of Properties…", "csv")):
            act = QAction(label, self)
            act.triggered.connect(lambda _=False, k=kind: self._export(k))
            exp_menu.addAction(act)
        exp_menu.addSeparator()
        act_export = QAction("&Image…", self)
        act_export.setShortcut("Ctrl+E")
        act_export.triggered.connect(self._export_image)
        exp_menu.addAction(act_export)

        file_menu.addSeparator()

        act_close = QAction("&Close Current", self)
        act_close.setShortcut("Ctrl+W")
        act_close.triggered.connect(self._close_current)
        file_menu.addAction(act_close)

        file_menu.addSeparator()

        act_quit = QAction("&Quit", self)
        act_quit.setShortcut(QKeySequence.StandardKey.Quit)
        act_quit.triggered.connect(QApplication.quit)
        file_menu.addAction(act_quit)

        # View
        view_menu = mb.addMenu("&View")
        act_reset = QAction("&Reset Camera  [R]", self)
        act_reset.triggered.connect(self._gl.reset_camera)
        view_menu.addAction(act_reset)
        act_wire = QAction("Toggle &Wireframe  [W]", self)
        act_wire.triggered.connect(
            lambda: self._gl.set_wireframe(not self._gl.show_wireframe)
        )
        view_menu.addAction(act_wire)
        act_sea = QAction("Toggle &Sea Level  [S]", self)
        act_sea.triggered.connect(
            lambda: self._gl.set_show_sea_level(not self._gl.show_sea_level)
        )
        view_menu.addAction(act_sea)
        act_layers = QAction("Toggle &All Layers  [A]", self)
        act_layers.triggered.connect(
            lambda: self._gl.set_show_all_layers(not self._gl.show_all_layers)
        )
        view_menu.addAction(act_layers)

        # Help
        # Tools
        from .tools_panel import TOOLS
        tools_menu = mb.addMenu("&Post-Processing")
        for i, (name, _, summary) in enumerate(TOOLS):
            act = QAction(name, self)
            act.setStatusTip(summary)
            act.triggered.connect(lambda _=False, i=i: self._open_tool(i))
            tools_menu.addAction(act)
        tools_menu.addSeparator()
        act_use = QAction("Use the Open Model as Tool Input", self)
        act_use.triggered.connect(self._use_model_as_input)
        tools_menu.addAction(act_use)

        help_menu = mb.addMenu("&Help")
        act_about = QAction("&About SedArchPostPro", self)
        act_about.triggered.connect(self._show_about)
        help_menu.addAction(act_about)

    def _open_dialog(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open SedArch File", "",
            "All supported (*.grid *.gridb *.toml *.hdf5 *.h5 *.he5 "
            + surface_import.FILE_FILTER.split("(", 1)[1] + ";;"
            "SedArch files (*.grid *.gridb *.toml);;"
            "Results (*.grid *.gridb);;Run files (*.toml);;"
            "Unknown Keyword Format (*.*);;"
            + surface_import.FILE_FILTER + ";;"
            + hdf5_model.FILE_FILTER + ";;All files (*)"
        )
        if path:
            self._load_file(path)

    # ── keyword files of unknown keywords ─────────────────────────────────

    def _load_keyword_file(self, path: str):
        """Load with the usual keywords; ask for them when the surfaces are
        not found."""
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            return GridParser(path).parse()
        except NeedKeywords as e:
            QApplication.restoreOverrideCursor()
            return self._ask_keywords(path, e.scan, e.guess, str(e))
        finally:
            if QApplication.overrideCursor() is not None:
                QApplication.restoreOverrideCursor()

    def _load_with_keywords(self, path: str):
        """File ▸ Open with Keywords: always say which keyword is which."""
        from ..model.grid_parser import scan_binary
        if path.lower().endswith(".gridb"):
            scan = scan_binary(path)
        elif keyword_map.is_keyword_text(path):
            scan = keyword_map.scan_keywords(path)
        else:
            raise GridParseError(f"'{Path(path).name}' has no "
                                 "KEYWORD = value lines")
        guess = keyword_map.guess_map(scan)
        return self._ask_keywords(path, scan, guess, "")

    def _ask_keywords(self, path, scan, guess, message):
        dlg = KeywordDialog(self, scan, guess, message)
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return None
        kmap = dlg.keyword_map()
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            return GridParser(path).parse(kmap)
        finally:
            QApplication.restoreOverrideCursor()

    def _open_with_keywords_dialog(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open a Keyword File", "",
            "Unknown Keyword Format (*.*)")
        if path:
            self._load_file(path, ask_keywords=True)

    def _set_surface_display(self, display: str):
        """Show the imported surface's values up, down or flat."""
        m = self._gl._model
        if m is None or m.surface_values is None:
            return
        surface_import.set_display(m, display)
        self._gl.refresh_geometry()
        for sec in (self._sec_xy, self._sec_xz, self._sec_yz):
            sec.refresh_geometry()
        self._panel.surface_display_set()

    def _import_surface(self, path: str):
        """Read a surface of another program; ask whether z is a depth and,
        for scattered points, the cell side. None when cancelled."""
        surf = surface_import.read_surface(path)
        dlg = _ImportDialog(self, surf)
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return None
        self._status.showMessage(f"Building the surface of {Path(path).name} …")
        QApplication.processEvents()
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            model = surface_import.surface_to_model(surf, dlg.cellside())
        finally:
            QApplication.restoreOverrideCursor()
        name = dlg.property_name()
        if name:
            surface_import.as_property(model, name, dlg.relief())
        elif dlg.depths():
            surface_import.init_values(model, "Depth (m)", "depth")
        return model

    # ── Viewer and tools ──────────────────────────────────────────────────────

    def _tab_changed(self, index: int):
        """The docks (sections, sea level) belong to the 3D viewer tab."""
        if self._tabs.widget(index) is self._tools:
            self._hidden_docks = [d for d in self._docks if d.isVisible()]
            for d in self._hidden_docks:
                d.hide()
        else:
            for d in self._hidden_docks:
                d.show()
            self._hidden_docks = []

    def _show_in_viewer(self, path: str):
        self._tabs.setCurrentIndex(0)
        self._load_file(path)

    def _open_tool(self, i: int):
        self._tabs.setCurrentWidget(self._tools)
        self._tools.tools.setCurrentRow(i)

    def _use_model_as_input(self):
        m = self._gl._model
        f = Path(m.filename) if m and m.filename else None
        if not f or f.suffix.lower() not in (".grid", ".gridb"):
            self._status.showMessage("The tools read .grid and .gridb results: "
                                     "open one in the 3D viewer first.")
            return
        self._tools.use_input(str(f.resolve()))
        self._tabs.setCurrentWidget(self._tools)

    def _show_about(self):
        from PySide6.QtWidgets import QMessageBox
        QMessageBox.about(
            self,
            f"About {APP_TITLE}",
            f"<h3>{APP_TITLE}</h3>"
            "<p>Post-processing of stratigraphic models: a GPU-accelerated "
            "4D viewer with sections, and tools to fit, crop, average, "
            "regrid, sample wells, add rock properties, combine "
            "realizations and export models.</p>"
            "<p>Controls:<br>"
            "Left-drag: orbit &nbsp; Mid/Scroll: zoom<br>"
            "Right-drag: pan &nbsp; R: reset camera<br>"
            "W: wireframe &nbsp; A: all layers &nbsp; S: sea level</p>"
        )

    # ── Recent files ──────────────────────────────────────────────────────────

    def _add_recent(self, path: str):
        path = str(Path(path).resolve())
        if path in self._recent_files:
            self._recent_files.remove(path)
        self._recent_files.insert(0, path)
        self._recent_files = self._recent_files[:self._MAX_RECENT]
        QSettings().setValue("recentFiles", self._recent_files)
        self._rebuild_recent_menu()

    def _rebuild_recent_menu(self):
        self._recent_menu.clear()
        for path in self._recent_files:
            name = Path(path).name
            act  = QAction(name, self)
            act.setToolTip(path)
            act.triggered.connect(lambda checked, p=path: self._load_file(p))
            self._recent_menu.addAction(act)
        if not self._recent_files:
            empty = QAction("(none)", self)
            empty.setEnabled(False)
            self._recent_menu.addAction(empty)
        else:
            self._recent_menu.addSeparator()
            act_clear = QAction("Clear Recent", self)
            act_clear.triggered.connect(self._clear_recent)
            self._recent_menu.addAction(act_clear)

    def _clear_recent(self):
        self._recent_files.clear()
        QSettings().setValue("recentFiles", [])
        self._rebuild_recent_menu()

    # ── Export data ───────────────────────────────────────────────────────────

    def _export(self, kind: str):
        m = self._gl._model
        if not m or not m.nsteps:
            self._status.showMessage("No model loaded — nothing to export.")
            return
        from .export_dialog import ExportDialog
        dlg = ExportDialog(self, m, kind, self._gl.current_step)
        if dlg.exec() != QDialog.DialogCode.Accepted or not dlg.files:
            return
        f = dlg.files
        folder = f[0].parent
        names = [p.name for p in f if p.parent == folder]
        more = len(f) - len(names)
        self._status.showMessage(
            f"Exported {len(f)} file(s) to {folder}: " + ", ".join(names[:4])
            + (" …" if len(names) > 4 else "")
            + (f" (+{more} in {f[1].parent.name}/)" if more else ""), 15000)

    # ── Export image ──────────────────────────────────────────────────────────

    def _export_image(self):
        if not self._gl._model:
            self._status.showMessage("No model loaded — nothing to export.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Image", "", "PNG (*.png);;JPEG (*.jpg *.jpeg);;BMP (*.bmp)"
        )
        if not path:
            return
        pixmap = self._gl.grab()
        if pixmap.save(path):
            self._status.showMessage(f"Image saved: {Path(path).name}")
        else:
            self._status.showMessage(f"Failed to save image: {path}")

    # ── Close current ─────────────────────────────────────────────────────────

    def _close_current(self):
        if not self._gl._model:
            return
        # Clear model from all views
        self._gl._model = None
        self._gl._surface_meshes.clear()
        self._gl._grid_meshes.clear()
        self._gl._strati_meshes.clear()
        self._gl.update()
        for sv in (self._sec_xy, self._sec_xz, self._sec_yz):
            sv._model = None
            sv._lith_cache.clear()
            sv._pixmap = None
            sv.update()
        self._panel.set_model(None)
        self._sea_panel._model = None
        self._sea_panel._sea_levels = []
        self._sea_panel._times = []
        self._sea_panel.update()
        self._panel._info_title.setText("(no file)")
        self._panel._info_grid.setText("")
        self._panel._info_cell.setText("")
        self._panel._info_seds.setText("")
        self._panel._info_steps.setText("")
        self._panel._info_extent.setText("")
        self._panel._step_slider.setRange(0, 0)
        self._panel._step_spin.setRange(0, 0)
        self.setWindowTitle(APP_TITLE)
        self._status.showMessage("Model closed.")

    # ── Animation ─────────────────────────────────────────────────────────────

    def _on_anim_toggled(self, running: bool):
        if running:
            self._anim_timer.start()
        else:
            self._anim_timer.stop()

    def _anim_tick(self):
        if not self._gl._model:
            return
        n = self._gl._model.nsteps
        if n == 0:
            return
        next_step = (self._gl.current_step + 1) % n
        self._panel.set_step(next_step)   # triggers stepChanged → gl update

    def _on_layer_anim_toggled(self, running: bool):
        if running:
            self._layer_anim_timer.start()
        else:
            self._layer_anim_timer.stop()

    def _layer_anim_tick(self):
        if not self._gl._model:
            return
        n = self._gl._model.nsteps
        if n == 0:
            return
        # Advances the same current_step as the time player (synced)
        next_layer = (self._gl.current_step + 1) % n
        self._panel.set_layer(next_layer)   # syncs both sliders → stepChanged → gl

    def _on_sed_colors_changed(self, colors: list):
        self._sec_xy.set_sed_colors(colors)
        self._sec_xz.set_sed_colors(colors)
        self._sec_yz.set_sed_colors(colors)


class _ImportDialog(QDialog):
    """Options for a surface of another program."""

    def __init__(self, parent, surf):
        super().__init__(parent)
        self.setWindowTitle(f"Import {surf.path.name}")
        self._surf = surf
        zmin, zmax = surf.z_range()
        form = QFormLayout(self)
        form.addRow("Format:", QLabel(surf.fmt))
        what = "points" if surf.scattered else "defined nodes"
        form.addRow("Data:", QLabel(f"{surf.count} {what}, "
                                    f"z from {zmin:g} to {zmax:g}"))
        self._elev = QRadioButton("Elevation (m)")
        self._depth = QRadioButton("Depth (m, positive downwards): "
                                   "shown going down")
        self._other = QRadioButton("Another property:")
        self._elev.setChecked(True)
        self._name = QLineEdit()
        self._name.setPlaceholderText("name and units, e.g. Porosity (%)")
        self._relief = QCheckBox("Show its values as relief")
        form.addRow("z is:", self._elev)
        form.addRow("", self._depth)
        row = QHBoxLayout()
        row.addWidget(self._other)
        row.addWidget(self._name, 1)
        form.addRow("", row)
        form.addRow("", self._relief)
        self._other.toggled.connect(self._sync)
        self._sync()
        self._cs = None
        if surf.scattered:
            self._cs = QDoubleSpinBox()
            self._cs.setDecimals(3)
            self._cs.setRange(1e-3, 1e9)
            self._cs.setValue(surf.suggested_cellside())
            self._cs.setSuffix(" m")
            form.addRow("Cell side of the grid:", self._cs)
            form.addRow(QLabel("Scattered points are resampled on a square "
                               "grid\n(linear on their triangulation, as "
                               "SedArch does)."))
        for n in surf.notes:
            form.addRow(QLabel(n))
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                               | QDialogButtonBox.StandardButton.Cancel)
        box.accepted.connect(self.accept)
        box.rejected.connect(self.reject)
        form.addRow(box)

    def _sync(self, *_):
        on = self._other.isChecked()
        self._name.setEnabled(on)
        self._relief.setEnabled(on)

    def depths(self) -> bool:
        return self._depth.isChecked()

    def property_name(self) -> str:
        """Name of the property z holds ("" for elevation or depth)."""
        if not self._other.isChecked():
            return ""
        return self._name.text().strip() or "Value"

    def relief(self) -> bool:
        return self._relief.isChecked()

    def cellside(self):
        return self._cs.value() if self._cs is not None else None
