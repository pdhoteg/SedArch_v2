"""
export_dialog.py  –  Options of File ▸ Export (GPM HDF5, ParaView or
NetCDF, QGIS GeoTIFF, CSV) and running the export.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication
from PySide6.QtWidgets import (
    QButtonGroup, QCheckBox, QDialog, QDialogButtonBox, QFileDialog,
    QFormLayout, QHBoxLayout, QLabel, QLineEdit, QListWidget,
    QListWidgetItem, QMessageBox, QPushButton, QRadioButton, QSpinBox,
    QVBoxLayout, QWidget,
)

from ..model import exporters

KINDS = {
    # kind: (title, file filter, suffix)
    "gpm": ("GPM HDF5", "GPM HDF5 (*.hdf5 *.h5)", ".hdf5"),
    "paraview": ("ParaView / NetCDF", "ParaView time series (*.pvd);;"
                 "ParaView final state (*.vts);;NetCDF (*.nc)", ".pvd"),
    "geotiff": ("QGIS GeoTIFF", "GeoTIFF (*.tif)", ".tif"),
    "csv": ("CSV", "CSV (*.csv)", ".csv"),
}

INTRO = {
    "gpm": "All time steps: surfaces (TOP), sediment fractions, sea level, "
           "erosion, depth of deposition, slopes and the other maps, laid "
           "out as GPM results.",
    "paraview": "A volume of the deposited layers (cells coloured by "
                "thickness, time, fractions, grain size, ...) with the sea "
                "surface. The time series (.pvd) opens in ParaView with the "
                "time controls; .vts is the final state only. NetCDF (.nc) "
                "holds the surfaces, horizons, thicknesses and maps of all "
                "steps (CF conventions).",
    "geotiff": "One GeoTIFF per property, one band per time step, in the "
               "coordinates of the model (rotation kept). Opens in QGIS as "
               "a raster layer.",
    "csv": "One CSV per property: node IX, IY, world X, Y and one column "
           "per time step.",
}


class ExportDialog(QDialog):
    def __init__(self, parent, model, kind: str, current_step: int):
        super().__init__(parent)
        self.m, self.kind = model, kind
        self.current_step = max(0, min(current_step, model.nsteps - 1))
        title, self._filter, self._suffix = KINDS[kind]
        self.setWindowTitle(f"Export {title}")
        self.resize(560, 520 if kind in ("geotiff", "csv") else 260)
        lay = QVBoxLayout(self)
        intro = QLabel(INTRO[kind])
        intro.setWordWrap(True)
        lay.addWidget(intro)

        form = QFormLayout()
        src = Path(model.filename) if model.filename else Path("model")
        self._path = QLineEdit(str(src.with_name(src.stem + "_export"
                                                 + self._suffix)))
        browse = QPushButton("Browse…")
        browse.clicked.connect(self._browse)
        row = QHBoxLayout()
        row.addWidget(self._path, 1)
        row.addWidget(browse)
        w = QWidget()
        w.setLayout(row)
        row.setContentsMargins(0, 0, 0, 0)
        form.addRow("File:", w)

        if kind == "paraview":
            self._series = QRadioButton("Time series (.pvd), every")
            self._final = QRadioButton("Final state only (.vts)")
            self._netcdf = QRadioButton("NetCDF, all steps (.nc)")
            self._every = QSpinBox()
            self._every.setRange(1, max(1, model.nsteps))
            self._every.setValue(1)
            self._every.setSuffix(" step(s)")
            g = QButtonGroup(self)
            g.addButton(self._series)
            g.addButton(self._final)
            g.addButton(self._netcdf)
            self._series.setChecked(True)
            r = QHBoxLayout()
            r.addWidget(self._series)
            r.addWidget(self._every)
            r.addStretch(1)
            r.setContentsMargins(0, 0, 0, 0)
            w = QWidget()
            w.setLayout(r)
            form.addRow("Write:", w)
            form.addRow("", self._final)
            form.addRow("", self._netcdf)
            for b in (self._series, self._final, self._netcdf):
                b.toggled.connect(self._kind_suffix)
        lay.addLayout(form)

        if kind in ("geotiff", "csv"):
            lay.addWidget(QLabel("Properties:"))
            self._list = QListWidget()
            for name, desc, _ in exporters.export_properties(model):
                it = QListWidgetItem(name if desc == name
                                     else f"{name}  –  {desc}")
                it.setData(Qt.ItemDataRole.UserRole, name)
                it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                it.setCheckState(Qt.CheckState.Checked
                                 if self._list.count() == 0
                                 else Qt.CheckState.Unchecked)
                self._list.addItem(it)
            lay.addWidget(self._list, 1)
            r = QHBoxLayout()
            for label, state in (("All", Qt.CheckState.Checked),
                                 ("None", Qt.CheckState.Unchecked)):
                b = QPushButton(label)
                b.clicked.connect(lambda _=False, s=state: self._check_all(s))
                r.addWidget(b)
            r.addStretch(1)
            lay.addLayout(r)

            f2 = QFormLayout()
            self._all_steps = QRadioButton(f"All {model.nsteps} time steps")
            ts = model.time_steps[self.current_step]
            self._cur_step = QRadioButton(
                f"Current step only (T = {ts.time:g} ka)")
            g = QButtonGroup(self)
            g.addButton(self._all_steps)
            g.addButton(self._cur_step)
            self._all_steps.setChecked(True)
            if model.nsteps > 1:
                f2.addRow("Steps:", self._all_steps)
                f2.addRow("", self._cur_step)
            if kind == "geotiff":
                self._epsg = QLineEdit()
                self._epsg.setPlaceholderText("optional, e.g. 32631")
                f2.addRow("EPSG code:", self._epsg)
            lay.addLayout(f2)

        self._buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel)
        self._buttons.button(
            QDialogButtonBox.StandardButton.Ok).setText("Export")
        self._buttons.accepted.connect(self._run)
        self._buttons.rejected.connect(self.reject)
        lay.addWidget(self._buttons)
        self.files: list[Path] = []

    # ── options ───────────────────────────────────────────────────────────
    def _pv_suffix(self) -> str:
        return (".vts" if self._final.isChecked() else
                ".nc" if self._netcdf.isChecked() else ".pvd")

    def _kind_suffix(self, on: bool):
        if on:
            p = Path(self._path.text())
            self._path.setText(str(p.with_suffix(self._pv_suffix())))

    def _check_all(self, state):
        for i in range(self._list.count()):
            self._list.item(i).setCheckState(state)

    def _browse(self):
        flt = self._filter
        if self.kind == "paraview":
            parts = flt.split(";;")
            first = {".pvd": 0, ".vts": 1, ".nc": 2}[self._pv_suffix()]
            flt = ";;".join([parts[first]] + parts[:first] + parts[first + 1:])
        path, _ = QFileDialog.getSaveFileName(self, self.windowTitle(),
                                              self._path.text(), flt)
        if path:
            self._path.setText(path)
            if self.kind == "paraview":
                low = path.lower()
                (self._final if low.endswith(".vts") else self._netcdf
                 if low.endswith(".nc") else self._series).setChecked(True)

    def _props(self) -> list[str]:
        return [self._list.item(i).data(Qt.ItemDataRole.UserRole)
                for i in range(self._list.count())
                if self._list.item(i).checkState() == Qt.CheckState.Checked]

    # ── export ────────────────────────────────────────────────────────────
    def _run(self):
        text = self._path.text().strip()
        if not text:
            return
        path = Path(text).expanduser()
        m = self.m
        try:
            if self.kind in ("geotiff", "csv"):
                props = self._props()
                if not props:
                    QMessageBox.warning(self, self.windowTitle(),
                                        "Choose at least one property.")
                    return
                steps = (None if self._all_steps.isChecked()
                         else [self.current_step])
            QGuiApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try:
                if self.kind == "gpm":
                    if path.suffix.lower() not in (".hdf5", ".h5"):
                        path = path.with_suffix(".hdf5")
                    exporters.export_gpm(m, path)
                    self.files = [path]
                elif self.kind == "paraview":
                    self.files = exporters.export_paraview(
                        m, path.with_suffix(self._pv_suffix()),
                        every=self._every.value())
                elif self.kind == "geotiff":
                    e = self._epsg.text().strip()
                    epsg = int(e) if e else None
                    self.files = exporters.export_geotiff(m, path, props,
                                                          steps, epsg)
                else:
                    self.files = exporters.export_csv(m, path, props, steps)
            finally:
                QGuiApplication.restoreOverrideCursor()
        except ValueError:
            QMessageBox.warning(self, self.windowTitle(),
                                "The EPSG code must be a number.")
            return
        except (exporters.ExportError, OSError) as e:
            QMessageBox.critical(self, self.windowTitle(), str(e))
            return
        self.accept()
