#!/usr/bin/env python3
"""SedArchPostPro GUI: run the SedArchPostPro tools and look at their outputs.

A form for each tool (input and output files, options, parameter tables
saved as the tool's TOML parameter file), the command it runs, its log, and
a viewer for the results: maps of .grid/.gridb files, wells (.xyz), HDF5
(.hdf5), NetCDF (.nc), ParaView files (.vts/.pvd) and text.

Each tool runs as ``python -m sedarchpostpro <tool> ...`` in a separate
process, so the results are the same as from the command line.

Usage:
    python -m sedarchpostpro.gui [--workdir dir] [--tool name] [file ...]

The files given are opened in the viewer. The working folder (default: the
folder that holds the sedarchpostpro package) is the folder the tools run in;
relative paths in the forms and parameter files are relative to it.
"""

from __future__ import annotations

import os
import sys

# Windows: Qt6 DLLs installed by other applications can shadow PySide6's own
# Qt DLLs; load PySide6's first
if sys.platform == "win32":
    try:
        import ctypes
        import PySide6 as _p6
        _dir = os.path.dirname(_p6.__file__)
        for _dll in ("Qt6Core.dll", "Qt6Gui.dll", "Qt6Widgets.dll"):
            if os.path.exists(os.path.join(_dir, _dll)):
                ctypes.WinDLL(os.path.join(_dir, _dll))
    except Exception:
        pass

import re
import shutil
import time
import tomllib
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np

# Matplotlib must use the same Qt binding as the GUI
os.environ.setdefault("QT_API", "pyside6")
import matplotlib
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavToolbar
from matplotlib.figure import Figure

from PySide6.QtCore import (QProcess, QProcessEnvironment, QSettings, QSize, Qt,
                            QUrl, Signal)
from PySide6.QtGui import QDesktopServices, QFont, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QDoubleSpinBox,
    QFileDialog, QFormLayout, QFrame, QGroupBox, QHBoxLayout, QHeaderView,
    QLabel, QLineEdit, QListWidget, QListWidgetItem, QMessageBox,
    QPlainTextEdit, QPushButton, QScrollArea, QSlider, QSpinBox, QSplitter,
    QStackedWidget, QTableWidget, QTableWidgetItem, QToolButton, QTreeWidget,
    QTreeWidgetItem, QVBoxLayout, QWidget)

from .result_reader import GridFile, node_xy, read_result, read_xyz  # noqa: E402

# ----------------------------------------------------------------- theme

# Light theme, the same as the 3D viewer's
DARK_BG = "#f0f2f5"
PANEL_BG = "#ffffff"
CARD_BG = "#f7f8fa"
BORDER = "#c8cace"
ACCENT = "#2a82da"
TEXT_PRI = "#141414"
TEXT_SEC = "#5a6070"
SUCCESS = "#2e7d32"
WARNING = "#e65100"
DANGER = "#c62828"
MUTED = "#d0d4dc"

matplotlib.rcParams.update({
    "axes.facecolor": PANEL_BG, "figure.facecolor": DARK_BG,
    "axes.edgecolor": BORDER, "axes.labelcolor": TEXT_PRI,
    "xtick.color": TEXT_SEC, "ytick.color": TEXT_SEC, "text.color": TEXT_PRI,
    "grid.color": BORDER, "grid.linewidth": 0.5,
    "legend.facecolor": CARD_BG, "legend.edgecolor": BORDER,
})

STYLESHEET = f"""
QMainWindow, QDialog, QWidget#root {{
    background-color: {DARK_BG}; color: {TEXT_PRI};
    font-family: 'Segoe UI', 'SF Pro Text', 'Helvetica Neue', sans-serif;
    font-size: 13px;
}}
QWidget {{ color: {TEXT_PRI}; }}
QScrollArea, QScrollArea > QWidget > QWidget {{ background: {PANEL_BG}; border: none; }}
QGroupBox {{
    border: 1px solid {BORDER}; border-radius: 6px; margin-top: 12px;
    padding: 10px; color: {TEXT_SEC}; font-weight: 600; font-size: 12px;
}}
QGroupBox::title {{ subcontrol-origin: margin; left: 10px; padding: 0 6px; color: {ACCENT}; }}
QPushButton, QToolButton {{
    background: {CARD_BG}; color: {TEXT_PRI}; border: 1px solid {BORDER};
    border-radius: 5px; padding: 6px 14px; font-weight: 600;
}}
QPushButton:hover, QToolButton:hover {{ background: {MUTED}; border-color: {ACCENT}; }}
QPushButton:pressed, QToolButton:pressed {{ background: {ACCENT}; color: #fff; }}
QPushButton:disabled {{ color: {MUTED}; }}
QPushButton#primary {{ background: {ACCENT}; color: #fff; border: none; }}
QPushButton#primary:hover {{ background: #6ab4ff; }}
QPushButton#primary:disabled {{ background: {MUTED}; color: {TEXT_SEC}; }}
QPushButton#danger {{ background: {DANGER}; color: #fff; border: none; }}
QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox {{
    background: {CARD_BG}; color: {TEXT_PRI}; border: 1px solid {BORDER};
    border-radius: 4px; padding: 5px 8px; selection-background-color: {ACCENT};
}}
QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus {{ border-color: {ACCENT}; }}
QLineEdit:disabled, QSpinBox:disabled, QDoubleSpinBox:disabled {{ color: {MUTED}; }}
QLineEdit#command {{ font-family: 'JetBrains Mono', 'Menlo', 'Consolas', monospace; font-size: 12px; color: {TEXT_SEC}; }}
QComboBox QAbstractItemView {{ background: {CARD_BG}; color: {TEXT_PRI}; selection-background-color: {ACCENT}; }}
QPlainTextEdit {{
    background: {CARD_BG}; color: {TEXT_PRI}; border: 1px solid {BORDER}; border-radius: 4px;
    font-family: 'JetBrains Mono', 'Menlo', 'Consolas', monospace; font-size: 12px;
}}
QSlider::groove:horizontal {{ height: 4px; background: {MUTED}; border-radius: 2px; }}
QSlider::handle:horizontal {{ background: {ACCENT}; width: 16px; height: 16px; margin: -6px 0; border-radius: 8px; }}
QSlider::sub-page:horizontal {{ background: {ACCENT}; border-radius: 2px; }}
QTreeWidget, QListWidget, QTableWidget {{
    background: {CARD_BG}; color: {TEXT_PRI}; border: 1px solid {BORDER};
    border-radius: 4px; alternate-background-color: {PANEL_BG}; gridline-color: {BORDER};
}}
QTreeWidget::item:selected, QListWidget::item:selected, QTableWidget::item:selected {{ background: {ACCENT}; color: #fff; }}
QTreeWidget::item:hover, QListWidget::item:hover {{ background: {MUTED}; }}
QListWidget#tools::item {{ padding-left: 8px; border-bottom: 1px solid {BORDER}; }}
QHeaderView::section {{
    background: {PANEL_BG}; color: {TEXT_SEC}; border: none; border-bottom: 1px solid {BORDER};
    padding: 5px 8px; font-weight: 600; font-size: 11px;
}}
QTableCornerButton::section {{ background: {PANEL_BG}; border: none; }}
QHeaderView {{ background: {PANEL_BG}; }}
QScrollBar:vertical {{ background: {DARK_BG}; width: 8px; border: none; }}
QScrollBar::handle:vertical {{ background: {MUTED}; border-radius: 4px; min-height: 30px; }}
QScrollBar:horizontal {{ background: {DARK_BG}; height: 8px; border: none; }}
QScrollBar::handle:horizontal {{ background: {MUTED}; border-radius: 4px; min-width: 30px; }}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QSplitter::handle {{ background: {BORDER}; }}
QToolTip {{ background: {CARD_BG}; color: {TEXT_PRI}; border: 1px solid {ACCENT}; padding: 4px 8px; }}
QStatusBar {{ background: {DARK_BG}; color: {TEXT_SEC}; border-top: 1px solid {BORDER}; }}
QLabel#heading {{ font-size: 18px; font-weight: 700; color: {TEXT_PRI}; }}
QLabel#subheading, QLabel#note {{ font-size: 12px; color: {TEXT_SEC}; }}
QLabel#paneltitle {{ font-size: 12px; font-weight: 700; color: {ACCENT}; }}
QFrame#topbar {{ background: {PANEL_BG}; border-bottom: 1px solid {BORDER}; }}
"""

RESULT_FILTER = "Results (*.grid *.gridb);;All files (*)"
TOML_FILTER = "Parameter files (*.toml);;All files (*)"
SAMPLE_IN = "sedarchpostpro/input"
SAMPLE_OUT = "sedarchpostpro/output"
SAMPLE_WORK = "work"  # outputs of the GUI runs


def fmt(v: float) -> str:
    """Number as written in parameter files (shortest form)."""
    s = f"{float(v):.10g}"
    return s


def toml_str(s: str) -> str:
    return '"' + s.replace("\\", "/").replace('"', '\\"') + '"'


def label(text: str, name: str = "", wrap: bool = False) -> QLabel:
    w = QLabel(text)
    if name:
        w.setObjectName(name)
    w.setWordWrap(wrap)
    return w


def hbox(*widgets, stretch: bool = False, margins: int = 0) -> QWidget:
    w = QWidget()
    lay = QHBoxLayout(w)
    lay.setContentsMargins(margins, margins, margins, margins)
    for x in widgets:
        if isinstance(x, int):
            lay.addSpacing(x)
        else:
            lay.addWidget(x)
    if stretch:
        lay.addStretch(1)
    return w


def spin(lo: int, hi: int, val: int) -> QSpinBox:
    s = QSpinBox()
    s.setRange(lo, hi)
    s.setValue(val)
    return s


def dspin(lo: float, hi: float, val: float, dec: int = 3) -> QDoubleSpinBox:
    s = QDoubleSpinBox()
    s.setDecimals(dec)
    s.setRange(lo, hi)
    s.setValue(val)
    return s


class Cancelled(Exception):
    """The user stopped a run (e.g. declined to delete a file)."""


# ----------------------------------------------------------------- path field

class PathField(QWidget):
    """A path relative to the working folder, with browse and view buttons."""

    changed = Signal()
    view = Signal(str)

    def __init__(self, win: "ToolsWorkspace", mode: str = "open",
                 filt: str = "All files (*)", viewable: bool = True,
                 placeholder: str = ""):
        super().__init__()
        self.win, self.mode, self.filt = win, mode, filt
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(4)
        self.edit = QLineEdit()
        self.edit.setPlaceholderText(placeholder)
        self.edit.textChanged.connect(lambda _: self.changed.emit())
        lay.addWidget(self.edit, 1)
        b = QToolButton()
        b.setText("…")
        b.setToolTip("Browse")
        b.clicked.connect(self.browse)
        lay.addWidget(b)
        if viewable:
            v = QToolButton()
            v.setText("View")
            v.setToolTip("Show the file in the viewer")
            v.clicked.connect(lambda: self.view.emit(self.text()))
            lay.addWidget(v)

    def text(self) -> str:
        return self.edit.text().strip()

    def set(self, path: str) -> None:
        self.edit.setText(path)

    def path(self) -> Path:
        return self.win.abs_path(self.text())

    def browse(self) -> None:
        start = str(self.path()) if self.text() else str(self.win.workdir())
        if self.mode == "dir":
            p = QFileDialog.getExistingDirectory(self, "Choose a folder", start)
        elif self.mode == "save":
            p, _ = QFileDialog.getSaveFileName(
                self, "Choose a file", start, self.filt,
                options=QFileDialog.Option.DontConfirmOverwrite)
        elif self.mode == "exe":
            p, _ = QFileDialog.getOpenFileName(self, "Choose the sedarchpostpro program", start)
        else:
            p, _ = QFileDialog.getOpenFileName(self, "Choose a file", start, self.filt)
        if p:
            self.set(p if self.mode in ("dir", "exe") else self.win.rel_path(p))


# ----------------------------------------------------------------- tool pages

class ToolPage(QWidget):
    """Form of one tool: builds the command-line arguments."""

    name = ""
    changed = Signal()

    def __init__(self, win: "ToolsWorkspace"):
        super().__init__()
        self.win = win
        self.lay = QVBoxLayout(self)
        self.lay.setContentsMargins(4, 0, 4, 4)
        box = QGroupBox("Files")
        self.files = QFormLayout(box)
        self.files.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.ExpandingFieldsGrow)
        self.lay.addWidget(box)
        self.build()
        self.lay.addStretch(1)

    # helpers for the forms
    def path_field(self, text: str, mode: str = "open", filt: str = RESULT_FILTER,
                   value: str = "", tip: str = "", placeholder: str = "") -> PathField:
        f = PathField(self.win, mode, filt, placeholder=placeholder)
        f.set(value)
        f.changed.connect(self.changed.emit)
        f.view.connect(self.win.view_file)
        lbl = label(text)
        if tip:
            lbl.setToolTip(tip)
            f.setToolTip(tip)
        self.files.addRow(lbl, f)
        return f

    def options_box(self, title: str = "Options") -> QFormLayout:
        box = QGroupBox(title)
        form = QFormLayout(box)
        self.lay.addWidget(box)
        return form

    def watch(self, *widgets) -> None:
        for w in widgets:
            if isinstance(w, (QSpinBox, QDoubleSpinBox)):
                w.valueChanged.connect(lambda _: self.changed.emit())
            elif isinstance(w, QCheckBox):
                w.toggled.connect(lambda _: self.changed.emit())
            elif isinstance(w, QComboBox):
                w.currentTextChanged.connect(lambda _: self.changed.emit())

    def sample(self, rel: str) -> str:
        """rel if the sample file exists in the working folder."""
        return rel if (self.win.workdir() / rel).exists() else ""

    def sample_out(self, name: str) -> str:
        """Default output for the sample files: work/<name>, so that the
        reference results in sedarchpostpro/output stay as they are."""
        return f"{SAMPLE_WORK}/{name}" if (self.win.workdir() / SAMPLE_IN).is_dir() else ""

    @staticmethod
    def need(field: PathField, what: str) -> str:
        t = field.text()
        if not t:
            raise ValueError(f"{what} is not set")
        return t

    def need_input(self, field: PathField, what: str = "Input file") -> str:
        t = self.need(field, what)
        if not field.path().exists():
            raise ValueError(f"{what} '{t}' not found")
        return t

    # interface
    def build(self) -> None:
        raise NotImplementedError

    def args(self) -> List[str]:
        """Arguments after the tool name; ValueError when the form is incomplete."""
        raise NotImplementedError

    def outputs(self) -> List[str]:
        """Output files to show after a run."""
        return []

    def prepare(self) -> List[str]:
        """Work before a run (save parameters...); returns log lines."""
        return []

    def activated(self) -> None:
        """The page is shown."""


class AvgmapsPage(ToolPage):
    name = "avgmaps"

    def build(self):
        self.inp = self.path_field("Input result", value=self.sample(f"{SAMPLE_IN}/dispersion.gridb"))
        self.out = self.path_field("Output", "save", value=self.sample_out("dispersion_avgmaps.gridb"))
        f = self.options_box("Layers to average")
        self.some = QCheckBox("Only layers m to n (the basement is layer 0 and is never included)")
        self.m = spin(1, 100000, 1)
        self.n = spin(1, 100000, 1)
        f.addRow(self.some)
        f.addRow("Bottom layer m", self.m)
        f.addRow("Top layer n", self.n)
        self.watch(self.some, self.m, self.n)
        self.some.toggled.connect(self._enable)
        self.inp.changed.connect(self._from_input)
        self._enable()
        self._from_input()

    def _enable(self):
        self.m.setEnabled(self.some.isChecked())
        self.n.setEnabled(self.some.isChecked())

    def _from_input(self):
        res = self.win.cached_result(self.inp.text())
        if res and res.steps:
            top = max(1, len(res.steps) - 1)
            self.m.setMaximum(top)
            self.n.setMaximum(top)
            if not self.some.isChecked():
                self.n.setValue(top)

    def args(self):
        a = [self.need_input(self.inp), self.need(self.out, "Output file")]
        if self.some.isChecked():
            if self.m.value() > self.n.value():
                raise ValueError("m must not be above n")
            a += [str(self.m.value()), str(self.n.value())]
        return a

    def outputs(self):
        return [self.out.text()]


class CropPage(ToolPage):
    name = "crop"

    def build(self):
        self.inp = self.path_field("Input result", value=self.sample(f"{SAMPLE_IN}/dispersion.gridb"))
        self.out = self.path_field("Output", "save", value=self.sample_out("dispersion_crop.gridb"))
        f = self.options_box("Window (cell numbers from 0)")
        f.addRow(label("Without a window the whole grid is kept. The surfaces are written as "
                       "they lie at the end of the run (after tectonics).", "note", True))
        self.window = QCheckBox("Cut to a window")
        f.addRow(self.window)
        self.xmin, self.xmax = spin(0, 100000, 0), spin(0, 100000, 0)
        self.ymin, self.ymax = spin(0, 100000, 0), spin(0, 100000, 0)
        f.addRow("x (columns)", hbox(self.xmin, label("to"), self.xmax, stretch=True))
        f.addRow("y (rows)", hbox(self.ymin, label("to"), self.ymax, stretch=True))
        self.layers = QCheckBox("Only layers")
        self.zmin, self.zmax = spin(0, 100000, 0), spin(0, 100000, 0)
        f.addRow(self.layers)
        f.addRow("Layers", hbox(self.zmin, label("to"), self.zmax, stretch=True))
        self.watch(self.window, self.layers, self.xmin, self.xmax, self.ymin,
                   self.ymax, self.zmin, self.zmax)
        self.window.toggled.connect(self._enable)
        self.layers.toggled.connect(self._enable)
        self.inp.changed.connect(self._from_input)
        self._from_input()
        self._enable()

    def _enable(self):
        w = self.window.isChecked()
        for s in (self.xmin, self.xmax, self.ymin, self.ymax):
            s.setEnabled(w)
        self.layers.setEnabled(w)
        z = w and self.layers.isChecked()
        self.zmin.setEnabled(z)
        self.zmax.setEnabled(z)

    def _from_input(self):
        res = self.win.cached_result(self.inp.text())
        if not res or not res.shape:
            return
        ny, nx = res.shape
        nz = max(1, len(res.steps))
        for s, top in ((self.xmin, nx - 1), (self.xmax, nx - 1),
                       (self.ymin, ny - 1), (self.ymax, ny - 1),
                       (self.zmin, nz - 1), (self.zmax, nz - 1)):
            s.setMaximum(top)
        if not self.window.isChecked():
            self.xmax.setValue(nx - 1)
            self.ymax.setValue(ny - 1)
            self.zmax.setValue(nz - 1)

    def args(self):
        a = [self.need_input(self.inp), self.need(self.out, "Output file")]
        if self.window.isChecked():
            if self.xmin.value() > self.xmax.value() or self.ymin.value() > self.ymax.value():
                raise ValueError("the window minimum must not be above the maximum")
            a += [str(s.value()) for s in (self.xmin, self.xmax, self.ymin, self.ymax)]
            if self.layers.isChecked():
                if self.zmin.value() > self.zmax.value():
                    raise ValueError("the first layer must not be above the last")
                a += [str(self.zmin.value()), str(self.zmax.value())]
        return a

    def outputs(self):
        return [self.out.text()]


class GpmexportPage(ToolPage):
    name = "gpmexport"

    def build(self):
        self.inp = self.path_field("Input result", value=self.sample(f"{SAMPLE_IN}/dispersion.gridb"))
        self.out = self.path_field("Output (.hdf5)", "save", "HDF5 (*.hdf5 *.h5);;All files (*)",
                                   value=self.sample_out("dispersion_gpmexport.hdf5"))
        f = self.options_box("About")
        f.addRow(label("Writes the result in the GPM HDF5 layout: surfaces, sediment "
                       "fractions, erosion, depth of deposition, slopes and the other maps of "
                       "every time step. The same as File ▸ Export ▸ GPM HDF5 in the 3D "
                       "viewer.", "note", True))

    def args(self):
        return [self.need_input(self.inp), self.need(self.out, "Output file")]

    def outputs(self):
        return [self.out.text()]


class McstatsPage(ToolPage):
    name = "mcstats"

    def build(self):
        self.out = self.path_field("Statistics output", "save",
                                   value=self.sample_out("dispersion_mcstats.gridb"))
        box = QGroupBox("Realizations (SedArch results with the same grid and layers)")
        v = QVBoxLayout(box)
        self.inputs = QListWidget()
        self.inputs.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.inputs.setMinimumHeight(120)
        v.addWidget(self.inputs)
        add, rem, show = QPushButton("Add…"), QPushButton("Remove"), QPushButton("View")
        add.clicked.connect(self._add)
        rem.clicked.connect(self._remove)
        show.clicked.connect(self._view)
        self.inputs.itemDoubleClicked.connect(lambda it: self.win.view_file(it.text()))
        v.addWidget(hbox(add, rem, show, stretch=True))
        self.lay.addWidget(box)
        f = self.options_box()
        self.fresh = QCheckBox("Start new statistics (delete an existing output file first)")
        self.fresh.setChecked(True)
        self.fresh.setToolTip("Otherwise the realizations are added to the statistics "
                              "already in the output file")
        f.addRow(self.fresh)
        self.watch(self.fresh)
        for p in (f"{SAMPLE_IN}/dispersion.gridb", f"{SAMPLE_IN}/dispersion_run2.gridb"):
            if self.sample(p):
                self.add_input(p)

    def add_input(self, path: str):
        self.inputs.addItem(path)
        self.changed.emit()

    def input_list(self) -> List[str]:
        return [self.inputs.item(i).text() for i in range(self.inputs.count())]

    def _add(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Add realizations",
                                                str(self.win.workdir()), RESULT_FILTER)
        for p in files:
            self.add_input(self.win.rel_path(p))

    def _remove(self):
        for it in self.inputs.selectedItems():
            self.inputs.takeItem(self.inputs.row(it))
        self.changed.emit()

    def _view(self):
        it = self.inputs.currentItem()
        if it:
            self.win.view_file(it.text())

    def args(self):
        ins = self.input_list()
        if not ins:
            raise ValueError("add one or more realizations")
        for p in ins:
            if not self.win.abs_path(p).exists():
                raise ValueError(f"realization '{p}' not found")
        return [self.need(self.out, "Output file")] + ins

    def prepare(self):
        out = self.out.path()
        if self.fresh.isChecked() and out.exists():
            if not self.win.ask(f"Delete the existing statistics file\n{out}\nand start again?"):
                raise Cancelled()
            out.unlink()
            return [f"deleted {self.out.text()}"]
        return []

    def outputs(self):
        return [self.out.text()]


class ModelexportPage(ToolPage):
    name = "modelexport"

    def build(self):
        self.inp = self.path_field(
            "Input result", value=self.sample(f"{SAMPLE_OUT}/dispersion_rockprops.gridb"),
            tip="A SedArch result, or the result of rockprops, crop, fitdepth or mcstats")
        self.pvd = self.path_field("ParaView series (.pvd)", "save", "ParaView (*.pvd)",
                                   tip="A 3D grid per time step (in <name>_vts/) and a "
                                   "sea-level plane", placeholder="optional")
        self.vts = self.path_field("Final 3D grid (.vts)", "save", "VTK (*.vts)",
                                   value=self.sample_out("dispersion_modelexport.vts"),
                                   placeholder="optional")
        self.nc = self.path_field("NetCDF (.nc)", "save", "NetCDF (*.nc)",
                                  value=self.sample_out("dispersion_modelexport.nc"),
                                  tip="Maps of each step, final horizons and thicknesses",
                                  placeholder="optional")
        f = self.options_box()
        self.every = spin(1, 100000, 1)
        self.every.setToolTip("With .pvd: write every n-th time step (the last one always)")
        f.addRow("Time steps of the .pvd: every", self.every)
        f.addRow(label("Open the .vts, .pvd or .nc files in ParaView (button in the viewer).",
                       "note", True))
        self.watch(self.every)

    def _outs(self):
        outs = []
        for fld, ext in ((self.pvd, ".pvd"), (self.vts, ".vts"), (self.nc, ".nc")):
            t = fld.text()
            if t:
                if not t.lower().endswith(ext):
                    raise ValueError(f"'{t}' must end in {ext}")
                outs.append(t)
        return outs

    def args(self):
        a = [self.need_input(self.inp)]
        outs = self._outs()
        if not outs:
            raise ValueError("give at least one output (.pvd, .vts or .nc)")
        a += outs
        if self.every.value() > 1:
            a += ["--every", str(self.every.value())]
        return a

    def outputs(self):
        try:
            return self._outs()
        except ValueError:
            return []


# ---- tools with a parameter file

class ParamPage(ToolPage):
    """A tool with parameters: entered in the form, and written to the
    small TOML file the tool reads (<output>_parm.toml, beside the output)
    when it runs."""

    param_name = ""
    out_filter = "All files (*)"

    def build(self):
        self.loading = False
        self.inp = self.path_field("Input result", value=self.default_input())
        self.out = self.path_field("Output", "save", self.out_filter, value=self.default_output())
        self.build_params()
        box = QGroupBox("Parameter file")
        v = QVBoxLayout(box)
        self.par_note = label("", "note", True)
        v.addWidget(self.par_note)
        load, save = QPushButton("Load from file…"), QPushButton("Save to file…")
        load.setToolTip("Fill the form from a parameter file (.toml)")
        save.setToolTip("Save the parameters of the form to a file of your choice")
        load.clicked.connect(self._load_dialog)
        save.clicked.connect(self._save_dialog)
        v.addWidget(hbox(load, save, stretch=True))
        self.lay.addWidget(box)
        self.inp.changed.connect(self.input_changed)
        self.out.changed.connect(self._update_note)
        sample = self.win.workdir() / SAMPLE_IN / self.param_name
        if not (sample.is_file() and self.load_file(sample, quiet=True)):
            self.set_params({})
        self.input_changed()
        self._update_note()

    def default_input(self) -> str:
        return self.sample(f"{SAMPLE_IN}/dispersion.gridb")

    def default_output(self) -> str:
        return ""

    def mark_dirty(self, *_):
        if not self.loading:
            self.changed.emit()

    def param_path(self) -> str:
        """Parameter file written for the run: <output>_parm.toml."""
        out = self.need(self.out, "Output file")
        q = Path(out)
        return (q.parent / (q.stem + "_parm.toml")).as_posix()

    def _update_note(self):
        try:
            where = self.param_path()
        except ValueError:
            where = "<output>_parm.toml"
        self.par_note.setText(f"Enter the parameters above. They are written to {where} "
                              "(beside the output) when you run, so the run can be "
                              "repeated from the command line.")

    def load_file(self, p: Path, quiet: bool = False) -> bool:
        try:
            with open(p, "rb") as fh:
                data = tomllib.load(fh)
        except (OSError, tomllib.TOMLDecodeError) as e:
            if not quiet:
                self.win.log_line(f"cannot read {p}: {e}", DANGER)
            return False
        self.loading = True
        try:
            self.set_params(data)
        finally:
            self.loading = False
        self.input_changed()
        self.changed.emit()
        return True

    def write_params(self, path: Path) -> None:
        text = self.params_text()
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)

    def _load_dialog(self):
        p, _ = QFileDialog.getOpenFileName(self, "Load parameters",
                                           str(self.win.workdir() / SAMPLE_IN), TOML_FILTER)
        if p and self.load_file(Path(p)):
            self.win.log_line(f"parameters loaded from {self.win.rel_path(p)}", TEXT_SEC)

    def _save_dialog(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save parameters", str(self.win.workdir()),
                                           TOML_FILTER)
        if not p:
            return
        try:
            self.write_params(Path(p))
            self.win.log_line(f"parameters saved to {self.win.rel_path(p)}", TEXT_SEC)
        except (ValueError, OSError) as e:
            self.win.log_line(f"cannot save the parameters: {e}", DANGER)

    def prepare(self):
        par = self.param_path()
        self.write_params(self.win.abs_path(par))
        return [f"parameters written to {par}"]

    def args(self):
        self.params_text()  # validates the form
        return [self.need_input(self.inp), self.param_path(), self.need(self.out, "Output file")]

    def outputs(self):
        return [self.out.text()]

    # for the tools
    def build_params(self) -> None:
        raise NotImplementedError

    def set_params(self, data: dict) -> None:
        raise NotImplementedError

    def params_text(self) -> str:
        """TOML text of the parameters; ValueError when incomplete."""
        raise NotImplementedError

    def input_changed(self) -> None:
        pass


def table_float(t: QTableWidget, r: int, c: int, what: str) -> float:
    it = t.item(r, c)
    s = it.text().strip() if it else ""
    try:
        return float(s)
    except ValueError:
        raise ValueError(f"{what}: '{s}' is not a number") from None


def make_table(cols: List[str]) -> QTableWidget:
    t = QTableWidget(0, len(cols))
    t.setHorizontalHeaderLabels(cols)
    t.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
    t.setAlternatingRowColors(True)
    t.setMinimumHeight(150)
    return t


class RockpropsPage(ParamPage):
    name = "rockprops"
    param_name = "rockprops_parm.toml"
    out_filter = RESULT_FILTER
    COLS = [("porosity_0", "Por. 0 m", "porosity (fraction) at deposition"),
            ("porosity_1000", "Por. 1000 m", "porosity (fraction) at 1000 m"),
            ("perm_0", "Perm. 0 m", "horiz. permeability (mD) at deposition"),
            ("perm_1000", "Perm. 1000 m", "horiz. permeability (mD) at 1000 m"),
            ("perm_ratio", "Perm. h/v", "permeability ratio (hor/vert) after burial")]

    def default_output(self):
        return self.sample_out("dispersion_rockprops.gridb")

    def build_params(self):
        box = QGroupBox("Pure sediment types (one row per SED in the model)")
        v = QVBoxLayout(box)
        self.table = make_table([c[1] for c in self.COLS])
        for c, (key, _, tip) in enumerate(self.COLS):
            self.table.horizontalHeaderItem(c).setToolTip(f"{key}: {tip}")
        self.table.itemChanged.connect(self.mark_dirty)
        v.addWidget(self.table)
        add, rem, match = QPushButton("Add"), QPushButton("Remove last"), QPushButton("Match input")
        add.clicked.connect(lambda: self.set_rows(self.table.rowCount() + 1))
        rem.clicked.connect(lambda: self.set_rows(max(0, self.table.rowCount() - 1)))
        match.setToolTip("One row per sediment type of the input result")
        match.clicked.connect(self.match_input)
        self.count = label("", "note")
        v.addWidget(hbox(add, rem, match, 8, self.count, stretch=True))
        v.addWidget(label("Porosity as a fraction, horizontal permeability in mD (at "
                          "deposition and at 1000 m), and the horizontal/vertical permeability "
                          "ratio after burial. Values of pure components (lab or literature); "
                          "rockprops works out the mixtures with sorting and compaction.",
                          "note", True))
        self.lay.addWidget(box)

    def set_rows(self, n: int):
        old = self.table.rowCount()
        self.table.setRowCount(n)
        for r in range(old, n):
            for c in range(len(self.COLS)):
                self.table.setItem(r, c, QTableWidgetItem(""))
        self.table.setVerticalHeaderLabels([f"SED{i + 1}" for i in range(n)])
        self.mark_dirty()

    def nsed_input(self) -> int:
        res = self.win.cached_result(self.inp.text())
        return res.num_sediments if res else 0

    def match_input(self):
        n = self.nsed_input()
        if n:
            self.set_rows(n)

    def input_changed(self):
        n = self.nsed_input()
        if n and self.table.rowCount() == 0:
            self.set_rows(n)
        if n and n != self.table.rowCount():
            self.count.setText(f"the input has {n} sediment types")
            self.count.setStyleSheet(f"color: {WARNING}")
        else:
            self.count.setText(f"the input has {n} sediment types" if n else "")
            self.count.setStyleSheet("")
        self.changed.emit()

    def set_params(self, data):
        seds = data.get("sediment", [])
        self.table.setRowCount(len(seds))
        self.table.setVerticalHeaderLabels([f"SED{i + 1}" for i in range(len(seds))])
        for r, sed in enumerate(seds):
            for c, (key, _, _) in enumerate(self.COLS):
                v = sed.get(key)
                self.table.setItem(r, c, QTableWidgetItem("" if v is None else fmt(v)))
        self.input_changed()

    def params_text(self):
        n = self.table.rowCount()
        if n == 0:
            raise ValueError("no sediment types in the table")
        lines = ["# Porosity and permeability of each pure sediment type, used by rockprops.",
                 "# One [[sediment]] table per sediment type, in SED1, SED2, ... order.",
                 "# The number of tables must equal the number of sediments in the model."]
        for r in range(n):
            lines += ["", f"[[sediment]]  # SED{r + 1}"]
            for c, (key, head, comment) in enumerate(self.COLS):
                v = table_float(self.table, r, c, f"SED{r + 1} {head}")
                lines.append(f"{key} = {fmt(v)}  # {comment}")
        return "\n".join(lines) + "\n"

    def args(self):
        a = super().args()
        n = self.nsed_input()
        if n and n != self.table.rowCount():
            raise ValueError(f"the input has {n} sediment types but the table "
                             f"{self.table.rowCount()} rows")
        return a


class WellsPage(ParamPage):
    name = "wells"
    param_name = "dispersion_wells_parm.toml"
    out_filter = "Scattered data (*.xyz);;All files (*)"

    def default_input(self):
        return self.sample(f"{SAMPLE_OUT}/dispersion_fitdepth.gridb")

    def default_output(self):
        return self.sample_out("dispersion_wells.xyz")

    def build_params(self):
        box = QGroupBox("Wells (world X and Y, m)")
        v = QVBoxLayout(box)
        self.table = make_table(["X", "Y"])
        self.table.itemChanged.connect(self.mark_dirty)
        self.table.itemChanged.connect(lambda _: self.win.update_markers())
        v.addWidget(self.table)
        add, rem = QPushButton("Add"), QPushButton("Remove")
        add.clicked.connect(lambda: self.add_well(None, None))
        rem.clicked.connect(self._remove)
        self.pick = QCheckBox("Add wells by clicking on the map")
        self.pick.setToolTip("Shows the input in the viewer; each click adds a well")
        self.pick.toggled.connect(self._pick)
        v.addWidget(hbox(add, rem, 8, self.pick, stretch=True))
        v.addWidget(label("Use the result of fitdepth as input. All wells go into one "
                          "output file.", "note", True))
        self.lay.addWidget(box)

    def _pick(self, on):
        if on and self.inp.text():
            self.win.view_file(self.inp.text())

    def add_well(self, x: Optional[float], y: Optional[float]):
        r = self.table.rowCount()
        self.table.insertRow(r)
        self.table.setItem(r, 0, QTableWidgetItem("" if x is None else f"{x:.0f}"))
        self.table.setItem(r, 1, QTableWidgetItem("" if y is None else f"{y:.0f}"))
        self.mark_dirty()
        self.win.update_markers()

    def _remove(self):
        rows = sorted({i.row() for i in self.table.selectedIndexes()}, reverse=True)
        if not rows and self.table.rowCount():
            rows = [self.table.rowCount() - 1]
        for r in rows:
            self.table.removeRow(r)
        self.mark_dirty()
        self.win.update_markers()

    def markers(self) -> List[Tuple[float, float]]:
        pts = []
        for r in range(self.table.rowCount()):
            try:
                pts.append((table_float(self.table, r, 0, ""), table_float(self.table, r, 1, "")))
            except ValueError:
                pass
        return pts

    def set_params(self, data):
        wells = data.get("wells", [])
        self.table.setRowCount(0)
        for w in wells:
            r = self.table.rowCount()
            self.table.insertRow(r)
            for c in range(2):
                self.table.setItem(r, c, QTableWidgetItem(fmt(w[c]) if len(w) > c else ""))
        self.win.update_markers()

    def params_text(self):
        n = self.table.rowCount()
        if n == 0:
            raise ValueError("no wells in the table")
        rows = []
        for r in range(n):
            x = table_float(self.table, r, 0, f"well {r + 1} X")
            y = table_float(self.table, r, 1, f"well {r + 1} Y")
            rows.append(f"  [{fmt(x)}, {fmt(y)}],")
        return ("# Virtual wells for wells: X and Y world coordinates (m)\n"
                "wells = [\n" + "\n".join(rows) + "\n]\n")

    def activated(self):
        self.win.update_markers()


class FitdepthPage(ParamPage):
    name = "fitdepth"
    param_name = "dispersion_fitdepth_parm.toml"
    out_filter = RESULT_FILTER
    SURFACES = [("present_top", "Present top"), ("present_base", "Present base"),
                ("present_isopach", "Present isopach")]
    OVER = [("", "None"), ("overburden_top", "Top of the overburden (m)"),
            ("overburden_thickness", "Thickness of the overburden (m)")]

    def default_output(self):
        return self.sample_out("dispersion_fitdepth.gridb")

    def build_params(self):
        box = QGroupBox("Present-day surfaces (.grid maps; give one or two of the three)")
        f = QFormLayout(box)
        self.surf: Dict[str, PathField] = {}
        for key, text in self.SURFACES:
            fld = PathField(self.win, "open", "Maps (*.grid *.gridb);;All files (*)",
                            placeholder="not used")
            fld.changed.connect(self.mark_dirty)
            fld.view.connect(self.win.view_file)
            f.addRow(text, fld)
            self.surf[key] = fld
        self.over = QComboBox()
        for _, text in self.OVER:
            self.over.addItem(text)
        self.over_val = dspin(-1e7, 1e7, 0.0, 2)
        self.over.currentIndexChanged.connect(self.mark_dirty)
        self.over.currentIndexChanged.connect(
            lambda i: self.over_val.setEnabled(i > 0))
        self.over_val.valueChanged.connect(self.mark_dirty)
        f.addRow("Overburden", hbox(self.over, self.over_val, stretch=True))
        self.over_val.setEnabled(False)
        self.lay.addWidget(box)

    def set_params(self, data):
        for key, fld in self.surf.items():
            fld.set(str(data.get(key, "")))
        idx, val = 0, 0.0
        for i, (key, _) in enumerate(self.OVER):
            if key and key in data:
                idx, val = i, float(data[key])
        self.over.setCurrentIndex(idx)
        self.over_val.setValue(val)
        self.over_val.setEnabled(idx > 0)

    def params_text(self):
        given = [(k, f.text()) for k, f in self.surf.items() if f.text()]
        if not given:
            raise ValueError("give one or two of the three present-day surfaces")
        if len(given) == 3:
            raise ValueError("give only two of the three present-day surfaces")
        for k, p in given:
            if not self.win.abs_path(p).exists():
                raise ValueError(f"{k} '{p}' not found")
        lines = ["# Parameters of fitdepth: present-day surfaces (.grid files) and overburden"]
        lines += [f"{k} = {toml_str(p)}" for k, p in given]
        key = self.OVER[self.over.currentIndex()][0]
        if key:
            lines.append(f"{key} = {fmt(self.over_val.value())}")
        return "\n".join(lines) + "\n"


class RegridPage(ParamPage):
    name = "regrid"
    param_name = "regrid_parm.toml"
    out_filter = "GSLIB (*.gslib);;All files (*)"
    SCALARS = {"TITLE", "SED_DIAMETERS", "CELLSIDE", "XORIGIN", "YORIGIN", "ROTATION",
               "TIME", "SEALEVEL", "NX", "NY", "N_REALIZATIONS"}

    def default_output(self):
        return self.sample_out("dispersion_regrid.gslib")

    def build_params(self):
        f = self.options_box("Regular grid")
        self.prop = QComboBox()
        self.prop.setEditable(True)
        self.prop.setToolTip("Property to regularize (from the input file)")
        self.mult = spin(1, 1000, 1)
        self.mult.setToolTip("Old cell side / new cell side")
        self.horiz = QCheckBox("Horizontalize the base")
        self.thick = dspin(0.001, 1e6, 10.0, 3)
        self.empty = dspin(-1e12, 1e12, -1.0, 3)
        self.head = QComboBox()
        self.head.addItems(["gslib", "grid", "plain"])
        self.head.setToolTip("gslib (SGeMS), grid, or plain (values only)")
        f.addRow("Property", self.prop)
        f.addRow("Multiplicity", self.mult)
        f.addRow("", self.horiz)
        f.addRow("Cell thickness (m)", self.thick)
        f.addRow("Empty value", self.empty)
        f.addRow("Headers", self.head)
        self.prop.currentTextChanged.connect(self.mark_dirty)
        self.mult.valueChanged.connect(self.mark_dirty)
        self.horiz.toggled.connect(self.mark_dirty)
        self.thick.valueChanged.connect(self.mark_dirty)
        self.empty.valueChanged.connect(self.mark_dirty)
        self.head.currentTextChanged.connect(self.mark_dirty)

    def input_changed(self):
        res = self.win.cached_result(self.inp.text())
        if not res:
            return
        names = [n for n in res.map_names()
                 if n not in self.SCALARS and not n.startswith("SURFACE")]
        cur = self.prop.currentText() or (names[0] if names else "")
        was = self.loading
        self.loading = True
        self.prop.clear()
        self.prop.addItems(names)
        self.prop.setCurrentText(cur)
        self.loading = was

    def set_params(self, data):
        self.prop.setCurrentText(str(data.get("property", "")))
        self.mult.setValue(int(data.get("multiplicity", 1)))
        self.horiz.setChecked(bool(data.get("horizontalize", False)))
        self.thick.setValue(float(data.get("cell_thickness", 10)))
        self.empty.setValue(float(data.get("empty_value", -1)))
        h = str(data.get("headers", "gslib"))
        if self.head.findText(h) < 0:
            self.head.addItem(h)
        self.head.setCurrentText(h)

    def params_text(self):
        p = self.prop.currentText().strip()
        if not p:
            raise ValueError("choose the property to regularize")
        return ("# Parameters of regrid\n"
                f"property = {toml_str(p)}  # name of the property to regularize\n"
                f"multiplicity = {self.mult.value()}  # old cell side / new cell side (integer)\n"
                f"horizontalize = {'true' if self.horiz.isChecked() else 'false'}"
                "  # horizontalize the base\n"
                f"cell_thickness = {fmt(self.thick.value())}  # m\n"
                f"empty_value = {fmt(self.empty.value())}\n"
                f"headers = {toml_str(self.head.currentText())}"
                "  # plain (grid only), grid or gslib (SGeMS)\n")


# ---- stratigraphic analysis (figure + tables)

FIGURE_FILTER = "Figure (*.png);;All files (*)"


def strip_png(path: str) -> str:
    return path[:-4] if path.lower().endswith(".png") else path


class WheelerPage(ToolPage):
    name = "wheeler"

    def build(self):
        self.inp = self.path_field("Input result", value=self.sample(f"{SAMPLE_IN}/dispersion.gridb"))
        self.out = self.path_field("Output figure", "save", FIGURE_FILTER,
                                   value=self.sample_out("dispersion_wheeler.png"),
                                   tip="Also writes <name>_tracts.csv and <name>_cells.csv")
        f = self.options_box("Section")
        self.line = QCheckBox("Section line (m from the grid origin); "
                              "otherwise west to east through the middle")
        self.x0, self.y0 = dspin(-1e9, 1e9, 0, 1), dspin(-1e9, 1e9, 0, 1)
        self.x1, self.y1 = dspin(-1e9, 1e9, 0, 1), dspin(-1e9, 1e9, 0, 1)
        f.addRow(self.line)
        f.addRow("Start x, y", hbox(self.x0, self.y0))
        f.addRow("End x, y", hbox(self.x1, self.y1))
        g = self.options_box()
        self.thick = dspin(0, 1e6, 0.01, 3)
        self.thick.setToolTip("Thinner deposits or erosion in a step count as a hiatus")
        self.smooth = spin(1, 1000, 1)
        self.smooth.setToolTip("Running mean of the shoreline over this many steps")
        g.addRow("Hiatus below (m)", self.thick)
        g.addRow("Shoreline smoothing (steps)", self.smooth)
        g.addRow(label("Systems tracts from the shoreline trajectory along the section and "
                       "the relative sea-level change at the shoreline: FSST (falling), TST "
                       "(rising, landward), LST and HST (rising, basinward, after a fall or "
                       "a transgression).", "note", True))
        self.watch(self.line, self.x0, self.y0, self.x1, self.y1, self.thick, self.smooth)
        self.line.toggled.connect(self._enable)
        self.inp.changed.connect(self._from_input)
        self._enable()
        self._from_input()

    def _enable(self):
        for w in (self.x0, self.y0, self.x1, self.y1):
            w.setEnabled(self.line.isChecked())

    def _from_input(self):
        res = self.win.cached_result(self.inp.text())
        if res is None or self.line.isChecked():
            return
        shape = res.shape
        if shape is None:
            return
        ny, nx = shape
        cs = res.float_header('CELLSIDE', 1.0)
        self.x0.setValue(0)
        self.x1.setValue((nx - 1) * cs)
        self.y0.setValue((ny // 2) * cs)
        self.y1.setValue((ny // 2) * cs)

    def args(self):
        a = [self.need_input(self.inp), strip_png(self.need(self.out, "Output figure"))]
        if self.line.isChecked():
            a += [fmt(w.value()) for w in (self.x0, self.y0, self.x1, self.y1)]
        if self.thick.value() != 0.01:
            a += ["--min-thickness", fmt(self.thick.value())]
        if self.smooth.value() > 1:
            a += ["--smooth", str(self.smooth.value())]
        return a

    def outputs(self):
        b = strip_png(self.out.text())
        return [b + ".png", b + "_tracts.csv", b + "_cells.csv"] if b else []


class SedfaultPage(ToolPage):
    name = "sedfault"

    def build(self):
        self.inp = self.path_field("Input result",
                                   value=self.sample(f"{SAMPLE_IN}/relay_ramp_rift.gridb"))
        self.traces = self.path_field(
            "Fault traces", filt="Run or trace files (*.toml *.txt);;All files (*)",
            value=self.sample(f"{SAMPLE_IN}/relay_ramp_rift_faults.txt"),
            tip="A run file (its [[fault]] traces) or a text file of x y rows, one fault "
            "per block of rows, blocks separated by blank lines")
        self.out = self.path_field("Output figure", "save", FIGURE_FILTER,
                                   value=self.sample_out("relay_ramp_rift_sedfault.png"),
                                   tip="Also writes <name>_profiles.csv and <name>_summary.csv")
        f = self.options_box()
        self.offset = dspin(0, 1e6, 0, 1)
        self.offset.setSpecialValueText("two cells")
        self.offset.setToolTip("Distance (m) of the measures on each side of the trace")
        self.tect = QCheckBox("Throw from TECTONICS (all tectonics) instead of FAULT_THROW")
        f.addRow("Measure at (m from the trace)", self.offset)
        f.addRow(self.tect)
        f.addRow(label("Throw: displacement of the up side less the down side. Growth "
                       "strata: thickness of each layer on both sides; expansion index = "
                       "down / up.", "note", True))
        self.watch(self.offset, self.tect)

    def args(self):
        a = [self.need_input(self.inp), self.need_input(self.traces, "Fault traces"),
             strip_png(self.need(self.out, "Output figure"))]
        if self.offset.value() > 0:
            a += ["--offset", fmt(self.offset.value())]
        if self.tect.isChecked():
            a.append("--tectonics")
        return a

    def outputs(self):
        b = strip_png(self.out.text())
        return [b + ".png", b + "_summary.csv", b + "_profiles.csv"] if b else []


class StructurePage(ToolPage):
    name = "structure"

    def build(self):
        self.inp = self.path_field("Input result",
                                   value=self.sample(f"{SAMPLE_IN}/thrust_stack.gridb"))
        self.out = self.path_field("Output figure", "save", FIGURE_FILTER,
                                   value=self.sample_out("thrust_stack_structure.png"),
                                   tip="Also writes <name>_horizons.csv, <name>_row.csv and "
                                   "<name>_throw.csv")
        f = self.options_box("Row")
        self.setrow = QCheckBox("Row y (m from the grid origin); otherwise the middle row")
        self.row = dspin(-1e9, 1e9, 0, 1)
        f.addRow(self.setrow)
        f.addRow("y", self.row)
        g = self.options_box("Horizon dips")
        self.setx = QCheckBox("Only from x0 to x1 (m); otherwise the whole row")
        self.x0, self.x1 = dspin(-1e9, 1e9, 0, 1), dspin(-1e9, 1e9, 0, 1)
        g.addRow(self.setx)
        g.addRow("x0, x1", hbox(self.x0, self.x1))
        g.addRow(label("For every horizon: the largest dip (the forelimb of a fold), where "
                       "it is, the width over which the dip is above half of it, the relief "
                       "and HORIZON_SHIFT. Also where the largest FAULT_THROW of each step is "
                       "(which thrust slipped), EXHUMATION and FAULT_BURIED along the row.",
                       "note", True))
        self.watch(self.setrow, self.row, self.setx, self.x0, self.x1)
        self.setrow.toggled.connect(self._enable)
        self.setx.toggled.connect(self._enable)
        self.inp.changed.connect(self._from_input)
        self._enable()
        self._from_input()

    def _enable(self):
        self.row.setEnabled(self.setrow.isChecked())
        for w in (self.x0, self.x1):
            w.setEnabled(self.setx.isChecked())

    def _from_input(self):
        res = self.win.cached_result(self.inp.text())
        if res is None or res.shape is None:
            return
        ny, nx = res.shape
        cs = res.float_header('CELLSIDE', 1.0)
        if not self.setrow.isChecked():
            self.row.setValue((ny // 2) * cs)
        if not self.setx.isChecked():
            self.x0.setValue(0)
            self.x1.setValue((nx - 1) * cs)

    def args(self):
        a = [self.need_input(self.inp), strip_png(self.need(self.out, "Output figure"))]
        if self.setrow.isChecked():
            a += ["--row", fmt(self.row.value())]
        if self.setx.isChecked():
            a += ["--x", fmt(self.x0.value()), fmt(self.x1.value())]
        return a

    def outputs(self):
        b = strip_png(self.out.text())
        return [b + ".png", b + "_horizons.csv", b + "_row.csv", b + "_throw.csv"] if b else []


TOOLS = [
    ("avgmaps", AvgmapsPage, "Vertical average of the properties over a range of layers"),
    ("crop", CropPage, "Extract the final model of a result, cut to an x/y window"),
    ("fitdepth", FitdepthPage, "Fit the thickness and depth of a result to a top, base or isopach"),
    ("gpmexport", GpmexportPage, "Write a result as GPM HDF5"),
    ("mcstats", McstatsPage, "Mean and standard deviation of several results (Monte Carlo runs)"),
    ("modelexport", ModelexportPage, "Export a result for ParaView (.pvd, .vts) or as NetCDF (.nc)"),
    ("regrid", RegridPage, "Regularize (rasterize) one property of a grid file"),
    ("rockprops", RockpropsPage, "Thickness, depth of deposition, burial, porosity and other rock properties"),
    ("sedfault", SedfaultPage, "Fault throw, throw rate and growth strata along fault traces"),
    ("structure", StructurePage, "Folds, thrusts and erosion along a west-east row"),
    ("wells", WellsPage, "Extract virtual vertical wells from a result"),
    ("wheeler", WheelerPage, "Wheeler diagram and systems tracts along a section"),
]


# ----------------------------------------------------------------- viewers

def colorbar(fig, ax, im):
    """Colour bar beside the axes, as tall as the drawn map."""
    from mpl_toolkits.axes_grid1 import make_axes_locatable
    cax = make_axes_locatable(ax).append_axes("right", size="4%", pad=0.12)
    cb = fig.colorbar(im, cax=cax)
    cb.ax.tick_params(colors=TEXT_SEC)
    return cb


class PlotPanel(QWidget):
    """Matplotlib figure with its toolbar."""

    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.fig = Figure(figsize=(6, 5), tight_layout=True)
        self.canvas = FigureCanvas(self.fig)
        self.toolbar = NavToolbar(self.canvas, self)
        self.toolbar.setStyleSheet(f"background: {PANEL_BG}; border: none;")
        lay.addWidget(self.toolbar)
        lay.addWidget(self.canvas, 1)

    def message(self, text: str):
        self.fig.clear()
        ax = self.fig.add_subplot()
        ax.set_axis_off()
        ax.text(0.5, 0.5, text, ha="center", va="center", color=TEXT_SEC, wrap=True)
        self.canvas.draw_idle()


class MapView(QWidget):
    """Maps of a .grid/.gridb file: keyword, time step, colours."""

    clicked = Signal(float, float)  # world x, y

    def __init__(self):
        super().__init__()
        self.res: Optional[GridFile] = None
        self.markers: List[Tuple[float, float]] = []
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.map = QComboBox()
        self.map.setMinimumWidth(150)
        self.cmap = QComboBox()
        self.cmap.addItems(["viridis", "terrain", "gist_earth", "cividis", "plasma",
                            "magma", "YlOrBr", "Blues", "RdBu_r", "gray"])
        self.world = QCheckBox("World coordinates")
        self.world.setChecked(True)
        lay.addWidget(hbox(label("Map"), self.map, 8, label("Colours"), self.cmap, 8,
                           self.world, stretch=True))
        self.step = QSlider(Qt.Orientation.Horizontal)
        self.step_lbl = label("", "subheading")
        self.step_lbl.setMinimumWidth(260)
        lay.addWidget(hbox(label("Step"), self.step, self.step_lbl))
        self.plot = PlotPanel()
        lay.addWidget(self.plot, 1)
        self.info = label("", "subheading", True)
        lay.addWidget(self.info)
        self.map.currentTextChanged.connect(lambda _: self.draw())
        self.cmap.currentTextChanged.connect(lambda _: self.draw())
        self.world.toggled.connect(lambda _: self.draw())
        self.step.valueChanged.connect(lambda _: self.draw())
        self.plot.canvas.mpl_connect("button_press_event", self._click)
        self.plot.canvas.mpl_connect("motion_notify_event", self._hover)
        self.z: Optional[np.ndarray] = None

    def set_result(self, res: GridFile):
        self.res = res
        self.map.blockSignals(True)
        self.step.blockSignals(True)
        cur = self.map.currentText()
        self.map.clear()
        names = res.map_names()
        self.map.addItems(names)
        if cur in names:
            self.map.setCurrentText(cur)
        n = len(res.steps)
        self.step.setRange(0, max(0, n - 1))
        self.step.setValue(max(0, n - 1))
        self.step.setEnabled(n > 1)
        self.map.blockSignals(False)
        self.step.blockSignals(False)
        h = res.header
        parts = []
        if isinstance(h.get("TITLE"), str):
            parts.append(h["TITLE"])
        if res.shape:
            parts.append(f"{res.shape[1]} x {res.shape[0]} nodes")
        if "CELLSIDE" in h:
            parts.append(f"cell side {res.float_header('CELLSIDE'):g} m")
        if n > 1:
            parts.append(f"{n} time steps")
        if res.num_sediments:
            parts.append(f"{res.num_sediments} sediment types")
        if "N_REALIZATIONS" in h:
            parts.append(f"{int(res.float_header('N_REALIZATIONS'))} realizations")
        self.info.setText("   ·   ".join(parts))
        self.draw()

    def _geometry(self) -> bool:
        return self.world.isChecked() and self.res is not None and "CELLSIDE" in self.res.header

    def world_to_index(self, x: float, y: float) -> Tuple[float, float]:
        return self.res.grid.to_node(x, y)

    def index_to_world(self, ix: float, iy: float) -> Tuple[float, float]:
        return self.res.grid.to_world(ix, iy)

    def draw(self):
        res = self.res
        if res is None:
            return
        name = self.map.currentText()
        istep = self.step.value() if res.steps else -1
        z = res.header_maps.get(name)
        if z is None and istep >= 0:
            z = res.step_map(istep, name)
        if res.steps:
            st = res.steps[istep]
            sl = st.sealevel
            self.step_lbl.setText(f"{istep + 1} / {len(res.steps)}   time {st.time:g}"
                                  + (f"   sea level {sl:g} m" if sl is not None else ""))
        else:
            self.step_lbl.setText("")
        self.z = z
        if z is None:
            self.plot.message(f"{name} is not in this time step" if name else "No maps")
            return
        fig = self.plot.fig
        fig.clear()
        ax = fig.add_subplot()
        zm = np.ma.masked_invalid(z)
        if self._geometry():
            ny, nx = z.shape
            x, y = node_xy(res, ny, nx)
            im = ax.pcolormesh(x, y, zm, cmap=self.cmap.currentText(), shading="nearest")
            ax.set_xlabel("X (m)")
            ax.set_ylabel("Y (m)")
            ax.ticklabel_format(useOffset=False, style="plain")
            for (mx, my) in self.markers:
                ax.plot(mx, my, "o", ms=8, mfc="none", mec="#ffffff", mew=2)
                ax.plot(mx, my, "+", ms=6, color="#ffffff")
        else:
            im = ax.imshow(zm, origin="lower", cmap=self.cmap.currentText(),
                           interpolation="nearest", aspect="equal")
            ax.set_xlabel("ix (column)")
            ax.set_ylabel("iy (row)")
            if self.markers and res is not None and "CELLSIDE" in res.header:
                for (mx, my) in self.markers:
                    ix, iy = self.world_to_index(mx, my)
                    ax.plot(ix, iy, "o", ms=8, mfc="none", mec="#ffffff", mew=2)
        ax.set_aspect("equal")
        ax.set_title(name, color=TEXT_PRI, fontsize=11)
        colorbar(fig, ax, im)
        self.ax = ax
        self.plot.canvas.draw_idle()

    def _click(self, ev):
        if ev.inaxes is None or ev.button != 1 or self.res is None:
            return
        if self.plot.toolbar.mode:  # zooming or panning
            return
        if self._geometry():
            self.clicked.emit(float(ev.xdata), float(ev.ydata))
        elif "CELLSIDE" in self.res.header:
            self.clicked.emit(*map(float, self.index_to_world(ev.xdata, ev.ydata)))

    def _hover(self, ev):
        if ev.inaxes is None or self.z is None or self.res is None:
            return
        if self._geometry():
            fx, fy = self.world_to_index(ev.xdata, ev.ydata)
        else:
            fx, fy = ev.xdata, ev.ydata
        ix, iy = int(round(fx)), int(round(fy))
        ny, nx = self.z.shape
        if 0 <= ix < nx and 0 <= iy < ny:
            self.plot.toolbar.set_message(
                f"x={ev.xdata:.6g}  y={ev.ydata:.6g}   node ({ix}, {iy})   "
                f"value {self.z[iy, ix]:.6g}")


class WellsView(QWidget):
    """Wells output: property against depth, and the table."""

    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.prop = QComboBox()
        lay.addWidget(hbox(label("Property"), self.prop, stretch=True))
        split = QSplitter(Qt.Orientation.Vertical)
        self.plot = PlotPanel()
        split.addWidget(self.plot)
        self.table = QTableWidget()
        self.table.setAlternatingRowColors(True)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        split.addWidget(self.table)
        split.setSizes([500, 250])
        lay.addWidget(split, 1)
        self.prop.currentIndexChanged.connect(lambda _: self.draw())
        self.data = None

    def set_data(self, data):
        self.data = data
        self.prop.blockSignals(True)
        self.prop.clear()
        self.prop.addItems(data.maps)
        self.prop.blockSignals(False)
        self.table.setColumnCount(len(data.fields))
        self.table.setHorizontalHeaderLabels(data.fields)
        self.table.setRowCount(sum(len(w) for w in data.wells))
        r = 0
        for w in data.wells:
            for row in w:
                for c, v in enumerate(row):
                    self.table.setItem(r, c, QTableWidgetItem(f"{v:.6g}"))
                r += 1
        self.draw()

    def draw(self):
        d = self.data
        if not d or not d.wells:
            self.plot.message("No wells")
            return
        name = self.prop.currentText()
        if name not in d.fields:
            return
        c = d.fields.index(name)
        iz = d.fields.index("z")
        fig = self.plot.fig
        fig.clear()
        ax = fig.add_subplot()
        for w in d.wells:
            ax.plot(w[:, c], w[:, iz], marker="o", ms=4,
                    label=f"well {w[0, 0]:.0f} ({w[0, 1]:.0f}, {w[0, 2]:.0f})")
        ax.set_xlabel(name)
        ax.set_ylabel("z (m)")
        ax.grid(True)
        ax.legend(fontsize=8)
        self.plot.canvas.draw_idle()


class ArrayView(QWidget):
    """Tree of an HDF5 or NetCDF file; arrays drawn when selected."""

    def __init__(self):
        super().__init__()
        self.h5 = None
        self.nc = None
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        split = QSplitter(Qt.Orientation.Horizontal)
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Name", "Shape", "Type"])
        self.tree.header().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        lv.addWidget(self.tree, 1)
        self.attrs = QPlainTextEdit()
        self.attrs.setReadOnly(True)
        self.attrs.setMaximumHeight(170)
        lv.addWidget(self.attrs)
        split.addWidget(left)
        right = QWidget()
        rv = QVBoxLayout(right)
        rv.setContentsMargins(0, 0, 0, 0)
        self.slice = QSlider(Qt.Orientation.Horizontal)
        self.slice_lbl = label("", "subheading")
        self.slice_row = hbox(label("Index"), self.slice, self.slice_lbl)
        rv.addWidget(self.slice_row)
        self.plot = PlotPanel()
        rv.addWidget(self.plot, 1)
        split.addWidget(right)
        split.setSizes([380, 520])
        lay.addWidget(split)
        self.tree.currentItemChanged.connect(lambda it, _: self.select(it))
        self.slice.valueChanged.connect(lambda _: self.draw())
        self.getter: Optional[Callable[[], np.ndarray]] = None
        self.data: Optional[np.ndarray] = None
        self.title = ""

    def close_files(self):
        if self.h5 is not None:
            self.h5.close()
            self.h5 = None
        if self.nc is not None:
            self.nc.close()
            self.nc = None

    def load_hdf5(self, path: Path):
        import h5py
        self.close_files()
        self.tree.clear()
        self.h5 = h5py.File(path, "r")

        def add(parent, group):
            for key in group:
                obj = group[key]
                if isinstance(obj, h5py.Dataset):
                    it = QTreeWidgetItem(parent, [key, " x ".join(map(str, obj.shape)) or "scalar",
                                                  str(obj.dtype)])
                    it.setData(0, Qt.ItemDataRole.UserRole, ("h5", obj.name))
                else:
                    it = QTreeWidgetItem(parent, [key, "", "group"])
                    it.setData(0, Qt.ItemDataRole.UserRole, ("h5g", obj.name))
                    add(it, obj)

        root = QTreeWidgetItem(self.tree, [path.name, "", "file"])
        root.setData(0, Qt.ItemDataRole.UserRole, ("h5g", "/"))
        add(root, self.h5)
        root.setExpanded(True)
        self.tree.setCurrentItem(root)

    def load_netcdf(self, path: Path):
        from scipy.io import netcdf_file
        self.close_files()
        self.tree.clear()
        self.nc = netcdf_file(str(path), "r", mmap=False)
        root = QTreeWidgetItem(self.tree, [path.name, "", "file"])
        root.setData(0, Qt.ItemDataRole.UserRole, ("ncf", ""))
        for name, var in self.nc.variables.items():
            it = QTreeWidgetItem(root, [name, " x ".join(map(str, var.shape)) or "scalar",
                                        f"{var.typecode()} ({', '.join(var.dimensions)})"])
            it.setData(0, Qt.ItemDataRole.UserRole, ("nc", name))
        root.setExpanded(True)
        self.tree.setCurrentItem(root)

    @staticmethod
    def _attr_text(attrs) -> str:
        out = []
        for k, v in attrs.items():
            if isinstance(v, bytes):
                v = v.decode("utf-8", "replace")
            elif isinstance(v, np.ndarray) and v.dtype.kind == "S":
                v = [x.decode("utf-8", "replace") for x in v.ravel()]
            out.append(f"{k} = {v}")
        return "\n".join(out)

    def select(self, it: Optional[QTreeWidgetItem]):
        if it is None:
            return
        kind, name = it.data(0, Qt.ItemDataRole.UserRole)
        self.data = None
        if kind == "h5g":
            g = self.h5[name]
            self.attrs.setPlainText(self._attr_text(g.attrs) or "(no attributes)")
            self.plot.message(f"{name}: group of {len(g)} items")
        elif kind == "ncf":
            dims = ", ".join(f"{k} = {v}" for k, v in self.nc.dimensions.items())
            self.attrs.setPlainText(f"dimensions: {dims}\n" + self._attr_text(self.nc._attributes))
            self.plot.message(f"{len(self.nc.variables)} variables")
        elif kind == "h5":
            ds = self.h5[name]
            self.attrs.setPlainText(self._attr_text(ds.attrs) or "(no attributes)")
            self.data = np.asarray(ds[()])
        elif kind == "nc":
            var = self.nc.variables[name]
            self.attrs.setPlainText(f"dimensions: {', '.join(var.dimensions)}\n"
                                    + self._attr_text(var._attributes))
            self.data = np.array(var[:])
        self.title = name
        d = self.data
        many = d is not None and d.ndim >= 3
        self.slice_row.setVisible(many)
        if many:
            self.slice.blockSignals(True)
            self.slice.setRange(0, d.shape[0] - 1)
            self.slice.setValue(d.shape[0] - 1)
            self.slice.blockSignals(False)
        if d is not None:
            self.draw()

    def draw(self):
        d = self.data
        if d is None:
            return
        if d.dtype.kind in "SUO":
            vals = [x.decode("utf-8", "replace") if isinstance(x, bytes) else str(x)
                    for x in np.ravel(d)[:50]]
            self.plot.message("\n".join(vals))
            return
        if d.ndim == 0 or d.size == 1:
            self.plot.message(f"{self.title} = {np.ravel(d)[0]}")
            return
        fig = self.plot.fig
        fig.clear()
        ax = fig.add_subplot()
        title = self.title
        if d.ndim >= 3:
            i = self.slice.value()
            self.slice_lbl.setText(f"{i} / {d.shape[0] - 1}")
            d2 = d[i]
            while d2.ndim > 2:
                d2 = d2[-1]
            title += f" [{i}]"
        else:
            d2 = d
        if d2.ndim == 1:
            ax.plot(d2, marker=".", color=ACCENT)
            ax.grid(True)
        else:
            dm = np.ma.masked_invalid(d2.astype(float))
            im = ax.imshow(dm, origin="lower", cmap="viridis", interpolation="nearest",
                           aspect="equal")
            colorbar(fig, ax, im)
        ax.set_title(title, color=TEXT_PRI, fontsize=10)
        self.plot.canvas.draw_idle()


class TextView(QWidget):
    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.note = label("", "subheading", True)
        lay.addWidget(self.note)
        self.text = QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        lay.addWidget(self.text, 1)

    def show_text(self, text: str, note: str = ""):
        self.note.setText(note)
        self.note.setVisible(bool(note))
        self.text.setPlainText(text)


class ImageView(QWidget):
    """A figure (.png), scaled to the panel"""

    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.note = label("", "subheading", True)
        lay.addWidget(self.note)
        self.image = QLabel()
        self.image.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.image.setMinimumSize(100, 100)
        lay.addWidget(self.image, 1)
        self.pix = QPixmap()

    def show_image(self, path: Path):
        self.pix = QPixmap(str(path))
        self.note.setText(f"{path.name}: {self.pix.width()} x {self.pix.height()} pixels")
        self._fit()

    def _fit(self):
        if not self.pix.isNull():
            self.image.setPixmap(self.pix.scaled(
                self.image.size(), Qt.AspectRatioMode.KeepAspectRatio,
                Qt.TransformationMode.SmoothTransformation))

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self._fit()


class OutputViewer(QWidget):
    """Shows a tool output or any result file."""

    MAX_TEXT = 2_000_000

    def __init__(self, win: "ToolsWorkspace"):
        super().__init__()
        self.win = win
        self.current: Optional[Path] = None
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.addWidget(label("OUTPUTS", "paneltitle"))
        self.files = QComboBox()
        self.files.setMinimumWidth(200)
        self.files.activated.connect(lambda i: self.show_file(self.files.itemData(i)))
        openb, reload_, ext = QPushButton("Open…"), QPushButton("Reload"), QPushButton("Open outside")
        self.paraview = QPushButton("Open in ParaView")
        self.in3d = QPushButton("Show in 3D Viewer")
        self.in3d.setToolTip("Open this result in the 3D viewer tab")
        self.in3d.clicked.connect(
            lambda: self.current and self.win.showInViewer.emit(str(self.current)))
        openb.clicked.connect(self._open)
        reload_.clicked.connect(lambda: self.current and self.show_file(str(self.current)))
        ext.setToolTip("Open with the program the system uses for this file type")
        ext.clicked.connect(self._external)
        self.paraview.clicked.connect(self._paraview)
        top = QWidget()
        tl = QHBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.addWidget(self.files, 1)
        for b in (openb, reload_, ext, self.in3d, self.paraview):
            tl.addWidget(b)
        lay.addWidget(top)
        self.stack = QStackedWidget()
        self.empty = label("Run a tool, or open a result file (.grid, .gridb, .xyz, .hdf5, "
                           ".nc, .vts, .pvd, .gslib, .png, .csv)", "subheading", True)
        self.empty.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.maps = MapView()
        self.wells = WellsView()
        self.arrays = ArrayView()
        self.text = TextView()
        self.image = ImageView()
        for w in (self.empty, self.maps, self.wells, self.arrays, self.text, self.image):
            self.stack.addWidget(w)
        lay.addWidget(self.stack, 1)
        self.paraview.setVisible(False)
        self.in3d.setVisible(False)

    def set_files(self, paths: List[str]):
        """List of files to choose from (outputs of the last run); shows the first."""
        self.files.clear()
        for p in paths:
            self.add_file(p, show=False)
        if paths:
            self.show_file(paths[0])

    def add_file(self, path: str, show: bool = True):
        full = str(self.win.abs_path(path))
        i = self.files.findData(full)
        if i < 0:
            self.files.addItem(self.win.rel_path(full), full)
            i = self.files.count() - 1
        self.files.setCurrentIndex(i)
        if show:
            self.show_file(full)

    def _open(self):
        p, _ = QFileDialog.getOpenFileName(
            self, "Open a file", str(self.current.parent if self.current else self.win.workdir()),
            "Outputs (*.grid *.gridb *.xyz *.hdf5 *.h5 *.nc *.vts *.pvd *.gslib *.toml *.txt "
            "*.png *.csv);;"
            "All files (*)")
        if p:
            self.add_file(p)

    def _external(self):
        if self.current:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.current)))

    @staticmethod
    def paraview_program() -> Optional[str]:
        p = shutil.which("paraview")
        if p:
            return p
        if sys.platform == "darwin":
            apps = sorted(Path("/Applications").glob("ParaView*.app"))
            if apps:
                return str(apps[-1])
        if sys.platform == "win32":
            for base in (os.environ.get("ProgramFiles", r"C:\Program Files"),):
                exes = sorted(Path(base).glob("ParaView*/bin/paraview.exe"))
                if exes:
                    return str(exes[-1])
        return None

    def _paraview(self):
        if not self.current:
            return
        prog = self.paraview_program()
        if prog is None:
            QMessageBox.information(self, "ParaView", "ParaView was not found (paraview on the "
                                    "PATH or in Applications). Use 'Open outside' instead.")
            return
        if prog.endswith(".app"):
            QProcess.startDetached("open", ["-a", prog, str(self.current)])
        else:
            QProcess.startDetached(prog, [str(self.current)])

    def show_file(self, path: Optional[str]):
        if not path:
            return
        p = self.win.abs_path(path)
        self.current = p
        ext = p.suffix.lower()
        self.paraview.setVisible(ext in (".vts", ".pvd", ".nc", ".vtk"))
        self.in3d.setVisible(ext in (".grid", ".gridb", ".hdf5", ".h5"))
        if not p.exists():
            self.text.show_text("", f"{p} does not exist (yet)")
            self.stack.setCurrentWidget(self.text)
            return
        try:
            if ext in (".grid", ".gridb"):
                res = read_result(p)
                if res.map_names():
                    self.maps.set_result(res)
                    self.stack.setCurrentWidget(self.maps)
                    return
                self._show_text(p, "No maps in this file")
            elif ext == ".xyz":
                self.wells.set_data(read_xyz(p))
                self.stack.setCurrentWidget(self.wells)
            elif ext in (".hdf5", ".h5"):
                self.arrays.load_hdf5(p)
                self.stack.setCurrentWidget(self.arrays)
            elif ext == ".nc":
                self.arrays.load_netcdf(p)
                self.stack.setCurrentWidget(self.arrays)
            elif ext in (".vts", ".pvd", ".vtk"):
                self._show_vtk(p)
            elif ext == ".png":
                self.image.show_image(p)
                self.stack.setCurrentWidget(self.image)
            else:
                self._show_text(p)
        except Exception as e:  # show any file problem instead of failing
            self.text.show_text("", f"Cannot show {p.name}: {e}")
            self.stack.setCurrentWidget(self.text)

    def _show_text(self, p: Path, note: str = ""):
        size = p.stat().st_size
        with open(p, "rb") as fh:
            raw = fh.read(self.MAX_TEXT)
        text = raw.decode("utf-8", "replace")
        info = f"{p.name}: {size:,} bytes"
        if size > self.MAX_TEXT:
            info += f" (first {self.MAX_TEXT:,} shown)"
        if note:
            info = note + "   ·   " + info
        self.text.show_text(text, info)
        self.stack.setCurrentWidget(self.text)

    def _show_vtk(self, p: Path):
        with open(p, "rb") as fh:
            raw = fh.read(200_000)
        cut = raw.find(b"<AppendedData")
        head = raw[:cut] if cut >= 0 else raw
        text = head.decode("utf-8", "replace")
        note = f"{p.name}: {p.stat().st_size:,} bytes — ParaView file (XML header shown)"
        if p.suffix.lower() == ".pvd":
            n = len(re.findall(r"<DataSet\b", text))
            note += f"; {n} data sets"
        self.text.show_text(text, note)
        self.stack.setCurrentWidget(self.text)


# ----------------------------------------------------------------- main window

def project_dir() -> Path:
    """The folder that holds the sedarchpostpro package (gui → sedarchpostpro → it)."""
    return Path(__file__).resolve().parent.parent.parent


PROGRAM = [sys.executable, "-m", "sedarchpostpro"]  # how the tools are run
PROGRAM_NAME = "python -m sedarchpostpro"


class _Status:
    """statusBar() of the tools workspace: messages go to the main window."""

    def __init__(self, ws: "ToolsWorkspace"):
        self.ws = ws

    def showMessage(self, text: str, timeout: int = 0):
        self.ws.message.emit(text)


class ToolsWorkspace(QWidget):
    """The Post-Processing tab: tool list, the form of a tool, its command and log, and
    a viewer for the outputs."""

    finished = Signal(int)  # exit code of a run (-1: not started / crashed)
    message = Signal(str)   # status-bar text
    showInViewer = Signal(str)  # open a file in the 3D viewer

    def statusBar(self) -> _Status:
        return self._status

    def __init__(self, workdir: str = "", tool: str = ""):
        super().__init__()
        self._status = _Status(self)
        self.setStyleSheet(STYLESHEET)
        self.settings = QSettings("SedArch", "SedArchPostPro")
        self._cache: Dict[str, Tuple[float, Optional[GridFile]]] = {}
        self.proc: Optional[QProcess] = None
        self.started = 0.0
        self.run_outputs: List[str] = []
        self._wd = Path(workdir or self.settings.value("workdir", "") or project_dir())
        if not self._wd.is_dir():
            self._wd = project_dir()

        self.setObjectName("root")
        rl = QVBoxLayout(self)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(0)

        # top bar: program and working folder
        bar = QFrame()
        bar.setObjectName("topbar")
        bl = QHBoxLayout(bar)
        bl.setContentsMargins(12, 8, 12, 8)
        title = label("Post-Processing", "heading")
        bl.addWidget(title)
        bl.addSpacing(20)
        self.wdir = PathField(self, "dir", viewable=False)
        self.wdir.set(str(self._wd))
        bl.addWidget(label("Working folder"))
        bl.addWidget(self.wdir, 3)
        rl.addWidget(bar)

        split = QSplitter(Qt.Orientation.Horizontal)
        rl.addWidget(split, 1)

        # tool list
        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(6, 6, 0, 6)
        ll.addWidget(label("TOOLS", "paneltitle"))
        self.tools = QListWidget()
        self.tools.setObjectName("tools")
        for name, _, summary in TOOLS:
            it = QListWidgetItem(name)
            it.setToolTip(summary)
            f = QFont()
            f.setBold(True)
            it.setFont(f)
            it.setSizeHint(QSize(0, 34))
            self.tools.addItem(it)
        ll.addWidget(self.tools, 1)
        split.addWidget(left)

        # form, command, log
        mid = QWidget()
        ml = QVBoxLayout(mid)
        ml.setContentsMargins(6, 6, 6, 6)
        self.heading = label("", "heading")
        self.summary = label("", "subheading", True)
        ml.addWidget(self.heading)
        ml.addWidget(self.summary)
        self.pages = QStackedWidget()
        self.page_list: List[ToolPage] = []
        for name, cls, _ in TOOLS:
            pg = cls(self)
            pg.changed.connect(self.update_command)
            self.page_list.append(pg)
            self.pages.addWidget(pg)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.pages)
        vsplit = QSplitter(Qt.Orientation.Vertical)
        vsplit.addWidget(scroll)
        runbox = QWidget()
        rbl = QVBoxLayout(runbox)
        rbl.setContentsMargins(0, 6, 0, 0)
        self.command = QLineEdit()
        self.command.setObjectName("command")
        self.command.setReadOnly(True)
        rbl.addWidget(label("Command", "paneltitle"))
        rbl.addWidget(self.command)
        self.run_btn = QPushButton("Run")
        self.run_btn.setObjectName("primary")
        self.stop_btn = QPushButton("Stop")
        self.stop_btn.setObjectName("danger")
        self.stop_btn.setEnabled(False)
        help_btn = QPushButton("Tool help")
        help_btn.setToolTip("Show the usage text of the tool")
        clear_btn = QPushButton("Clear log")
        self.status = label("", "subheading")
        rbl.addWidget(hbox(self.run_btn, self.stop_btn, help_btn, clear_btn, 10, self.status,
                           stretch=True))
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        rbl.addWidget(self.log, 1)
        vsplit.addWidget(runbox)
        vsplit.setSizes([660, 200])
        ml.addWidget(vsplit, 1)
        split.addWidget(mid)

        # outputs
        self.viewer = OutputViewer(self)
        self.viewer.maps.clicked.connect(self.map_clicked)
        split.addWidget(self.viewer)
        split.setSizes([170, 560, 770])
        split.setStretchFactor(2, 1)

        self.tools.currentRowChanged.connect(self.select_tool)
        self.run_btn.clicked.connect(self.run_tool)
        self.stop_btn.clicked.connect(self.stop_tool)
        help_btn.clicked.connect(self.tool_help)
        clear_btn.clicked.connect(self.log.clear)
        self.wdir.changed.connect(self.workdir_changed)
        self.statusBar().showMessage(f"Working folder: {self._wd}")

        names = [t[0] for t in TOOLS]
        start = tool if tool in names else str(self.settings.value("tool", "rockprops"))
        self.tools.setCurrentRow(names.index(start) if start in names else 0)

    # paths
    def workdir(self) -> Path:
        return self._wd

    def abs_path(self, p: str) -> Path:
        q = Path(p).expanduser()
        return q if q.is_absolute() else self._wd / q

    def rel_path(self, p: str) -> str:
        q = Path(p).resolve()
        try:
            return q.relative_to(self._wd.resolve()).as_posix()
        except ValueError:
            return str(q)

    def workdir_changed(self):
        p = Path(self.wdir.text()).expanduser()
        if p.is_dir():
            self._wd = p
            self.statusBar().showMessage(f"Working folder: {p}")
            self.update_command()

    def cached_result(self, rel: str) -> Optional[GridFile]:
        """The result file read once (again when it changes); None if unreadable."""
        if not rel:
            return None
        p = self.abs_path(rel)
        try:
            mt = p.stat().st_mtime
        except OSError:
            return None
        key = str(p)
        hit = self._cache.get(key)
        if hit and hit[0] == mt:
            return hit[1]
        try:
            res = read_result(p) if p.suffix.lower() in (".grid", ".gridb") else None
        except Exception:
            res = None
        self._cache[key] = (mt, res)
        return res

    # tools
    def page(self) -> ToolPage:
        return self.page_list[self.pages.currentIndex()]

    def select_tool(self, row: int):
        if row < 0:
            return
        name, _, summary = TOOLS[row]
        self.pages.setCurrentIndex(row)
        self.heading.setText(name)
        self.summary.setText(summary)
        self.settings.setValue("tool", name)
        self.page().activated()
        self.update_markers()
        self.update_command()

    def update_command(self):
        pg = self.page()
        try:
            args = pg.args()
            self.command.setText(" ".join([PROGRAM_NAME] + [_quote(a) for a in [pg.name] + args]))
            self.command.setStyleSheet("")
            self.run_btn.setEnabled(self.proc is None)
            self.run_btn.setToolTip("")
        except ValueError as e:
            self.command.setText(f"incomplete: {e}")
            self.command.setStyleSheet(f"color: {WARNING}")
            self.run_btn.setEnabled(False)
            self.run_btn.setToolTip(str(e))

    def update_markers(self):
        if not hasattr(self, "viewer"):
            return
        pg = self.page()
        marks = pg.markers() if isinstance(pg, WellsPage) else []
        if marks != self.viewer.maps.markers:
            self.viewer.maps.markers = marks
            if self.viewer.stack.currentWidget() is self.viewer.maps:
                self.viewer.maps.draw()

    def map_clicked(self, x: float, y: float):
        pg = self.page()
        if isinstance(pg, WellsPage) and pg.pick.isChecked():
            pg.add_well(x, y)

    def use_input(self, path: str) -> None:
        """Make path (a result open in the 3D viewer) the input of the tools."""
        rel = self.rel_path(path)
        for pg in self.page_list:
            if hasattr(pg, "inp"):
                pg.inp.set(rel)
            elif isinstance(pg, McstatsPage) and rel not in pg.input_list():
                pg.add_input(rel)
        self.update_command()

    def view_file(self, rel: str):
        if rel:
            self.viewer.add_file(rel)

    def ask(self, question: str) -> bool:
        return QMessageBox.question(self, "SedArchPostPro", question) == \
            QMessageBox.StandardButton.Yes

    def log_line(self, text: str, color: str = ""):
        if color:
            safe = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            self.log.appendHtml(f'<span style="color:{color}">{safe}</span>')
        else:
            self.log.appendPlainText(text)
        self.log.ensureCursorVisible()

    def _program(self) -> Optional[str]:
        self.settings.setValue("workdir", str(self._wd))
        return PROGRAM[0]

    def _start(self, exe: str, args: List[str]):
        self.proc = QProcess(self)
        self.proc.setWorkingDirectory(str(self._wd))
        # the sedarchpostpro package is found from any working folder
        env = QProcessEnvironment.systemEnvironment()
        path = env.value("PYTHONPATH", "")
        env.insert("PYTHONPATH", str(project_dir()) + (os.pathsep + path if path else ""))
        env.insert("PYTHONIOENCODING", "utf-8")
        self.proc.setProcessEnvironment(env)
        self.proc.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self._read)
        self.proc.finished.connect(self._done)
        self.proc.errorOccurred.connect(self._error)
        self.run_btn.setEnabled(False)
        self.stop_btn.setEnabled(True)
        self.status.setText("running…")
        self.status.setStyleSheet(f"color: {ACCENT}")
        self.started = time.time()
        self.log_line("$ " + " ".join([PROGRAM_NAME] + [_quote(a) for a in args]), ACCENT)
        self.proc.start(exe, PROGRAM[1:] + args)

    def run_tool(self):
        if self.proc is not None:
            return
        exe = self._program()
        if exe is None:
            self.finished.emit(-1)
            return
        pg = self.page()
        try:
            args = pg.args()
            for line in pg.prepare():
                self.log_line(line, TEXT_SEC)
            args = pg.args()
        except Cancelled:
            self.log_line("not run", WARNING)
            self.finished.emit(-1)
            return
        except (ValueError, OSError) as e:
            self.log_line(f"cannot run {pg.name}: {e}", DANGER)
            self.finished.emit(-1)
            return
        self.run_outputs = [o for o in pg.outputs() if o]
        for o in self.run_outputs:
            self.abs_path(o).parent.mkdir(parents=True, exist_ok=True)
        self._start(exe, [pg.name] + args)

    def tool_help(self):
        exe = self._program()
        if exe and self.proc is None:
            self.run_outputs = []
            self._start(exe, [self.page().name, "--help"])

    def stop_tool(self):
        if self.proc is not None:
            self.proc.kill()

    def _read(self):
        if self.proc is None:
            return
        text = bytes(self.proc.readAllStandardOutput()).decode("utf-8", "replace")
        for line in text.rstrip("\n").split("\n"):
            low = line.lower()
            if "error" in low:
                self.log_line(line, DANGER)
            elif "warning" in low:
                self.log_line(line, WARNING)
            else:
                self.log_line(line.rstrip("\r"))

    def _error(self, err):
        if err == QProcess.ProcessError.FailedToStart and self.proc is not None:
            self.log_line(f"cannot start {PROGRAM_NAME}: {self.proc.errorString()}", DANGER)
            self._finish(-1)

    def _done(self, code: int, status):
        self._read()
        if status == QProcess.ExitStatus.CrashExit:
            code = -1
        self._finish(code)

    def _finish(self, code: int):
        if self.proc is None:
            return
        self.proc.deleteLater()
        self.proc = None
        dt = time.time() - self.started
        self.stop_btn.setEnabled(False)
        ok = code == 0
        self.status.setText(f"{'finished' if ok else 'failed'} in {dt:.1f} s (exit code {code})")
        self.status.setStyleSheet(f"color: {SUCCESS if ok else DANGER}")
        self.log_line(f"exit code {code}, {dt:.1f} s", SUCCESS if ok else DANGER)
        if ok and self.run_outputs:
            outs = [o for o in self.run_outputs if self.abs_path(o).exists()]
            self.viewer.set_files(outs)
            # inputs of other tools may have changed
            self._cache.clear()
            for pg in self.page_list:
                if isinstance(pg, ParamPage):
                    pg.input_changed()
        self.update_command()
        self.finished.emit(code)


def _quote(a: str) -> str:
    return f'"{a}"' if (" " in a or not a) else a
