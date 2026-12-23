#!/usr/bin/env python3
# SedArch - stratigraphic forward modelling
# Copyright (C) 2026 Prashant Dhote (pdhoteg@gmail.com)
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. This program is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
# Public License for more details. You should have received a copy of the
# GNU General Public License along with this program (the LICENSE file);
# if not, see <https://www.gnu.org/licenses/>.
"""
SedArch GUI — PySide6 desktop application
Covers: Input editor, simulation runner, output visualization, multi-run comparison.

Requirements:
    pip install -r requirements.txt

Usage:
    python sedarch_gui.py
    python sedarch_gui.py path/to/input.toml
"""

import sys
import os
import re

# Windows: Qt6 DLLs installed by other applications can
# shadow PySide6's own Qt DLLs. Explicitly preload from the correct location
# before any Qt module is imported.
if sys.platform == "win32":
    try:
        import ctypes, PySide6 as _p6
        _pyside_dir = os.path.dirname(_p6.__file__)
        for _dll in ("Qt6Core.dll", "Qt6Gui.dll", "Qt6Widgets.dll"):
            _dll_path = os.path.join(_pyside_dir, _dll)
            if os.path.exists(_dll_path):
                ctypes.WinDLL(_dll_path)
        del _p6, _pyside_dir, _dll, _dll_path, ctypes
    except Exception:
        pass
import copy
import time
import tempfile
import threading
from pathlib import Path
from typing import Optional, List, Dict, Tuple, Any

import numpy as np
# Matplotlib must use the same Qt binding as the GUI (it would take PyQt6 or
# PyQt5 first when one is installed too, and Qt then fails to start)
os.environ.setdefault("QT_API", "pyside6")
from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavToolbar
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
from matplotlib.ticker import MaxNLocator

from PySide6.QtCore import (Qt, QThread, Signal, QTimer, QSize, QSettings,
                             QMutex, QMutexLocker)
from PySide6.QtGui import (QColor, QPalette, QFont, QIcon, QPixmap,
                            QAction, QKeySequence, QPainter, QBrush,
                            QTextCursor)
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QTabWidget, QVBoxLayout, QHBoxLayout,
    QGridLayout, QFormLayout, QSplitter, QLabel, QPushButton, QLineEdit,
    QDoubleSpinBox, QSpinBox, QTextEdit, QProgressBar, QFileDialog,
    QComboBox, QSlider, QGroupBox, QCheckBox, QScrollArea, QFrame,
    QTreeWidget, QTreeWidgetItem, QTableWidget, QTableWidgetItem,
    QHeaderView, QSizePolicy, QMessageBox, QDialog, QDialogButtonBox,
    QStatusBar, QToolBar, QDockWidget, QListWidget, QListWidgetItem,
    QAbstractItemView, QMenu, QRadioButton, QButtonGroup, QStackedWidget
)

# ─────────────────────────────────────────────────────────────────────────────
# THEME
# ─────────────────────────────────────────────────────────────────────────────

DARK_BG      = "#0f1117"
PANEL_BG     = "#161b27"
CARD_BG      = "#1e2535"
BORDER       = "#2a3550"
ACCENT       = "#4a9eff"
ACCENT2      = "#ff6b35"
TEXT_PRI     = "#e8eaf0"
TEXT_SEC     = "#8a93b0"
SUCCESS      = "#4caf50"
WARNING      = "#ff9800"
DANGER       = "#f44336"
MUTED        = "#3a4460"

MPL_STYLE = {
    "axes.facecolor":    PANEL_BG,
    "figure.facecolor":  DARK_BG,
    "axes.edgecolor":    BORDER,
    "axes.labelcolor":   TEXT_PRI,
    "xtick.color":       TEXT_SEC,
    "ytick.color":       TEXT_SEC,
    "text.color":        TEXT_PRI,
    "grid.color":        BORDER,
    "grid.linewidth":    0.5,
}

STYLESHEET = f"""
QMainWindow, QDialog {{
    background-color: {DARK_BG};
    color: {TEXT_PRI};
    font-family: 'Segoe UI', 'SF Pro Text', 'Helvetica Neue', sans-serif;
    font-size: 13px;
}}
QTabWidget::pane {{
    border: 1px solid {BORDER};
    background: {PANEL_BG};
    border-radius: 6px;
}}
QTabBar::tab {{
    background: {CARD_BG};
    color: {TEXT_SEC};
    padding: 10px 22px;
    border: 1px solid {BORDER};
    border-bottom: none;
    border-radius: 5px 5px 0 0;
    margin-right: 2px;
    font-weight: 600;
    font-size: 13px;
}}
QTabBar::tab:selected {{
    background: {PANEL_BG};
    color: {ACCENT};
    border-bottom: 2px solid {ACCENT};
}}
QTabBar::tab:hover:!selected {{
    background: {MUTED};
    color: {TEXT_PRI};
}}
QGroupBox {{
    border: 1px solid {BORDER};
    border-radius: 6px;
    margin-top: 12px;
    padding: 10px;
    color: {TEXT_SEC};
    font-weight: 600;
    font-size: 12px;
}}
QGroupBox::title {{
    subcontrol-origin: margin;
    left: 10px;
    padding: 0 6px;
    color: {ACCENT};
}}
QPushButton {{
    background: {CARD_BG};
    color: {TEXT_PRI};
    border: 1px solid {BORDER};
    border-radius: 5px;
    padding: 7px 18px;
    font-weight: 600;
}}
QPushButton:hover {{ background: {MUTED}; border-color: {ACCENT}; }}
QPushButton:pressed {{ background: {ACCENT}; color: #fff; }}
QPushButton#primary {{
    background: {ACCENT};
    color: #fff;
    border: none;
}}
QPushButton#primary:hover {{ background: #6ab4ff; }}
QPushButton#danger {{
    background: {DANGER};
    color: #fff;
    border: none;
}}
QPushButton#danger:hover {{ background: #e53935; }}
QLineEdit, QSpinBox, QDoubleSpinBox, QComboBox {{
    background: {CARD_BG};
    color: {TEXT_PRI};
    border: 1px solid {BORDER};
    border-radius: 4px;
    padding: 6px 10px;
    selection-background-color: {ACCENT};
}}
QLineEdit:focus, QSpinBox:focus, QDoubleSpinBox:focus, QComboBox:focus {{
    border-color: {ACCENT};
}}
QTextEdit {{
    background: {CARD_BG};
    color: {TEXT_PRI};
    border: 1px solid {BORDER};
    border-radius: 4px;
    font-family: 'JetBrains Mono', 'Cascadia Code', 'Fira Code', monospace;
    font-size: 12px;
}}
QSlider::groove:horizontal {{
    height: 4px;
    background: {MUTED};
    border-radius: 2px;
}}
QSlider::handle:horizontal {{
    background: {ACCENT};
    width: 16px;
    height: 16px;
    margin: -6px 0;
    border-radius: 8px;
}}
QSlider::sub-page:horizontal {{ background: {ACCENT}; border-radius: 2px; }}
QProgressBar {{
    background: {CARD_BG};
    border: 1px solid {BORDER};
    border-radius: 4px;
    height: 18px;
    text-align: center;
    color: {TEXT_PRI};
    font-weight: 600;
}}
QProgressBar::chunk {{
    background: qlineargradient(x1:0, y1:0, x2:1, y2:0,
        stop:0 {ACCENT}, stop:1 #6ab4ff);
    border-radius: 4px;
}}
QTreeWidget, QListWidget, QTableWidget {{
    background: {CARD_BG};
    color: {TEXT_PRI};
    border: 1px solid {BORDER};
    border-radius: 4px;
    alternate-background-color: {PANEL_BG};
    gridline-color: {BORDER};
}}
QTreeWidget::item:selected, QListWidget::item:selected,
QTableWidget::item:selected {{
    background: {ACCENT};
    color: #fff;
}}
QTreeWidget::item:hover, QListWidget::item:hover {{
    background: {MUTED};
}}
QHeaderView::section {{
    background: {PANEL_BG};
    color: {TEXT_SEC};
    border: none;
    border-bottom: 1px solid {BORDER};
    padding: 6px 10px;
    font-weight: 600;
    font-size: 11px;
    text-transform: uppercase;
    letter-spacing: 0.5px;
}}
QScrollBar:vertical {{
    background: {DARK_BG};
    width: 8px;
    border: none;
}}
QScrollBar::handle:vertical {{
    background: {MUTED};
    border-radius: 4px;
    min-height: 30px;
}}
QScrollBar::handle:vertical:hover {{ background: {ACCENT}; }}
QScrollBar:horizontal {{
    background: {DARK_BG};
    height: 8px;
    border: none;
}}
QScrollBar::handle:horizontal {{
    background: {MUTED};
    border-radius: 4px;
    min-width: 30px;
}}
QSplitter::handle {{
    background: {BORDER};
}}
QToolTip {{
    background: {CARD_BG};
    color: {TEXT_PRI};
    border: 1px solid {ACCENT};
    border-radius: 4px;
    padding: 4px 8px;
}}
QStatusBar {{
    background: {DARK_BG};
    color: {TEXT_SEC};
    border-top: 1px solid {BORDER};
}}
QLabel#heading {{
    font-size: 18px;
    font-weight: 700;
    color: {TEXT_PRI};
}}
QLabel#subheading {{
    font-size: 12px;
    color: {TEXT_SEC};
}}
QLabel#badge {{
    background: {ACCENT};
    color: #fff;
    border-radius: 10px;
    padding: 2px 8px;
    font-size: 11px;
    font-weight: 700;
}}
"""


# ─────────────────────────────────────────────────────────────────────────────
# OUTPUT PARSER  — reads SedArch .grid / .gridb output files
# ─────────────────────────────────────────────────────────────────────────────

class SimResult:
    """Holds parsed simulation results for one output file."""

    def __init__(self):
        self.path: str = ""
        self.label: str = ""
        self.times: np.ndarray = np.array([])
        self.sealevels: np.ndarray = np.array([])
        self.tops: List[np.ndarray] = []      # list of (ncols, nrows)
        self.seds: List[List[np.ndarray]] = []  # [nsed][timestep]
        self.ncols: int = 0
        self.nrows: int = 0
        self.cellside: float = 100.0
        self.nsed: int = 0
        self.diameters: List[float] = []
        self.title: str = ""

    @property
    def ntimes(self) -> int:
        return len(self.times)

    def top_at(self, ti: int) -> np.ndarray:
        return self.tops[ti]

    def sed_at(self, is_: int, ti: int) -> np.ndarray:
        if is_ < len(self.seds) and ti < len(self.seds[is_]):
            return self.seds[is_][ti]
        return np.zeros((self.ncols, self.nrows))

    def mean_grain_size(self, ti: int, diameters=None) -> np.ndarray:
        if diameters is None or self.nsed == 0:
            return np.zeros((self.ncols, self.nrows))
        diams = np.array(diameters[:self.nsed], dtype=float)
        mg = np.zeros((self.ncols, self.nrows))
        total = np.zeros((self.ncols, self.nrows))
        for i, d in enumerate(diams):
            if i < len(self.seds) and ti < len(self.seds[i]):
                f = self.seds[i][ti]
                mg += f * d
                total += f
        return np.where(total > 0, mg / total, 0.0)

    def shoreline_x(self, ti: int) -> Optional[float]:
        top = self.tops[ti]
        sl  = self.sealevels[ti]
        mid = self.nrows // 2
        col = top[:, mid]
        for i in range(len(col) - 1):
            if (col[i] - sl) * (col[i+1] - sl) <= 0:
                return i + (sl - col[i]) / (col[i+1] - col[i])
        return None


def _grid_text(path: str) -> str:
    """Text of a .grid output file (.gridb binary files are converted)."""
    if path.lower().endswith(".gridb"):
        from sedarch.io.gridb import gridb_to_text
        return gridb_to_text(path)
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def _is_surface_key(key: str) -> bool:
    return key == "BATHYMETRY" or key.startswith("SURFACE_")


def parse_output(path: str) -> SimResult:
    """Parse a SedArch .grid/.gridb output file.

    Header: TITLE, SED_DIAMETERS, CELLSIDE, XORIGIN, YORIGIN, ROTATION.
    Then one block per step: TIME, SEALEVEL, the surface (BATHYMETRY first,
    SURFACE_<time> after), SED1..SEDn and optional maps. Grids are written
    as ny rows (south first) of nx values; they are kept as (nx, ny) arrays
    indexed [ix, iy].
    """
    result = SimResult()
    result.path = path
    result.label = Path(path).stem
    lines = _grid_text(path).splitlines()

    blocks: List[Dict[str, Any]] = []
    header: Dict[str, Any] = {}
    cur = header
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i].split("!")[0].strip()
        i += 1
        if "=" not in line:
            continue
        key, val = (t.strip() for t in line.split("=", 1))
        if key == "TIME":
            cur = {}
            blocks.append(cur)
        if val:
            cur[key] = val
            continue
        rows = []
        while i < n:
            t = lines[i].split("!")[0].strip()
            if not t or "=" in t:
                break
            rows.append([float(x) for x in t.split()])
            i += 1
        if rows:
            cur[key] = np.array(rows, dtype=np.float32).T  # (nx, ny)

    if "CELLSIDE" in header:
        result.cellside = float(header["CELLSIDE"].split()[0])
    if "SED_DIAMETERS" in header:
        result.diameters = [float(x) for x in header["SED_DIAMETERS"].split()]
    if "TITLE" in header:
        result.title = header["TITLE"].strip('"')

    nsed = 0
    for blk in blocks:
        while f"SED{nsed + 1}" in blk:
            nsed += 1
    result.nsed = nsed
    sed_lists: List[List[np.ndarray]] = [[] for _ in range(nsed)]
    times, sealevels = [], []
    for blk in blocks:
        top = next((v for k, v in blk.items() if _is_surface_key(k)), None)
        if top is None or not isinstance(top, np.ndarray):
            continue
        if not result.tops:
            result.ncols, result.nrows = top.shape
        if top.shape != (result.ncols, result.nrows):
            continue
        times.append(float(blk.get("TIME", 0)))
        sealevels.append(float(blk.get("SEALEVEL", 0)))
        result.tops.append(top)
        for k in range(nsed):
            sed = blk.get(f"SED{k + 1}")
            if isinstance(sed, np.ndarray) and sed.shape == top.shape:
                sed_lists[k].append(sed)
            elif sed_lists[k]:
                sed_lists[k].append(sed_lists[k][-1].copy())
            else:
                sed_lists[k].append(np.full(top.shape, 1.0 / nsed,
                                            dtype=np.float32))
    result.times = np.array(times)
    result.sealevels = np.array(sealevels)
    result.seds = sed_lists
    return result


# ─────────────────────────────────────────────────────────────────────────────
# MATPLOTLIB CANVAS HELPER
# ─────────────────────────────────────────────────────────────────────────────

class MplCanvas(FigureCanvas):
    """Matplotlib figure embedded in Qt with dark theme."""

    def __init__(self, nrows=1, ncols=1, figsize=(6, 4), tight=True):
        with plt.style.context(MPL_STYLE):
            self.fig = Figure(figsize=figsize, facecolor=DARK_BG)
        super().__init__(self.fig)
        self.setStyleSheet(f"background: {DARK_BG};")
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

        self._nrows = nrows
        self._ncols = ncols
        self._tight = tight
        self.axes = []
        self._make_axes()

    def _make_axes(self):
        self.fig.clear()
        self.axes = []
        for i in range(self._nrows * self._ncols):
            ax = self.fig.add_subplot(self._nrows, self._ncols, i + 1)
            _style_ax(ax)
            self.axes.append(ax)
        if self._tight:
            self.fig.tight_layout(pad=1.5)

    def ax(self, i=0) -> plt.Axes:
        return self.axes[i]

    def clear_and_draw(self):
        self._make_axes()
        self.draw()

    def redraw(self):
        if self._tight:
            try:
                self.fig.tight_layout(pad=1.5)
            except Exception:
                pass
        self.draw()


def _style_ax(ax):
    ax.set_facecolor(PANEL_BG)
    ax.tick_params(colors=TEXT_SEC, labelsize=8)
    for spine in ax.spines.values():
        spine.set_edgecolor(BORDER)
    ax.xaxis.label.set_color(TEXT_SEC)
    ax.yaxis.label.set_color(TEXT_SEC)
    ax.title.set_color(TEXT_PRI)
    ax.grid(True, color=BORDER, linewidth=0.5, alpha=0.7)


# ─────────────────────────────────────────────────────────────────────────────
# SIMULATION WORKER  (QThread)
# ─────────────────────────────────────────────────────────────────────────────

class SimulationWorker(QThread):
    """Runs one SedArch simulation (sedarch.model.simulation) in a
    background thread, from run_dir (relative paths in the TOML file are
    taken from there, as on the command line)."""

    progress    = Signal(int, int, float)               # step, total, time_ka
    live_update = Signal(int, int, np.ndarray, float)   # step, total, top, sealevel
    log_line    = Signal(str)
    finished    = Signal(bool, str)                     # success, message

    def __init__(self, input_file: str, sedarch_path: str, run_dir: str):
        super().__init__()
        self.input_file   = os.path.abspath(input_file)
        self.sedarch_path = sedarch_path
        self.run_dir      = run_dir
        self.output_path  = ""
        self._cancel      = False
        self._mutex       = QMutex()

    def cancel(self):
        with QMutexLocker(self._mutex):
            self._cancel = True

    def run(self):
        added = False
        if self.sedarch_path and self.sedarch_path not in sys.path:
            sys.path.insert(0, self.sedarch_path)
            added = True
        old_cwd = os.getcwd()
        old_stderr, old_stdout = sys.stderr, sys.stdout
        log_signal = self.log_line

        class Tee:
            def __init__(self):
                self._buf = ""

            def write(self, s):
                self._buf += s
                while True:
                    i = min((k for k in (self._buf.find("\n"),
                                         self._buf.find("\r")) if k >= 0),
                            default=-1)
                    if i < 0:
                        break
                    line, self._buf = self._buf[:i], self._buf[i + 1:]
                    if line.strip():
                        log_signal.emit(line.rstrip())
                return len(s)

            def flush(self):
                pass

        tee = Tee()
        try:
            from sedarch.model.simulation import Simulation
            from sedarch.processes import channel_paths
            channel_paths._shift_icall = 0  # As a fresh command-line run

            def callback(step, total, time_ka, top, sealevel):
                self.progress.emit(step, total, time_ka)
                self.live_update.emit(step, total, top, sealevel)
                with QMutexLocker(self._mutex):
                    return self._cancel

            sys.stderr = sys.stdout = tee
            os.chdir(self.run_dir)
            sim = Simulation(self.input_file, err=tee, step_callback=callback)
            ran = sim.run()
            self.output_path = os.path.abspath(sim.output) \
                if sim.output else ""
            tee.write("\n")
            if not ran or not sim.ok:
                self.finished.emit(False, "Run failed (see log).")
            elif sim.cancelled:
                self.finished.emit(False, "Run cancelled.")
            else:
                self.finished.emit(True, "Run completed successfully.")
        except ImportError as e:
            self.finished.emit(False, f"Cannot import sedarch: {e}\n"
                                      "Check SedArch path in Settings.")
        except Exception as e:
            self.finished.emit(False, f"ERROR: {type(e).__name__}: {e}")
        finally:
            sys.stderr, sys.stdout = old_stderr, old_stdout
            os.chdir(old_cwd)
            if added:
                try:
                    sys.path.remove(self.sedarch_path)
                except ValueError:
                    pass


# ─────────────────────────────────────────────────────────────────────────────
# CURVE EDITOR DIALOG
# ─────────────────────────────────────────────────────────────────────────────

class CurveEditorDialog(QDialog):
    """Modal dialog for editing a 2-column X/Y curve with live preview."""

    def __init__(self, title: str, data: np.ndarray,
                 x_label="X", y_label="Y", parent=None, start_dir=None):
        super().__init__(parent)
        self._start_dir = start_dir or str(_samples_dir())
        self.setWindowTitle(f"Edit Curve — {title}")
        self.setMinimumSize(700, 500)
        self._data = data.copy() if data is not None else np.zeros((0, 2))

        layout = QHBoxLayout(self)
        layout.setSpacing(10)

        # Left: table
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)

        lv.addWidget(QLabel(f"<b>{title}</b>"))

        self.table = QTableWidget()
        self.table.setColumnCount(2)
        self.table.setHorizontalHeaderLabels([x_label, y_label])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setAlternatingRowColors(True)
        self._populate_table()
        lv.addWidget(self.table)

        btns = QHBoxLayout()
        add_btn = QPushButton("+ Add Row")
        del_btn = QPushButton("− Delete Row")
        load_btn = QPushButton("📂 Load curve…")
        add_btn.clicked.connect(self._add_row)
        del_btn.clicked.connect(self._del_row)
        load_btn.clicked.connect(self._load_from_file)
        btns.addWidget(add_btn)
        btns.addWidget(del_btn)
        btns.addWidget(load_btn)
        btns.addStretch()
        lv.addLayout(btns)

        # Right: preview
        right = QWidget()
        rv = QVBoxLayout(right)
        rv.setContentsMargins(0, 0, 0, 0)
        rv.addWidget(QLabel("Preview"))
        self.canvas = MplCanvas(figsize=(4, 4))
        rv.addWidget(self.canvas)

        layout.addWidget(left, 1)
        layout.addWidget(right, 1)

        # Dialog buttons
        dbb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        dbb.accepted.connect(self.accept)
        dbb.rejected.connect(self.reject)

        wrapper = QVBoxLayout()
        wrapper.addLayout(layout)
        wrapper.addWidget(dbb)
        self.setLayout(wrapper)

        self.table.itemChanged.connect(self._refresh_preview)
        self._refresh_preview()

    def _populate_table(self):
        self.table.blockSignals(True)
        self.table.setRowCount(len(self._data))
        for i, (x, y) in enumerate(self._data):
            self.table.setItem(i, 0, QTableWidgetItem(f"{x:.4g}"))
            self.table.setItem(i, 1, QTableWidgetItem(f"{y:.4g}"))
        self.table.blockSignals(False)

    def _add_row(self):
        r = self.table.rowCount()
        self.table.insertRow(r)
        self.table.setItem(r, 0, QTableWidgetItem("0"))
        self.table.setItem(r, 1, QTableWidgetItem("0"))

    def _del_row(self):
        rows = sorted({i.row() for i in self.table.selectedItems()}, reverse=True)
        for r in rows:
            self.table.removeRow(r)
        self._refresh_preview()

    def _load_from_file(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load curve", self._start_dir,
            "Curve files (*.toml *.txt);;All files (*)")
        if not path:
            return
        try:
            rows = load_curve_file(path)
        except (OSError, ValueError, IndexError) as e:
            QMessageBox.warning(self, "Load failed", str(e))
            return
        if not len(rows):
            QMessageBox.warning(self, "Load failed",
                                "No curve points found in the file.")
            return
        self.table.blockSignals(True)
        self.table.setRowCount(len(rows))
        for i, (x, y) in enumerate(rows):
            self.table.setItem(i, 0, QTableWidgetItem(f"{x:.6g}"))
            self.table.setItem(i, 1, QTableWidgetItem(f"{y:.6g}"))
        self.table.blockSignals(False)
        self._refresh_preview()

    def _refresh_preview(self):
        data = self._read_table()
        ax = self.canvas.ax()
        ax.clear()
        _style_ax(ax)
        if len(data) >= 2:
            ax.plot(data[:, 0], data[:, 1], color=ACCENT, lw=2, marker="o",
                    markersize=4, markerfacecolor=ACCENT2)
            ax.fill_between(data[:, 0], data[:, 1], alpha=0.15, color=ACCENT)
        ax.set_xlabel(self.table.horizontalHeaderItem(0).text())
        ax.set_ylabel(self.table.horizontalHeaderItem(1).text())
        self.canvas.redraw()

    def _read_table(self) -> np.ndarray:
        rows = []
        for i in range(self.table.rowCount()):
            try:
                x = float(self.table.item(i, 0).text())
                y = float(self.table.item(i, 1).text())
                rows.append([x, y])
            except (ValueError, AttributeError):
                pass
        return np.array(rows) if rows else np.zeros((0, 2))

    def get_data(self) -> np.ndarray:
        return self._read_table()


# ─────────────────────────────────────────────────────────────────────────────
# TOML HELPERS  — read run files, patch single keys keeping everything else
# ─────────────────────────────────────────────────────────────────────────────

def run_dir_for(path: str) -> str:
    """Folder a run file's relative paths are taken from: the folder above
    'input/' for files kept in an input folder (paths read "input/maps/..."),
    the folder above 'examples/' for an example (paths read
    "examples/<name>/maps/..."), else the run file's own folder."""
    d = Path(path).resolve().parent
    if d.name.lower() == "input":
        return str(d.parent)
    if d.parent.name.lower() == "examples":
        return str(d.parent.parent)
    return str(d)


def _samples_dir() -> Path:
    """Folder the file dialogs open in: input/ if present, else examples/"""
    here = Path(__file__).parent
    return here / "input" if (here / "input").is_dir() else here / "examples"


def _toml_num(x) -> str:
    x = float(x)
    if x == int(x) and abs(x) < 1e15:
        return str(int(x))
    return f"{x:.10g}"


def _toml_str(s: str) -> str:
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def _toml_array(vals) -> str:
    return "[" + ", ".join(_toml_num(v) for v in vals) + "]"


def _toml_curve(data) -> str:
    rows = "".join(f"  [{_toml_num(x)}, {_toml_num(y)}],\n" for x, y in data)
    return "[\n" + rows + "]"


_HEADER_RE = re.compile(r'^\s*(\[\[?)\s*([A-Za-z0-9_\-]+)\s*\]\]?\s*(#.*)?$')


def _value_end(lines: List[str], i: int, start: int) -> Tuple[int, int, str]:
    """Value of the key on line i starting at column start: (last line,
    column after the value on it, trailing comment)."""
    depth = 0
    instr = None
    j, k = i, start
    while j < len(lines):
        s = lines[j]
        while k < len(s):
            c = s[k]
            if instr:
                if c == "\\" and instr == '"':
                    k += 1
                elif c == instr:
                    instr = None
            elif c in "\"'":
                instr = c
            elif c in "[{":
                depth += 1
            elif c in "]}":
                depth -= 1
            elif c == "#":
                if depth == 0:
                    return j, k, s[k:]
                break
            k += 1
        if depth <= 0:
            return j, len(s), ""
        j += 1
        k = 0
    return len(lines) - 1, len(lines[-1]), ""


def _section_range(lines: List[str], section: Optional[str]):
    """(header line or -1, end line) of the first [section] / [[section]];
    None if absent. section None is the top level."""
    if section is None:
        start = -1
    else:
        start = None
        for i, l in enumerate(lines):
            m = _HEADER_RE.match(l)
            if m and m.group(2) == section:
                start = i
                break
        if start is None:
            return None
    end = len(lines)
    for i in range(start + 1, len(lines)):
        if _HEADER_RE.match(lines[i]):
            end = i
            break
    return start, end


def _find_key(lines, lo, hi, key):
    rx = re.compile(rf'^\s*{re.escape(key)}\s*=')
    for i in range(lo, hi):
        m = rx.match(lines[i])
        if m:
            return i, m.end()
    return None


def toml_set(text: str, section: Optional[str], key: str, value: str,
             array_table: bool = False) -> str:
    """Set key = value (TOML text) in the first [section] ([[section]] when
    array_table), keeping comments and everything else."""
    lines = text.split("\n")
    rng = _section_range(lines, section)
    if rng is None:
        hdr = f"[[{section}]]" if array_table else f"[{section}]"
        while lines and not lines[-1].strip():
            lines.pop()
        lines += ["", hdr, f"{key} = {value}", ""]
        return "\n".join(lines)
    lo, hi = rng[0] + 1, rng[1]
    found = _find_key(lines, lo, hi, key)
    if found:
        i, col = found
        j, jcol, comment = _value_end(lines, i, col)
        tail = lines[j][jcol:] if not comment else ""
        new = lines[i][:col] + " " + value
        if comment:
            new += "  " + comment.strip()
        elif tail.strip():
            new += tail
        lines[i:j + 1] = [new]
        return "\n".join(lines)
    ins = hi
    while ins > lo and not lines[ins - 1].strip():
        ins -= 1
    if section is None:  # Top-level keys before the first table
        ins = lo
        while ins < hi and (lines[ins].strip().startswith("#") or
                            "=" in lines[ins]):
            ins += 1
    lines.insert(ins, f"{key} = {value}")
    return "\n".join(lines)


def toml_del(text: str, section: Optional[str], key: str) -> str:
    lines = text.split("\n")
    rng = _section_range(lines, section)
    if rng is None:
        return text
    found = _find_key(lines, rng[0] + 1, rng[1], key)
    if not found:
        return text
    i, col = found
    j, _, _ = _value_end(lines, i, col)
    del lines[i:j + 1]
    return "\n".join(lines)


def load_curve_file(path: str) -> np.ndarray:
    """Curve from a TOML curve file (curve = [[x, y], ...]) or from plain
    two-column text."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    if path.lower().endswith(".toml"):
        from sedarch.io.toml import parse_text
        root = parse_text(text, path)
        cv = root.find("curve")
        if cv is None or not cv.is_array():
            raise ValueError("no 'curve = [[x, y], ...]' in the file")
        return np.array([[float(p.items[0].text), float(p.items[1].text)]
                         for p in cv.items], dtype=float)
    rows = []
    for raw in text.splitlines():
        parts = raw.split("#")[0].split("!")[0].split()
        if len(parts) == 2:
            try:
                rows.append((float(parts[0]), float(parts[1])))
            except ValueError:
                pass
    return np.array(rows, dtype=float).reshape(-1, 2)


_DEFAULT_TOML = '''title = "New SedArch Model"
output = "output/out.grid"  # Output file (.grid text or .gridb binary)

[grid]
cellside = 100  # Square cell size in m
nx = 61
ny = 41

[bathymetry]
plane = { z0 = 0, slope_x = 0, slope_y = 0 }  # Initial bathymetry in m

[sediments]
diameters = [20, 10, 5, 1]  # Diameters in mm
base_fractions = [0.25, 0.25, 0.25, 0.25]  # Base sediment proportions

[time]
start = 0  # Start time in ka
step_duration = 20  # Step duration in ka
step_count = 10  # Number of steps
sealevel = 0  # Initial sea level in m

[[dispersion]]
diffusivity = 1000  # Of 1 mm sand, before the curves (m2/ka)
'''


# ─────────────────────────────────────────────────────────────────────────────
# TOML PARAMETER EDITOR
# ─────────────────────────────────────────────────────────────────────────────

class InputEditorWidget(QWidget):
    """Tab 1 — edit a TOML run file.

    The raw TOML text is the master copy. "Apply" writes the form fields
    into it one key at a time, so everything the form does not show (other
    process groups, comments) is kept.
    """

    file_saved = Signal(str)  # emitted when user saves

    MAXSED = 8

    def __init__(self, parent=None):
        super().__init__(parent)
        self._toml_path: Optional[str] = None
        self._curves: Dict[str, Optional[np.ndarray]] = {}
        self._curves_edited: set = set()
        self._build_ui()

    # ── UI construction ──────────────────────────────────────────────────────

    def _build_ui(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(10, 10, 10, 10)
        root.setSpacing(8)

        tb = QHBoxLayout()
        title = QLabel("Input Editor")
        title.setObjectName("heading")
        tb.addWidget(title)
        tb.addStretch()

        self.new_btn = QPushButton("⊕  New")
        self.open_btn = QPushButton("📂  Open TOML…")
        self.save_btn = QPushButton("💾  Save")
        self.saveas_btn = QPushButton("Save As…")
        self.save_btn.setObjectName("primary")
        self.new_btn.clicked.connect(self._on_new)
        self.open_btn.clicked.connect(self._on_open)
        self.save_btn.clicked.connect(self._on_save)
        self.saveas_btn.clicked.connect(self._on_save_as)
        for w in [self.new_btn, self.open_btn, self.save_btn, self.saveas_btn]:
            tb.addWidget(w)
        root.addLayout(tb)

        self.file_label = QLabel("No file loaded")
        self.file_label.setObjectName("subheading")
        self.file_label.setFixedHeight(20)
        self.file_label.setWordWrap(False)
        root.addWidget(self.file_label)

        splitter = QSplitter(Qt.Horizontal)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabel("Sections")
        self.tree.setMaximumWidth(220)
        self.tree.itemClicked.connect(self._on_tree_select)
        splitter.addWidget(self.tree)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        self.form_widget = QWidget()
        self.form_layout = QVBoxLayout(self.form_widget)
        self.form_layout.setSpacing(12)
        scroll.setWidget(self.form_widget)
        splitter.addWidget(scroll)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)

        root.addWidget(splitter)
        self._build_tree()
        self._build_forms()
        self.raw_edit.setPlainText(_DEFAULT_TOML)
        self._parse_into_fields(_DEFAULT_TOML)

    def _build_tree(self):
        self.tree.clear()
        sections = [
            ("🗃  General",      "general"),
            ("🌐  Grid",          "grid"),
            ("🪨  Sediments",     "sediments"),
            ("🌊  Sea Level",     "sea level"),
            ("🌀  Dispersion",    "dispersion"),
            ("🌱  Growth",        "growth"),
            ("📄  Raw",           "raw"),
        ]
        for label, _ in sections:
            self.tree.addTopLevelItem(QTreeWidgetItem([label]))
        self.tree.expandAll()

    def _build_forms(self):
        fl = self.form_layout
        while fl.count():
            child = fl.takeAt(0)
            if child.widget():
                child.widget().deleteLater()
        self._widgets = {}

        # ── General ──────────────────────────────────────────────────────────
        gb_gen = self._group("General", fl)
        self._add_field(gb_gen, "title", "Title", QLineEdit)
        out_row = QHBoxLayout()
        self._out_edit = QLineEdit()
        self._out_edit.setPlaceholderText("output/out.grid")
        out_btn = QPushButton("…")
        out_btn.setFixedWidth(30)
        out_btn.clicked.connect(self._browse_output)
        out_row.addWidget(self._out_edit)
        out_row.addWidget(out_btn)
        out_w = QWidget()
        out_w.setLayout(out_row)
        out_row.setContentsMargins(0, 0, 0, 0)
        gb_gen.layout().addRow("Output File", out_w)
        self._add_field(gb_gen, "step_count", "Step Count", QSpinBox,
                        extra={"minimum": 1, "maximum": 1000000})
        self._add_field(gb_gen, "step_duration", "Step Duration (ka)",
                        QDoubleSpinBox,
                        extra={"minimum": -1e6, "maximum": 1e6, "decimals": 4})
        self._add_field(gb_gen, "start", "Start Time (ka)", QDoubleSpinBox,
                        extra={"minimum": -1e9, "maximum": 1e9, "decimals": 3})

        # ── Grid / bathymetry ───────────────────────────────────────────────
        gb_grid = self._group("Grid", fl)
        self._add_field(gb_grid, "cellside", "Cell Side (m)", QDoubleSpinBox,
                        extra={"minimum": 0.001, "maximum": 1e7, "decimals": 3})

        self._topo_btn_file = QRadioButton("Map file (.grid)")
        self._topo_btn_plane = QRadioButton("Plane")
        self._topo_btn_values = QRadioButton("Values (edit raw)")
        self._topo_btn_values.setEnabled(False)
        topo_bg = QButtonGroup(self)
        for b in (self._topo_btn_file, self._topo_btn_plane,
                  self._topo_btn_values):
            topo_bg.addButton(b)
        self._topo_btn_file.setChecked(True)
        radio_row = QHBoxLayout()
        radio_row.addWidget(self._topo_btn_file)
        radio_row.addWidget(self._topo_btn_plane)
        radio_row.addWidget(self._topo_btn_values)
        radio_row.addStretch()
        gb_grid.layout().addRow("Bathymetry", radio_row)

        self._topo_file_widget = QWidget()
        file_row = QHBoxLayout(self._topo_file_widget)
        file_row.setContentsMargins(0, 0, 0, 0)
        self._topo_file_edit = QLineEdit()
        self._topo_file_edit.setPlaceholderText(
            "input/maps/top_slope_4p_60x40.grid")
        topo_browse_btn = QPushButton("📂 …")
        topo_browse_btn.setFixedWidth(36)
        topo_browse_btn.clicked.connect(self._browse_topo_file)
        file_row.addWidget(self._topo_file_edit)
        file_row.addWidget(topo_browse_btn)
        gb_grid.layout().addRow("Map File", self._topo_file_widget)

        self._topo_plane_widget = QWidget()
        pr = QHBoxLayout(self._topo_plane_widget)
        pr.setContentsMargins(0, 0, 0, 0)
        self._topo_nx = QSpinBox(); self._topo_nx.setRange(1, 99999)
        self._topo_ny = QSpinBox(); self._topo_ny.setRange(1, 99999)
        self._topo_z0 = QDoubleSpinBox()
        self._topo_z0.setRange(-1e6, 1e6); self._topo_z0.setDecimals(3)
        self._topo_sx = QDoubleSpinBox()
        self._topo_sx.setRange(-10, 10); self._topo_sx.setDecimals(6)
        self._topo_sy = QDoubleSpinBox()
        self._topo_sy.setRange(-10, 10); self._topo_sy.setDecimals(6)
        for lab, w in (("NX:", self._topo_nx), ("NY:", self._topo_ny),
                       ("z0 (m):", self._topo_z0),
                       ("slope x:", self._topo_sx),
                       ("slope y:", self._topo_sy)):
            pr.addWidget(QLabel(lab))
            pr.addWidget(w)
        pr.addStretch()
        gb_grid.layout().addRow("Plane", self._topo_plane_widget)

        def _topo_mode():
            self._topo_file_widget.setVisible(self._topo_btn_file.isChecked())
            self._topo_plane_widget.setVisible(
                self._topo_btn_plane.isChecked())
        self._topo_btn_file.toggled.connect(lambda _: _topo_mode())
        self._topo_btn_plane.toggled.connect(lambda _: _topo_mode())
        _topo_mode()

        # ── Sediments ────────────────────────────────────────────────────────
        gb_sed = self._group("Sediments", fl)
        self._add_field(gb_sed, "nsed", "# of Sediment Types", QSpinBox,
                        extra={"minimum": 1, "maximum": self.MAXSED})
        self._sed_rows = []
        for i in range(1, self.MAXSED + 1):
            self._add_field(gb_sed, f"diam_{i}", f"Diameter {i} (mm)",
                            QDoubleSpinBox,
                            extra={"minimum": 0.0001, "maximum": 100000,
                                   "decimals": 4})
            self._add_field(gb_sed, f"frac_{i}", f"Base Fraction {i}",
                            QDoubleSpinBox,
                            extra={"minimum": 0, "maximum": 1, "decimals": 4,
                                   "singleStep": 0.05})
        self._widgets["nsed"].valueChanged.connect(self._show_sed_rows)

        # ── Sea level ─────────────────────────────────────────────────────────
        gb_sl = self._group("Sea Level", fl)
        self._add_field(gb_sl, "sealevel", "Initial Sea Level (m)",
                        QDoubleSpinBox,
                        extra={"minimum": -10000, "maximum": 10000,
                               "decimals": 3})
        btn_sl = QPushButton("Edit sealevel_curve…")
        btn_sl.clicked.connect(lambda: self._edit_curve(
            "sealevel_curve", "Time (ka)", "Sea Level (m)"))
        gb_sl.layout().addRow("Sea Level Curve", btn_sl)

        # ── Dispersion ────────────────────────────────────────────────────────
        gb_disp = self._group("Dispersion (first [[dispersion]] group)", fl)
        self._add_field(gb_disp, "disp_diffusivity",
                        "Diffusivity of 1 mm Sand (m²/ka)", QDoubleSpinBox,
                        extra={"minimum": 0, "maximum": 1e9, "decimals": 4,
                               "singleStep": 10})
        btn_ldc = QPushButton("Edit level_curve…")
        btn_ldc.clicked.connect(lambda: self._edit_curve(
            "disp_level_curve", "Depth below sea level (m)", "Multiplier"))
        gb_disp.layout().addRow("Depth Curve", btn_ldc)

        # ── Growth ────────────────────────────────────────────────────────────
        gb_gr = self._group("Growth (first [[growth]] group)", fl)
        self._add_field(gb_gr, "growth_factor", "Growth Factor (m/ka)",
                        QDoubleSpinBox,
                        extra={"minimum": 0, "maximum": 1e6, "decimals": 4})
        self._add_field(gb_gr, "growth_sed_id", "Sediment Grown (1…n)",
                        QSpinBox, extra={"minimum": 1, "maximum": self.MAXSED})

        apply_btn = QPushButton("Apply Fields to TOML")
        apply_btn.setToolTip("Write the fields above into the TOML text "
                             "below (other groups and comments are kept)")
        apply_btn.clicked.connect(self._apply_fields_to_raw)
        fl.addWidget(apply_btn)

        gb_raw = self._group("Raw TOML", fl)
        self.raw_edit = QTextEdit()
        self.raw_edit.setMinimumHeight(260)
        self.raw_edit.setAcceptRichText(False)
        self.raw_edit.setPlaceholderText(
            "The TOML run file appears here. Edit it directly for the "
            "process groups not in the form (channel, wave, tectonics, "
            "fault, …).")
        gb_raw.layout().addRow(self.raw_edit)
        reread_btn = QPushButton("Read TOML into Fields")
        reread_btn.clicked.connect(
            lambda: self._parse_into_fields(self.raw_edit.toPlainText(),
                                            report=True))
        gb_raw.layout().addRow(reread_btn)
        fl.addStretch()

    def _show_sed_rows(self, n: int):
        lay = None
        for i in range(1, self.MAXSED + 1):
            for key in (f"diam_{i}", f"frac_{i}"):
                w = self._widgets[key]
                w.setVisible(i <= n)
                lay = w.parentWidget().layout()
                lab = lay.labelForField(w) if lay else None
                if lab:
                    lab.setVisible(i <= n)

    def _group(self, title: str, parent_layout: QVBoxLayout) -> QGroupBox:
        gb = QGroupBox(title)
        fl = QFormLayout()
        fl.setLabelAlignment(Qt.AlignRight | Qt.AlignVCenter)
        fl.setSpacing(8)
        gb.setLayout(fl)
        parent_layout.addWidget(gb)
        return gb

    def _add_field(self, gb: QGroupBox, key: str, label: str,
                   widget_cls, extra: dict = None):
        w = widget_cls()
        for k, v in (extra or {}).items():
            getattr(w, f"set{k[0].upper()}{k[1:]}")(v)
        self._widgets[key] = w
        gb.layout().addRow(label, w)

    # ── Paths ────────────────────────────────────────────────────────────────

    def run_dir(self) -> str:
        if self._toml_path:
            return run_dir_for(self._toml_path)
        return str(Path(__file__).parent)

    def _rel(self, p: str) -> str:
        try:
            return os.path.relpath(p, self.run_dir()).replace("\\", "/")
        except ValueError:
            return p.replace("\\", "/")

    def _abs(self, p: str) -> str:
        return p if os.path.isabs(p) else os.path.join(self.run_dir(), p)

    def _browse_topo_file(self):
        default_dir = str(Path(self.run_dir()) / "input" / "maps")
        p, _ = QFileDialog.getOpenFileName(
            self, "Bathymetry map", default_dir,
            "Grid maps (*.grid *.gridb);;All files (*)")
        if p:
            self._topo_file_edit.setText(self._rel(p))

    def _browse_output(self):
        default_dir = str(Path(self.run_dir()) / "output")
        p, _ = QFileDialog.getSaveFileName(
            self, "Output file", default_dir,
            "Grid output (*.grid *.gridb)")
        if p:
            self._out_edit.setText(self._rel(p))

    # ── Actions ───────────────────────────────────────────────────────────────

    def _on_new(self):
        self._toml_path = None
        self.file_label.setText("New file (unsaved)")
        self.file_label.setToolTip("")
        self.raw_edit.setPlainText(_DEFAULT_TOML)
        self._parse_into_fields(_DEFAULT_TOML)

    def _on_open(self):
        default_dir = str(_samples_dir())
        path, _ = QFileDialog.getOpenFileName(
            self, "Open TOML run file", default_dir,
            "TOML run files (*.toml);;All files (*)")
        if path:
            self.load_file(path)

    def _on_save(self):
        if not self._toml_path:
            self._on_save_as()
        else:
            self._write_file(self._toml_path)

    def _on_save_as(self):
        default_dir = str(_samples_dir())
        path, _ = QFileDialog.getSaveFileName(
            self, "Save TOML run file", default_dir,
            "TOML run files (*.toml);;All files (*)")
        if path:
            if not path.lower().endswith(".toml"):
                path += ".toml"
            self._toml_path = path
            self.file_label.setText(f"📄  {os.path.basename(path)}")
            self.file_label.setToolTip(path)
            self._write_file(path)

    def _on_tree_select(self, item: QTreeWidgetItem, col: int):
        label = item.text(0).split(None, 1)[-1].lower()
        for i in range(self.form_layout.count()):
            w = self.form_layout.itemAt(i).widget()
            if isinstance(w, QGroupBox) and w.title().lower().startswith(
                    label):
                self.form_widget.parent().parent().ensureWidgetVisible(w)
                break

    def _edit_curve(self, key: str, x_label: str, y_label: str):
        data = self._curves.get(key)
        if data is None:
            data = np.zeros((0, 2))
        dlg = CurveEditorDialog(key, data, x_label, y_label, parent=self,
                                start_dir=str(Path(self.run_dir()) / "input"
                                              / "curves"))
        if dlg.exec() == QDialog.Accepted:
            self._curves[key] = dlg.get_data()
            self._curves_edited.add(key)

    # ── TOML → fields ─────────────────────────────────────────────────────────

    def load_file(self, path: str):
        try:
            with open(path, encoding="utf-8", errors="replace") as f:
                text = f.read()
        except OSError as e:
            QMessageBox.warning(self, "Error", f"Cannot open file:\n{e}")
            return
        self._toml_path = path
        self.file_label.setText(f"📄  {os.path.basename(path)}")
        self.file_label.setToolTip(path)
        self.raw_edit.setPlainText(text)
        self._parse_into_fields(text, report=True)

    def _curve_value(self, v) -> Optional[np.ndarray]:
        if v is None:
            return None
        if v.is_table() and v.find("include") is not None:
            return load_curve_file(self._abs(v.find("include").text))
        if v.is_array():
            return np.array([[float(p.items[0].text), float(p.items[1].text)]
                             for p in v.items], dtype=float).reshape(-1, 2)
        return None

    def _parse_into_fields(self, text: str, report: bool = False):
        from sedarch.io.toml import parse_text, TomlError
        try:
            root = parse_text(text, self._toml_path or "new.toml")
        except TomlError as e:
            if report:
                QMessageBox.warning(self, "TOML error", str(e))
            return

        def tab(name, first=True):
            v = root.find(name)
            if v is not None and v.is_array() and v.table_array:
                return v.items[0] if v.items else None
            return v

        def num(t, key):
            if t is None:
                return None
            v = t.find(key)
            return float(v.text) if v is not None and v.is_number() else None

        def setw(key, val):
            if val is None:
                return
            w = self._widgets[key]
            if isinstance(w, QLineEdit):
                w.setText(str(val))
            else:
                w.setValue(val)

        t = root.find("title")
        self._widgets["title"].setText(t.text if t is not None else "")
        o = root.find("output")
        self._out_edit.setText(o.text if o is not None else "")

        g = tab("grid")
        setw("cellside", num(g, "cellside") or 100.0)
        b = tab("bathymetry")
        self._topo_btn_values.setEnabled(False)
        if b is not None and b.find("file") is not None:
            self._topo_btn_file.setChecked(True)
            self._topo_file_edit.setText(b.find("file").text)
        elif b is not None and b.find("plane") is not None:
            self._topo_btn_plane.setChecked(True)
            p = b.find("plane")
            self._topo_z0.setValue(num(p, "z0") or 0.0)
            self._topo_sx.setValue(num(p, "slope_x") or 0.0)
            self._topo_sy.setValue(num(p, "slope_y") or 0.0)
        elif b is not None and b.find("values") is not None:
            self._topo_btn_values.setEnabled(True)
            self._topo_btn_values.setChecked(True)
            self._topo_file_widget.setVisible(False)
            self._topo_plane_widget.setVisible(False)
        self._topo_nx.setValue(int(num(g, "nx") or 61))
        self._topo_ny.setValue(int(num(g, "ny") or 41))

        s = tab("sediments")
        diams, fracs = [], []
        if s is not None:
            d = s.find("diameters")
            if d is not None and d.is_array():
                diams = [float(x.text) for x in d.items]
            f = s.find("base_fractions")
            if f is not None and f.is_array():
                fracs = [float(x.text) if x.is_number() else 0.0
                         for x in f.items]
        n = max(1, min(len(diams), self.MAXSED))
        self._widgets["nsed"].setValue(n)
        for i in range(self.MAXSED):
            self._widgets[f"diam_{i + 1}"].setValue(
                diams[i] if i < len(diams) else 1.0)
            self._widgets[f"frac_{i + 1}"].setValue(
                fracs[i] if i < len(fracs) else 0.0)
        self._show_sed_rows(n)

        tm = tab("time")
        setw("start", num(tm, "start") or 0.0)
        setw("step_duration", num(tm, "step_duration") or 0.0)
        setw("step_count", int(num(tm, "step_count") or 1))
        setw("sealevel", num(tm, "sealevel") or 0.0)
        dg = tab("dispersion")
        df = num(dg, "diffusivity")
        if df is None:  # The old key
            df = float(f"{10000 * (num(dg, 'factor') or 0.0):.12g}")
        setw("disp_diffusivity", df)
        gr = tab("growth")
        setw("growth_factor", num(gr, "factor") or 0.0)
        setw("growth_sed_id", int(num(gr, "sed_id") or 1))

        self._loaded = self._field_values()
        self._curves = {}
        self._curves_edited = set()
        try:
            self._curves["sealevel_curve"] = self._curve_value(
                tm.find("sealevel_curve") if tm is not None else None)
            self._curves["disp_level_curve"] = self._curve_value(
                dg.find("level_curve") if dg is not None else None)
        except (OSError, ValueError, IndexError) as e:
            if report:
                QMessageBox.warning(self, "Curve", f"Cannot read curve:\n{e}")

    # ── fields → TOML ─────────────────────────────────────────────────────────

    def _apply_fields_to_raw(self):
        self.raw_edit.setPlainText(
            self._build_toml_text(self.raw_edit.toPlainText()))

    def _field_values(self) -> Dict[str, Any]:
        w = self._widgets
        n = w["nsed"].value()
        mode = ("file" if self._topo_btn_file.isChecked() else
                "plane" if self._topo_btn_plane.isChecked() else "values")
        return {
            "title": w["title"].text(),
            "output": self._out_edit.text().strip(),
            "cellside": w["cellside"].value(),
            "bathymetry": (mode, self._topo_file_edit.text().strip(),
                           self._topo_nx.value(), self._topo_ny.value(),
                           self._topo_z0.value(), self._topo_sx.value(),
                           self._topo_sy.value()),
            "diameters": tuple(w[f"diam_{i}"].value()
                               for i in range(1, n + 1)),
            "base_fractions": tuple(w[f"frac_{i}"].value()
                                    for i in range(1, n + 1)),
            "start": w["start"].value(),
            "step_duration": w["step_duration"].value(),
            "step_count": w["step_count"].value(),
            "sealevel": w["sealevel"].value(),
            "disp_diffusivity": w["disp_diffusivity"].value(),
            "growth": (w["growth_factor"].value(),
                       w["growth_sed_id"].value()),
        }

    def _build_toml_text(self, text: str) -> str:
        """Write into text the fields changed since the TOML was read."""
        w = self._widgets
        now = self._field_values()
        old = getattr(self, "_loaded", {})

        def changed(k):
            return now[k] != old.get(k)

        if changed("title"):
            text = toml_set(text, None, "title", _toml_str(now["title"]))
        if changed("output") and now["output"]:
            text = toml_set(text, None, "output", _toml_str(now["output"]))
        if changed("cellside"):
            text = toml_set(text, "grid", "cellside",
                            _toml_num(now["cellside"]))
        if not changed("bathymetry"):
            pass
        elif self._topo_btn_file.isChecked():
            f = self._topo_file_edit.text().strip()
            if f:
                for k in ("plane", "values"):
                    text = toml_del(text, "bathymetry", k)
                text = toml_set(text, "bathymetry", "file", _toml_str(f))
        elif self._topo_btn_plane.isChecked():
            for k in ("file", "values"):
                text = toml_del(text, "bathymetry", k)
            text = toml_set(text, "grid", "nx", str(self._topo_nx.value()))
            text = toml_set(text, "grid", "ny", str(self._topo_ny.value()))
            text = toml_set(
                text, "bathymetry", "plane",
                f"{{ z0 = {_toml_num(self._topo_z0.value())}, "
                f"slope_x = {_toml_num(self._topo_sx.value())}, "
                f"slope_y = {_toml_num(self._topo_sy.value())} }}")
        for k in ("diameters", "base_fractions"):
            if changed(k):
                text = toml_set(text, "sediments", k, _toml_array(now[k]))
        for k in ("start", "step_duration", "sealevel"):
            if changed(k):
                text = toml_set(text, "time", k, _toml_num(now[k]))
        if changed("step_count"):
            text = toml_set(text, "time", "step_count",
                            str(now["step_count"]))
        if "sealevel_curve" in self._curves_edited:
            c = self._curves.get("sealevel_curve")
            text = (toml_set(text, "time", "sealevel_curve", _toml_curve(c))
                    if c is not None and len(c) else
                    toml_del(text, "time", "sealevel_curve"))
        df = now["disp_diffusivity"]
        if changed("disp_diffusivity") and (
                df > 0 or _section_range(text.split("\n"), "dispersion")):
            lines = text.split("\n")
            rng = _section_range(lines, "dispersion")
            if rng and _find_key(lines, rng[0] + 1, rng[1], "factor"):
                key, df = "factor", float(f"{df / 10000:.12g}")  # Old key
            else:
                key = "diffusivity"
            text = toml_set(text, "dispersion", key, _toml_num(df),
                            array_table=True)
        if "disp_level_curve" in self._curves_edited:
            c = self._curves.get("disp_level_curve")
            text = (toml_set(text, "dispersion", "level_curve",
                             _toml_curve(c), array_table=True)
                    if c is not None and len(c) else
                    toml_del(text, "dispersion", "level_curve"))
        gf = now["growth"][0]
        if changed("growth") and (
                gf > 0 or _section_range(text.split("\n"), "growth")):
            text = toml_set(text, "growth", "factor", _toml_num(gf),
                            array_table=True)
            text = toml_set(text, "growth", "sed_id",
                            str(w["growth_sed_id"].value()), array_table=True)
        self._curves_edited = set()
        self._loaded = now
        return text

    def _write_file(self, path: str):
        content = self.raw_edit.toPlainText()
        if not content.strip():
            content = _DEFAULT_TOML
            self._loaded = {}
        content = self._build_toml_text(content)
        self.raw_edit.setPlainText(content)
        if not content.endswith("\n"):
            content += "\n"
        from sedarch.io.toml import parse_text, TomlError
        try:
            parse_text(content, path)
        except TomlError as e:
            if QMessageBox.question(
                    self, "TOML error",
                    f"The text is not valid TOML:\n{e}\n\nSave anyway?"
            ) != QMessageBox.Yes:
                return
        try:
            os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
            with open(path, "w", encoding="utf-8") as f:
                f.write(content)
            self.file_saved.emit(path)
            QMessageBox.information(self, "Saved", f"Saved to:\n{path}")
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Cannot save:\n{e}")

    def get_input_path(self) -> Optional[str]:
        return self._toml_path


# ─────────────────────────────────────────────────────────────────────────────
# RUN WIDGET
# ─────────────────────────────────────────────────────────────────────────────

class RunWidget(QWidget):
    """Tab 2 — run simulation with progress and live preview."""

    run_complete = Signal(str)   # emits output .grid/.gridb path

    def __init__(self, sedarch_path: str, parent=None):
        super().__init__(parent)
        self.sedarch_path = sedarch_path
        self._worker: Optional[SimulationWorker] = None
        self._build_ui()

    def _build_ui(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)
        root.setSpacing(6)

        # Main splitter: controls | live preview
        splitter = QSplitter(Qt.Horizontal)

        # ── Left panel: controls ──────────────────────────────────────────────
        left = QWidget()
        left.setMaximumWidth(400)
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        lv.setSpacing(8)

        # File selection
        gb_files = QGroupBox("Files")
        ff = QFormLayout()
        ff.setSpacing(8)

        self.input_edit = QLineEdit()
        self.input_edit.setPlaceholderText("input/simple.toml")
        self.input_edit.textChanged.connect(self._input_changed)
        input_browse = QPushButton("…")
        input_browse.setFixedWidth(30)
        input_browse.clicked.connect(self._browse_input)
        in_row = QHBoxLayout()
        in_row.addWidget(self.input_edit)
        in_row.addWidget(input_browse)
        in_cont = QWidget(); in_cont.setLayout(in_row)
        ff.addRow("Input TOML", in_cont)

        self.rundir_edit = QLineEdit()
        self.rundir_edit.setPlaceholderText("folder the TOML paths start from")
        self.rundir_edit.setToolTip(
            "Relative paths in the TOML file (maps, curves, output) are "
            "taken from this folder, as when SedArch is run from it.")
        rd_browse = QPushButton("…")
        rd_browse.setFixedWidth(30)
        rd_browse.clicked.connect(lambda: self._browse_dir(self.rundir_edit))
        rd_row = QHBoxLayout()
        rd_row.addWidget(self.rundir_edit)
        rd_row.addWidget(rd_browse)
        rd_cont = QWidget(); rd_cont.setLayout(rd_row)
        ff.addRow("Run Folder", rd_cont)

        self.sedarch_edit = QLineEdit(self.sedarch_path)
        self.sedarch_edit.setPlaceholderText("folder holding the sedarch package")
        sa_browse = QPushButton("…")
        sa_browse.setFixedWidth(30)
        sa_browse.clicked.connect(lambda: self._browse_dir(self.sedarch_edit))
        sa_row = QHBoxLayout()
        sa_row.addWidget(self.sedarch_edit)
        sa_row.addWidget(sa_browse)
        sa_cont = QWidget(); sa_cont.setLayout(sa_row)
        ff.addRow("SedArch Path", sa_cont)

        gb_files.setLayout(ff)
        lv.addWidget(gb_files)

        # Run controls
        gb_run = QGroupBox("Controls")
        gb_run.setMaximumHeight(140)
        rv = QVBoxLayout()
        rv.setSpacing(4)
        rv.setContentsMargins(6, 6, 6, 6)

        ctrl_row = QHBoxLayout()
        self.run_btn  = QPushButton("▶  Run")
        self.stop_btn = QPushButton("⬛  Stop")
        self.run_btn.setObjectName("primary")
        self.stop_btn.setObjectName("danger")
        self.stop_btn.setEnabled(False)
        self.run_btn.clicked.connect(self._start_run)
        self.stop_btn.clicked.connect(self._stop_run)
        ctrl_row.addWidget(self.run_btn)
        ctrl_row.addWidget(self.stop_btn)
        rv.addLayout(ctrl_row)

        self.progress = QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setValue(0)
        self.progress.setFixedHeight(14)
        rv.addWidget(self.progress)

        # Status and elapsed on one line
        info_row = QHBoxLayout()
        self.status_lbl = QLabel("Ready")
        self.status_lbl.setObjectName("subheading")
        self.elapsed_lbl = QLabel("")
        self.elapsed_lbl.setObjectName("subheading")
        self.elapsed_lbl.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        info_row.addWidget(self.status_lbl)
        info_row.addWidget(self.elapsed_lbl)
        rv.addLayout(info_row)

        gb_run.setLayout(rv)
        lv.addWidget(gb_run)

        # Log
        gb_log = QGroupBox("Log")
        log_v = QVBoxLayout()
        self.log = QTextEdit()
        self.log.setReadOnly(True)
        self.log.setMinimumHeight(150)
        log_v.addWidget(self.log)
        clear_log = QPushButton("Clear Log")
        clear_log.clicked.connect(self.log.clear)
        log_v.addWidget(clear_log)
        gb_log.setLayout(log_v)
        lv.addWidget(gb_log)

        splitter.addWidget(left)

        # ── Right panel: live preview ──────────────────────────────────────────
        right = QWidget()
        rv2 = QVBoxLayout(right)
        rv2.setContentsMargins(0, 0, 0, 0)

        gb_preview = QGroupBox("Live Preview — Topography")
        pv = QVBoxLayout()
        self.live_canvas = MplCanvas(figsize=(5, 4))
        pv.addWidget(self.live_canvas)
        self.step_lbl = QLabel("No data yet")
        self.step_lbl.setObjectName("subheading")
        self.step_lbl.setAlignment(Qt.AlignCenter)
        pv.addWidget(self.step_lbl)
        gb_preview.setLayout(pv)
        rv2.addWidget(gb_preview)

        splitter.addWidget(right)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([400, 9999])   # left panel fixed ~400 px; preview takes the rest

        root.addWidget(splitter)

        # Elapsed timer
        self._timer = QTimer()
        self._timer.timeout.connect(self._update_elapsed)
        self._t_start = 0.0

    # ── Actions ───────────────────────────────────────────────────────────────

    def set_input(self, path: str):
        self.input_edit.setText(path)

    def _input_changed(self, text: str):
        text = text.strip()
        if text and os.path.isfile(text):
            self.rundir_edit.setText(run_dir_for(text))

    def _browse_input(self):
        default_dir = str(_samples_dir())
        p, _ = QFileDialog.getOpenFileName(self, "Input TOML", default_dir,
                                            "TOML run files (*.toml);;All files (*)")
        if p:
            self.input_edit.setText(p)

    def _browse_dir(self, le: QLineEdit):
        d = QFileDialog.getExistingDirectory(self, "Select directory",
                                              le.text() or ".")
        if d:
            le.setText(d)

    def _start_run(self):
        inp = self.input_edit.text().strip()
        if not inp or not os.path.exists(inp):
            QMessageBox.warning(self, "Error", "Please select a valid input TOML file.")
            return
        run_dir = self.rundir_edit.text().strip() or run_dir_for(inp)
        if not os.path.isdir(run_dir):
            QMessageBox.warning(self, "Error", f"Run folder not found:\n{run_dir}")
            return
        try:
            from sedarch.io.toml import parse_file
            if parse_file(inp).find("output") is None:
                QMessageBox.warning(
                    self, "Error", "The TOML file has no 'output' file; "
                    "add  output = \"output/name.grid\"  to it.")
                return
        except Exception as e:
            QMessageBox.warning(self, "Error", f"Cannot read the TOML file:\n{e}")
            return

        sa_path = self.sedarch_edit.text().strip()
        self.sedarch_path = sa_path

        self.log.clear()
        self.progress.setValue(0)
        self.status_lbl.setText("Running…")
        self.run_btn.setEnabled(False)
        self.stop_btn.setEnabled(True)
        self._t_start = time.time()
        self._timer.start(500)

        self._live_cbar = None
        self.live_canvas.clear_and_draw()
        self._worker = SimulationWorker(inp, sa_path, run_dir)
        self._worker.progress.connect(self._on_progress)
        self._worker.live_update.connect(self._on_live_update)
        self._worker.log_line.connect(self._on_log)
        self._worker.finished.connect(self._on_finished)
        self._worker.start()

    def _stop_run(self):
        if self._worker:
            self._worker.cancel()
        self.status_lbl.setText("Cancelling…")

    def _on_progress(self, step: int, total: int, time_ka: float):
        pct = int(step / total * 100) if total else 0
        self.progress.setValue(pct)
        self.status_lbl.setText(
            f"Step {step}/{total}  ·  t = {time_ka:.1f} ka")

    def _on_live_update(self, step: int, total: int,
                         top: np.ndarray, sealevel: float):
        ax = self.live_canvas.ax()
        ax.clear()
        _style_ax(ax)
        ncols, nrows = top.shape
        im = ax.imshow(top.T, origin="lower", cmap="RdYlBu_r",
                       vmin=top.min(), vmax=top.max(), aspect="auto")
        ax.contour(top.T, levels=[sealevel], colors="cyan",
                   linewidths=1.2, linestyles="--")
        ax.set_title(f"t = step {step}/{total}", fontsize=9, color=TEXT_PRI)
        ax.axis("off")
        if not hasattr(self, "_live_cbar") or self._live_cbar is None:
            self._live_cbar = self.live_canvas.fig.colorbar(
                im, ax=ax, fraction=0.046, pad=0.04)
            self._live_cbar.ax.tick_params(colors=TEXT_SEC, labelsize=7)
        else:
            self._live_cbar.update_normal(im)
        try:
            self.live_canvas.fig.tight_layout(pad=1.0)
        except Exception:
            pass
        self.live_canvas.draw_idle()
        self.step_lbl.setText(f"Step {step}/{total}  ·  SL = {sealevel:.1f} m")

    def _on_log(self, line: str):
        self.log.append(line)

    def _on_finished(self, success: bool, msg: str):
        self._timer.stop()
        self.run_btn.setEnabled(True)
        self.stop_btn.setEnabled(False)

        color = SUCCESS if success else DANGER
        self.status_lbl.setText(f'<span style="color:{color}">{msg}</span>')
        self.log.append(f"\n{'✓' if success else '✗'} {msg}")
        self.progress.setValue(100 if success else self.progress.value())

        out = self._worker.output_path if self._worker else ""
        if out and os.path.exists(out) and (
                success or msg.startswith("Run cancelled")):
            self.run_complete.emit(out)

    def _update_elapsed(self):
        elapsed = time.time() - self._t_start
        mins, secs = divmod(int(elapsed), 60)
        self.elapsed_lbl.setText(f"⏱ {mins:02d}:{secs:02d}")


# ─────────────────────────────────────────────────────────────────────────────
# COPY A RUN AS A NEW PROJECT
# ─────────────────────────────────────────────────────────────────────────────

_PROJECT_SUBDIR = {".grid": "maps", ".gridb": "maps", ".toml": "curves"}


def _toml_string_spans(line: str):
    """(start, end, text) of each "..." string before a comment"""
    i, n = 0, len(line)
    while i < n:
        c = line[i]
        if c == "#":
            return
        if c == '"':
            j = i + 1
            while j < n and line[j] != '"':
                j += 2 if line[j] == "\\" else 1
            if j >= n:
                return
            yield i, j + 1, line[i + 1:j]
            i = j + 1
        elif c == "'":
            j = line.find("'", i + 1)
            if j < 0:
                return
            yield i, j + 1, line[i + 1:j]
            i = j + 1
        else:
            i += 1


def copy_run_project(src: str, dest_dir: str, name: str = "run.toml"):
    """Copy run file src with every file it names (maps, curves, included
    files, a continue_from result) and its NOTE.md into dest_dir: maps in
    maps/, curves in curves/, other files in data/, the result in output/.
    The paths in the copies are rewritten for the new run folder.
    Returns (new run file, copied files, paths not found)."""
    src = os.path.abspath(src)
    dest_dir = os.path.abspath(dest_dir)
    base = run_dir_for(src)
    dest_run = os.path.join(dest_dir, name)
    new_base = run_dir_for(dest_run)
    placed: Dict[str, str] = {}       # source file -> copy
    missing: List[str] = []

    def rel(p):
        return os.path.relpath(p, new_base).replace(os.sep, "/")

    def place(p):
        p = os.path.realpath(p)
        if p in placed:
            return placed[p]
        ext = os.path.splitext(p)[1].lower()
        sub = os.path.join(dest_dir, _PROJECT_SUBDIR.get(ext, "data"))
        os.makedirs(sub, exist_ok=True)
        stem, e = os.path.splitext(os.path.basename(p))
        target, k = os.path.join(sub, stem + e), 2
        while target in placed.values():
            target = os.path.join(sub, f"{stem}_{k}{e}")
            k += 1
        placed[p] = target
        if ext == ".toml":
            text = rewrite(Path(p).read_text(encoding="utf-8"), False)
            Path(target).write_text(text, encoding="utf-8")
        else:
            import shutil
            shutil.copyfile(p, target)
        return target

    def rewrite(text, is_run):
        out = []
        for line in text.splitlines(keepends=True):
            key = line.split("=", 1)[0].strip() if "=" in line else ""
            pieces, last = [], 0
            for a, b, s in _toml_string_spans(line):
                new = None
                if is_run and key == "output":
                    new = rel(os.path.join(dest_dir, "output",
                                           os.path.basename(s)))
                elif s:
                    p = s if os.path.isabs(s) else os.path.join(base, s)
                    if os.path.isfile(p):
                        new = rel(place(p))
                    elif ("/" in s or "\\" in s or os.path.splitext(s)[1]
                          .lower() in (".grid", ".gridb", ".toml", ".xyz",
                                       ".txt", ".dat", ".irap", ".evg")):
                        missing.append(s)
                if new is not None:
                    pieces.append(line[last:a] + '"' + new + '"')
                    last = b
            pieces.append(line[last:])
            out.append("".join(pieces))
        return "".join(out)

    os.makedirs(dest_dir, exist_ok=True)
    text = rewrite(Path(src).read_text(encoding="utf-8"), True)
    # Comments naming the old run file or run folder
    old_rel = os.path.relpath(src, base).replace(os.sep, "/")
    new_rel = rel(dest_run)
    text = "".join(
        ln.replace(old_rel, new_rel).replace(
            f"the {os.path.basename(base)} folder",
            f"the {os.path.basename(new_base)} folder")
        if ln.lstrip().startswith("#") else ln
        for ln in text.splitlines(keepends=True))
    Path(dest_run).write_text(text, encoding="utf-8")
    note = os.path.join(os.path.dirname(src), "NOTE.md")
    if os.path.isfile(note) and not os.path.exists(
            os.path.join(dest_dir, "NOTE.md")):
        import shutil
        shutil.copyfile(note, os.path.join(dest_dir, "NOTE.md"))
    return dest_run, sorted(placed.values()), missing


def result_path_for(run_file: str, run_dir: Optional[str] = None) -> str:
    """The result file a run file writes (its output key)"""
    from sedarch.io.toml import parse_file
    v = parse_file(run_file).find("output")
    if v is None:
        return ""
    p = v.text
    return p if os.path.isabs(p) else os.path.normpath(
        os.path.join(run_dir or run_dir_for(run_file), p))


def summary_png_for(result: str) -> str:
    """Summary figure beside a result: summary.png for result.*, else
    <name>_summary.png"""
    d, stem = os.path.split(os.path.splitext(result)[0])
    return os.path.join(d, "summary.png" if stem == "result"
                        else stem + "_summary.png")


# ─────────────────────────────────────────────────────────────────────────────
# CHECK WIDGET — measures, expected result (NOTE.md) and summary figure
# ─────────────────────────────────────────────────────────────────────────────

_NOTE_HINT = (
    "No NOTE.md beside the run file.\n\n"
    "Use **Edit Note** to write the setting, the nearest real-world analog "
    "and what you expect to see (thickness, composition, shoreline "
    "movement). It is kept as NOTE.md beside the run file, so the measures "
    "can be compared with it after every run.")

_NOTE_TEMPLATE = (
    "# {title}\n\n**Setting.** \n\n**Nearest analog.** \n\n"
    "**What to check.** \n")


class CheckWidget(QWidget):
    """Measures of a result next to the expected result written in the
    NOTE.md beside its run file, and the summary figure: maps, thickness,
    composition and two sections."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._result = None
        self._build_ui()

    def _build_ui(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)
        root.setSpacing(6)

        bar = QGridLayout()
        bar.setHorizontalSpacing(6)
        self.res_edit = QLineEdit()
        self.res_edit.setPlaceholderText("result file (.grid or .gridb)")
        b1 = QPushButton("…"); b1.setFixedWidth(30)
        b1.clicked.connect(self._browse_result)
        self.run_edit = QLineEdit()
        self.run_edit.setPlaceholderText(
            "run file (optional: its NOTE.md holds the expected result)")
        b2 = QPushButton("…"); b2.setFixedWidth(30)
        b2.clicked.connect(self._browse_run)
        bar.addWidget(QLabel("Result"), 0, 0)
        bar.addWidget(self.res_edit, 0, 1)
        bar.addWidget(b1, 0, 2)
        bar.addWidget(QLabel("Run file"), 1, 0)
        bar.addWidget(self.run_edit, 1, 1)
        bar.addWidget(b2, 1, 2)

        self.ysec = QDoubleSpinBox(); self.xsec = QDoubleSpinBox()
        for s in (self.ysec, self.xsec):
            s.setDecimals(2); s.setSingleStep(0.5); s.setRange(0, 1e4)
            s.setSuffix(" km"); s.setFixedWidth(95)
        self.check_btn = QPushButton("🔎  Check")
        self.check_btn.setObjectName("primary")
        self.check_btn.clicked.connect(self._on_check)
        self.save_btn = QPushButton("Save Figure…")
        self.save_btn.clicked.connect(self._save_figure)
        sec = QHBoxLayout()
        sec.addWidget(QLabel("W–E section at y"))
        sec.addWidget(self.ysec)
        sec.addWidget(QLabel("S–N section at x"))
        sec.addWidget(self.xsec)
        sec.addStretch(1)
        sec.addWidget(self.check_btn)
        sec.addWidget(self.save_btn)
        bar.addLayout(sec, 2, 0, 1, 3)
        root.addLayout(bar)

        split = QSplitter(Qt.Horizontal)
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        gb_m = QGroupBox("Measures")
        mv = QVBoxLayout(gb_m)
        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(["Measure", "Value"])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setWordWrap(True)
        mv.addWidget(self.table)
        lv.addWidget(gb_m, 3)

        gb_n = QGroupBox("Expected result (NOTE.md beside the run file)")
        nv = QVBoxLayout(gb_n)
        from PySide6.QtWidgets import QTextBrowser
        self.note_view = QTextBrowser()
        self.note_view.setOpenExternalLinks(True)
        nv.addWidget(self.note_view)
        self.note_btn = QPushButton("Edit Note…")
        self.note_btn.clicked.connect(self._edit_note)
        nv.addWidget(self.note_btn)
        lv.addWidget(gb_n, 2)
        split.addWidget(left)

        right = QWidget()
        rv = QVBoxLayout(right)
        rv.setContentsMargins(0, 0, 0, 0)
        self.fig = Figure(figsize=(14, 9.5), facecolor="white")
        self.canvas = FigureCanvas(self.fig)
        self.canvas.setSizePolicy(QSizePolicy.Expanding,
                                  QSizePolicy.Expanding)
        rv.addWidget(NavToolbar(self.canvas, self))
        rv.addWidget(self.canvas)
        split.addWidget(right)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        split.setSizes([420, 9999])
        root.addWidget(split, 1)
        self._show_note()

    # ── Loading ──────────────────────────────────────────────────────────────

    def check(self, result: str, run_file: str = ""):
        """Check a result (run_file: the run file that wrote it)"""
        self.res_edit.setText(result)
        self.run_edit.setText(run_file or "")
        self._result = None
        self._on_check()

    def _browse_result(self):
        p, _ = QFileDialog.getOpenFileName(
            self, "Result file", self.res_edit.text() or str(_samples_dir()),
            "SedArch results (*.grid *.gridb);;All files (*)")
        if p:
            self.res_edit.setText(p)
            self._result = None

    def _browse_run(self):
        p, _ = QFileDialog.getOpenFileName(
            self, "Run file", self.run_edit.text() or str(_samples_dir()),
            "TOML run files (*.toml);;All files (*)")
        if p:
            self.run_edit.setText(p)
            self._show_note()

    def _on_check(self):
        path = self.res_edit.text().strip()
        if not path or not os.path.isfile(path):
            QMessageBox.warning(self, "Check", "Choose a result file "
                                "(.grid or .gridb).")
            return
        import sedarch_check as SC
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            new = self._result is None or self._result.path != path
            if new:
                self._result = SC.Result(path)
                y, x = self._result.default_sections()
                cs = self._result.cellside / 1000
                self.ysec.setRange(0, (self._result.ny - 1) * cs)
                self.xsec.setRange(0, (self._result.nx - 1) * cs)
                self.ysec.setValue(y)
                self.xsec.setValue(x)
            r = self._result
            m = SC.measures(r)
            self.table.setRowCount(len(m))
            for i, (k, v) in enumerate(m.items()):
                self.table.setItem(i, 0, QTableWidgetItem(k))
                self.table.setItem(i, 1, QTableWidgetItem(v))
            self.table.resizeRowsToContents()
            self._show_note()
            self._draw()
            QApplication.processEvents()
            self.table.resizeRowsToContents()
        except Exception as e:
            QMessageBox.critical(self, "Check", f"Cannot check the result:"
                                 f"\n{type(e).__name__}: {e}")
        finally:
            QApplication.restoreOverrideCursor()

    def _draw(self):
        import matplotlib
        import sedarch_check as SC
        rc = {k: v for k, v in matplotlib.rcParamsDefault.items()
              if k != "backend"}
        self.fig.clear()
        with matplotlib.rc_context(rc):
            self.fig.set_facecolor("white")
            title = self._result.title or Path(self._result.path).stem
            SC.draw_summary(self.fig, self._result, title,
                            self.ysec.value(), self.xsec.value())
        self.canvas.draw_idle()

    def _save_figure(self):
        if self._result is None:
            QMessageBox.information(self, "Save Figure", "Check a result "
                                    "first.")
            return
        p, _ = QFileDialog.getSaveFileName(
            self, "Save summary figure", summary_png_for(self._result.path),
            "PNG (*.png);;PDF (*.pdf);;SVG (*.svg)")
        if p:
            self.fig.savefig(p, dpi=110, facecolor="white")

    # ── Note ─────────────────────────────────────────────────────────────────

    def _note_file(self) -> str:
        run = self.run_edit.text().strip()
        if run:
            return os.path.join(os.path.dirname(os.path.abspath(run)),
                                "NOTE.md")
        return ""

    def _show_note(self):
        p = self._note_file()
        self.note_btn.setEnabled(bool(p))
        if not p:
            self.note_view.setMarkdown(
                "Give the run file to see the expected result written in "
                "its NOTE.md.")
        elif os.path.isfile(p):
            self.note_view.setMarkdown(
                Path(p).read_text(encoding="utf-8", errors="replace"))
        else:
            self.note_view.setMarkdown(_NOTE_HINT)

    def _edit_note(self):
        p = self._note_file()
        if not p:
            return
        if os.path.isfile(p):
            text = Path(p).read_text(encoding="utf-8", errors="replace")
        else:
            title = ""
            try:
                from sedarch.io.toml import parse_file
                v = parse_file(self.run_edit.text().strip()).find("title")
                title = v.text if v is not None else ""
            except Exception:
                pass
            text = _NOTE_TEMPLATE.format(
                title=title or Path(self.run_edit.text()).stem)
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Edit {p}")
        dlg.resize(640, 480)
        v = QVBoxLayout(dlg)
        ed = QTextEdit()
        ed.setAcceptRichText(False)
        ed.setPlainText(text)
        ed.setFont(QFont("Menlo, Consolas, monospace", 11))
        v.addWidget(ed)
        bb = QDialogButtonBox(QDialogButtonBox.Save |
                              QDialogButtonBox.Cancel)
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        v.addWidget(bb)
        if dlg.exec() == QDialog.Accepted:
            try:
                Path(p).write_text(ed.toPlainText(), encoding="utf-8")
            except OSError as e:
                QMessageBox.critical(self, "Note", f"Cannot save:\n{e}")
            self._show_note()


# ─────────────────────────────────────────────────────────────────────────────
# BATCH WIDGET — several runs, in turn or in parallel
# ─────────────────────────────────────────────────────────────────────────────

class BatchWidget(QWidget):
    """A list of run files run as separate processes (python -m sedarch),
    one at a time or several in parallel, each from its own run folder.
    After each run the summary figure can be written beside its result."""

    check_requested = Signal(str, str)    # result, run file
    open_requested = Signal(str)          # run file

    COLS = ["Run file", "Status", "Time", "Result"]

    def __init__(self, sedarch_path: str, parent=None):
        super().__init__(parent)
        self.sedarch_path = sedarch_path
        self._jobs: List[Dict[str, Any]] = []
        self._running = False
        self._timer = QTimer(self)
        self._timer.timeout.connect(self._tick)
        self._build_ui()

    def _build_ui(self):
        from PySide6.QtCore import QProcess  # noqa: F401
        root = QVBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)
        root.setSpacing(6)

        row = QHBoxLayout()
        for text, fn in (("Add Files…", self._add_files),
                         ("Add Folder…", self._add_folder),
                         ("Remove", self._remove),
                         ("▲", lambda: self._move(-1)),
                         ("▼", lambda: self._move(1)),
                         ("Clear", self._clear)):
            b = QPushButton(text)
            b.clicked.connect(fn)
            if text in ("▲", "▼"):
                b.setFixedWidth(34)
            row.addWidget(b)
        row.addStretch(1)
        row.addWidget(QLabel("Runs at a time"))
        self.jobs_spin = QSpinBox()
        self.jobs_spin.setRange(1, max(1, os.cpu_count() or 1))
        self.jobs_spin.setValue(1)
        self.jobs_spin.setToolTip(
            "1 runs the files in turn, in list order (needed when a run "
            "continues from the result of the one before); more runs them "
            "in parallel")
        row.addWidget(self.jobs_spin)
        self.fig_chk = QCheckBox("Write summary figure")
        self.fig_chk.setChecked(True)
        self.fig_chk.setToolTip(
            "After each run write the summary figure beside the result "
            "(summary.png, or <result>_summary.png)")
        row.addWidget(self.fig_chk)
        self.run_btn = QPushButton("▶  Run All")
        self.run_btn.setObjectName("primary")
        self.run_btn.clicked.connect(self._run_all)
        self.stop_btn = QPushButton("⬛  Stop")
        self.stop_btn.setObjectName("danger")
        self.stop_btn.setEnabled(False)
        self.stop_btn.clicked.connect(self._stop)
        row.addWidget(self.run_btn)
        row.addWidget(self.stop_btn)
        root.addLayout(row)

        split = QSplitter(Qt.Vertical)
        self.table = QTableWidget(0, len(self.COLS))
        self.table.setHorizontalHeaderLabels(self.COLS)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.Stretch)
        for c in (1, 2):
            hh.setSectionResizeMode(c, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(3, QHeaderView.Stretch)
        self.table.setTextElideMode(Qt.ElideMiddle)
        self.table.itemSelectionChanged.connect(self._show_log)
        self.table.cellDoubleClicked.connect(lambda r, c: self._check(r))
        split.addWidget(self.table)

        bottom = QWidget()
        bv = QVBoxLayout(bottom)
        bv.setContentsMargins(0, 0, 0, 0)
        brow = QHBoxLayout()
        self.summary_lbl = QLabel("No runs")
        self.summary_lbl.setObjectName("subheading")
        brow.addWidget(self.summary_lbl)
        brow.addStretch(1)
        b = QPushButton("🔎  Check Selected")
        b.clicked.connect(lambda: self._check(self.table.currentRow()))
        brow.addWidget(b)
        b = QPushButton("Open in Editor")
        b.clicked.connect(self._open)
        brow.addWidget(b)
        bv.addLayout(brow)
        self.log = QTextEdit()
        self.log.setReadOnly(True)
        self.log.setFont(QFont("Menlo, Consolas, monospace", 10))
        bv.addWidget(self.log)
        split.addWidget(bottom)
        split.setSizes([300, 250])
        root.addWidget(split, 1)

    # ── List ─────────────────────────────────────────────────────────────────

    def add_files(self, paths):
        known = {j["file"] for j in self._jobs}
        for p in paths:
            p = os.path.abspath(p)
            if p in known:
                continue
            known.add(p)
            self._jobs.append({"file": p, "status": "waiting", "log": "",
                               "result": "", "t0": 0.0, "dt": 0.0,
                               "proc": None})
        self._refresh()

    def _add_files(self):
        ps, _ = QFileDialog.getOpenFileNames(
            self, "Run files", str(_samples_dir()),
            "TOML run files (*.toml);;All files (*)")
        if ps:
            self.add_files(ps)

    def _add_folder(self):
        d = QFileDialog.getExistingDirectory(
            self, "Folder with run files (searched with its subfolders)",
            str(_samples_dir()))
        if not d:
            return
        from sedarch.io.toml import parse_file
        found = []
        for dirpath, dirs, files in os.walk(d):
            dirs.sort()
            for f in sorted(files):
                if not f.lower().endswith(".toml"):
                    continue
                p = os.path.join(dirpath, f)
                try:            # run files have an output; curves do not
                    if parse_file(p).find("output") is not None:
                        found.append(p)
                except Exception:
                    pass
        if not found:
            QMessageBox.information(self, "Batch", "No run files (TOML "
                                    "files with an output) in that folder.")
        self.add_files(found)

    def _selected_rows(self):
        return sorted({i.row() for i in self.table.selectedIndexes()})

    def _remove(self):
        for r in reversed(self._selected_rows()):
            if self._jobs[r]["status"] != "running":
                del self._jobs[r]
        self._refresh()

    def _move(self, d):
        rows = self._selected_rows()
        if len(rows) != 1 or self._running:
            return
        r = rows[0]
        s = r + d
        if 0 <= s < len(self._jobs):
            self._jobs[r], self._jobs[s] = self._jobs[s], self._jobs[r]
            self._refresh()
            self.table.selectRow(s)

    def _clear(self):
        if self._running:
            return
        self._jobs.clear()
        self._refresh()
        self.log.clear()

    def _refresh(self):
        colors = {"done": SUCCESS, "failed": DANGER, "stopped": WARNING,
                  "running": ACCENT, "checking": ACCENT}
        self.table.setRowCount(len(self._jobs))
        for r, j in enumerate(self._jobs):
            dt = j["dt"] if j["status"] not in ("running", "checking") \
                else time.time() - j["t0"]
            status = j["status"]
            if status == "running" and j.get("step"):
                status = f"running  {j['step']}"
            vals = [self._short(j["file"]), status,
                    f"{int(dt) // 60:02d}:{int(dt) % 60:02d}" if dt else "",
                    self._short(j["result"])]
            for c, v in enumerate(vals):
                it = self.table.item(r, c)
                if it is None:
                    it = QTableWidgetItem()
                    self.table.setItem(r, c, it)
                it.setText(v)
                it.setToolTip(v)
                if c == 1:
                    it.setForeground(QColor(colors.get(j["status"],
                                                       TEXT_SEC)))
        n = len(self._jobs)
        cnt = {s: sum(j["status"] == s for j in self._jobs)
               for s in ("done", "failed", "stopped", "running",
                         "checking", "waiting")}
        self.summary_lbl.setText(
            f"{n} run files  ·  {cnt['done']} done  ·  "
            f"{cnt['running'] + cnt['checking']} running  ·  "
            f"{cnt['waiting']} waiting"
            + (f"  ·  {cnt['failed']} failed" if cnt["failed"] else "")
            + (f"  ·  {cnt['stopped']} stopped" if cnt["stopped"] else "")
            if n else "No runs")

    @staticmethod
    def _short(p: str) -> str:
        """Path relative to the project folder when inside it"""
        if not p:
            return ""
        here = str(Path(__file__).parent.resolve())
        a = os.path.abspath(p)
        return os.path.relpath(a, here) if a.startswith(here + os.sep) else a

    def _show_log(self):
        r = self.table.currentRow()
        if 0 <= r < len(self._jobs):
            self.log.setPlainText(self._jobs[r]["log"])
            self.log.moveCursor(QTextCursor.End)

    # ── Running ──────────────────────────────────────────────────────────────

    def _env(self):
        from PySide6.QtCore import QProcessEnvironment
        env = QProcessEnvironment.systemEnvironment()
        paths = [self.sedarch_path, str(Path(__file__).parent)]
        old = env.value("PYTHONPATH", "")
        env.insert("PYTHONPATH", os.pathsep.join(
            [p for p in paths if p] + ([old] if old else [])))
        env.insert("PYTHONUNBUFFERED", "1")
        env.remove("SEDARCH_RUN_RELATIVE")      # paths are taken from the run folder
        return env

    def _run_all(self):
        if self._running:
            return
        if not self._jobs:
            QMessageBox.information(self, "Batch", "Add run files first.")
            return
        # Run the files not done yet; when all are done, run them all again
        todo = [j for j in self._jobs if j["status"] != "done"] or self._jobs
        for j in todo:
            j.update(status="waiting", log="", dt=0.0, result="")
        self._running = True
        self.run_btn.setEnabled(False)
        self.stop_btn.setEnabled(True)
        self._timer.start(1000)
        self._refresh()
        self._fill_slots()

    def _fill_slots(self):
        busy = sum(j["status"] in ("running", "checking")
                   for j in self._jobs)
        for j in self._jobs:
            if not self._running or busy >= self.jobs_spin.value():
                break
            if j["status"] == "waiting" and self._start(j):
                busy += 1
        if busy == 0:
            self._finish()

    def _start(self, j):
        from PySide6.QtCore import QProcess
        run_dir = run_dir_for(j["file"])
        try:
            j["result"] = result_path_for(j["file"], run_dir)
        except Exception as e:
            j.update(status="failed", log=f"Cannot read the run file:\n{e}")
            self._refresh()
            return False
        p = QProcess(self)
        p.setProcessEnvironment(self._env())
        p.setWorkingDirectory(run_dir)
        p.setProcessChannelMode(QProcess.MergedChannels)
        p.readyReadStandardOutput.connect(lambda: self._read(j))
        p.finished.connect(lambda code, st: self._run_done(j, code))
        j.update(status="running", proc=p, t0=time.time(), dt=0.0, step="",
                 log=f"$ python -m sedarch {j['file']}\n"
                     f"  (run folder {run_dir})\n")
        p.start(sys.executable, ["-m", "sedarch", j["file"]])
        self._refresh()
        return True

    def _read(self, j):
        p = j["proc"]
        if p is None:
            return
        j["log"] += bytes(p.readAllStandardOutput()).decode(
            "utf-8", "replace")
        m = re.findall(r"cycle = (\d+) of (\d+)", j["log"][-2000:])
        if m and j["status"] == "running":
            j["step"] = f"{m[-1][0]}/{m[-1][1]}"
        r = self._jobs.index(j) if j in self._jobs else -1
        if r == self.table.currentRow():
            self._show_log()

    def _run_done(self, j, code):
        self._read(j)
        j["proc"] = None
        j["dt"] = time.time() - j["t0"]
        if j["status"] == "stopped":
            pass
        elif code != 0 or "Run completed normally" not in j["log"]:
            j["status"] = "failed"
        elif self.fig_chk.isChecked() and os.path.isfile(j["result"]):
            self._start_check(j)
            return
        else:
            j["status"] = "done"
        self._refresh()
        self._show_log()
        self._fill_slots()

    def _start_check(self, j):
        from PySide6.QtCore import QProcess
        png = summary_png_for(j["result"])
        p = QProcess(self)
        p.setProcessEnvironment(self._env())
        p.setProcessChannelMode(QProcess.MergedChannels)
        p.readyReadStandardOutput.connect(lambda: self._read(j))
        p.finished.connect(lambda code, st: self._check_done(j, code))
        j.update(status="checking", proc=p)
        j["log"] += f"\nMeasures ({os.path.basename(j['result'])}):\n"
        p.start(sys.executable, [str(Path(__file__).parent /
                                     "sedarch_check.py"),
                                 j["result"], "--png", png])
        self._refresh()

    def _check_done(self, j, code):
        self._read(j)
        j["proc"] = None
        j["dt"] = time.time() - j["t0"]
        if j["status"] != "stopped":
            j["status"] = "done"
            if code == 0:
                j["log"] += f"Summary figure: {summary_png_for(j['result'])}\n"
            else:
                j["log"] += "(the summary figure could not be written)\n"
        self._refresh()
        self._show_log()
        self._fill_slots()

    def _stop(self):
        self._running = False
        for j in self._jobs:
            if j["proc"] is not None:
                j["status"] = "stopped"
                j["proc"].kill()
        self._finish()

    def _finish(self):
        self._running = False
        self._timer.stop()
        self.run_btn.setEnabled(True)
        self.stop_btn.setEnabled(False)
        self._refresh()

    def _tick(self):
        self._refresh()

    def is_running(self) -> bool:
        return self._running

    # ── Selected row ─────────────────────────────────────────────────────────

    def _check(self, r):
        if not (0 <= r < len(self._jobs)):
            return
        j = self._jobs[r]
        res = j["result"]
        if not res:
            try:
                res = result_path_for(j["file"])
            except Exception:
                res = ""
        if not res or not os.path.isfile(res):
            QMessageBox.information(self, "Check", "That run has no result "
                                    "yet.")
            return
        self.check_requested.emit(res, j["file"])

    def _open(self):
        r = self.table.currentRow()
        if 0 <= r < len(self._jobs):
            self.open_requested.emit(self._jobs[r]["file"])


# ─────────────────────────────────────────────────────────────────────────────
# VISUALIZATION WIDGET
# ─────────────────────────────────────────────────────────────────────────────

_SED_CMAPS  = ["Reds", "Oranges", "Blues", "Greens",
               "Purples", "YlOrRd", "BuGn", "PiYG"]
_SED_COLORS = ["#ef5350", "#ffa726", "#42a5f5", "#66bb6a",
               "#ab47bc", "#ffca28", "#26a69a", "#d4e157"]


class VizWidget(QWidget):
    """Tab 3 — output visualization with timestep slider."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._result: Optional[SimResult] = None
        self._diameters: List[float] = [20, 10, 5, 1]
        self._build_ui()

    def _build_ui(self):
        root = QHBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)

        # ── Left: controls ────────────────────────────────────────────────────
        ctrl = QWidget()
        ctrl.setFixedWidth(220)
        ctrl.setStyleSheet(f"background:{CARD_BG}; border-right:1px solid {BORDER};")
        cv = QVBoxLayout(ctrl)
        cv.setContentsMargins(12, 12, 12, 12)
        cv.setSpacing(10)

        cv.addWidget(QLabel("Visualization"))

        load_btn = QPushButton("📂  Load Output…")
        load_btn.clicked.connect(self._on_load)
        cv.addWidget(load_btn)

        self.file_lbl = QLabel("No file loaded")
        self.file_lbl.setObjectName("subheading")
        self.file_lbl.setWordWrap(True)
        cv.addWidget(self.file_lbl)

        sep = QFrame(); sep.setFrameShape(QFrame.HLine)
        sep.setStyleSheet(f"color:{BORDER};")
        cv.addWidget(sep)

        # Plot type
        cv.addWidget(QLabel("Plot Type"))
        self.plot_type = QComboBox()
        self.plot_type.addItems([
            "Topography Map",
            "Sediment Maps",
            "E–W Cross-Section",
            "N–S Cross-Section",
            "Sea Level & Shoreline",
            "Grain-Size Timeseries",
            "Strat Column",
            "Net Change Map",
            "Overview (4-panel)",
        ])
        self.plot_type.currentIndexChanged.connect(self._update_plot)
        cv.addWidget(self.plot_type)

        sep2 = QFrame(); sep2.setFrameShape(QFrame.HLine)
        sep2.setStyleSheet(f"color:{BORDER};")
        cv.addWidget(sep2)

        # Timestep slider
        cv.addWidget(QLabel("Timestep"))
        self.ts_slider = QSlider(Qt.Horizontal)
        self.ts_slider.setRange(0, 0)
        self.ts_slider.valueChanged.connect(self._on_ts_change)
        cv.addWidget(self.ts_slider)

        self.ts_lbl = QLabel("—")
        self.ts_lbl.setAlignment(Qt.AlignCenter)
        self.ts_lbl.setObjectName("subheading")
        cv.addWidget(self.ts_lbl)

        sep3 = QFrame(); sep3.setFrameShape(QFrame.HLine)
        sep3.setStyleSheet(f"color:{BORDER};")
        cv.addWidget(sep3)

        # Options
        cv.addWidget(QLabel("Options"))
        self.show_sl_cb = QCheckBox("Show shoreline")
        self.show_sl_cb.setChecked(True)
        self.show_sl_cb.toggled.connect(self._update_plot)
        cv.addWidget(self.show_sl_cb)

        self.show_grid_cb = QCheckBox("Show grid")
        self.show_grid_cb.setChecked(True)
        self.show_grid_cb.toggled.connect(self._update_plot)
        cv.addWidget(self.show_grid_cb)

        self.cmap_box = QComboBox()
        self.cmap_box.addItems(["RdYlBu_r", "terrain", "viridis",
                                 "plasma", "coolwarm", "seismic"])
        self.cmap_box.currentIndexChanged.connect(self._update_plot)
        cv.addWidget(QLabel("Colormap"))
        cv.addWidget(self.cmap_box)

        cv.addStretch()

        export_btn = QPushButton("📤  Export PNG…")
        export_btn.clicked.connect(self._export_png)
        cv.addWidget(export_btn)

        # ── Right: canvas ─────────────────────────────────────────────────────
        canvas_wrap = QWidget()
        cw_v = QVBoxLayout(canvas_wrap)
        cw_v.setContentsMargins(6, 6, 6, 6)

        self.canvas = MplCanvas(figsize=(9, 6))
        self.toolbar = NavToolbar(self.canvas, canvas_wrap)
        self.toolbar.setStyleSheet(f"background:{DARK_BG}; color:{TEXT_PRI};")
        cw_v.addWidget(self.toolbar)
        cw_v.addWidget(self.canvas)

        root.addWidget(ctrl)
        root.addWidget(canvas_wrap, 1)

    # ── Load / data ────────────────────────────────────────────────────────────

    def _on_load(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Load output", str(Path(__file__).parent / "output"),
            "SedArch output (*.grid *.gridb);;All files (*)")
        if path:
            self.load_result(path)

    def load_result(self, path: str):
        try:
            result = parse_output(path)
            if result.ntimes == 0:
                QMessageBox.warning(self, "Error",
                                    "No timestep data found in this file.")
                return
            self._result = result
            if result.diameters:
                self._diameters = list(result.diameters)
            self.file_lbl.setText(f"📄 {Path(path).name}\n"
                                   f"{result.ntimes} steps · "
                                   f"{result.ncols}×{result.nrows}")
            self.ts_slider.setRange(0, result.ntimes - 1)
            self.ts_slider.setValue(result.ntimes - 1)
            self._update_plot()
        except Exception as e:
            QMessageBox.critical(self, "Parse Error", str(e))

    def _on_ts_change(self, val: int):
        if self._result and val < self._result.ntimes:
            t = self._result.times[val]
            sl = self._result.sealevels[val]
            self.ts_lbl.setText(f"t = {t:.1f} ka  ·  SL = {sl:.1f} m")
        self._update_plot()

    # ── Plot dispatcher ────────────────────────────────────────────────────────

    def _update_plot(self):
        if self._result is None:
            return
        pt = self.plot_type.currentText()
        self.canvas.fig.clear()
        ax = self.canvas.fig.add_subplot(111)
        _style_ax(ax)

        ti = self.ts_slider.value()
        cmap = self.cmap_box.currentText()

        try:
            if pt == "Topography Map":
                self._plot_topo(ax, ti, cmap)
            elif pt == "Sediment Maps":
                self._plot_sed_maps(ti)
                return
            elif pt == "E–W Cross-Section":
                self._plot_xsec(ax, "EW")
            elif pt == "N–S Cross-Section":
                self._plot_xsec(ax, "NS")
            elif pt == "Sea Level & Shoreline":
                self._plot_sl_shore(ax)
            elif pt == "Grain-Size Timeseries":
                self._plot_gs_ts(ax, ti)
            elif pt == "Strat Column":
                self._plot_strat(ax, ti)
            elif pt == "Net Change Map":
                self._plot_net_change(ax, cmap)
            elif pt == "Overview (4-panel)":
                self._plot_overview(ti, cmap)
                return
        except Exception as e:
            ax.text(0.5, 0.5, f"Plot error:\n{e}",
                    ha="center", va="center", transform=ax.transAxes,
                    color=DANGER, fontsize=10)

        self.canvas.redraw()

    def _x_km(self) -> np.ndarray:
        r = self._result
        return np.arange(r.ncols) * r.cellside / 1000

    def _y_km(self) -> np.ndarray:
        r = self._result
        return np.arange(r.nrows) * r.cellside / 1000

    def _plot_topo(self, ax, ti, cmap):
        r = self._result
        top = r.top_at(ti)
        sl  = r.sealevels[ti]
        im  = ax.pcolormesh(self._x_km(), self._y_km(), top.T,
                             cmap=cmap, shading="auto")
        if self.show_sl_cb.isChecked():
            ax.contour(self._x_km(), self._y_km(), top.T,
                       levels=[sl], colors="cyan", linewidths=1.5)
        cb = self.canvas.fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        cb.set_label("Elevation (m)", color=TEXT_SEC, fontsize=8)
        cb.ax.tick_params(colors=TEXT_SEC, labelsize=7)
        ax.set_xlabel("Distance E–W (km)")
        ax.set_ylabel("Distance N–S (km)")
        ax.set_title(f"Topography  ·  t = {r.times[ti]:.0f} ka  ·  SL = {sl:.1f} m",
                     color=TEXT_PRI, fontsize=10)
        if self.show_grid_cb.isChecked():
            ax.grid(True, color=BORDER, alpha=0.3, lw=0.5)

    def _plot_sed_maps(self, ti):
        r = self._result
        n = min(r.nsed, 4)
        self.canvas.fig.clear()
        for i in range(n):
            ax = self.canvas.fig.add_subplot(2, 2, i + 1)
            _style_ax(ax)
            frac = r.sed_at(i, ti)
            im = ax.pcolormesh(self._x_km(), self._y_km(), frac.T,
                                cmap=_SED_CMAPS[i], vmin=0, vmax=1,
                                shading="auto")
            if self.show_sl_cb.isChecked():
                ax.contour(self._x_km(), self._y_km(), r.top_at(ti).T,
                           levels=[r.sealevels[ti]], colors="cyan",
                           linewidths=1.0, linestyles="--")
            cb = self.canvas.fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
            cb.ax.tick_params(colors=TEXT_SEC, labelsize=7)
            diam = self._diameters[i] if i < len(self._diameters) else "?"
            ax.set_title(f"SED {i+1}  ({diam} mm)", color=TEXT_PRI, fontsize=9)
            ax.set_xlabel("E–W (km)", fontsize=8)
            ax.set_ylabel("N–S (km)", fontsize=8)
        self.canvas.redraw()

    def _plot_xsec(self, ax, orientation):
        r = self._result
        mid = r.nrows // 2 if orientation == "EW" else r.ncols // 2
        x   = self._x_km() if orientation == "EW" else self._y_km()
        palette = plt.cm.plasma(np.linspace(0.1, 0.95, r.ntimes))

        step = max(1, r.ntimes // 8)
        shown = list(range(0, r.ntimes, step))
        if r.ntimes - 1 not in shown:
            shown.append(r.ntimes - 1)

        for i, ti in enumerate(shown):
            top = r.top_at(ti)
            col = top[:, mid] if orientation == "EW" else top[mid, :]
            sl  = r.sealevels[ti]
            ax.plot(x, col, color=palette[ti], lw=1.4,
                    label=f"{r.times[ti]:.0f} ka", zorder=5)
            if self.show_sl_cb.isChecked():
                ax.axhline(sl, color=palette[ti], lw=0.5, ls="--", alpha=0.6)

        ax.set_xlabel(f"{'E–W' if orientation=='EW' else 'N–S'} distance (km)")
        ax.set_ylabel("Elevation (m)")
        ax.set_title(f"{'E–W' if orientation=='EW' else 'N–S'} cross-section "
                     f"(centreline)")
        ax.legend(fontsize=7, loc="best",
                  facecolor=CARD_BG, edgecolor=BORDER, labelcolor=TEXT_PRI,
                  framealpha=0.85)
        ax.axhline(0, color=TEXT_SEC, lw=0.5, ls=":")

    def _plot_sl_shore(self, ax):
        r = self._result
        ax2 = ax.twinx()

        ax.plot(r.times, r.sealevels, color=ACCENT, lw=2, label="Sea level")
        ax.fill_between(r.times, r.sealevels, r.sealevels.min(),
                         color=ACCENT, alpha=0.1)
        ax.set_xlabel("Time (ka)")
        ax.set_ylabel("Sea Level (m)", color=ACCENT)
        ax.tick_params(axis="y", colors=ACCENT)

        shores = [r.shoreline_x(i) for i in range(r.ntimes)]
        valid  = [(t, s * r.cellside / 1000)
                  for t, s in zip(r.times, shores) if s is not None]
        if valid:
            vt, vs = zip(*valid)
            ax2.plot(vt, vs, color=ACCENT2, lw=2, label="Shoreline")
            ax2.set_ylabel("Shoreline position (km)", color=ACCENT2)
            ax2.tick_params(axis="y", colors=ACCENT2)
            ax2.spines["right"].set_edgecolor(ACCENT2)
            ax2.yaxis.label.set_color(ACCENT2)

        ax.set_title("Sea Level & Shoreline Migration")
        lines1, labels1 = ax.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        ax.legend(lines1 + lines2, labels1 + labels2,
                  facecolor=CARD_BG, edgecolor=BORDER,
                  labelcolor=TEXT_PRI, fontsize=8)

    def _plot_gs_ts(self, ax, ti):
        r = self._result
        mid_x = r.ncols // 2
        mid_y = r.nrows // 2
        for i in range(r.nsed):
            fracs = [float(r.sed_at(i, t)[mid_x, mid_y]) for t in range(r.ntimes)]
            diam  = self._diameters[i] if i < len(self._diameters) else f"SED{i+1}"
            ax.plot(r.times, fracs, color=_SED_COLORS[i % len(_SED_COLORS)],
                    lw=1.8, label=f"{diam} mm")
        ax.axvline(r.times[ti], color=TEXT_SEC, lw=1, ls="--", alpha=0.7)
        ax.set_xlabel("Time (ka)")
        ax.set_ylabel("Surface fraction at centre")
        ax.set_ylim(0, 1)
        ax.set_title("Grain-size History (grid centre)")
        ax.legend(fontsize=8, facecolor=CARD_BG, edgecolor=BORDER,
                  labelcolor=TEXT_PRI, framealpha=0.85)

    def _plot_strat(self, ax, ti):
        r = self._result
        mid_x = r.ncols // 2
        mid_y = r.nrows // 2
        topo  = [float(r.top_at(t)[mid_x, mid_y]) for t in range(r.ntimes)]
        sls   = list(r.sealevels)
        ax.plot(r.times, topo, color="#81c784", lw=2, label="Surface")
        ax.plot(r.times, sls,  color=ACCENT,    lw=1.5, ls="--", label="Sea level")
        ax.fill_between(r.times, topo, sls,
                         where=[t < s for t, s in zip(topo, sls)],
                         color="#1a5276", alpha=0.4, label="Marine")
        ax.fill_between(r.times, topo, sls,
                         where=[t >= s for t, s in zip(topo, sls)],
                         color="#6d4c41", alpha=0.3, label="Terrestrial")
        ax.axvline(r.times[ti], color=TEXT_SEC, lw=1, ls="--", alpha=0.7)
        ax.set_xlabel("Time (ka)")
        ax.set_ylabel("Elevation (m)")
        ax.set_title("Stratigraphic Column (grid centre)")
        ax.legend(fontsize=8, facecolor=CARD_BG, edgecolor=BORDER,
                  labelcolor=TEXT_PRI, framealpha=0.85)

    def _plot_net_change(self, ax, cmap):
        r = self._result
        if r.ntimes < 2:
            ax.text(0.5, 0.5, "Need ≥2 timesteps",
                    ha="center", va="center", transform=ax.transAxes)
            return
        delta = r.top_at(-1) - r.top_at(0)
        vmax  = np.abs(delta).max()
        im = ax.pcolormesh(self._x_km(), self._y_km(), delta.T,
                            cmap=cmap, vmin=-vmax, vmax=vmax,
                            shading="auto")
        if self.show_sl_cb.isChecked():
            ax.contour(self._x_km(), self._y_km(), r.top_at(-1).T,
                       levels=[r.sealevels[-1]], colors="white", linewidths=1.2)
        cb = self.canvas.fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        cb.set_label("Δ Elevation (m)", color=TEXT_SEC, fontsize=8)
        cb.ax.tick_params(colors=TEXT_SEC, labelsize=7)
        ax.set_xlabel("E–W (km)")
        ax.set_ylabel("N–S (km)")
        ax.set_title(f"Net Change  ({r.times[0]:.0f} → {r.times[-1]:.0f} ka)")

    def _plot_overview(self, ti, cmap):
        r = self._result
        self.canvas.fig.clear()
        gs = gridspec.GridSpec(2, 3, figure=self.canvas.fig,
                               hspace=0.45, wspace=0.38)
        axes = []
        for i in range(6):
            ax = self.canvas.fig.add_subplot(gs[i // 3, i % 3])
            _style_ax(ax)
            axes.append(ax)

        # [0] Topo
        top = r.top_at(ti); sl = r.sealevels[ti]
        im0 = axes[0].pcolormesh(self._x_km(), self._y_km(), top.T,
                                  cmap=cmap, shading="auto")
        axes[0].contour(self._x_km(), self._y_km(), top.T,
                         levels=[sl], colors="cyan", linewidths=1.0)
        axes[0].set_title(f"Topography  t={r.times[ti]:.0f} ka",
                          color=TEXT_PRI, fontsize=9)
        self.canvas.fig.colorbar(im0, ax=axes[0], fraction=0.046, pad=0.04)\
            .ax.tick_params(colors=TEXT_SEC, labelsize=7)

        # [1] Net change
        if r.ntimes >= 2:
            delta = r.top_at(-1) - r.top_at(0)
            vmax  = max(np.abs(delta).max(), 0.01)
            im1 = axes[1].pcolormesh(self._x_km(), self._y_km(), delta.T,
                                      cmap=cmap, vmin=-vmax, vmax=vmax,
                                      shading="auto")
            axes[1].set_title("Net Elevation Change", color=TEXT_PRI, fontsize=9)
            self.canvas.fig.colorbar(im1, ax=axes[1], fraction=0.046, pad=0.04)\
                .ax.tick_params(colors=TEXT_SEC, labelsize=7)

        # [2] Mean grain size
        mg = r.mean_grain_size(ti, self._diameters)
        if mg.max() > 0:
            im2 = axes[2].pcolormesh(self._x_km(), self._y_km(), mg.T,
                                      cmap="YlOrRd_r", vmin=0,
                                      vmax=max(self._diameters),
                                      shading="auto")
            axes[2].set_title("Mean Grain Size (mm)", color=TEXT_PRI, fontsize=9)
            self.canvas.fig.colorbar(im2, ax=axes[2], fraction=0.046, pad=0.04)\
                .ax.tick_params(colors=TEXT_SEC, labelsize=7)

        # [3] Cross-section
        mid = r.nrows // 2
        pal = plt.cm.plasma(np.linspace(0.1, 0.9, 5))
        step = max(1, (r.ntimes - 1) // 4)
        snap = list(range(0, r.ntimes, step))[:5]
        for idx, t_ in enumerate(snap):
            axes[3].plot(self._x_km(), r.top_at(t_)[:, mid],
                         color=pal[idx], lw=1.3,
                         label=f"{r.times[t_]:.0f} ka")
        axes[3].set_xlabel("E–W (km)", fontsize=8)
        axes[3].set_ylabel("Elevation (m)", fontsize=8)
        axes[3].set_title("Cross-section", color=TEXT_PRI, fontsize=9)
        axes[3].legend(fontsize=6, facecolor=CARD_BG,
                       edgecolor=BORDER, labelcolor=TEXT_PRI)

        # [4] Sea level
        axes[4].plot(r.times, r.sealevels, color=ACCENT, lw=1.8)
        axes[4].fill_between(r.times, r.sealevels, min(r.sealevels),
                              color=ACCENT, alpha=0.1)
        axes[4].axvline(r.times[ti], color=TEXT_SEC, lw=1, ls="--", alpha=0.6)
        axes[4].set_xlabel("Time (ka)", fontsize=8)
        axes[4].set_ylabel("Sea Level (m)", fontsize=8)
        axes[4].set_title("Sea Level", color=TEXT_PRI, fontsize=9)

        # [5] Grain-size at centre
        mid_x, mid_y = r.ncols // 2, r.nrows // 2
        for i in range(min(r.nsed, 4)):
            fracs = [float(r.sed_at(i, t)[mid_x, mid_y]) for t in range(r.ntimes)]
            d = self._diameters[i] if i < len(self._diameters) else f"SED{i+1}"
            axes[5].plot(r.times, fracs,
                         color=_SED_COLORS[i % len(_SED_COLORS)],
                         lw=1.4, label=f"{d} mm")
        axes[5].axvline(r.times[ti], color=TEXT_SEC, lw=1, ls="--", alpha=0.6)
        axes[5].set_xlabel("Time (ka)", fontsize=8)
        axes[5].set_ylabel("Surface fraction", fontsize=8)
        axes[5].set_title("Grain-size (centre)", color=TEXT_PRI, fontsize=9)
        axes[5].legend(fontsize=6, facecolor=CARD_BG,
                       edgecolor=BORDER, labelcolor=TEXT_PRI)
        axes[5].set_ylim(0, 1)

        self.canvas.redraw()

    def _export_png(self):
        p, _ = QFileDialog.getSaveFileName(self, "Export PNG", "",
                                            "PNG (*.png);;PDF (*.pdf)")
        if p:
            self.canvas.fig.savefig(p, dpi=200, bbox_inches="tight",
                                     facecolor=DARK_BG)
            QMessageBox.information(self, "Exported", f"Saved to:\n{p}")

    def set_diameters(self, diameters: List[float]):
        self._diameters = diameters


# ─────────────────────────────────────────────────────────────────────────────
# COMPARE WIDGET
# ─────────────────────────────────────────────────────────────────────────────

class CompareWidget(QWidget):
    """Tab 4 — side-by-side run comparison."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._runs: List[Optional[SimResult]] = [None, None]
        self._diameters: List[float] = [20, 10, 5, 1]
        self._build_ui()

    def _build_ui(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(10, 10, 10, 10)
        root.setSpacing(8)

        title = QLabel("Compare Runs")
        title.setObjectName("heading")
        root.addWidget(title)

        # Load panels
        load_row = QHBoxLayout()
        for i in range(2):
            gb = QGroupBox(f"Run {'A' if i==0 else 'B'}")
            gv = QHBoxLayout()
            lbl = QLabel("No file")
            lbl.setObjectName("subheading")
            lbl.setWordWrap(True)
            btn = QPushButton(f"📂  Load Run {'A' if i==0 else 'B'}…")
            idx = i
            btn.clicked.connect(lambda _, x=idx: self._load_run(x))
            gv.addWidget(btn)
            gv.addWidget(lbl, 1)
            gb.setLayout(gv)
            setattr(self, f"_lbl_{i}", lbl)
            load_row.addWidget(gb)
        root.addLayout(load_row)

        # Controls row
        ctrl_row = QHBoxLayout()

        ctrl_row.addWidget(QLabel("Plot:"))
        self.plot_type = QComboBox()
        self.plot_type.addItems([
            "Topography Maps",
            "Cross-sections",
            "Sea Level & Shoreline",
            "Grain-size",
            "Difference Map",
        ])
        self.plot_type.currentIndexChanged.connect(self._update)
        ctrl_row.addWidget(self.plot_type)

        ctrl_row.addStretch()
        ctrl_row.addWidget(QLabel("Timestep:"))
        self.ts_slider = QSlider(Qt.Horizontal)
        self.ts_slider.setRange(0, 0)
        self.ts_slider.valueChanged.connect(self._update)
        self.ts_slider.setFixedWidth(200)
        ctrl_row.addWidget(self.ts_slider)

        self.ts_lbl = QLabel("—")
        self.ts_lbl.setObjectName("subheading")
        ctrl_row.addWidget(self.ts_lbl)

        ctrl_row.addStretch()
        self.cmap_box = QComboBox()
        self.cmap_box.addItems(["RdYlBu_r", "terrain", "viridis", "plasma"])
        self.cmap_box.currentIndexChanged.connect(self._update)
        ctrl_row.addWidget(QLabel("Cmap:"))
        ctrl_row.addWidget(self.cmap_box)

        export_btn = QPushButton("📤  Export…")
        export_btn.clicked.connect(self._export)
        ctrl_row.addWidget(export_btn)
        root.addLayout(ctrl_row)

        # Canvas
        self.canvas = MplCanvas(figsize=(12, 5))
        self.toolbar = NavToolbar(self.canvas, self)
        self.toolbar.setStyleSheet(f"background:{DARK_BG};")
        root.addWidget(self.toolbar)
        root.addWidget(self.canvas, 1)

    def _load_run(self, idx: int):
        path, _ = QFileDialog.getOpenFileName(
            self, f"Load Run {'AB'[idx]} output",
            str(Path(__file__).parent / "output"),
            "SedArch output (*.grid *.gridb);;All files (*)")
        if not path:
            return
        try:
            result = parse_output(path)
            if result.ntimes == 0:
                QMessageBox.warning(self, "Error", "No data found.")
                return
            self._runs[idx] = result
            getattr(self, f"_lbl_{idx}").setText(
                f"📄 {Path(path).name}  "
                f"({result.ntimes} steps)")
            # Update slider range to min of both runs
            valid = [r for r in self._runs if r is not None]
            if valid:
                mn = min(r.ntimes for r in valid)
                self.ts_slider.setRange(0, mn - 1)
                self.ts_slider.setValue(mn - 1)
            self._update()
        except Exception as e:
            QMessageBox.critical(self, "Error", str(e))

    def _update(self):
        ti   = self.ts_slider.value()
        runs = self._runs
        cmap = self.cmap_box.currentText()
        pt   = self.plot_type.currentText()

        # Update label
        labels = []
        for r in runs:
            if r is not None and ti < r.ntimes:
                labels.append(f"t = {r.times[ti]:.0f} ka")
        self.ts_lbl.setText("  |  ".join(labels) if labels else "—")

        self.canvas.fig.clear()

        if pt == "Topography Maps":
            self._plot_topo_pair(ti, cmap)
        elif pt == "Cross-sections":
            self._plot_xsec_pair(ti)
        elif pt == "Sea Level & Shoreline":
            self._plot_sl_pair()
        elif pt == "Grain-size":
            self._plot_gs_pair(ti)
        elif pt == "Difference Map":
            self._plot_diff(ti, cmap)

        self.canvas.redraw()

    def _x_km(self, r: SimResult) -> np.ndarray:
        return np.arange(r.ncols) * r.cellside / 1000

    def _y_km(self, r: SimResult) -> np.ndarray:
        return np.arange(r.nrows) * r.cellside / 1000

    def _plot_topo_pair(self, ti, cmap):
        runs = self._runs
        n = sum(1 for r in runs if r is not None)
        for i, r in enumerate(runs):
            if r is None:
                continue
            col = [j for j, rr in enumerate(runs) if rr is not None].index(i) + 1
            ax = self.canvas.fig.add_subplot(1, n, col)
            _style_ax(ax)
            if ti >= r.ntimes: continue
            top = r.top_at(ti)
            sl  = r.sealevels[ti]
            im = ax.pcolormesh(self._x_km(r), self._y_km(r), top.T,
                                cmap=cmap, shading="auto")
            ax.contour(self._x_km(r), self._y_km(r), top.T,
                       levels=[sl], colors="cyan", linewidths=1.0)
            ax.set_title(f"Run {'AB'[i]}  ·  t = {r.times[ti]:.0f} ka",
                         color=TEXT_PRI, fontsize=9)
            ax.set_xlabel("E–W (km)", fontsize=8)
            ax.set_ylabel("N–S (km)", fontsize=8)
            self.canvas.fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)\
                .ax.tick_params(colors=TEXT_SEC, labelsize=7)

    def _plot_xsec_pair(self, ti):
        ax = self.canvas.fig.add_subplot(111)
        _style_ax(ax)
        colors = [ACCENT, ACCENT2]
        styles = ["-", "--"]
        for i, r in enumerate(self._runs):
            if r is None or ti >= r.ntimes:
                continue
            mid = r.nrows // 2
            x   = self._x_km(r)
            top = r.top_at(ti)[:, mid]
            ax.plot(x, top, color=colors[i], lw=2, ls=styles[i],
                    label=f"Run {'AB'[i]}  t={r.times[ti]:.0f} ka")
            ax.axhline(r.sealevels[ti], color=colors[i],
                       lw=0.8, ls=":", alpha=0.7)
        ax.set_xlabel("E–W (km)")
        ax.set_ylabel("Elevation (m)")
        ax.set_title("E–W Cross-section comparison")
        ax.legend(facecolor=CARD_BG, edgecolor=BORDER,
                  labelcolor=TEXT_PRI, fontsize=9)

    def _plot_sl_pair(self):
        ax = self.canvas.fig.add_subplot(111)
        _style_ax(ax)
        colors = [ACCENT, ACCENT2]
        for i, r in enumerate(self._runs):
            if r is None:
                continue
            ax.plot(r.times, r.sealevels, color=colors[i], lw=2,
                    label=f"Run {'AB'[i]} — Sea Level")
            shores = [r.shoreline_x(t) for t in range(r.ntimes)]
            valid  = [(t, s * r.cellside / 1000)
                      for t, s in zip(r.times, shores) if s is not None]
            if valid:
                vt, vs = zip(*valid)
                ax.plot(vt, vs, color=colors[i], lw=2, ls="--",
                        label=f"Run {'AB'[i]} — Shoreline")
        ax.set_xlabel("Time (ka)")
        ax.set_ylabel("Level (m) or position (km)")
        ax.set_title("Sea Level & Shoreline")
        ax.legend(facecolor=CARD_BG, edgecolor=BORDER,
                  labelcolor=TEXT_PRI, fontsize=9)

    def _plot_gs_pair(self, ti):
        gs_obj = gridspec.GridSpec(1, 2, self.canvas.fig, wspace=0.35)
        for i, r in enumerate(self._runs):
            if r is None:
                continue
            ax = self.canvas.fig.add_subplot(gs_obj[0, i])
            _style_ax(ax)
            mid_x, mid_y = r.ncols // 2, r.nrows // 2
            for j in range(min(r.nsed, 4)):
                fracs = [float(r.sed_at(j, t)[mid_x, mid_y])
                         for t in range(r.ntimes)]
                d = self._diameters[j] if j < len(self._diameters) else f"SED{j+1}"
                ax.plot(r.times, fracs,
                        color=_SED_COLORS[j], lw=1.5, label=f"{d} mm")
            ax.axvline(r.times[ti], color=TEXT_SEC, lw=1, ls="--", alpha=0.6)
            ax.set_ylim(0, 1)
            ax.set_xlabel("Time (ka)", fontsize=8)
            ax.set_ylabel("Surface fraction", fontsize=8)
            ax.set_title(f"Run {'AB'[i]} — Grain-size",
                         color=TEXT_PRI, fontsize=9)
            ax.legend(fontsize=7, facecolor=CARD_BG,
                      edgecolor=BORDER, labelcolor=TEXT_PRI)

    def _plot_diff(self, ti, cmap):
        runs = [r for r in self._runs if r is not None]
        if len(runs) < 2:
            ax = self.canvas.fig.add_subplot(111)
            _style_ax(ax)
            ax.text(0.5, 0.5, "Load both Run A and Run B",
                    ha="center", va="center", transform=ax.transAxes,
                    color=TEXT_SEC, fontsize=12)
            return
        rA, rB = runs
        tiA = min(ti, rA.ntimes - 1)
        tiB = min(ti, rB.ntimes - 1)

        # Interpolate to common grid if needed (simple crop)
        nco = min(rA.ncols, rB.ncols)
        nro = min(rA.nrows, rB.nrows)
        diff = rA.top_at(tiA)[:nco, :nro] - rB.top_at(tiB)[:nco, :nro]
        vmax = max(np.abs(diff).max(), 0.01)

        ax_diff = self.canvas.fig.add_subplot(121)
        ax_stat = self.canvas.fig.add_subplot(122)
        _style_ax(ax_diff); _style_ax(ax_stat)

        x = np.arange(nco) * rA.cellside / 1000
        y = np.arange(nro) * rA.cellside / 1000
        im = ax_diff.pcolormesh(x, y, diff.T, cmap=cmap,
                                  vmin=-vmax, vmax=vmax, shading="auto")
        self.canvas.fig.colorbar(im, ax=ax_diff, fraction=0.046, pad=0.04)\
            .ax.tick_params(colors=TEXT_SEC, labelsize=7)
        ax_diff.set_title(f"Δ Top (A − B)  t≈{rA.times[tiA]:.0f} ka",
                          color=TEXT_PRI, fontsize=9)
        ax_diff.set_xlabel("E–W (km)", fontsize=8)
        ax_diff.set_ylabel("N–S (km)", fontsize=8)

        # Stats panel
        flat = diff.ravel()
        ax_stat.hist(flat, bins=40, color=ACCENT, alpha=0.8, edgecolor=BORDER)
        ax_stat.axvline(0, color="white", lw=1, ls="--")
        ax_stat.set_xlabel("Elevation difference (m)", fontsize=8)
        ax_stat.set_ylabel("Count", fontsize=8)
        ax_stat.set_title(f"Distribution  μ={flat.mean():.2f} m  "
                          f"σ={flat.std():.2f} m",
                          color=TEXT_PRI, fontsize=9)

    def _export(self):
        p, _ = QFileDialog.getSaveFileName(self, "Export comparison", "",
                                            "PNG (*.png);;PDF (*.pdf)")
        if p:
            self.canvas.fig.savefig(p, dpi=200, bbox_inches="tight",
                                     facecolor=DARK_BG)
            QMessageBox.information(self, "Exported", f"Saved:\n{p}")

    def set_diameters(self, diameters: List[float]):
        self._diameters = diameters

    def load_result_as(self, idx: int, result: SimResult):
        self._runs[idx] = result
        getattr(self, f"_lbl_{idx}").setText(
            f"📄 {Path(result.path).name}  ({result.ntimes} steps)")
        valid = [r for r in self._runs if r is not None]
        if valid:
            mn = min(r.ntimes for r in valid)
            self.ts_slider.setRange(0, mn - 1)
            self.ts_slider.setValue(mn - 1)
        self._update()


# ─────────────────────────────────────────────────────────────────────────────
# MAIN WINDOW
# ─────────────────────────────────────────────────────────────────────────────

class MainWindow(QMainWindow):
    def __init__(self, input_file: Optional[str] = None):
        super().__init__()
        self.setWindowTitle("SedArch GUI")
        self.setMinimumSize(1200, 750)
        self._settings = QSettings("SedArch", "GUI")
        self._sedarch_path = self._settings.value(
            "sedarch_path",
            str(Path(__file__).parent))

        self._build_ui()
        self._restore_geometry()

        if input_file:
            self.editor.load_file(input_file)
            self.runner.set_input(input_file)

    # ── UI construction ───────────────────────────────────────────────────────

    def _build_ui(self):
        # Status bar
        self.status = QStatusBar()
        self.setStatusBar(self.status)
        self.status.showMessage("Ready  ·  SedArch GUI")

        # Central tabs (widgets must exist before menu wires to them)
        self.tabs = QTabWidget()
        self.setCentralWidget(self.tabs)

        self.editor  = InputEditorWidget()
        self.runner  = RunWidget(self._sedarch_path)
        self.viz     = VizWidget()
        self.compare = CompareWidget()
        self.checker = CheckWidget()
        self.batch   = BatchWidget(self._sedarch_path)

        # Menu (built after widgets so signal connections work)
        self._build_menu()

        self.tabs.addTab(self.editor,  "✏  Input Editor")
        self.tabs.addTab(self.runner,  "▶  Run")
        self.tabs.addTab(self.viz,     "📊  Visualize")
        self.tabs.addTab(self.compare, "⚖  Compare")
        self.tabs.addTab(self.checker, "🔎  Check")
        self.tabs.addTab(self.batch,   "⏩  Batch Run")

        # Wire signals
        self.editor.file_saved.connect(self._on_file_saved)
        self.runner.run_complete.connect(self._on_run_complete)
        self.batch.check_requested.connect(self._check_result)
        self.batch.open_requested.connect(self._open_in_editor)

        # Quick-send input path from editor → runner
        self.editor.save_btn.clicked.connect(
            lambda: self.runner.set_input(self.editor.get_input_path() or ""))

    def _build_menu(self):
        mb = self.menuBar()
        mb.setStyleSheet(
            f"QMenuBar {{ background: {DARK_BG}; color: {TEXT_PRI}; }}"
            f"QMenuBar::item:selected {{ background: {MUTED}; }}"
            f"QMenu {{ background: {CARD_BG}; color: {TEXT_PRI}; "
            f"border: 1px solid {BORDER}; }}"
            f"QMenu::item:selected {{ background: {ACCENT}; color: #fff; }}")

        # File
        file_menu = mb.addMenu("File")
        act_new  = QAction("New Input…",  self)
        act_open = QAction("Open Input…", self)
        act_save = QAction("Save",        self)
        act_load_out = QAction("Load Output…", self)
        act_copy = QAction("Copy Run as New Project…", self)
        act_copy.setToolTip("Copy the run file with its maps, curves and "
                            "note into a new folder")
        act_copy.triggered.connect(self._copy_project)
        act_check = QAction("Check Result…", self)
        act_check.triggered.connect(lambda: (
            self.tabs.setCurrentWidget(self.checker),
            self.checker._browse_result()))
        act_quit = QAction("Quit",        self)
        act_new.setShortcut(QKeySequence.New)
        act_open.setShortcut(QKeySequence.Open)
        act_save.setShortcut(QKeySequence.Save)
        act_quit.setShortcut(QKeySequence.Quit)
        act_new.triggered.connect(self.editor._on_new)
        act_open.triggered.connect(self.editor._on_open)
        act_save.triggered.connect(self.editor._on_save)
        act_load_out.triggered.connect(lambda: (
            self.tabs.setCurrentIndex(2),
            self.viz._on_load()))
        act_quit.triggered.connect(self.close)
        for a in [act_new, act_open, act_save, act_copy, None,
                  act_load_out, act_check, None, act_quit]:
            if a is None:
                file_menu.addSeparator()
            else:
                file_menu.addAction(a)

        # Run
        run_menu = mb.addMenu("Run")
        act_run  = QAction("Start Simulation", self)
        act_stop = QAction("Stop",             self)
        act_run.setShortcut("F5")
        act_run.triggered.connect(lambda: (
            self.tabs.setCurrentIndex(1),
            self.runner._start_run()))
        act_stop.triggered.connect(self.runner._stop_run)
        run_menu.addAction(act_run)
        run_menu.addAction(act_stop)
        run_menu.addSeparator()
        act_batch_add = QAction("Add Current Run File to Batch", self)
        act_batch_add.triggered.connect(self._add_to_batch)
        act_batch = QAction("Batch Run…", self)
        act_batch.triggered.connect(
            lambda: self.tabs.setCurrentWidget(self.batch))
        run_menu.addAction(act_batch_add)
        run_menu.addAction(act_batch)

        # Settings
        set_menu = mb.addMenu("Settings")
        act_path = QAction("Set SedArch Path…", self)
        act_path.triggered.connect(self._set_sedarch_path)
        set_menu.addAction(act_path)

        # Help
        help_menu = mb.addMenu("Help")
        act_about = QAction("About", self)
        act_about.triggered.connect(self._about)
        help_menu.addAction(act_about)

    # ── Signal handlers ────────────────────────────────────────────────────────

    def _on_file_saved(self, path: str):
        self.runner.set_input(path)
        self.status.showMessage(f"Saved: {path}")

    def _on_run_complete(self, output_path: str):
        self.status.showMessage(f"✓ Run complete  ·  Output: {output_path}")
        if output_path and os.path.exists(output_path):
            # Load the result in the viewer and show its check: measures,
            # expected result and summary figure
            self.viz.load_result(output_path)
            self._check_result(output_path,
                               self.runner.input_edit.text().strip())

    def _check_result(self, result: str, run_file: str = ""):
        self.tabs.setCurrentWidget(self.checker)
        QApplication.processEvents()
        self.checker.check(result, run_file)

    def _open_in_editor(self, path: str):
        self.editor.load_file(path)
        self.runner.set_input(path)
        self.tabs.setCurrentWidget(self.editor)

    def _add_to_batch(self):
        p = self.editor.get_input_path() or \
            self.runner.input_edit.text().strip()
        if not p or not os.path.isfile(p):
            QMessageBox.information(self, "Batch", "Open or save a run file "
                                    "first.")
            return
        self.batch.add_files([p])
        self.tabs.setCurrentWidget(self.batch)

    def _copy_project(self):
        src = self.editor.get_input_path()
        if not src or not os.path.isfile(src):
            QMessageBox.information(self, "Copy Run", "Open or save a run "
                                    "file first.")
            return
        try:
            on_disk = Path(src).read_text(encoding="utf-8")
        except OSError:
            on_disk = ""
        if on_disk != self.editor.raw_edit.toPlainText():
            r = QMessageBox.question(
                self, "Copy Run", "The run file has unsaved changes. Save "
                "it first?", QMessageBox.Save | QMessageBox.Cancel)
            if r != QMessageBox.Save:
                return
            self.editor._on_save()
        dest = QFileDialog.getExistingDirectory(
            self, "Folder for the new project (create a new one here)",
            str(Path(src).parent.parent))
        if not dest:
            return
        if os.path.abspath(dest) == os.path.dirname(os.path.abspath(src)):
            QMessageBox.warning(self, "Copy Run", "Choose a folder other "
                                "than the one of the run file.")
            return
        if os.path.exists(os.path.join(dest, "run.toml")) and \
                QMessageBox.question(
                    self, "Copy Run", f"{dest} already holds a run.toml. "
                    "Replace it (and files of the same name in maps/ and "
                    "curves/)?") != QMessageBox.Yes:
            return
        try:
            new, files, missing = copy_run_project(src, dest)
        except Exception as e:
            QMessageBox.critical(self, "Copy Run", f"Cannot copy:\n{e}")
            return
        self._open_in_editor(new)
        msg = (f"New run file:\n{new}\n\n{len(files)} files copied "
               "(maps/, curves/, data/); the result goes to output/.")
        if missing:
            msg += ("\n\nNot found, left as they were:\n  " +
                    "\n  ".join(missing))
        QMessageBox.information(self, "Copy Run", msg)
        self.status.showMessage(f"New project: {new}")

    def _set_sedarch_path(self):
        d = QFileDialog.getExistingDirectory(
            self, "Select SedArch Python directory",
            self._sedarch_path)
        if d:
            self._sedarch_path = d
            self.runner.sedarch_path = d
            self.runner.sedarch_edit.setText(d)
            self.batch.sedarch_path = d
            self._settings.setValue("sedarch_path", d)

    def _about(self):
        QMessageBox.about(self, "SedArch GUI",
                          "<b>SedArch GUI</b><br>"
                          "Graphical interface for the SedArch "
                          "sedimentary simulation engine.<br><br>"
                          "PySide6  ·  Matplotlib  ·  NumPy")

    # ── Geometry persistence ──────────────────────────────────────────────────

    def _restore_geometry(self):
        geom = self._settings.value("geometry")
        if geom:
            self.restoreGeometry(geom)
        else:
            self.resize(1280, 800)

    def closeEvent(self, event):
        self._settings.setValue("geometry", self.saveGeometry())
        super().closeEvent(event)


# ─────────────────────────────────────────────────────────────────────────────
# ENTRY POINT
# ─────────────────────────────────────────────────────────────────────────────

def main():
    app = QApplication(sys.argv)
    app.setStyle("Fusion")
    app.setStyleSheet(STYLESHEET)

    # Global matplotlib style
    for k, v in MPL_STYLE.items():
        plt.rcParams[k] = v

    # Dark palette for native widgets
    palette = QPalette()
    palette.setColor(QPalette.Window,          QColor(DARK_BG))
    palette.setColor(QPalette.WindowText,      QColor(TEXT_PRI))
    palette.setColor(QPalette.Base,            QColor(CARD_BG))
    palette.setColor(QPalette.AlternateBase,   QColor(PANEL_BG))
    palette.setColor(QPalette.Text,            QColor(TEXT_PRI))
    palette.setColor(QPalette.Button,          QColor(CARD_BG))
    palette.setColor(QPalette.ButtonText,      QColor(TEXT_PRI))
    palette.setColor(QPalette.Highlight,       QColor(ACCENT))
    palette.setColor(QPalette.HighlightedText, QColor("#ffffff"))
    palette.setColor(QPalette.Link,            QColor(ACCENT))
    app.setPalette(palette)

    inp = sys.argv[1] if len(sys.argv) > 1 else None
    win = MainWindow(input_file=inp)
    win.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
