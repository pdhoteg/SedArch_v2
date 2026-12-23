"""
keyword_dialog.py  –  Ask which keyword of a keyword file is which.

Shown when SedArchPostPro opens a keyword file (KEYWORD = value records) whose
surfaces it does not find with the usual keywords, or from
File ▸ Open with Keywords…. The table lists the keywords of the file; the
form gives each role (surface, time, sea level, sediment fractions, header)
its keyword. The surface may be a pattern with * and several patterns
separated by commas.
"""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QDialog, QDialogButtonBox,
    QFormLayout, QHBoxLayout, QHeaderView, QLabel, QTableWidget,
    QTableWidgetItem, QVBoxLayout, QWidget,
)

from ..model import keyword_map
from ..model.keyword_map import KeywordMap, Scan, ROLES

NONE = "(none)"


class KeywordDialog(QDialog):
    def __init__(self, parent, scan: Scan, guess: KeywordMap,
                 message: str = ""):
        super().__init__(parent)
        self.scan = scan
        self.setWindowTitle(f"Keywords of {scan.path.name}")
        self.resize(760, 620)
        lay = QVBoxLayout(self)

        intro = QLabel(
            (message + "\n\n" if message else "")
            + "Say which keyword holds what. The surface is needed; the "
            "others can be left at (none). A surface may be a pattern "
            "with * (SURFACE_*), several separated by commas.")
        intro.setWordWrap(True)
        lay.addWidget(intro)

        # ── keywords of the file ─────────────────────────────────────────
        keys = list(scan.keys.values())
        tab = QTableWidget(len(keys), 3)
        tab.setHorizontalHeaderLabels(["Keyword", "Times", "Value"])
        tab.verticalHeader().setVisible(False)
        tab.verticalHeader().setDefaultSectionSize(20)
        tab.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        tab.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        for r, k in enumerate(keys):
            tab.setItem(r, 0, QTableWidgetItem(k.name))
            it = QTableWidgetItem(str(k.count))
            it.setTextAlignment(Qt.AlignmentFlag.AlignRight
                                | Qt.AlignmentFlag.AlignVCenter)
            tab.setItem(r, 1, it)
            tab.setItem(r, 2, QTableWidgetItem(
                f"{k.kind}: {k.example}" if k.example else k.kind))
        hh = tab.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        hh.setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        tab.setMinimumHeight(180)
        lay.addWidget(tab, 1)
        if not scan.complete:
            note = QLabel("Big file: the keywords are those of its first "
                          "64 MB; the counts are of that part only.")
            note.setStyleSheet("color: #806000;")
            lay.addWidget(note)

        # ── roles ────────────────────────────────────────────────────────
        form = QFormLayout()
        self._combo: dict[str, QComboBox] = {}
        grids = scan.names("grid")
        prefixes = keyword_map.sed_prefixes(scan)
        surface = guess.surface or next(
            (g for g in grids
             if not any(g.startswith(p) and g[len(p):].isdigit()
                        for p in prefixes)), "")
        for role, label, kind in ROLES:
            cb = QComboBox()
            if role == "surface":
                cb.setEditable(True)
                names = grids + [n for n in scan.names() if n not in grids]
                cb.addItems(names)
                cb.setEditText(surface)
                cb.editTextChanged.connect(self._update)
            elif role == "sed":
                cb.setEditable(True)
                cb.addItems([NONE] + prefixes)
                cb.setCurrentText(guess.sed or NONE)
                cb.editTextChanged.connect(self._update)
            else:
                pref = {"number": ("number",), "numbers": ("numbers", "number"),
                        "text": ("text", "number")}.get(kind, ())
                first = [n for n in scan.names() if scan.keys[n].kind in pref]
                rest = [n for n in scan.names() if n not in first]
                cb.addItems([NONE] + first + rest)
                cb.setCurrentText(getattr(guess, role) or NONE)
                cb.currentTextChanged.connect(self._update)
            self._combo[role] = cb
            form.addRow(label + ":", cb)
        lay.addLayout(form)

        self._props = QCheckBox("Keep the other grids of a time step as maps "
                                "to colour by")
        self._props.setChecked(guess.props)
        lay.addWidget(self._props)

        self._summary = QLabel()
        self._summary.setWordWrap(True)
        lay.addWidget(self._summary)

        self._buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel)
        self._buttons.button(QDialogButtonBox.StandardButton.Ok).setText("Load")
        self._buttons.accepted.connect(self.accept)
        self._buttons.rejected.connect(self.reject)
        lay.addWidget(self._buttons)
        self._update()

    # ── result ────────────────────────────────────────────────────────────
    def keyword_map(self) -> KeywordMap:
        km = KeywordMap()
        for role, cb in self._combo.items():
            t = cb.currentText().strip()
            setattr(km, role, "" if t in ("", NONE) else t)
        km.props = self._props.isChecked()
        km._pats = None
        return km

    # ── what the map finds ────────────────────────────────────────────────
    def _update(self, *_):
        km = self.keyword_map()
        sc = self.scan
        surf = [n for n in sc.names("grid") if km.is_surface(n)]
        nsurf = sum(sc.keys[n].count for n in surf)
        ok = nsurf > 0
        self._buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled(ok)
        if not ok:
            self._summary.setText("<b style='color:#a00000'>No grid keyword "
                                  "matches the surface.</b>")
            return
        k0 = sc.keys[surf[0]]
        parts = [f"{nsurf} surface(s) of {k0.cols} × {k0.rows} nodes "
                 f"({', '.join(surf[:4])}{' ...' if len(surf) > 4 else ''})"]
        if km.time and km.time in sc.keys:
            parts.append(f"{sc.keys[km.time].count} time steps ({km.time})")
        else:
            parts.append("no time keyword: each surface is one step")
        nsed = sum(1 for n in sc.names("grid") if km.sed_index(n))
        if nsed:
            parts.append(f"{nsed} sediment fractions ({km.sed}1 ...)")
        if km.props:
            other = [n for n in sc.names("grid")
                     if not km.is_surface(n) and not km.sed_index(n)]
            if other:
                parts.append(f"{len(other)} other map(s) to colour by")
        self._summary.setText("Will load: " + "; ".join(parts) + ".")
