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
"""Reading a SedArch result to continue a run from it.

A result (.grid text or .gridb binary) holds a header (TITLE,
SED_DIAMETERS, CELLSIDE, XORIGIN, YORIGIN, ROTATION) and then one layer per
time: TIME, SEALEVEL, the surface, SED1..SEDn (top-layer fractions) and
the maps carried on (TECTONICS, FAULT_THROW, FLEX_DEFLECTION, THERMAL_SUBS,
the wave, wave current, sheet flow, turbidity and salt maps). After the layers
it may hold the volumes HORIZON_SHIFT, HORIZON_DX and HORIZON_DY,
BACKSTRIP_THICKNESS, BACKSTRIP_SUBSIDENCE and CEMENT_FRACTION. Values
are returned in the engine's precision (numerics.REAL).
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field

import numpy as np

from ..errors import InputError
from ..numerics import REAL
from .gridb import is_gridb_path
from .records import read_records
from .surface_names import SURFACE_KEYWORD, canonical_keyword
from .text_grid import ends_in_line

MAX_SEDIMENTS = 10000  # A larger number is a damaged keyword
# A run that begins with one of these has it in every later step, so a last
# step without it is cut off
_IN_EVERY_STEP = ('TECTONICS', 'FLEX_DEFLECTION', 'THERMAL_SUBS')
# Records written one after the other
_TOGETHER = (('SALT_THICKNESS', 'SALT_ROOF'), ('HORIZON_DX', 'HORIZON_DY'),
             ('BACKSTRIP_THICKNESS', 'BACKSTRIP_SUBSIDENCE'))
_AFTER_STEPS = ('HORIZON_SHIFT', 'HORIZON_DX', 'HORIZON_DY',
                'BACKSTRIP_THICKNESS', 'BACKSTRIP_SUBSIDENCE',
                'CEMENT_FRACTION', 'NET_TO_GROSS', 'NET_THICKNESS',
                'CONNECTED_FRACTION', 'NET_BODY')

# Maps of a result step that are carried on
CARRIED_MAPS = ('TECTONICS', 'FAULT_THROW', 'FAULT_BURIED', 'FLEX_DEFLECTION',
                'THERMAL_SUBS', 'WAVE_ERG_MAP', 'WAVE_ERGVX_MAP',
                'WAVE_ERGVY_MAP', 'WAVE_CUR_VX_MAP', 'WAVE_CUR_VY_MAP',
                'SFLOW_DISCHARGE_MAP', 'SFLOW_DEPTH_MAP', 'TURBIDITY_MAP',
                'SALT_THICKNESS', 'SALT_ROOF', 'FACIES')


def _empty(ndim):
    return np.zeros((0,) * ndim, REAL)


@dataclass
class ResultLayer:
    """One step of a result, or the bathymetry of a new run"""
    time: REAL = REAL(0)
    sealevel: REAL = REAL(0)
    surface: np.ndarray = field(default_factory=lambda: _empty(2))
    sed: list = field(default_factory=list)  # SED1, SED2, ... (None: none)
    maps: dict = field(default_factory=dict)  # TECTONICS, FAULT_THROW, ...


@dataclass
class Result:
    title: str = ''
    diameters: np.ndarray = field(default_factory=lambda: _empty(1))
    geometry: dict = field(default_factory=dict)  # CELLSIDE, ... -> REAL
    layers: list[ResultLayer] = field(default_factory=list)
    shift: np.ndarray = field(default_factory=lambda: _empty(3))
    dx: np.ndarray = field(default_factory=lambda: _empty(3))
    dy: np.ndarray = field(default_factory=lambda: _empty(3))
    # BACKSTRIP_THICKNESS, BACKSTRIP_SUBSIDENCE, CEMENT_FRACTION
    volumes: dict = field(default_factory=dict)


_GEOMETRY = ('CELLSIDE', 'XORIGIN', 'YORIGIN', 'ROTATION')
_LATER_MOTION = {'HORIZON_SHIFT': 'shift', 'HORIZON_DX': 'dx',
                 'HORIZON_DY': 'dy'}
_VOLUMES = ('BACKSTRIP_THICKNESS', 'BACKSTRIP_SUBSIDENCE', 'CEMENT_FRACTION')


def _sed_index(key: str) -> int:
    """n of SEDn (0 if key is not SEDn)"""
    if len(key) >= 4 and key.startswith('SED') and key.isascii() and \
            key[3:].isdecimal():
        return int(key[3:])
    return 0


class EndCheck:
    """Finds out whether a result file was cut off at its end. Every record
    read is given to add(); check() raises InputError if the file is cut off
    and warns on err if it may be."""

    def __init__(self, path: str):
        self.path = path
        self.steps: list[list[str]] = []  # keywords of each step
        self.after: list[str] = []  # and of the volumes after the last

    def add(self, key: str):
        if key == 'TIME':
            self.steps.append([])
        if key in _AFTER_STEPS:
            self.after.append(key)
        elif self.steps:
            self.steps[-1].append(key)

    def check(self, err=None):
        path = self.path
        if not is_gridb_path(path) and ends_in_line(path):
            raise InputError(f"'{path}' is cut off: its last line has no line "
                             'end')
        last = self.steps[-1] if self.steps else []
        for first, second in _TOGETHER:
            if (first in last or first in self.after) and \
                    second not in last and second not in self.after:
                raise InputError(f"'{path}' is cut off: {first} without "
                                 f'{second}')
        if self.after or len(self.steps) < 2:
            return
        before = self.steps[-2]
        lost = [k for k in before if k not in last]
        for k in lost:
            if k in _IN_EVERY_STEP or _sed_index(k):
                raise InputError(f"'{path}' is cut off: the last step has no "
                                 f'{k}, the step before it has')
        # A process of an earlier stage may be off in the last one
        if lost and before[:len(last)] == last:
            print(f"WARNING: the last step of '{path}' has no "
                  f'{", ".join(lost)}, the step before it has; the file may '
                  'be cut off', file=err or sys.stderr)


def read_result(path: str, err=None) -> Result:
    """The header and layers of a result file. Raises InputError; warnings
    go to err (the standard error output)."""
    if not os.path.exists(path):
        raise InputError(f"continue_from file '{path}' not found")
    res = Result()
    end = EndCheck(path)
    for record in read_records(path):
        key = canonical_keyword(record.keyword)
        end.add(key)
        if key == 'TIME':
            res.layers.append(ResultLayer(time=REAL(record.number())))
        elif key in _LATER_MOTION:
            setattr(res, _LATER_MOTION[key], record.stack().astype(REAL))
        elif key in _VOLUMES:
            res.volumes[key] = record.stack().astype(REAL)
        elif res.layers:
            _read_step_record(res.layers[-1], key, record)
        elif key == 'TITLE':
            res.title = record.text()
        elif key == 'SED_DIAMETERS':
            # No value: the run that wrote the result had no diameters
            if record.has_numbers:
                res.diameters = record.vector().astype(REAL)
        elif key in _GEOMETRY:
            res.geometry[key] = REAL(record.number())
    _check_steps(res, path)
    end.check(err)
    return res


def _read_step_record(layer: ResultLayer, key, record):
    """One record of a time step; keys of no use here are skipped"""
    if key == 'SEALEVEL':
        layer.sealevel = REAL(record.number())
    elif key == SURFACE_KEYWORD:
        layer.surface = record.map().astype(REAL)
    elif _sed_index(key):
        i = _sed_index(key)
        if i > MAX_SEDIMENTS:
            record.fail(f'more than {MAX_SEDIMENTS} sediments')
        while len(layer.sed) < i:
            layer.sed.append(None)
        layer.sed[i - 1] = record.map().astype(REAL)
    elif key in CARRIED_MAPS:
        layer.maps[key] = record.map().astype(REAL)


def _check_steps(res: Result, path):
    """Every step needs a surface, and all maps must have one size. Raises
    InputError."""
    if not res.layers:
        raise InputError(f"'{path}' is not a SedArch result (no TIME)")
    shape = res.layers[0].surface.shape
    for layer in res.layers:
        at = f"'{path}': TIME = {float(layer.time):f}"
        if not layer.surface.size:
            raise InputError(f"'{path}': no surface at TIME = "
                             f'{float(layer.time):f}')
        maps = [('the surface', layer.surface)]
        maps += [(f'SED{i + 1}', m) for i, m in enumerate(layer.sed)]
        maps += layer.maps.items()
        for name, m in maps:
            if m is None:
                raise InputError(f'{at}: {name} is missing')
            if m.shape != shape:
                raise InputError(
                    f'{at}: {name} has {m.shape[0]} x {m.shape[1]} nodes, '
                    f'the first surface {shape[0]} x {shape[1]}')
        if len(layer.sed) != len(res.layers[0].sed):
            raise InputError(f'{at}: {len(layer.sed)} sediment map(s), the '
                             f'first step has {len(res.layers[0].sed)}')
