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
from . import grid_data as gd
from .grid_reader import GridReader
from .surface_names import SURFACE_KEYWORD

# Maps of a result step that are carried on
CARRIED_MAPS = ('TECTONICS', 'FAULT_THROW', 'FLEX_DEFLECTION',
                'THERMAL_SUBS', 'WAVE_ERG_MAP', 'WAVE_ERGVX_MAP',
                'WAVE_ERGVY_MAP', 'WAVE_CUR_VX_MAP', 'WAVE_CUR_VY_MAP',
                'SFLOW_DISCHARGE_MAP', 'SFLOW_DEPTH_MAP', 'TURBIDITY_MAP',
                'SALT_THICKNESS', 'SALT_ROOF')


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


def _sed_index(key: str) -> int:
    """n of SEDn (0 if key is not SEDn)"""
    if len(key) >= 4 and key.startswith('SED') and key[3:].isdigit():
        return int(key[3:])
    return 0


def read_result(path: str, err=sys.stderr) -> Result:
    """The header and layers of a result file. Raises InputError."""
    if not os.path.exists(path):
        raise InputError(f"continue_from file '{path}' not found")
    reader = GridReader(path)
    if not reader.ok:
        raise InputError(f"cannot read continue_from file '{path}'")
    res = Result()
    while True:
        key = reader.advance_to_equal()
        if key is None:
            break
        if reader.next_is_number():
            mod = reader.read_raw_data() or []
            svals = []
        else:
            svals = reader.read_raw_strings() or []
            mod = []
        if key == 'TIME':
            v = gd.convert_value(mod)
            if v is None:
                raise InputError(f"bad TIME in '{path}'")
            res.layers.append(ResultLayer(time=REAL(v)))
            continue
        if key in ('HORIZON_SHIFT', 'HORIZON_DX', 'HORIZON_DY'):
            v = gd.convert_volume(mod)
            v = _empty(3) if v is None else v.astype(REAL)
            setattr(res, {'HORIZON_SHIFT': 'shift', 'HORIZON_DX': 'dx',
                          'HORIZON_DY': 'dy'}[key], v)
            continue
        if key in ('BACKSTRIP_THICKNESS', 'BACKSTRIP_SUBSIDENCE',
                   'CEMENT_FRACTION'):
            v = gd.convert_volume(mod)
            res.volumes[key] = _empty(3) if v is None else v.astype(REAL)
            continue
        if not res.layers:  # header
            if key == 'TITLE':
                for s in svals:
                    if isinstance(s, str):
                        res.title += (' ' if res.title else '') + s
            elif key == 'SED_DIAMETERS':
                v = gd.convert_vec(mod)
                if v is not None:
                    res.diameters = v.astype(REAL)
            elif key in _GEOMETRY:
                v = gd.convert_value(mod)
                if v is not None:
                    res.geometry[key] = REAL(v)
            continue
        layer = res.layers[-1]
        if key == 'SEALEVEL':
            v = gd.convert_value(mod)
            if v is not None:
                layer.sealevel = REAL(v)
        elif key == SURFACE_KEYWORD:
            g = gd.convert_grid(mod)
            if g is not None:
                layer.surface = g.astype(REAL)
        elif _sed_index(key):
            g = gd.convert_grid(mod)
            if g is not None:
                i = _sed_index(key)
                while len(layer.sed) < i:
                    layer.sed.append(None)
                layer.sed[i - 1] = g.astype(REAL)
        elif key in CARRIED_MAPS:
            g = gd.convert_grid(mod)
            if g is not None:
                layer.maps[key] = g.astype(REAL)
    if not res.layers:
        raise InputError(f"'{path}' is not a SedArch result (no TIME)")
    for layer in res.layers:
        if not layer.surface.size:
            raise InputError(f"'{path}': no surface at TIME = "
                             f'{float(layer.time):f}')
    return res
