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
"""Measures of a finished run ([[measure]] tables of a measures or ensemble
file): numbers taken from the sediment columns and the surface at the end,
over a region of the grid, written to measures.csv next to the result. Used
by the ensemble runner (model/ensemble.py) to compare its members.

    thickness         mean thickness (m) of the deposit (of the sediments
                      listed, default all, and of the [provenance] sources
                      listed, default all) over the region
    volume            volume (km3) of the deposit (of the sediments listed)
    fraction          part of the deposit made of the sediments listed
    net_to_gross      part of the deposit in layers in which the sediments
                      listed make at least cutoff (default 0.5)
    elevation         mean surface (m) over the region
    shoreline         mean distance (km, from the grid origin) of the
                      shoreline: along each row (or column) of the region
                      the first node below sea level coming from the side
                      named by from (west, east, south, north)
    thickness_misfit  root mean square (m) of the deposit thickness (of the
                      sediments listed) less the map given by map (an
                      observed isopach, .grid)
    surface_misfit    root mean square (m) of the surface at the end less
                      the map given by map (an observed horizon)

The deposit is everything above the basement (layer 0). The region is x and
y (m from the grid origin, as channel sources): a number (the nearest node)
or [min, max]; the whole grid when not given. A map path is relative as the
paths of a run file; a map of another size than the grid gives NaN.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass, field

import numpy as np

from ..config import grid_from_rows, resolve_path
from ..core.sediment_column import SedColumn
from ..errors import InputError
from ..io import toml
from ..io.grid_file import read_grid_file
from ..io.numbers import parse_float
from ..io.toml import TomlError
from ..numerics import REAL

KINDS = ('thickness', 'volume', 'fraction', 'net_to_gross', 'elevation',
         'shoreline', 'thickness_misfit', 'surface_misfit')
NAN = float('nan')


@dataclass
class Measure:
    name: str = ''
    kind: str = ''
    sediments: list = field(default_factory=list)  # From 1; empty: all
    sources: list = field(default_factory=list)  # [provenance]; empty: all
    cutoff: REAL = REAL(0.5)
    side: str = 'west'  # shoreline: from
    has_x: bool = False
    has_y: bool = False
    x0: REAL = REAL(0)
    x1: REAL = REAL(0)
    y0: REAL = REAL(0)
    y1: REAL = REAL(0)
    map: str = ''
    observed: np.ndarray | None = None  # (nx, ny)


def _number(v, what) -> REAL:
    if not v.is_number():
        raise InputError(f'{v.where()}: {what} must be a number, not '
                         f'{v.kind_name()}')
    return REAL(parse_float(v.text))


def _range(v, what):
    """x = number or [min, max]"""
    if v.is_number():
        a = _number(v, what)
        return a, a
    if not v.is_array() or len(v.items) != 2:
        raise InputError(f'{v.where()}: {what} must be a number or '
                         '[min, max]')
    a = _number(v.items[0], what)
    b = _number(v.items[1], what)
    if b < a:
        raise InputError(f'{v.where()}: {what} = [min, max] with max < min')
    return a, b


def read_measures(root, folder='') -> list[Measure]:
    """The [[measure]] tables of a parsed TOML file (other keys are left to
    the caller); map paths are taken from folder. Raises InputError."""
    lst = root.find('measure')
    if lst is None:
        return []
    if not lst.is_array() or not lst.table_array:
        raise InputError(f'{lst.where()}: measures are [[measure]] tables')
    names = set()
    out = []
    for t in lst.items:
        m = Measure()
        for k, v in t.fields:
            if k in ('name', 'kind', 'from', 'map'):
                if not v.is_string():
                    raise InputError(f'{v.where()}: {k} must be a string')
                setattr(m, 'side' if k == 'from' else k, v.text)
            elif k == 'sediments':
                if not v.is_array():
                    raise InputError(f'{v.where()}: sediments must be an '
                                     'array of numbers')
                for e in v.items:
                    s = _number(e, 'sediments')
                    if s < 1 or s != math.floor(s):
                        raise InputError(f'{e.where()}: sediments are '
                                         'numbered from 1')
                    m.sediments.append(int(s))
            elif k == 'sources':
                for e in (v.items if v.is_array() else [v]):
                    if not e.is_string():
                        raise InputError(f'{e.where()}: sources must be a '
                                         'name or an array of names (of '
                                         '[provenance] sources)')
                    m.sources.append(e.text)
            elif k == 'cutoff':
                m.cutoff = _number(v, k)
            elif k == 'x':
                m.x0, m.x1 = _range(v, k)
                m.has_x = True
            elif k == 'y':
                m.y0, m.y1 = _range(v, k)
                m.has_y = True
            else:
                raise InputError(
                    f"{v.where()}: unknown key '{k}' in [[measure]] (name, "
                    'kind, sediments, sources, cutoff, from, map, x, y)')
        if not m.name or not m.kind:
            raise InputError(f'{t.where()}: a [[measure]] needs name and '
                             'kind')
        if any(c in m.name for c in ', \t"') or m.name in names:
            raise InputError(f"{t.where()}: measure name '{m.name}' is used "
                             'twice or holds a comma, quote or space')
        names.add(m.name)
        if m.kind not in KINDS:
            raise InputError(
                f'{t.where()}: kind must be "thickness", "volume", '
                '"fraction", "net_to_gross", "elevation", "shoreline", '
                '"thickness_misfit" or "surface_misfit"')
        misfit = m.kind in ('thickness_misfit', 'surface_misfit')
        if misfit != bool(m.map):
            raise InputError(
                f'{t.where()}: map is ' + ('needed by' if misfit else
                                           'only for') +
                ' kind = "thickness_misfit" and "surface_misfit"')
        if misfit:
            g = read_grid_file(resolve_path(m.map, folder))
            m.observed = grid_from_rows(g.rows)
        if m.side not in ('west', 'east', 'south', 'north'):
            raise InputError(f'{t.where()}: from must be "west", "east", '
                             '"south" or "north"')
        out.append(m)
    return out


def read_measure_file(path) -> list[Measure]:
    """The [[measure]] tables of a file (other keys are ignored). Raises
    InputError."""
    from .simulation import run_folder
    try:
        root = toml.parse_file(path)
    except TomlError as e:
        raise InputError(str(e))
    ms = read_measures(root, run_folder(path))
    if not ms:
        raise InputError(f'{path}: no [[measure]] tables')
    return ms


def node_range(has, a, b, cellside, n):
    """Node range (i0, i1) of a region side (empty if i1 < i0)"""
    if not has:
        return 0, n - 1
    cs = REAL(cellside)
    if a == b:  # Nearest node
        i = int(math.floor(REAL(REAL(a / cs) + REAL(0.5))))
        i = 0 if i < 0 else (n - 1 if i > n - 1 else i)
        return i, i
    i0 = int(math.ceil(REAL(REAL(a / cs) - REAL(1e-4))))
    i1 = int(math.floor(REAL(REAL(b / cs) + REAL(1e-4))))
    return max(i0, 0), min(i1, n - 1)


def compute_measures(measures, columns, top, cellside, sealevel):
    """Values of the measures at the end of a run (NaN where a measure has
    nothing to measure, e.g. no shoreline)"""
    nx, ny = columns.nx, columns.ny
    nsed = SedColumn.nsed
    cs = float(REAL(cellside))
    sea = REAL(sealevel)
    values = []
    for m in measures:
        ix0, ix1 = node_range(m.has_x, m.x0, m.x1, cellside, nx)
        iy0, iy1 = node_range(m.has_y, m.y0, m.y1, cellside, ny)
        chosen = [not m.sediments] * nsed
        for s in m.sediments:
            if s <= nsed:
                chosen[s - 1] = True
        if ix1 < ix0 or iy1 < iy0:
            values.append(NAN)
            continue
        if m.kind == 'shoreline':
            alongx = m.side in ('west', 'east')
            reverse = m.side in ('east', 'north')
            a0, a1 = (iy0, iy1) if alongx else (ix0, ix1)
            b0, b1 = (ix0, ix1) if alongx else (iy0, iy1)
            total = 0.0
            count = 0
            for a in range(a0, a1 + 1):
                for k in range(b1 - b0 + 1):
                    b = b1 - k if reverse else b0 + k
                    z = top[b, a] if alongx else top[a, b]
                    if z < sea:
                        total += float(b) * cs / 1000.0
                        count += 1
                        break
            values.append(total / count if count > 0 else NAN)
            continue
        misfit = m.kind in ('thickness_misfit', 'surface_misfit')
        if misfit and m.observed.shape != top.shape:
            values.append(NAN)
            continue
        area = cs * cs
        cutoff = float(m.cutoff)
        tot = part = net = surface = square = 0.0
        count = mapped = 0
        for iy in range(iy0, iy1 + 1):
            for ix in range(ix0, ix1 + 1):
                col = columns(ix, iy)
                surface += float(top[ix, iy])
                count += 1
                here = 0.0
                for layer in range(1, len(col.layers)):
                    sed = col.layers[layer]
                    h = 0.0
                    c = 0.0
                    for i in range(nsed):
                        x = float(sed[i])
                        h += x
                        if chosen[i]:
                            c += x
                    tot += h
                    part += c
                    here += c
                    if h > 0 and c >= cutoff * h:
                        net += h
                if misfit:
                    o = float(m.observed[ix, iy])
                    if math.isfinite(o):
                        d = (float(top[ix, iy]) if m.kind == 'surface_misfit'
                             else here) - o
                        square += d * d
                        mapped += 1
        v = NAN
        if m.kind == 'thickness':
            v = part / count
        elif m.kind == 'volume':
            v = part * area / 1e9
        elif m.kind == 'fraction':
            v = part / tot if tot > 0 else NAN
        elif m.kind == 'net_to_gross':
            v = net / tot if tot > 0 else NAN
        elif m.kind == 'elevation':
            v = surface / count
        elif misfit:
            v = math.sqrt(square / mapped) if mapped > 0 else NAN
        values.append(v)
    return values


def measure_text(v) -> str:
    """A value as written to the .csv files ("nan" for NaN)"""
    v = float(v)
    if math.isnan(v):
        return 'nan'
    return '%.6g' % v


def write_measures(path, measures, values) -> bool:
    """Write name,value lines"""
    try:
        with open(path, 'w', newline='\n') as f:
            f.write('measure,value\n')
            for m, v in zip(measures, values):
                f.write(f'{m.name},{measure_text(v)}\n')
    except OSError:
        return False
    return True


def measures_path(output) -> str:
    """measures.csv in the folder of the result"""
    return os.path.join(os.path.dirname(output), 'measures.csv')
