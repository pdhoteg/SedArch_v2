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
"""Bedrock units ([[bedrock_unit]]): the rock under the deposits, in units
of their own erodibility and composition.

Each [[bedrock_unit]] has a base: an elevation (m, a number or a map) in
the frame of the rock, which moves with the tectonics (the surface less
TECTONICS). The rock at elevation z belongs to the unit with the highest
base at or below z (the first listed if two are equal); rock below every
base is the basement of the run (unit 0). A unit has its stream-power
erodibility (times that of [stream_power]) and, optionally, the fractions
of the sediment it gives when eroded. The unit at the top of the rock (the
surface less the deposits) of each node is found at the start of each
step's transport: it sets the erodibility of the bare rock there and the
composition of the basement layer, so every process that erodes the rock
takes the unit's sediment.
"""

from __future__ import annotations

import numpy as np

from .._jit import njit
from ..core.packed import Packed, col_sum
from ..core.sediment_column import SedColumn
from ..errors import InputError
from ..numerics import REAL

BASEMENT_THICKNESS = REAL(1e30)


def bedrock_units_on(units) -> bool:
    return len(units) > 0


def _accu(v):
    """Sum of a float vector as Armadillo's accu adds it (two running sums,
    alternate elements)"""
    a1 = REAL(0.0)
    a2 = REAL(0.0)
    n = len(v)
    i = 0
    while i + 1 < n:
        a1 = REAL(a1 + v[i])
        a2 = REAL(a2 + v[i + 1])
        i += 2
    if i < n:
        a1 = REAL(a1 + v[i])
    return REAL(a1 + a2)


@njit
def _update(top, tect, use_tect, sed, nlay, nsed, base, erod, fracs, has,
            start, unit, erodibility):
    nx, ny = top.shape
    nunits = base.shape[0]
    for iy in range(ny):
        for ix in range(nx):
            c = iy * nx + ix
            col = sed[c]
            deposit = 0.0
            for layer in range(1, nlay[c]):
                deposit += np.float64(col_sum(col[layer], nsed))
            z = np.float64(top[ix, iy]) - deposit
            if use_tect:
                z -= np.float64(tect[ix, iy])
            best = -1
            for u in range(nunits):
                b = base[u, ix, iy]
                if np.float64(b) <= z and (best < 0 or
                                           b > base[best, ix, iy]):
                    best = u
            f = start[c]
            if best >= 0:
                unit[ix, iy] = REAL(best + 1)
                erodibility[ix, iy] = erod[best]
                if has[best]:
                    f = fracs[best]
            if nlay[c] > 0:
                for i in range(nsed):
                    col[0, i] = f[i] * BASEMENT_THICKNESS


class BedrockUnits:
    def __init__(self):
        self.units = []
        self.base = None  # (units, nx, ny): base of each unit at every node
        self.erod = None
        self.fracs = None  # (units, nsed): fractions of each unit
        self.has = None  # whether a unit gives its own fractions
        self.start = None  # (nodes, nsed): basement fractions at the start

    def setup(self, units, columns):
        """Check the units and keep the basement fractions of every column.
        Raises InputError."""
        nx, ny = columns.nx, columns.ny
        nsed = SedColumn.nsed
        self.units = units
        base = []
        for u, b in enumerate(units):
            m = b.base_map
            if m is not None and m.shape != (nx, ny):
                raise InputError(
                    f'[[bedrock_unit]] {u + 1}: the base map is {m.shape[0]} '
                    f'x {m.shape[1]} nodes, the grid {nx} x {ny}')
            base.append(np.array(m, REAL) if m is not None else
                        np.full((nx, ny), REAL(b.base), REAL))
            if not b.erodibility >= 0:
                raise InputError(f'[[bedrock_unit]] {u + 1}: erodibility '
                                 'must be 0 or more')
            f = b.fractions
            if len(f):
                if len(f) != nsed or (f < 0).any() or not _accu(f) > 0:
                    raise InputError(
                        f'[[bedrock_unit]] {u + 1}: fractions needs {nsed} '
                        'values, 0 or more, not all 0')
        self.base = np.stack(base).astype(REAL) if base else \
            np.zeros((0, nx, ny), REAL)
        self.erod = np.array([REAL(b.erodibility) for b in units], REAL)
        self.has = np.array([len(b.fractions) > 0 for b in units], np.bool_)
        self.fracs = np.zeros((len(units), nsed), REAL)
        for u, b in enumerate(units):
            if self.has[u]:
                total = _accu(np.asarray(b.fractions, REAL))
                for i in range(nsed):
                    self.fracs[u, i] = REAL(REAL(b.fractions[i]) / total)
        self.start = np.zeros((nx * ny, nsed), REAL)
        for c, col in enumerate(columns.cols):
            if col.n_layers() == 0:
                continue
            self.start[c] = SedColumn.normalize(col.layers[0])[:nsed]

    def update(self, top, tectonics, columns):
        """Unit at the top of the rock of every node (1 .. units by listing
        order, 0 below every base) and erodibility factor of the bare rock;
        sets the basement fractions of the unit in the columns. top: the
        surface (with the tectonics); tectonics: the tectonics in it (empty:
        none). Returns (unit, erodibility)."""
        nx, ny = top.shape
        unit = np.zeros((nx, ny), REAL)
        erodibility = np.ones((nx, ny), REAL)
        p = Packed(columns)
        use_tect = bool(tectonics.size)
        _update(top, tectonics if use_tect else np.zeros((1, 1), REAL),
                use_tect, p.sed, p.nlay, p.nsed, self.base, self.erod,
                self.fracs, self.has, self.start, unit, erodibility)
        p.unpack()
        return unit, erodibility
