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

from ..errors import InputError
from ..numerics import REAL


def bedrock_units_on(units) -> bool:
    return len(units) > 0


class BedrockUnits:
    def __init__(self):
        self.units = []
        self.base = None  # (units, nx, ny): base of each unit at every node
        self.erod = None
        self.fracs = None  # (units, nsed): fractions of each unit
        self.has = None  # whether a unit gives its own fractions
        self.start = None  # (nx, ny, nsed): basement fractions at the start

    def setup(self, units, strata):
        """Check the units and keep the basement fractions of every column.
        Raises InputError."""
        nx, ny = strata.nx, strata.ny
        nsed = strata.nsed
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
                if len(f) != nsed or (f < 0).any() or not f.sum() > 0:
                    raise InputError(
                        f'[[bedrock_unit]] {u + 1}: fractions needs {nsed} '
                        'values, 0 or more, not all 0')
        self.base = np.stack(base).astype(REAL) if base else \
            np.zeros((0, nx, ny), REAL)
        self.erod = np.array([REAL(b.erodibility) for b in units], REAL)
        self.has = np.array([len(b.fractions) > 0 for b in units], np.bool_)
        self.fracs = np.zeros((len(units), nsed))
        for u, b in enumerate(units):
            if self.has[u]:
                f = np.asarray(b.fractions, np.float64)
                self.fracs[u] = f / f.sum()
        self.start = strata.as_map(strata.basement).copy()

    def move_columns(self, src):
        """The basement of the run (unit 0, and units without fractions)
        moves with the columns; the units stay where they are"""
        ny, nsed = self.start.shape[1], self.start.shape[2]
        flat = self.start.swapaxes(0, 1).reshape(-1, nsed)[src]
        self.start = flat.reshape(ny, -1, nsed).swapaxes(0, 1).copy()

    def update(self, top, tectonics, strata):
        """Unit at the top of the rock of every node (1 .. units by listing
        order, 0 below every base) and erodibility factor of the bare rock;
        gives the basement of the strata the fractions of the unit. top: the
        surface (with the tectonics); tectonics: the tectonics in it (empty:
        none). Returns (unit, erodibility)."""
        unit = np.zeros(top.shape, REAL)
        erodibility = np.ones(top.shape, REAL)
        z = np.asarray(top, np.float64) - strata.thickness()
        if tectonics.size:
            z = z - tectonics
        best = np.full(top.shape, -np.inf)  # Highest base below the rock top
        fractions = self.start.copy()
        for u, base in enumerate(self.base):
            here = (base <= z) & (base > best)
            best[here] = base[here]
            unit[here] = u + 1
            erodibility[here] = self.erod[u]
            fractions[here] = self.fracs[u] if self.has[u] else \
                self.start[here]
        strata.set_basement(fractions)
        return unit, erodibility
