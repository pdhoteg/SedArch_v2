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
"""Subaerial exposure and karst ([karst]): dissolution of the soluble
sediments (carbonates) while the ground is above the sea.

The time a node spends above the sea in a step is measured on the sea-level
curve (SAMPLES levels through the step). While exposed, rainwater dissolves
the soluble sediments at rate (m of soluble sediment per ka, times the
time_curve factor for the climate) from the top down; the insoluble grains
stay as a residue. Insoluble sediment shields what is under it: dissolution
stops at the layer below cover m of insoluble sediment, so a clastic cover
or a thick residue (terra rossa) seals the surface. Only deposits dissolve,
not the basement. What is dissolved leaves the model in solution.
"""

from __future__ import annotations

import numpy as np

from .._jit import njit
from ..core.grid_ops import interpolate_value
from ..core.packed import Packed, col_sum
from ..numerics import REAL

SAMPLES = 10  # Sea levels through a step for the exposure


def karst_on(k) -> bool:
    return k.rate > 0


@njit
def _dissolve(top, sed, nlay, nsed, sol, sea, duration, rate, cover_max,
              area, exposure, dissolved):
    nx, ny = top.shape
    ns = sea.shape[0]
    total = 0.0
    for iy in range(ny):
        for ix in range(nx):
            above = 0
            for k in range(ns):
                if top[ix, iy] > sea[k]:
                    above += 1
            if above == 0:
                continue
            exposed = REAL(duration * REAL(above)) / REAL(ns)
            exposure[ix, iy] = exposure[ix, iy] + exposed
            left = rate * exposed  # To dissolve (m)
            if not left > 0:
                continue
            c = iy * nx + ix
            col = sed[c]
            cover = REAL(0.0)
            lost = REAL(0.0)
            layer = nlay[c] - 1
            while layer >= 1 and left > 0 and cover < cover_max:
                s = REAL(0.0)
                rest = REAL(0.0)
                for i in range(nsed):
                    if sol[i]:
                        s = s + col[layer, i]
                    else:
                        rest = rest + col[layer, i]
                if s > 0:
                    take = left if left < s else s
                    keep = REAL(1.0) - take / s if take < s else REAL(0.0)
                    for i in range(nsed):
                        if sol[i]:
                            col[layer, i] = col[layer, i] * keep
                    left = left - take
                    lost = lost + take
                cover = cover + rest
                layer -= 1
            # Emptied layers at the top go
            while nlay[c] > 1 and col_sum(col[nlay[c] - 1], nsed) <= 0:
                nlay[c] -= 1
            top[ix, iy] = top[ix, iy] - lost
            dissolved[ix, iy] = dissolved[ix, iy] + lost
            total += np.float64(lost) * area
    return total


def dissolve_exposed(top, columns, cellside, begin, end, sealevel_curve, k,
                     exposure, dissolved):
    """Dissolve the soluble sediments of the nodes above the sea from begin
    to end (ka). exposure gets the time (ka) each node was above the sea and
    dissolved the thickness it lost (m) added to; returns the volume
    dissolved (m3)."""
    begin, end = REAL(begin), REAL(end)
    duration = REAL(end - begin)
    p = Packed(columns)
    nsed = p.nsed
    sol = np.zeros(nsed, np.bool_)
    for x in k.soluble:
        i = int(x) - 1
        if 0 <= i < nsed:
            sol[i] = True
    if not duration > 0:
        return 0.0
    sea = np.array([interpolate_value(
        sealevel_curve,
        REAL(begin + REAL(REAL(duration * REAL(i + 0.5)) / REAL(SAMPLES))),
        0.0) for i in range(SAMPLES)], REAL)
    factor = REAL(1.0) if not len(k.time_curve) else REAL(interpolate_value(
        k.time_curve, REAL(REAL(0.5) * REAL(begin + end)), 1.0))
    if factor < 0:
        factor = REAL(0.0)
    cs = np.float64(REAL(cellside))
    total = _dissolve(top, p.sed, p.nlay, nsed, sol, sea, duration,
                      REAL(REAL(k.rate) * factor), REAL(k.cover), cs * cs,
                      exposure, dissolved)
    p.unpack()
    return total
