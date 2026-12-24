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
"""Creep of the ground on land and under water.

Between a node and each lower neighbour (4 neighbours) the flux per m of
width is D S (m2/ka), D = land_diffusivity where the giving node is at or
above sea level and seafloor_diffusivity where it is below. With
limit_slope Sc > 0 the flux is D S / (1 - (S/Sc)^2) (non-linear creep,
Roering et al. 1999, eq. 8): close to D S on gentle slopes, growing
without bound as S nears Sc; (S/Sc)^2 is held below 0.95. The number of
sub-steps follows from d(flux)/dS on the steepest slope at the start of
the step. At most a
quarter of the drop to a neighbour moves per sub-step; the step is split
so that the explicit scheme stays stable. The ground taken carries the
composition of the eroded layers and is laid in the top layer where it
arrives. Edges: extrapolate, ground leaves where the extrapolated surface
is lower; closed, nothing crosses; fixed, edge nodes do not give and what
reaches them leaves.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.strata import DUST, lay_column, layer_thickness
from ..numerics import REAL
from .routing import EXTRAPOLATE, FIXED, is_edge

MAX_SUBSTEPS = 2000
MAX_RATIO = 0.95  # highest (S / Sc)^2 of non-linear creep
_DX4 = np.array([1, -1, 0, 0], np.int64)
_DY4 = np.array([0, 0, 1, -1], np.int64)


@njit
def _take(lay, n, low, rock, amount, load):
    """take_column(lay, n, rock, amount, load, True) of core/strata.py, with
    the same operations in the same order, for a column whose layers low + 1
    to n - 2 hold nothing: it does not visit them. Returns (thickness taken,
    the new low). Creep lays only in the top layer, so the layers below it
    that are empty stay empty; without this an eroded column was searched
    through all its empty layers in every sub-step (example 76)."""
    nsed = lay.shape[1]
    if not amount > 0:
        return 0.0, low
    left = np.float64(amount)
    dust = DUST * left
    j = n - 1
    while j >= 0:
        t = layer_thickness(lay, j)
        if t > 0 and t <= left + dust:
            for i in range(nsed):
                load[i] = REAL(np.float64(load[i]) + np.float64(lay[j, i]))
                lay[j, i] = REAL(0.0)
            left -= t
            if left <= dust:
                return np.float64(amount) - left, low if j == n - 1 else j - 1
        elif t > 0:
            f = left / t
            for i in range(nsed):
                x = np.float64(lay[j, i])
                part = x * f
                lay[j, i] = REAL(x - part)
                load[i] = REAL(np.float64(load[i]) + part)
            return np.float64(amount), low if j == n - 1 else j
        j = low if j == n - 1 else j - 1
    for i in range(nsed):
        load[i] = REAL(np.float64(load[i]) + rock[i] * left)
    return np.float64(amount), -1


@njit
def creep(z, store, count, rock, sea, dland, dsea, duration, edge, nx, ny, cs,
          sc=0.0):
    """Diffuse the ground for duration (ka); sc: limit slope of non-linear
    creep (0: linear); returns (volume moved m3, volume lost over the edges
    m3, sub-steps)"""
    n = nx * ny
    nsed = store.shape[2]
    area = cs * cs
    dmax = max(dland, dsea)
    if dmax <= 0 or duration <= 0:
        return 0.0, 0.0, 0
    if sc > 0:
        smax = 0.0
        for i in range(n):
            ix = i % nx
            iy = i // nx
            for d in range(4):
                jx = ix + _DX4[d]
                jy = iy + _DY4[d]
                if 0 <= jx < nx and 0 <= jy < ny:
                    smax = max(smax, (z[i] - z[jy * nx + jx]) / cs)
        r2 = min((smax / sc) ** 2, MAX_RATIO)
        dmax = dmax * (1.0 + r2) / (1.0 - r2) ** 2  # d(flux)/dS
    number = dmax * duration / area
    nsub = min(MAX_SUBSTEPS, max(1, int(math.ceil(4.0 * number))))
    dt = duration / nsub
    out = np.zeros(4 * n)
    give = np.zeros(n)
    load = np.zeros(nsed, REAL)
    inc = np.zeros((n, nsed), REAL)
    moved = 0.0
    lost = 0.0
    low = np.empty(n, np.int64)  # the highest layer under the top with ground
    for i in range(n):
        low[i] = -1
        for j in range(count - 2, -1, -1):
            if layer_thickness(store[i], j) > 0:
                low[i] = j
                break
    for sub in range(nsub):
        for i in range(n):
            give[i] = 0.0
            for d in range(4):
                out[4 * i + d] = 0.0
            ix = i % nx
            iy = i // nx
            if edge == FIXED and is_edge(ix, iy, nx, ny):
                continue
            dif = dland if z[i] >= sea else dsea
            if dif <= 0:
                continue
            for d in range(4):
                jx = ix + _DX4[d]
                jy = iy + _DY4[d]
                if 0 <= jx < nx and 0 <= jy < ny:
                    zj = z[jy * nx + jx]
                elif edge == EXTRAPOLATE:
                    ox = ix - _DX4[d]
                    oy = iy - _DY4[d]
                    zj = 2.0 * z[i] - z[oy * nx + ox] if (
                        0 <= ox < nx and 0 <= oy < ny) else z[i]
                else:
                    continue
                if zj >= z[i]:
                    continue
                if sc > 0:
                    r = (z[i] - zj) / cs / sc
                    v = dif / (1.0 - min(r * r, MAX_RATIO)) * (
                        z[i] - zj) / cs * dt / cs
                else:
                    v = dif * (z[i] - zj) / cs * dt / cs
                v = min(v, (z[i] - zj) / 4.0)
                out[4 * i + d] = v
                give[i] += v
        for i in range(n):
            if give[i] <= 0:
                continue
            ix = i % nx
            iy = i // nx
            for c in range(nsed):
                load[c] = 0.0
            _, low[i] = _take(store[i], count, low[i], rock[i], give[i], load)
            z[i] -= give[i]
            tot = 0.0
            for c in range(nsed):
                tot += np.float64(load[c])
            if tot <= 0:
                continue
            for d in range(4):
                v = out[4 * i + d]
                if v <= 0:
                    continue
                f = REAL(v / give[i])
                jx = ix + _DX4[d]
                jy = iy + _DY4[d]
                if 0 <= jx < nx and 0 <= jy < ny and not (
                        edge == FIXED and is_edge(jx, jy, nx, ny)):
                    j = jy * nx + jx
                    for c in range(nsed):
                        inc[j, c] += load[c] * f
                    moved += v * area
                else:
                    lost += v * area
        for j in range(n):
            t = 0.0
            for c in range(nsed):
                t += inc[j, c]
            if t <= 0:
                continue
            got = lay_column(store[j], count, inc[j])
            z[j] += got
            inc[j, :] = REAL(0.0)
    return moved, lost, nsub
