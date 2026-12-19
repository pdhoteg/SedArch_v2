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
from ..core.packed import col_deposit_all, col_erode_thickness, col_sum
from ..numerics import REAL
from .routing import EXTRAPOLATE, FIXED, is_edge, keep_top_open

MAX_SUBSTEPS = 2000
MAX_RATIO = 0.95  # highest (S / Sc)^2 of non-linear creep
_DX4 = np.array([1, -1, 0, 0], np.int64)
_DY4 = np.array([0, 0, 1, -1], np.int64)


@njit
def creep(z, sed, nlay, nsed, sea, dland, dsea, duration, edge, nx, ny, cs,
          sc=0.0):
    """Diffuse the ground for duration (ka); sc: limit slope of non-linear
    creep (0: linear); returns (volume moved m3, volume lost over the edges
    m3, sub-steps)"""
    n = nx * ny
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
            nl, _ = col_erode_thickness(sed[i], nlay[i], load,
                                        REAL(give[i]), nsed)
            keep_top_open(sed, nlay, i, nl, nsed)
            z[i] -= give[i]
            tot = np.float64(col_sum(load, nsed))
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
            got = col_deposit_all(sed[j, nlay[j] - 1], inc[j], nsed)
            z[j] += got
    return moved, lost, nsub
