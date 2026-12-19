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
"""Backstripping ([backstrip]): decompaction of the deposits and the
tectonic subsidence they record, after the last step.

For the end of each step k the layers laid down up to k are taken out of
the final columns, the younger ones stripped off, and moved back up to the
surface: each keeps its solid and takes the thickness the porosity law of
[compaction] gives at its depth at time k (the decompacted thickness). The
column of S_k metres, with mean bulk density rho_s (pore water and grains),
is replaced by water in local (Airy) isostasy:
    Y_k = S_k (rho_m - rho_s) / (rho_m - rho_w) + W_k
          - dSL_k rho_m / (rho_m - rho_w),
W_k the water depth at time k (sea level less the surface, both as the run
had them; negative on land) and dSL_k the sea-level change since the start.
Y_k - Y_0 is the tectonic subsidence since the start of the run, what the
basement would have done without the sediment load and the sea-level
change.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.packed import Packed
from ..numerics import REAL


@njit
def thickness_at_depth(h, z1, z2, phi0, c):
    """Thickness a layer of thickness h with its top at depth z1 has when
    its top is at depth z2 (deeper: compacted; shallower: decompacted; the
    solid is kept; phi0, c: porosity law of the layer)"""
    if h <= 0 or phi0 <= 0 or c <= 0 or z2 == z1:
        return h
    # Solid in the layer: its thickness less the pore space, the integral
    # of phi0 * exp(-z / c) from z1 to z1 + h
    solid = h - phi0 * c * math.exp(-z1 / c) * (1 - math.exp(-h / c))
    # Thickness at z2 holding the same solid: g(x) = 0, g increasing and
    # convex (Newton from the right of the root goes down to it)
    a = phi0 * c * math.exp(-z2 / c)
    x = h / (1 - phi0) if z2 < z1 else h
    for _ in range(60):
        e = math.exp(-x / c)
        g = x - a * (1 - e) - solid
        dg = 1 - a / c * e
        dx = g / dg
        x -= dx
        if abs(dx) <= 1e-10 * h:
            break
    return solid if x < solid else x


@njit
def _backstrip(sed, nlay, nsed, counts, porosity, decay, grain, rm, rw,
               water, sea, nx, ny, thickness, subsidence):
    nsteps = water.shape[0] - 1
    fs = 1.0 / (rm - rw)
    y = np.zeros(nsteps + 1)
    tops = np.zeros(nsteps + 1, np.int64)
    maxlay = sed.shape[1]
    h = np.zeros(maxlay)
    phi0 = np.zeros(maxlay)
    cl = np.zeros(maxlay)
    gl = np.zeros(maxlay)
    for iy in range(ny):
        for ix in range(nx):
            ci = iy * nx + ix
            nl = nlay[ci]
            for layer in range(nl):
                h[layer] = 0.0
                phi0[layer] = 0.0
                cl[layer] = 0.0
                gl[layer] = 0.0
            for layer in range(1, nl):
                for i in range(nsed):
                    t = np.float64(sed[ci, layer, i])
                    h[layer] += t
                    phi0[layer] += t * np.float64(porosity[i])
                    cl[layer] += t * np.float64(decay[i])
                    gl[layer] += t * np.float64(grain[i])
                if h[layer] > 0:
                    phi0[layer] /= h[layer]
                    cl[layer] /= h[layer]
                    gl[layer] /= h[layer]
            # Top layer of the deposit of steps up to k
            fewest = nl
            for k in range(nsteps, -1, -1):
                n = int(counts[k, ix, iy] + REAL(0.5))
                if n < fewest:
                    fewest = n
                tops[k] = fewest - 1
            for k in range(nsteps + 1):
                topk = max(0, min(tops[k], nl - 1))
                # Present depth of the top of layer topk, then strip and
                # move up
                zp = 0.0
                for layer in range(nl - 1, topk, -1):
                    zp += h[layer]
                s = 0.0  # Decompacted thickness
                mass = 0.0  # Mass per m2
                for layer in range(topk, 0, -1):
                    hl = h[layer]
                    if hl <= 0:
                        continue
                    x = thickness_at_depth(hl, zp, s, phi0[layer], cl[layer])
                    # Solid of the layer (kept) and its pore water
                    if phi0[layer] > 0 and cl[layer] > 0:
                        solid = hl - phi0[layer] * cl[layer] * math.exp(
                            -zp / cl[layer]) * (1 - math.exp(-hl / cl[layer]))
                    else:
                        solid = hl - 0.0
                    mass += solid * gl[layer] + (x - solid) * rw
                    s += x
                    zp += hl
                rs = mass / s if s > 0 else rm
                y[k] = s * (rm - rs) * fs + np.float64(water[k, ix, iy]) - \
                    (np.float64(sea[k]) - np.float64(sea[0])) * rm * fs
                if k > 0:
                    thickness[ix, iy, k - 1] = REAL(s)
            for k in range(1, nsteps + 1):
                subsidence[ix, iy, k - 1] = REAL(y[k] - y[0])


def backstrip_columns(columns, counts, compaction, b, water, sea):
    """Backstrip the final columns. counts[k], water[k] and sea[k] (k = 0 ..
    steps): number of layers of each column (the basement included), water
    depth and sea level at the start (k = 0) and at the end of each step.
    The deposit of steps up to k is the layers below the fewest a column had
    from step k on (erosion takes whole layers off the top, and later steps
    add new ones). Returns (thickness, subsidence), one slice per step:
    decompacted thickness of the deposits and tectonic subsidence since the
    start (m, positive down)."""
    nx, ny = columns.nx, columns.ny
    nsteps = len(water) - 1
    thickness = np.zeros((nx, ny, max(nsteps, 0)), REAL)
    subsidence = np.zeros((nx, ny, max(nsteps, 0)), REAL)
    if nsteps <= 0:
        return thickness, subsidence
    p = Packed(columns)
    _backstrip(p.sed, p.nlay, p.nsed, np.stack(counts).astype(REAL),
               np.asarray(compaction.porosity, REAL),
               np.asarray(compaction.decay, REAL),
               np.asarray(b.grain_density, REAL),
               float(REAL(b.mantle_density)), float(REAL(b.water_density)),
               np.stack(water).astype(REAL), np.asarray(sea, REAL), nx, ny,
               thickness, subsidence)
    return thickness, subsidence
