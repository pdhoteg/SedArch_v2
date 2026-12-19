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
"""Pelagic and hemipelagic rain ([pelagic]): the background settling of
plankton tests and fine clay from the water column.

Under the sea the ground gains, per ka (times the time_curve factor), rate m
of the pelagic composition everywhere and hemipelagic m of the hemipelagic
composition at the shore, falling off as exp(-distance / shore_length) with
the distance to the nearest land node (two-pass chamfer distance, steps of
the cell side and of sqrt(2) times it). Both are scaled by the water depth:
nothing above min_depth (the waves keep the fines in suspension), all below
full_depth, linear in between. The carbonate sediments of the rain dissolve
on the way down below the lysocline: their part falls linearly to nothing
at the carbonate compensation depth ccd (0: no dissolution). Depths are
taken at the mean sea level of the step. Where the other processes bring
little, the rain alone builds a thin condensed section.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.grid_ops import interpolate_value
from ..core.packed import Packed, col_deposit_all
from ..numerics import REAL

DIAGONAL = 1.41421356237309505  # sqrt(2)
TINY = 1.0e-12  # Thinnest rain laid down (m)


def pelagic_on(p) -> bool:
    return p.rate > 0 or p.hemipelagic > 0


def _parts(v, nsed):
    """Parts of the sediments, normalised to sum 1 (empty or zero: none)"""
    p = np.zeros(nsed, REAL)
    total = 0.0
    m = min(nsed, len(v))
    for i in range(m):
        if v[i] > 0:
            total += np.float64(REAL(v[i]))
    if total > 0:
        for i in range(m):
            p[i] = REAL(np.float64(REAL(v[i])) / total) if v[i] > 0 \
                else REAL(0.0)
    return p


@njit
def _relax(d, i, jx, jy, nx, ny, w):
    if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
        return
    v = d[jy * nx + jx] + w
    if v < d[i]:
        d[i] = v


@njit
def shore_distance(top, sealevel, cs):
    """Distance (m) of each node to the nearest land node (top >= sealevel):
    two chamfer passes; -1 where there is no land at all"""
    nx, ny = top.shape
    n = nx * ny
    d = np.full(n, 1.0e30)
    land = False
    for i in range(n):
        if top[i % nx, i // nx] >= sealevel:
            d[i] = 0.0
            land = True
    if not land:
        return np.full(n, -1.0)
    diag = cs * DIAGONAL
    for iy in range(ny):  # Forward
        for ix in range(nx):
            i = iy * nx + ix
            _relax(d, i, ix - 1, iy, nx, ny, cs)
            _relax(d, i, ix, iy - 1, nx, ny, cs)
            _relax(d, i, ix - 1, iy - 1, nx, ny, diag)
            _relax(d, i, ix + 1, iy - 1, nx, ny, diag)
    for iy in range(ny - 1, -1, -1):  # Backward
        for ix in range(nx - 1, -1, -1):
            i = iy * nx + ix
            _relax(d, i, ix + 1, iy, nx, ny, cs)
            _relax(d, i, ix, iy + 1, nx, ny, cs)
            _relax(d, i, ix + 1, iy + 1, nx, ny, diag)
            _relax(d, i, ix - 1, iy + 1, nx, ny, diag)
    return d


@njit
def _rain(top, sed, nlay, nsed, area, factor, duration, sealevel, rate, pel,
          hemipelagic, hemi, carb, dist, use_dist, shore_length, min_depth,
          span, lyso, ccd, rained):
    nx, ny = top.shape
    n = nx * ny
    load = np.zeros(nsed, REAL)
    tiny = REAL(TINY)
    total = 0.0
    for i in range(n):
        ix, iy = i % nx, i // nx
        h = REAL(sealevel - top[ix, iy])  # Water depth
        if not h > min_depth:
            continue
        ramp = REAL(h - min_depth) / span if span > 0 else REAL(1.0)
        if ramp > 1:
            ramp = REAL(1.0)
        near = 0.0  # Hemipelagic rain here (m/ka)
        if use_dist and dist[i] >= 0:
            near = np.float64(hemipelagic) * math.exp(
                -dist[i] / np.float64(shore_length))
        keep = REAL(1.0)  # Part of the carbonate that reaches the floor
        if ccd > 0 and h > lyso:
            if h >= ccd or not ccd > lyso:
                keep = REAL(0.0)
            else:
                keep = REAL(ccd - h) / REAL(ccd - lyso)
        s = REAL(0.0)
        for k in range(nsed):
            r = np.float64(REAL(rate * pel[k])) + near * np.float64(hemi[k])
            if carb[k]:
                r *= np.float64(keep)
            load[k] = REAL(r * np.float64(factor) * np.float64(ramp) *
                           np.float64(duration))
            s = s + load[k]
        if not s > tiny:
            continue
        col_deposit_all(sed[i, nlay[i] - 1], load, nsed)
        top[ix, iy] = top[ix, iy] + s
        rained[ix, iy] = rained[ix, iy] + s
        total += np.float64(s) * area
    return total


def rain_pelagic(top, columns, cellside, time, duration, sealevel, p,
                 rained):
    """Lay down the pelagic and hemipelagic rain of a (sub-)step of duration
    (ka) at mean sea level sealevel; time (ka) is the middle of the step.
    rained gets the thickness laid down added to; returns the volume (m3).
    """
    nx, ny = top.shape
    duration = REAL(duration)
    if nx * ny == 0 or not duration > 0:
        return 0.0
    factor = REAL(1.0) if not len(p.time_curve) else REAL(
        interpolate_value(p.time_curve, REAL(time), 1.0))
    if not factor > 0:
        return 0.0
    cols = Packed(columns)
    nsed = cols.nsed
    pel = _parts(p.composition, nsed)
    hemi = pel if not len(p.hemipelagic_composition) else \
        _parts(p.hemipelagic_composition, nsed)
    carb = np.zeros(nsed, np.bool_)
    for x in p.carbonate:
        i = int(x) - 1
        if 0 <= i < nsed:
            carb[i] = True
    ccd = REAL(p.ccd)
    lyso = REAL(p.lysocline) if p.lysocline > 0 else ccd
    cs = np.float64(REAL(cellside))
    sea = REAL(sealevel)
    use_dist = bool(p.hemipelagic > 0)
    dist = shore_distance(top, sea, cs) if use_dist else np.zeros(1)
    span = REAL(REAL(p.full_depth) - REAL(p.min_depth))
    total = _rain(top, cols.sed, cols.nlay, nsed, cs * cs, factor, duration,
                  sea, REAL(p.rate), pel, REAL(p.hemipelagic), hemi, carb,
                  dist, use_dist, REAL(p.shore_length), REAL(p.min_depth),
                  span, lyso, ccd, rained)
    cols.unpack()
    return total
