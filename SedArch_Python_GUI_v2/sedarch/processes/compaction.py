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
"""Mechanical compaction of the sediment columns.

The porosity of a sediment falls with burial depth z as
phi(z) = phi0 * exp(-z / c) (Athy). Each step every layer of a column is
brought to the thickness that holds its solid at its new depth: the
deposit of the step buries the layers below it, which lose pore space, and
the surface sinks by the sum of their losses. The surfaces written earlier
(horizons) are lowered with the sediment below them; a surface cut by
erosion is no longer followed.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.strata import deposit_thickness
from ..numerics import REAL

ON_TOP = 1e-3  # m: a surface this close to the top is on it


def compaction_on(porosity) -> bool:
    return bool(np.any(np.asarray(porosity) > 0))


@njit
def compacted_thickness(h, z1, z2, phi0, c):
    """Thickness at depth z2 of a layer of thickness h at depth z1 (all
    double)"""
    if h <= 0 or phi0 <= 0 or c <= 0 or z2 <= z1:
        return h
    solid = h - phi0 * c * math.exp(-z1 / c) * (1.0 - math.exp(-h / c))
    a = phi0 * c * math.exp(-z2 / c)
    x = h
    for _ in range(50):
        e = math.exp(-x / c)
        g = x - a * (1.0 - e) - solid
        dg = 1.0 - a / c * e
        dx = g / dg
        x -= dx
        if abs(dx) <= 1e-9 * h:
            break
    return min(h, max(x, solid))


@njit
def _upper_bound(b, lo, hi, u):
    """First index in b[lo:hi] with b[i] > u (hi if none)"""
    while lo < hi:
        mid = (lo + hi) // 2
        if b[mid] > u:
            hi = mid
        else:
            lo = mid + 1
    return lo


@njit
def _compact(top, store, n, top_start, top_min, porosity, decay,
             surfaces, offset, has_offset, shifts, cut):
    nx, ny = top.shape
    nsed = store.shape[2]
    nsurf = surfaces.shape[0]
    h1 = np.zeros(n)  # Thickness of the layers before and after
    h2 = np.zeros(n)
    b1 = np.zeros(n + 1)  # Height of their bases above the basement
    b2 = np.zeros(n + 1)
    npor = porosity.shape[0]
    ndec = decay.shape[0]
    for iy in range(ny):
        for ix in range(nx):
            c_ = iy * nx + ix
            if not deposit_thickness(store[c_], n) > 0:
                continue
            fresh = max(0.0, np.float64(top[ix, iy]) -
                        np.float64(top_start[ix, iy]))
            for k in range(n):
                h1[k] = 0.0
                h2[k] = 0.0
            above1 = 0.0
            above2 = 0.0
            changed = False
            for layer in range(n - 1, -1, -1):
                s = store[c_, layer]
                h = 0.0
                phi0 = 0.0
                c = 0.0
                for i in range(nsed):
                    t = np.float64(s[i])
                    h += t
                    if i < npor:
                        phi0 += t * np.float64(porosity[i])
                    if i < ndec:
                        c += t * np.float64(decay[i])
                hnew = h
                if h > 0:
                    phi0 /= h
                    c /= h
                    z1 = max(0.0, above1 - fresh)
                    hnew = compacted_thickness(h, z1, above2, phi0, c)
                if hnew < h:
                    f = REAL(hnew / h)
                    for i in range(nsed):
                        s[i] = s[i] * f
                    th = REAL(0.0)
                    for i in range(nsed):
                        th = th + s[i]
                    hnew = np.float64(th)
                    changed = True
                h1[layer] = h
                h2[layer] = min(h, hnew)
                above1 += h
                above2 += h2[layer]
            # Surfaces cut by erosion in this step
            for k in range(nsurf):
                if cut[k, ix, iy]:
                    continue
                e = np.float64(surfaces[k, ix, iy]) - \
                    np.float64(shifts[k, ix, iy])
                if has_offset:
                    e += np.float64(offset[ix, iy])
                if e > np.float64(top_min[ix, iy]) + ON_TOP:
                    cut[k, ix, iy] = 1
            if not changed:
                continue
            loss = above1 - above2
            base = np.float64(top[ix, iy]) - above1
            top[ix, iy] = REAL(np.float64(top[ix, iy]) - loss)
            # Lower the earlier surfaces with the sediment below them
            for k in range(n + 1):
                b1[k] = 0.0
                b2[k] = 0.0
            for layer in range(n):
                b1[layer + 1] = b1[layer] + h1[layer]
                b2[layer + 1] = b2[layer] + h2[layer]
            for k in range(nsurf):
                if cut[k, ix, iy]:
                    continue
                e = np.float64(surfaces[k, ix, iy]) - \
                    np.float64(shifts[k, ix, iy])
                if has_offset:
                    e += np.float64(offset[ix, iy])
                u = e - base
                if u <= 0:
                    continue
                if u >= above1:
                    down = loss
                else:
                    layer = _upper_bound(b1, 0, n + 1, u) - 1
                    layer = max(0, min(layer, n - 1))
                    t = (u - b1[layer]) / h1[layer] if h1[layer] > 0 \
                        else 0.0
                    down = u - (b2[layer] + t * h2[layer])
                if down > 0:
                    shifts[k, ix, iy] = REAL(
                        np.float64(shifts[k, ix, iy]) + down)


def compact_columns(top, strata, top_start, top_min, porosity, decay,
                    surfaces, offset, shifts, cut):
    """Compact every column; top, the shifts (one grid per surface) and
    cut (one byte grid per surface) are changed in place. offset: added to
    the surfaces (the tectonics; empty: none)"""
    nx, ny = top.shape
    surf = np.array(surfaces, top.dtype).reshape(len(surfaces), nx, ny)
    sh = np.array(shifts, top.dtype).reshape(len(shifts), nx, ny)
    ct = np.array(cut, np.uint8).reshape(len(cut), nx, ny)
    has_offset = offset is not None and offset.size == top.size
    off = offset if has_offset else np.zeros((1, 1), top.dtype)
    _compact(top, strata.store, strata.count, top_start, top_min,
             np.asarray(porosity, top.dtype), np.asarray(decay, top.dtype),
             surf, off, has_offset, sh, ct)
    for k in range(len(shifts)):
        shifts[k][...] = sh[k]
        cut[k][...] = ct[k]
