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
"""Organic matter ([organic]): the organic carbon content (TOC) of the
sediment laid down in each step, a source-rock indicator.

The plankton of the surface water fixes productivity gC/m2/a (times
productivity_map, if given, and the time_curve factor). The part that
reaches the floor through h m of water falls as J = P / (0.0238 h + 0.212)
(Suess 1980). The part of J that is buried grows with the sedimentation
rate S (cm/ka) of the step where the bottom water holds oxygen, burial_max
* S^2 / (S^2 + burial_rate^2): little is kept where the floor is buried
slowly, most of it where it is buried fast; where the water holds no oxygen
it is anoxic_efficiency * S / (S + 1) (sulphate reduction still consumes it
on a starved floor), or the oxic part if that is more. TOC therefore peaks
at moderate rates and falls where faster deposition dilutes it.

The oxygen of the bottom water (0 to 1, OXYGEN_MAP) is 1, but 0 in the
oxygen-minimum zone (between omz_top and omz_bottom m of water) and falling
to 0 in stagnant water: water trapped below the spill level of its basin (a
priority flood from the grid edges) more than stagnant_depth m deep holds
none, linear in between. The buried carbon over the dry mass of the deposit
(dry_density kg/m3) is the TOC (wt %, TOC_MAP) of the net deposit of the
step; 0 where the step laid nothing down or less than 0.2 cm/ka (a floor so
starved that its organic matter is oxidised before it is buried). It is a
property of the deposit only: the carbon adds no thickness.
"""

from __future__ import annotations

import numpy as np

from .._jit import njit
from ..core.grid_ops import interpolate_value
from ..numerics import REAL
from .tides import heap_pop, heap_push

MIN_RATE = 0.2  # cm/ka: slower, the floor is a hardground
ANOXIC_RATE = 1.0  # cm/ka of half the anoxic burial
_DX = np.array([1, -1, 0, 0], np.int64)
_DY = np.array([0, 0, 1, -1], np.int64)


def organic_on(o) -> bool:
    return o.productivity > 0


@njit
def _oxygen(top, sealevel, omz_top, omz_bottom, stagnant, dx, dy):
    nx, ny = top.shape
    n = nx * ny
    oxygen = np.ones((nx, ny), REAL)
    for i in range(n):
        ix, iy = i % nx, i // nx
        h = REAL(sealevel - top[ix, iy])
        if not h > 0:
            oxygen[ix, iy] = REAL(0.0)  # Land: no bottom water
        elif omz_bottom > omz_top and h >= omz_top and h <= omz_bottom:
            oxygen[ix, iy] = REAL(0.0)
    if not stagnant > 0 or n == 0:
        return oxygen
    # Spill level: the lowest level at which the water of a node reaches the
    # grid edge (priority flood from the edges)
    spill = np.zeros(n, REAL)
    seen = np.zeros(n, np.bool_)
    lev = np.empty(n, REAL)
    nod = np.empty(n, np.int64)
    size = 0
    for i in range(n):
        ix, iy = i % nx, i // nx
        if ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1:
            size = heap_push(lev, nod, size, top[ix, iy], i)
            seen[i] = True
    while size > 0:
        level, node, size = heap_pop(lev, nod, size)
        spill[node] = level
        ix, iy = node % nx, node // nx
        for d in range(4):
            jx, jy = ix + dx[d], iy + dy[d]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            j = jy * nx + jx
            if seen[j]:
                continue
            seen[j] = True
            z = top[jx, jy]
            size = heap_push(lev, nod, size, z if z > level else level, j)
    for i in range(n):
        ix, iy = i % nx, i // nx
        h = REAL(sealevel - top[ix, iy])
        if not h > 0:
            continue
        level = spill[i] if spill[i] < sealevel else sealevel
        trapped = REAL(level - top[ix, iy])  # Water below the sill
        if trapped > 0:
            o = REAL(1.0) - trapped / stagnant
            if o < 0:
                o = REAL(0.0)
            if o < oxygen[ix, iy]:
                oxygen[ix, iy] = o
    return oxygen


def bottom_oxygen(top, sealevel, o):
    """Oxygen of the bottom water (0 to 1) at mean sea level sealevel"""
    return _oxygen(top, REAL(sealevel), REAL(o.omz_top), REAL(o.omz_bottom),
                   REAL(o.stagnant_depth), _DX, _DY)


@njit
def _carbon(top, deposit, oxygen, pmap, mapped, prod, factor, duration,
            sealevel, burial_max, burial_rate, anoxic_eff, carbon):
    nx, ny = top.shape
    r2 = np.float64(burial_rate) * np.float64(burial_rate)
    for iy in range(ny):
        for ix in range(nx):
            h = REAL(sealevel - top[ix, iy])
            dz = deposit[ix, iy]
            if not h > 0 or not dz > 0:
                continue
            p = np.float64(prod) * np.float64(factor) * np.float64(
                pmap[ix, iy] if mapped else REAL(1.0))
            if not p > 0:
                continue
            flux = p / (0.0238 * np.float64(h) + 0.212)  # gC/m2/a at floor
            rate = np.float64(REAL(dz / duration)) * 100.0  # cm/ka
            if rate < MIN_RATE:  # Its organic matter is oxidised
                continue
            oxic = np.float64(burial_max) * rate * rate / (rate * rate + r2)
            anoxic = np.float64(anoxic_eff) * rate / (rate + ANOXIC_RATE)
            if anoxic < oxic:
                anoxic = oxic
            o = np.float64(oxygen[ix, iy])
            eff = o * oxic + (1 - o) * anoxic
            # g/m2 over the step (duration in ka: 1000 a per ka)
            carbon[ix, iy] = carbon[ix, iy] + REAL(
                flux * eff * np.float64(duration) * 1000.0)


def buried_carbon(top, deposit, oxygen, time, duration, sealevel, o, carbon):
    """Organic carbon (g/m2) buried with deposit (m, laid down over duration
    ka) under the water at mean sea level sealevel, at time (ka), added to
    carbon"""
    duration = REAL(duration)
    if not duration > 0:
        return
    factor = REAL(1.0) if not len(o.time_curve) else REAL(
        interpolate_value(o.time_curve, REAL(time), 1.0))
    if not factor > 0:
        return
    pmap = o.productivity_map
    mapped = pmap is not None and pmap.shape == top.shape
    if not mapped:
        pmap = np.ones((1, 1), REAL)
    _carbon(top, deposit, oxygen, np.asarray(pmap, REAL), mapped,
            REAL(o.productivity), factor, duration, REAL(sealevel),
            REAL(o.burial_max), REAL(o.burial_rate),
            REAL(o.anoxic_efficiency), carbon)
