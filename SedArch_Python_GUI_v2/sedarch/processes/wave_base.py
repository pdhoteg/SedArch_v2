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
"""Wave base of [[dispersion]]: the sea floor above it is eroded, and nothing
is laid there."""

from __future__ import annotations

import heapq
import math

import numpy as np

from ..core.strata import lay_column, take_column
from ..numerics import REAL


def has_wave_base(groups) -> bool:
    """True if one of the dispersion groups has a wave base"""
    return any(g.wave_base > 0 for g in groups)


def shore_distance(top, sea, cellside):
    """Distance (m) over the water from the nearest land cell (inf where
    no land is reached; 0 on land)"""
    nx, ny = top.shape
    wet = top < sea
    dist = np.where(wet, np.inf, 0.0)
    heap = []
    for ix, iy in zip(*np.nonzero(~wet)):
        heapq.heappush(heap, (0.0, int(ix), int(iy)))
    steps = [(dx, dy, math.hypot(dx, dy)) for dx in (-1, 0, 1)
             for dy in (-1, 0, 1) if dx or dy]
    while heap:
        d, ix, iy = heapq.heappop(heap)
        if d > dist[ix, iy]:
            continue
        for dx, dy, f in steps:
            jx, jy = ix + dx, iy + dy
            if 0 <= jx < nx and 0 <= jy < ny and wet[jx, jy]:
                dn = d + f * float(cellside)
                if dn < dist[jx, jy]:
                    dist[jx, jy] = dn
                    heapq.heappush(heap, (dn, jx, jy))
    return dist


def apply_wave_base(top, strata, cellside, sea, timeinc, groups):
    """Wave base of the dispersion groups (top and the open layer of strata in
    place), after slope dispersion: the sea floor shallower than the wave base
    is eroded down to it (at most wave_erosion_rate x timeinc (ka)), and
    nothing is laid above it. The wave base is wave_base below the sea level
    sea, reached shoreface_length from the shoreline along
    depth ~ distance^(2/3). The load goes down the steepest path over the sea
    floor and is laid where there is room below the wave base, or in the first
    hollow; it never goes onto land. Mass is kept."""
    if not has_wave_base(groups):
        return
    wb = max(float(g.wave_base) for g in groups)
    rates = [float(g.wave_erosion_rate) for g in groups
             if g.wave_base > 0 and g.wave_erosion_rate > 0]
    cap = max(rates) * float(timeinc) if rates else math.inf
    length = max(float(g.shoreface_length) for g in groups)
    sea = float(sea)
    nx, ny = top.shape
    z0 = top.astype(np.float64)
    wet = z0 < sea
    if not wet.any():
        return
    depth = np.full((nx, ny), wb)
    if length > 0:
        d = shore_distance(z0, sea, cellside)
        depth = wb * np.minimum(1.0, d / length) ** (2.0 / 3.0)
    ceiling = sea - depth
    z = z0.copy()
    loads = np.zeros((nx, ny, strata.nsed), REAL)
    n = strata.count
    for k in np.argsort(-z0, axis=None, kind='stable'):
        ix, iy = divmod(int(k), ny)
        if not wet[ix, iy]:
            continue
        c = iy * nx + ix
        load = loads[ix, iy]
        excess = z[ix, iy] - ceiling[ix, iy]
        if excess > 0:
            z[ix, iy] -= take_column(strata.store[c], n, strata.basement[c],
                                     min(excess, cap), load, True)
        total = float(load.sum(dtype=np.float64))
        if total <= 0:
            continue
        room = ceiling[ix, iy] - z[ix, iy]
        if room >= total:
            z[ix, iy] += lay_column(strata.store[c], n, load)
            continue
        if room > 0:
            part = (load * (room / total)).astype(REAL)
            z[ix, iy] += lay_column(strata.store[c], n, part)
            load -= part
        best, bx, by = z0[ix, iy], -1, -1
        for dx, dy in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            jx, jy = ix + dx, iy + dy
            if 0 <= jx < nx and 0 <= jy < ny and wet[jx, jy] and \
                    z0[jx, jy] < best:
                best, bx, by = z0[jx, jy], jx, jy
        if bx < 0:  # A hollow or the grid edge: lay it all here
            z[ix, iy] += lay_column(strata.store[c], n, load)
        else:
            loads[bx, by] += load
    top[...] = z
