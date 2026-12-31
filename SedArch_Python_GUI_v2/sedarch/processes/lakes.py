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
"""Lakes and standing water of the rivers (stage 5, processes/rivers.py).

Lakes. A hollow of the surface holds a lake whose level is that of its
lowest outlet. It is found by the priority-flood method (Barnes, Lehman and
Mulla 2014): cells are taken from a priority queue, lowest first, starting
at the bottom of the hollow; the level is the highest cell taken so far, and
the first cell taken that lies below the level is outside the hollow, so the
cell through which it was reached is the outlet. A cell on the grid edge
lets the water leave the grid. flood_from does this for one hollow,
priority_flood for the whole grid (seeded at the grid edges).

Standing water (sea and lakes). The load enters at the mouth and settles as
the water spreads. After the water has crossed an area A, the share of grain
size i still carried is exp(-w_i A / Q) (eq. 6 of the stage 5
specification), with w_i the settling speed (Soulsby 1997) and Q the water
discharge. spread_load takes the cells of the water body in order of their
distance from the mouth through the water (8 neighbours, Dijkstra's method),
each crossing the area of one cell, so each takes 1 - exp(-w_i dx^2 / Q) of
what is still carried. Nothing is laid above the water level: what a cell
has no room for goes on to the next. The load is in the units of the
layers (m3 of deposit, pores included); the shares are the same.

Ties. Heights that are equal are taken in a fixed order (the order in
which cells came into the queue, then the cell number), so the same input
gives the same lakes on every computer.

References
Barnes, Lehman and Mulla (2014) Comput. Geosci. 62, 117-127.
Soulsby (1997) Dynamics of marine sands. Thomas Telford, London.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit

# Neighbours in the fixed order of the tie rule: E, W, N, S, NE, NW, SE, SW
DX8 = np.array([1, -1, 0, 0, 1, -1, 1, -1], np.int64)
DY8 = np.array([0, 0, 1, -1, 1, 1, -1, -1], np.int64)
DIST8 = np.array([1.0, 1.0, 1.0, 1.0, math.sqrt(2.0), math.sqrt(2.0),
                  math.sqrt(2.0), math.sqrt(2.0)])
# A load below this share of what entered is a rounding error: it is laid in
# the last cell that has room (numerical, no physics)
DUST = 1e-14


# ---------------------------------------------------------------------------
# A binary heap of (key, order, cell), lowest key first; equal keys in order

@njit
def _push(key, order, cell, n, k, o, c):
    """Add to the heap of n entries held in k, o, c; returns n + 1"""
    i = n
    while i > 0:
        p = (i - 1) // 2
        if k[p] < key or (k[p] == key and o[p] < order):
            break
        k[i], o[i], c[i] = k[p], o[p], c[p]
        i = p
    k[i], o[i], c[i] = key, order, cell
    return n + 1


@njit
def _pop(n, k, o, c):
    """Remove the lowest entry; returns (cell, key, n - 1). The gap goes down
    to the end of the heap and the last entry up from there: it belongs near
    the end nearly always, so this takes fewer comparisons. No two entries
    have the same order: they come out in one sequence only."""
    cell, key = c[0], k[0]
    n -= 1
    lk, lo, lc = k[n], o[n], c[n]
    i = 0
    a = 1
    while a + 1 < n:
        b = a + 1
        a += (k[b] < k[a]) | ((k[b] == k[a]) & (o[b] < o[a]))
        k[i], o[i], c[i] = k[a], o[a], c[a]
        i = a
        a = 2 * i + 1
    if a < n:
        k[i], o[i], c[i] = k[a], o[a], c[a]
        i = a
    while i > 0:
        a = (i - 1) // 2
        if k[a] < lk or (k[a] == lk and o[a] < lo):
            break
        k[i], o[i], c[i] = k[a], o[a], c[a]
        i = a
    k[i], o[i], c[i] = lk, lo, lc
    return cell, key, n


def heap_arrays(size):
    return (np.empty(size), np.empty(size, np.int64),
            np.empty(size, np.int64))


# ---------------------------------------------------------------------------
# Lakes

@njit
def flood_from(h, nx, ny, pit, wall, stamp, mark, mstamp, region, parent, hk,
               ho, hc):
    """Fill the hollow around cell pit of the surface h (flat, cell
    c = iy * nx + ix). Cells with wall[c] == stamp are not entered (the
    course of the river upstream). mark: work array, marked with mstamp
    (a number not used in it before); region and parent
    receive the cells of the hollow in the order taken and the cell each was
    reached from. Returns (level, cells in region, outlet, next): the outlet
    is the cell of the region from which the water leaves, next the cell it
    flows to (-1: off the grid, -2: nowhere, the hollow fills the grid)."""
    order = 0
    n = 0
    level = h[pit]
    mark[pit] = mstamp
    region[0] = pit
    parent[pit] = -1
    count = 1
    ix, iy = pit % nx, pit // nx
    if ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1:
        return level, count, pit, -1
    cur = pit
    while True:
        cx, cy = cur % nx, cur // nx
        for j in range(8):
            x, y = cx + DX8[j], cy + DY8[j]
            if x < 0 or y < 0 or x >= nx or y >= ny:
                continue
            q = y * nx + x
            if mark[q] == mstamp or wall[q] == stamp:
                continue
            mark[q] = mstamp
            parent[q] = cur  # parent is indexed by cell here
            n = _push(h[q], order, q, n, hk, ho, hc)
            order += 1
        if n == 0:
            return level, count, cur, -2
        q, key, n = _pop(n, hk, ho, hc)
        if key < level:  # lower than the lake: the water flows out to q
            return level, count, parent[q], q
        level = key
        region[count] = q
        count += 1
        qx, qy = q % nx, q // nx
        if qx == 0 or qy == 0 or qx == nx - 1 or qy == ny - 1:
            return level, count, q, -1
        cur = q


@njit
def basin(h, nx, ny, pit, top, depth, mark, mstamp, region, hk, ho, hc):
    """The closed basin around cell pit for a flow of the given thickness
    (turbidity.py). Like flood_from, but a neighbouring hollow no deeper below
    the level than depth is part of the basin, and it is full at the level
    top (the sea). Returns (level of the sill, cells in region, next): next
    is the cell beyond the sill (-1: off the grid, -2: no sill below top)"""
    order = 0
    n = 0
    level = h[pit]
    mark[pit] = mstamp
    count = 0
    kept, beyond = -1, -2  # cells when the first ground below the level came
    n = _push(h[pit], order, pit, n, hk, ho, hc)
    while n > 0:
        q, key, n = _pop(n, hk, ho, hc)
        if key >= top:
            return top, count, -2
        if key > level:
            level = key
            kept = -1
        elif key < level:
            if kept < 0:
                kept, beyond = count, q
            if level - key > depth:
                return level, kept, beyond
        region[count] = q
        count += 1
        cx, cy = q % nx, q // nx
        if cx == 0 or cy == 0 or cx == nx - 1 or cy == ny - 1:
            if kept < 0:
                return level, count, -1
            return level, kept, beyond
        for j in range(8):
            c = (cy + DY8[j]) * nx + cx + DX8[j]
            if mark[c] == mstamp:
                continue
            mark[c] = mstamp
            order += 1
            n = _push(h[c], order, c, n, hk, ho, hc)
    return level, count, -2


@njit
def priority_flood(h, nx, ny, sea):
    """Water level of every cell (flat): the surface filled up to the
    lowest outlet of each hollow, at least the sea level, seeded at the grid
    edges, which let the water leave (Barnes et al. 2014, alg. 1)"""
    nc = nx * ny
    w = np.empty(nc)
    done = np.zeros(nc, np.bool_)
    hk = np.empty(nc)
    ho = np.empty(nc, np.int64)
    hc = np.empty(nc, np.int64)
    n = 0
    order = 0
    for c in range(nc):
        ix, iy = c % nx, c // nx
        if ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1:
            w[c] = max(h[c], sea)
            done[c] = True
            n = _push(w[c], order, c, n, hk, ho, hc)
            order += 1
    while n > 0:
        c, key, n = _pop(n, hk, ho, hc)
        cx, cy = c % nx, c // nx
        for j in range(8):
            x, y = cx + DX8[j], cy + DY8[j]
            if x < 0 or y < 0 or x >= nx or y >= ny:
                continue
            q = y * nx + x
            if done[q]:
                continue
            done[q] = True
            w[q] = max(h[q], key)
            n = _push(w[q], order, q, n, hk, ho, hc)
            order += 1
    return w


# ---------------------------------------------------------------------------
# Standing water

@njit
def spread_load(h, nx, ny, entry, level, load, keep, area, stamp, mark,
                dist, cells, deposit, hk, ho, hc):
    """Lay the load (one value per sediment, m3 of deposit) in the water
    below level that is connected to the cell entry, by eq. 6; keep[i] is
    exp(-w_i area / Q), the share carried on over one cell. cells and
    deposit (cells, sediments) receive the cells used and what each got;
    load keeps what is left. Returns (cells used, whether the water body
    was used up before the load)."""
    nsed = load.shape[0]
    total = 0.0
    for i in range(nsed):
        total += load[i]
    if not total > 0 or not h[entry] < level:
        return 0, not h[entry] < level
    dust = DUST * total
    n = 0
    order = 0
    used = 0
    mark[entry] = stamp
    dist[entry] = 0.0
    n = _push(0.0, order, entry, n, hk, ho, hc)
    order += 1
    while n > 0:
        c, d, n = _pop(n, hk, ho, hc)
        room = (level - h[c]) * area
        take = 0.0
        for i in range(nsed):
            deposit[used, i] = load[i] * (1.0 - keep[i])
            take += deposit[used, i]
        if take > room:
            f = room / take
            for i in range(nsed):
                deposit[used, i] *= f
            take = room
        left = 0.0
        for i in range(nsed):
            load[i] -= deposit[used, i]
            if load[i] < 0.0:
                load[i] = 0.0
            left += load[i]
        if left <= dust and left > 0 and room - take >= left:
            for i in range(nsed):  # the last rounding error: here
                deposit[used, i] += load[i]
                load[i] = 0.0
            left = 0.0
        cells[used] = c
        used += 1
        if left <= 0.0:
            return used, False
        cx, cy = c % nx, c // nx
        for j in range(8):
            x, y = cx + DX8[j], cy + DY8[j]
            if x < 0 or y < 0 or x >= nx or y >= ny:
                continue
            q = y * nx + x
            if not h[q] < level:
                continue
            nd = d + DIST8[j]
            if mark[q] == stamp:
                if nd < dist[q] and dist[q] >= 0:
                    dist[q] = nd  # shorter way to a cell still queued
                    n = _push(nd, order, q, n, hk, ho, hc)
                    order += 1
                continue
            mark[q] = stamp
            dist[q] = nd
            n = _push(nd, order, q, n, hk, ho, hc)
            order += 1
        dist[c] = -1.0  # taken: queued copies of it are skipped
        while n > 0 and dist[hc[0]] < 0:
            _, _, n = _pop(n, hk, ho, hc)
    return used, True


def full_lakes(h, nx, ny, sea):
    """Water depth of the lakes and the sea over the surface h (flat)"""
    return priority_flood(np.asarray(h, np.float64), nx, ny, float(sea)) - h
