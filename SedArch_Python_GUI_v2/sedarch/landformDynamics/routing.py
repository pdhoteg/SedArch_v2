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
"""Flow routing over the land: depressions filled to their spill level
(priority flood), one receiver per node (steepest descent over 8
neighbours on the filled surface) and the nodes ordered from upstream to
downstream.

Nodes are numbered i = iy * nx + ix (the order of the packed columns).
Receiver codes: j >= 0 a node, LEAVES the water leaves the grid over an
edge, NONE no receiver (a sea node, or the lowest node of a closed grid).
Edges (settings.EDGES): 0 extrapolate, the ground goes on past the edge
with the slope it has inside, and water leaves where that is downhill;
1 closed, nothing leaves; 2 fixed, edge nodes keep their height and take
in everything that reaches them, which leaves the grid.
"""

from __future__ import annotations

import heapq
import math

import numpy as np

from .._jit import njit

LEAVES = -1
NONE = -2
EXTRAPOLATE, CLOSED, FIXED = 0, 1, 2
RISE = 1.0e-5  # m per node across a filled depression

DXS = np.array([-1, 1, 0, 0, -1, 1, -1, 1], np.int64)
DYS = np.array([0, 0, -1, 1, -1, -1, 1, 1], np.int64)
DIST = np.array([1.0, 1.0, 1.0, 1.0, math.sqrt(2.0), math.sqrt(2.0),
                 math.sqrt(2.0), math.sqrt(2.0)])


@njit
def is_edge(ix, iy, nx, ny):
    return ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1


@njit
def ghost_height(z, ix, iy, k, nx, ny):
    """Height off the grid in direction k from node (ix, iy) on the
    extrapolated surface"""
    ox = ix - DXS[k]
    oy = iy - DYS[k]
    zc = z[iy * nx + ix]
    if 0 <= ox < nx and 0 <= oy < ny:
        return 2.0 * zc - z[oy * nx + ox]
    return zc


@njit
def _has_lower_ghost(z, ix, iy, nx, ny):
    zc = z[iy * nx + ix]
    for k in range(8):
        jx = ix + DXS[k]
        jy = iy + DYS[k]
        if 0 <= jx < nx and 0 <= jy < ny:
            continue
        if ghost_height(z, ix, iy, k, nx, ny) < zc:
            return True
    return False


@njit
def fill_surface(z, sea, edge, nx, ny):
    """z with its closed depressions filled to their spill level (rising
    by RISE per node across them); the sea, and the edges water can leave
    by, are the outlets"""
    n = nx * ny
    filled = z.copy()
    done = np.zeros(n, np.uint8)
    heap = [(z[0], np.int64(0))]
    heap.pop()
    for iy in range(ny):
        for ix in range(nx):
            i = iy * nx + ix
            seed = z[i] < sea
            if not seed and is_edge(ix, iy, nx, ny):
                if edge == FIXED:
                    seed = True
                elif edge == EXTRAPOLATE:
                    seed = _has_lower_ghost(z, ix, iy, nx, ny)
            if seed:
                done[i] = 1
                heapq.heappush(heap, (z[i], np.int64(i)))
    if len(heap) == 0:  # a closed grid without sea: its lowest node
        i = np.int64(np.argmin(z))
        done[i] = 1
        heapq.heappush(heap, (z[i], i))
    while len(heap) > 0:
        item = heapq.heappop(heap)
        i = item[1]
        ix = i % nx
        iy = i // nx
        for k in range(8):
            jx = ix + DXS[k]
            jy = iy + DYS[k]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            j = jy * nx + jx
            if done[j]:
                continue
            done[j] = 1
            v = filled[i] + RISE
            if z[j] < v and z[j] >= sea:
                filled[j] = v
            heapq.heappush(heap, (filled[j], np.int64(j)))
    return filled


@njit
def keep_top_open(sed, nlay, i, nl, nsed):
    """After erosion left nl of the column's nlay[i] layers: if a layer was
    removed, open an empty top layer again, so that what is laid down later
    in the step goes into a layer of its own and not into an older layer or
    the basement"""
    if nl < nlay[i]:
        for c in range(nsed):
            sed[i, nl, c] = 0.0
        nlay[i] = nl + 1


@njit
def fill_to_edges(z, edge, nx, ny):
    """z with every closed depression filled to its spill level (rising by
    RISE per node across it, so flats drain); the outlets are the grid
    edges (closed grid: its lowest node)"""
    n = nx * ny
    filled = z.copy()
    done = np.zeros(n, np.uint8)
    heap = [(z[0], np.int64(0))]
    heap.pop()
    if edge != CLOSED:
        for iy in range(ny):
            for ix in range(nx):
                if is_edge(ix, iy, nx, ny):
                    i = iy * nx + ix
                    done[i] = 1
                    heapq.heappush(heap, (z[i], np.int64(i)))
    else:
        i = np.int64(np.argmin(z))
        done[i] = 1
        heapq.heappush(heap, (z[i], i))
    while len(heap) > 0:
        item = heapq.heappop(heap)
        i = item[1]
        ix = i % nx
        iy = i // nx
        for k in range(8):
            jx = ix + DXS[k]
            jy = iy + DYS[k]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            j = jy * nx + jx
            if done[j]:
                continue
            done[j] = 1
            v = filled[i] + RISE
            if z[j] < v:
                filled[j] = v
            heapq.heappush(heap, (filled[j], np.int64(j)))
    return filled


@njit
def receivers(f, z, sea, edge, nx, ny, cs, rcv, dist, ghost):
    """Steepest-descent receiver of every land node (z >= sea) on the
    filled surface f; dist: distance to it (m); ghost: height of the
    receiver when it is off the grid"""
    n = nx * ny
    for i in range(n):
        rcv[i] = NONE
        dist[i] = cs
        ghost[i] = 0.0
        if z[i] < sea:
            continue
        ix = i % nx
        iy = i // nx
        if edge == FIXED and is_edge(ix, iy, nx, ny):
            rcv[i] = LEAVES
            continue
        best = 0.0
        for k in range(8):
            jx = ix + DXS[k]
            jy = iy + DYS[k]
            inside = 0 <= jx < nx and 0 <= jy < ny
            if inside:
                zj = f[jy * nx + jx]
            elif edge == EXTRAPOLATE:
                zj = ghost_height(f, ix, iy, k, nx, ny)
            else:
                continue
            s = (f[i] - zj) / (DIST[k] * cs)
            if s > best:
                best = s
                dist[i] = DIST[k] * cs
                if inside:
                    rcv[i] = jy * nx + jx
                else:
                    rcv[i] = LEAVES
                    ghost[i] = zj


def stack(f, z, sea):
    """Land nodes from upstream (highest on the filled surface) to
    downstream"""
    land = np.nonzero(z >= sea)[0]
    return land[np.argsort(-f[land], kind='mergesort')]


@njit
def discharge(order, rcv, rain_volume, n):
    """Water (m3/a) through every land node: its own rain (rain_volume[i],
    m3/a) and all that comes from upstream"""
    q = np.zeros(n)
    for io in range(order.size):
        i = order[io]
        q[i] += rain_volume[i]
        r = rcv[i]
        if r >= 0:
            q[r] += q[i]
    return q
