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
"""Offshore spreading of the river sediment.

The load a river brings to a sea node moves down the sea floor in passes,
over the sea floor with its closed depressions filled (draining to the grid
edges, so that the load crosses flats and leaves pits by their spill
point). At each pass a node keeps (1 - pass_share) of what reaches it, no
more than fills it to sea level, and hands the rest to its lower
neighbours (8 neighbours, in proportion to the slope). After `passes`
passes a node keeps all it can hold up to sea level and hands on the rest,
until all is laid down; what still moves after many passes stays where it
is; what reaches an open edge leaves the grid. On a closed grid the low
point keeps what fits under the sea and the rest fills the basin up from
there (fill_up), above sea level only when the basin is full. Below routing_depth_limit (if above 0)
all of it stays. The new deposit is then diffused over the sea floor with
spreading_diffusivity (only the new deposit moves) and laid into the
columns.

Hyperpycnal flows (plunge): where the load a river brings to the sea is
denser than plunging_concentration (kg of dry load, load_density kg per
m3 of deposit, per m3 of river water over the sub-step), the river
plunges and its whole load runs without settling down the steepest path
of the sea floor with its hollows filled (8 neighbours; it crosses flats
and fills), until the first reach gentler than bypass_slope after a
steeper one (the foot of a slope) or the lowest point, and is handed to
the spreading there; what runs over an open edge leaves the grid. Seawater is about
36-43 kg/m3 denser than river water (Mulder and Syvitski 1995);
sediment-laden surface plumes can also sink by convective settling at
concentrations as low as about 1 kg/m3 (Parsons et al. 2001).
"""

from __future__ import annotations

import heapq
import math

import numpy as np

from .._jit import njit
from ..core.packed import col_deposit_all
from ..numerics import REAL
from .routing import (CLOSED, DIST, RISE, DXS, DYS, EXTRAPOLATE, FIXED,
                      fill_to_edges, ghost_height, is_edge)

MAX_SUBSTEPS = 2000
_DX4 = np.array([1, -1, 0, 0], np.int64)
_DY4 = np.array([0, 0, 1, -1], np.int64)


@njit
def spread_down(h, to_sea, sea, passes, share, depth_limit, edge, nx, ny,
                cs, fresh):
    """Move the loads to_sea (n, nsed; m over one cell) down the sea floor
    h (m, raised as the deposit grows) into fresh (n, nsed); returns the
    thickness-cells that left the grid"""
    n = nx * ny
    nsed = to_sea.shape[1]
    mv = to_sea.copy()
    nxt = np.zeros((n, nsed), REAL)
    flag = np.zeros(n, np.uint8)
    active = np.empty(n, np.int64)
    na = 0
    for i in range(n):
        s = 0.0
        for c in range(nsed):
            s += mv[i, c]
        if s > 0:
            active[na] = i
            na += 1
    newact = np.empty(n, np.int64)
    w = np.zeros(8)
    fl = fill_to_edges(h, edge, nx, ny)
    stall = np.zeros((n, nsed), REAL)
    lost = 0.0
    most = passes + 4 * (nx + ny)
    p = 0
    while na > 0 and p < most:
        nn = 0
        for a in range(na):
            i = active[a]
            tot = 0.0
            for c in range(nsed):
                tot += mv[i, c]
            if tot <= 0:
                continue
            ix = i % nx
            iy = i // nx
            hi = h[i]
            fi = fl[i]
            # lower neighbours on the filled sea floor
            wsum = 0.0
            for k in range(8):
                w[k] = 0.0
                jx = ix + DXS[k]
                jy = iy + DYS[k]
                if 0 <= jx < nx and 0 <= jy < ny:
                    fj = fl[jy * nx + jx]
                elif edge == EXTRAPOLATE:
                    fj = ghost_height(fl, ix, iy, k, nx, ny)
                elif edge == FIXED:  # off the grid: as low as the node
                    fj = fi - RISE
                else:
                    continue
                if fj < fi:
                    w[k] = (fi - fj) / DIST[k]
                    wsum += w[k]
            deep = depth_limit > 0 and sea - hi > depth_limit
            room = max(sea - hi, 0.0)
            if wsum <= 0 and edge != CLOSED and is_edge(ix, iy, nx, ny):
                lost += tot  # an outlet on the edge: it leaves the grid
                for c in range(nsed):
                    mv[i, c] = 0.0
                continue
            if wsum <= 0 and not deep and p < most - 1:
                # the low point of a closed grid: keep what fits under the
                # sea, fill the basin up from here with the rest (below)
                place = min(tot, room)
                if tot > place:
                    f = (tot - place) / tot
                    for c in range(nsed):
                        stall[i, c] += mv[i, c] * REAL(f)
                        mv[i, c] *= REAL(1.0 - f)
                    tot = place
            elif wsum <= 0 or deep or p == most - 1:
                place = tot
            elif p < passes:
                place = min((1.0 - share) * tot, room)
            else:
                place = min(tot, room)
            if place > 0:
                f = place / tot
                for c in range(nsed):
                    x = mv[i, c] * REAL(f)
                    fresh[i, c] += x
                h[i] += place
            rest = tot - place
            if rest <= 0:
                continue
            for k in range(8):
                if w[k] <= 0:
                    continue
                g = rest / tot * w[k] / wsum
                jx = ix + DXS[k]
                jy = iy + DYS[k]
                if not (0 <= jx < nx and 0 <= jy < ny):
                    lost += tot * g
                    continue
                j = jy * nx + jx
                if edge == FIXED and is_edge(jx, jy, nx, ny):
                    lost += tot * g
                    continue
                for c in range(nsed):
                    nxt[j, c] += mv[i, c] * REAL(g)
                if not flag[j]:
                    flag[j] = 1
                    newact[nn] = j
                    nn += 1
        for a in range(na):
            i = active[a]
            for c in range(nsed):
                mv[i, c] = 0.0
        for a in range(nn):
            j = newact[a]
            flag[j] = 0
            for c in range(nsed):
                mv[j, c] = nxt[j, c]
                nxt[j, c] = 0.0
            active[a] = j
        na = nn
        p += 1
    over = 0.0
    for i in range(n):
        s = 0.0
        for c in range(nsed):
            s += stall[i, c]
        if s > 0:
            over += fill_up(h, stall, i, s, sea, nx, ny, fresh)
    return lost, over


@njit
def fill_up(h, stall, i0, vol, sea, nx, ny, fresh):
    """Lays vol (m over one cell) of the loads stall[i0] (n, nsed) as a
    flat fill rising from node i0 over its lowest connected neighbours (8
    neighbours, like water poured into a basin), raising h; above sea
    level only when the whole connected basin is full. Returns the
    thickness-cells laid above sea level"""
    n = nx * ny
    nsed = stall.shape[1]
    seen = np.zeros(n, np.uint8)
    region = np.empty(n, np.int64)
    nr = 0
    region[nr] = i0
    nr += 1
    seen[i0] = 1
    level = h[i0]
    left = vol
    part = -1  # a node the fill spills into without filling it
    pamt = 0.0
    heap = [(h[i0], np.int64(i0))]
    heap.pop()
    while True:
        i = region[nr - 1]
        ix = i % nx
        iy = i // nx
        for k in range(8):
            jx = ix + DXS[k]
            jy = iy + DYS[k]
            if 0 <= jx < nx and 0 <= jy < ny:
                j = jy * nx + jx
                if not seen[j]:
                    seen[j] = 1
                    heapq.heappush(heap, (h[j], np.int64(j)))
        if len(heap) == 0:
            level += left / nr
            break
        item = heapq.heappop(heap)
        j = item[1]
        if item[0] < level:
            # lower than the fill (the low point was raised before): the
            # fill spills into it first
            need = level - item[0]
            if left <= need:
                part = j
                pamt = left
                break
        else:
            need = (item[0] - level) * nr
            if left <= need:
                level += left / nr
                break
            level = item[0]
        left -= need
        region[nr] = j
        nr += 1
    if part >= 0:
        region[nr] = part
        nr += 1
    over = 0.0
    for a in range(nr):
        j = region[a]
        d = pamt if j == part else level - h[j]
        if d <= 0:
            continue
        f = d / vol
        for c in range(nsed):
            fresh[j, c] += stall[i0, c] * REAL(f)
        h[j] += d
        if h[j] > sea:
            over += h[j] - max(sea, h[j] - d)
    for c in range(nsed):
        stall[i0, c] = 0.0
    return over


@njit
def diffuse_fresh(h, fresh, sea, dif, duration, edge, nx, ny, cs):
    """Diffuse the new deposit fresh over the sea floor for duration (ka)
    with diffusivity dif (m2/ka); only nodes under the sea give, only lower
    nodes under the sea take; returns the thickness-cells lost"""
    n = nx * ny
    nsed = fresh.shape[1]
    area = cs * cs
    if dif <= 0 or duration <= 0:
        return 0.0
    number = dif * duration / area
    nsub = min(MAX_SUBSTEPS, max(1, int(math.ceil(4.0 * number))))
    dt = duration / nsub
    out = np.zeros(4 * n)
    tot = np.zeros(n)
    inc = np.zeros((n, nsed), REAL)
    lost = 0.0
    for sub in range(nsub):
        for i in range(n):
            s = 0.0
            for c in range(nsed):
                s += fresh[i, c]
            tot[i] = s
        for i in range(n):
            for d in range(4):
                out[4 * i + d] = 0.0
            if tot[i] <= 0 or h[i] >= sea:
                continue
            ix = i % nx
            iy = i // nx
            want = 0.0
            for d in range(4):
                jx = ix + _DX4[d]
                jy = iy + _DY4[d]
                if 0 <= jx < nx and 0 <= jy < ny:
                    hj = h[jy * nx + jx]
                elif edge == EXTRAPOLATE:
                    ox = ix - _DX4[d]
                    oy = iy - _DY4[d]
                    hj = 2.0 * h[i] - h[oy * nx + ox] if (
                        0 <= ox < nx and 0 <= oy < ny) else h[i]
                else:
                    continue
                if hj >= h[i]:
                    continue
                v = dif * (h[i] - hj) / cs * dt / cs  # thickness over a cell
                v = min(v, (h[i] - hj) / 4.0)
                out[4 * i + d] = v
                want += v
            if want > tot[i]:
                f = tot[i] / want
                for d in range(4):
                    out[4 * i + d] *= f
        for i in range(n):
            if tot[i] <= 0:
                continue
            ix = i % nx
            iy = i // nx
            gave = 0.0
            for d in range(4):
                v = out[4 * i + d]
                if v <= 0:
                    continue
                f = REAL(v / tot[i])
                jx = ix + _DX4[d]
                jy = iy + _DY4[d]
                inside = 0 <= jx < nx and 0 <= jy < ny
                j = jy * nx + jx
                if inside and not (edge == FIXED and
                                   is_edge(jx, jy, nx, ny)):
                    for c in range(nsed):
                        inc[j, c] += fresh[i, c] * f
                    h[j] += v
                else:
                    lost += v
                gave += v
            if gave > 0:
                f = REAL(1.0 - gave / tot[i])
                for c in range(nsed):
                    fresh[i, c] *= f
                h[i] -= gave
        for i in range(n):
            for c in range(nsed):
                if inc[i, c] != 0:
                    fresh[i, c] += inc[i, c]
                    inc[i, c] = 0.0
    return lost


@njit
def lay_down(fresh, sed, nlay, nsed, z):
    """Lay the new deposit into the top layer of each column"""
    n = fresh.shape[0]
    for i in range(n):
        s = 0.0
        for c in range(nsed):
            s += fresh[i, c]
        if s <= 0:
            continue
        got = col_deposit_all(sed[i, nlay[i] - 1], fresh[i], nsed)
        z[i] += got


@njit
def plunge(to_sea, q, years, h, sea, conc, density, bypass, edge, nx, ny,
           cs):
    """Move the river loads to_sea (n, nsed; m over a cell) whose
    concentration in the river water q (m3/a over years a) is conc (kg/m3)
    or more down the sea floor h; returns (thickness-cells plunged,
    thickness-cells that left the grid)"""
    n = nx * ny
    nsed = to_sea.shape[1]
    area = cs * cs
    fl = fill_to_edges(h, edge, nx, ny)
    src = to_sea.copy()  # loads as the rivers brought them
    plunged = 0.0
    lost = 0.0
    for i in range(n):
        if h[i] >= sea or q[i] <= 0:
            continue
        tot = 0.0
        for c in range(nsed):
            tot += src[i, c]
        if tot <= 0 or tot * area * density / (q[i] * years) < conc:
            continue
        # down the filled sea floor (across flats and hollows) to the
        # first reach gentler than bypass after a steeper one
        k = i
        out = False
        steep = False
        for step in range(n):
            kx = k % nx
            ky = k // nx
            best = -1
            fbest = 0.0
            for d in range(8):
                jx = kx + DXS[d]
                jy = ky + DYS[d]
                if 0 <= jx < nx and 0 <= jy < ny:
                    fj = fl[jy * nx + jx]
                elif edge == EXTRAPOLATE:
                    fj = ghost_height(fl, kx, ky, d, nx, ny)
                elif edge == FIXED:  # off the grid: as low as the node
                    fj = fl[k] - RISE
                else:
                    continue
                g = (fl[k] - fj) / DIST[d]
                if g > fbest:
                    fbest = g
                    best = d
            if best < 0:
                break
            jx = kx + DXS[best]
            jy = ky + DYS[best]
            if not (0 <= jx < nx and 0 <= jy < ny) or (
                    edge == FIXED and is_edge(jx, jy, nx, ny)):
                out = True
                break
            j = jy * nx + jx
            sl = (h[k] - h[j]) / (DIST[best] * cs)
            if sl > bypass:
                steep = True
            elif steep:
                break
            k = j
        if k == i and not out:
            continue
        plunged += tot
        for c in range(nsed):
            to_sea[i, c] -= src[i, c]
            if not out:
                to_sea[k, c] += src[i, c]
        if out:
            lost += tot
    return plunged, lost
