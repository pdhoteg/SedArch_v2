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
"""Sheet flow and stream-power erosion: overland flow over the land surface,
the sediment it erodes and deposits, and the plume where it reaches the sea.

The water runs from the sources down the land surface, split among the
lower of the 8 neighbours by slope (sheet flow), or all of it down the
steepest one over the surface with its depressions filled (stream power).
It can carry sed_factor * discharge * slope * time (m3) of its most mobile
grain: it erodes where it carries less and deposits, the least mobile
grains first, where it carries more (core/exchange.py). Sheet flow sorts
the bed it erodes; stream power cuts the bed as it lies, limited also by
the incision k Q^m S^n, solved implicitly down the flow paths. Where the flow
reaches the sea, coarse grains fill the water next to the entry up to sea
level and fine grains spread as a plume that thins with distance
(plume_length for the finest grain, shorter for faster-settling ones;
Ferguson and Church 2004 settling velocities).
"""

from __future__ import annotations

import heapq
import math

import numpy as np

from .._jit import njit
from ..core.exchange import (BALANCE, STEP, capacity_filled, copy_mobility,
                             cut_column, erode_column, settle_column)
from ..core.strata import deposit_thickness, lay_column
from ..numerics import REAL

MANNING = 0.03  # Manning's n of the flow (ASSUMED), for its depth: the
# default of [[sheet_flow]] manning
MIN_SLOPE = 1.0e-4  # for the flow depth on flat ground
MAX_THICK_INCREMENT = 0.25  # m eroded or deposited per increment, at most
MAX_STREAM_INCREMENT = 1.0  # the same for stream power
MAX_INCREMENTS = 500
FILL_RADIUS = 30  # cells searched around an entry
PLUME_REACH = 4.0  # plume window in plume lengths
SECONDS_PER_YEAR = 365.25 * 86400.0

# Neighbours: W, E, S, N, SW, SE, NW, NE
_DX = np.array([-1, 1, 0, 0, -1, 1, -1, 1], np.int64)
_DY = np.array([0, 0, -1, 1, -1, -1, 1, 1], np.int64)


def _fill_offsets():
    r = FILL_RADIUS
    side = 2 * r + 1
    offs = sorted((dx * dx + dy * dy, (dy + r) * side + dx + r)
                  for dy in range(-r, r + 1) for dx in range(-r, r + 1)
                  if dx * dx + dy * dy <= r * r)
    offx = np.array([o[1] % side - r for o in offs], np.int64)
    offy = np.array([o[1] // side - r for o in offs], np.int64)
    return offx, offy


_OFFX, _OFFY = _fill_offsets()


def settling_velocity(diam):
    """Settling velocity (m/s) of a grain of diameter diam (mm) in water
    (Ferguson and Church 2004, natural grains)"""
    r, g, nu, c1, c2 = 1.65, 9.81, 1.0e-6, 18.0, 1.0
    d = float(REAL(diam)) * 1.0e-3
    if d <= 0:
        return REAL(0.0)
    return REAL(r * g * d * d / (c1 * nu + math.sqrt(0.75 * c2 * r * g * d *
                                                     d * d)))


def sheet_flow_sources(groups, time, nx, ny):
    """Source discharge (m3/s) of all groups at the given time"""
    src = np.zeros((nx, ny), REAL)
    for grp in groups:
        if grp.factor <= 0 or grp.map is None or grp.map.shape != (nx, ny):
            continue
        mult = REAL(grp.factor)
        if grp.time_curve is not None and len(grp.time_curve):
            mult = REAL(mult * grp.time_curve(time, 1.0))
        src = (src + (grp.map.astype(REAL) * mult)).astype(REAL)
    return src


# ---------------------------------------------------------------------------
# Kernels; every grid is flat, i = iy * nx + ix

@njit
def _fill_depressions(top, sealevel, edges, nx, ny, dxs, dys):
    """The surface with its depressions filled to their spill level
    (priority flood from the sea, or from the grid edges), rising by 1e-3 m
    per node across a lake"""
    rise = REAL(1.0e-3)
    filled = top.copy()
    n = nx * ny
    done = np.zeros(n, np.uint8)
    heap = [(top[0], np.int64(0))]
    heap.pop()
    for iy in range(ny):
        for ix in range(nx):
            i = iy * nx + ix
            if top[i] < sealevel or (edges and (ix == 0 or iy == 0 or
                                                ix == nx - 1 or
                                                iy == ny - 1)):
                done[i] = 1
                heapq.heappush(heap, (top[i], np.int64(i)))
    while len(heap) > 0:
        item = heapq.heappop(heap)
        i = item[1]
        ix = i % nx
        iy = i // nx
        for k in range(8):
            jx = ix + dxs[k]
            jy = iy + dys[k]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            j = jy * nx + jx
            if done[j]:
                continue
            done[j] = 1
            v = filled[i] + rise
            filled[j] = top[j] if top[j] >= v else v
            heapq.heappush(heap, (filled[j], np.int64(j)))
    return filled


@njit
def _route(top0, sealevel, src, cellside, steepest, nx, ny, dxs, dys, dist,
           q, slope, recv, frac, land, z, ln):
    """Water routing over the land; returns the land nodes, highest first
    (q, slope, recv, frac, land and, if steepest, z and ln are filled)"""
    zero = REAL(0.0)
    two = REAL(2.0)
    n = nx * ny
    edges = (not steepest) or top0.min() >= sealevel
    if steepest:
        top = _fill_depressions(top0, sealevel, edges, nx, ny, dxs, dys)
        for i in range(n):
            z[i] = top[i]
            ln[i] = cellside
    else:
        top = top0
    nland = 0
    for i in range(n):
        land[i] = 0
        if top[i] >= sealevel:
            land[i] = 1
            nland += 1
    idx = np.empty(nland, np.int64)
    vals = np.empty(nland, top.dtype)
    k = 0
    for i in range(n):
        if land[i]:
            idx[k] = i
            vals[k] = -top[i]
            k += 1
    order = idx[np.argsort(vals, kind='mergesort')]
    for i in range(n):
        q[i] = zero
        slope[i] = zero
        if top[i] >= sealevel and src[i] > 0:
            q[i] = src[i]
    for i in range(8 * n):
        recv[i] = -2
        frac[i] = zero
    s = np.zeros(8, top.dtype)
    for i in order:
        ix = i % nx
        iy = i // nx
        zc = top[i]
        ssum = zero
        s2sum = zero
        for k in range(8):
            s[k] = zero
            jx = ix + dxs[k]
            jy = iy + dys[k]
            if jx >= 0 and jx < nx and jy >= 0 and jy < ny:
                j = jy * nx + jx
                zj = top[j]
            elif not edges:
                continue
            else:  # off the grid: the slope goes on as on the other side
                j = -1
                ox = ix - dxs[k]
                oy = iy - dys[k]
                if ox >= 0 and ox < nx and oy >= 0 and oy < ny:
                    zj = two * zc - top[oy * nx + ox]
                else:
                    zj = zc
            if zj < zc:
                s[k] = (zc - zj) / (dist[k] * cellside)
                recv[8 * i + k] = j
                ssum = ssum + s[k]
                s2sum = s2sum + s[k] * s[k]
        if ssum <= 0:  # a pit: the water stays
            continue
        if steepest:  # all down the steepest neighbour
            kmax = 0
            for k in range(1, 8):
                if s[k] > s[kmax]:
                    kmax = k
            for k in range(8):
                if k != kmax:
                    s[k] = zero
            ssum = s[kmax]
            s2sum = ssum * ssum
            ln[i] = dist[kmax] * cellside
        slope[i] = s2sum / ssum
        qi = q[i]
        for k in range(8):
            if s[k] <= 0:
                continue
            f = s[k] / ssum
            frac[8 * i + k] = f
            j = recv[8 * i + k]
            if j >= 0 and land[j]:
                q[j] = q[j] + qi * f
    return order


@njit
def _implicit(h0, hr, f, n):
    """h with h - h0 + f (h - hr)^n = 0, by Newton from the old height"""
    if n == 1:
        return (h0 + f * hr) / (1.0 + f)
    h = h0
    for _ in range(20):
        d = max(h - hr, 0.0)
        g = h - h0 + f * math.pow(d, n)
        dg = 1.0 + f * n * (math.pow(d, n - 1.0) if d > 0 else 0.0)
        hn = max(hr, h - g / dg)
        if abs(hn - h) < 1.0e-6:
            break
        h = hn
    return h


@njit
def _stream_incision(order, q, slope, recv, frac, land, z, ln, cover, k, m,
                     n, sed_k, rock_k, dt, e):
    """Incision (m) of each node in dt (ka) by the stream-power law, solved
    implicitly from the outlets up: h - h0 + F (h - hr)^n = 0,
    F = k dt q^m / L^n (times sed_k on deposits, rock_k on the bare rock).
    cover: deposit thickness (m). Where the step cuts through the deposits,
    they are cut first (sed_k), then the rock at its own rate (rock_k) in the
    time that is left"""
    for i in range(e.size):
        e[i] = REAL(0.0)
    kd = np.float64(k)
    md = np.float64(m)
    nd = np.float64(n)
    for io in range(order.size - 1, -1, -1):
        i = order[io]
        if slope[i] <= 0:
            continue
        j = -2
        for kk in range(8):
            if frac[8 * i + kk] > 0:
                j = recv[8 * i + kk]
        h0 = np.float64(z[i])
        hr = h0 - np.float64(slope[i]) * np.float64(ln[i])
        if j >= 0 and land[j]:
            hr -= np.float64(e[j])
        base = kd * np.float64(dt) * math.pow(np.float64(q[i]), md) / \
            math.pow(np.float64(ln[i]), nd)
        cov = np.float64(cover[i])
        f = base * np.float64(sed_k if cov > 0 else rock_k[i])
        cut = max(0.0, h0 - _implicit(h0, hr, f, nd))
        if cov > 0 and cut > cov and rock_k[i] != sed_k:
            # tau: share of the step it takes to cut the deposits
            drop = h0 - cov - hr
            if drop > 0:
                tau = min(1.0, cov / (f * math.pow(drop, nd)))
                h = _implicit(h0 - cov, hr,
                              base * np.float64(rock_k[i]) * (1.0 - tau), nd)
                cut = cov + max(0.0, h0 - cov - h)
        e[i] = REAL(cut)


@njit
def _overland(top, store, count, rock, mob, mixing, nx, ny, cellside, duration,
              sealevel, src, sed_factor, plume, coarse, use_law, k, m, n,
              sed_k, rock_k, dxs, dys, dist, offx, offy, discharge,
              depth, most, keep_slope, lost_each, no_room, manning):
    zero = REAL(0.0)
    npts = nx * ny
    nsed = store.shape[2]
    cellarea = np.float64(cellside) * np.float64(cellside)
    fcellarea = REAL(cellarea)
    lost = 0.0
    to_sea = 0.0
    q = np.zeros(npts, top.dtype)
    slope = np.zeros(npts, top.dtype)
    recv = np.zeros(8 * npts, np.int64)
    frac = np.zeros(8 * npts, top.dtype)
    land = np.zeros(npts, np.uint8)
    z = np.zeros(npts, top.dtype)
    ln = np.zeros(npts, top.dtype)
    e = np.zeros(npts, top.dtype)
    cover = np.zeros(npts)  # deposits on the basement (m)

    # Number of increments from the largest capacity at the start
    order = _route(top, sealevel, src, cellside, use_law, nx, ny, dxs, dys,
                   dist, q, slope, recv, frac, land, z, ln)
    capmax = zero
    if not use_law:
        for i in order:
            v = q[i] * slope[i]
            if capmax < v:
                capmax = v
        capmax = capmax * (sed_factor * duration / fcellarea)
    else:
        for i in range(npts):
            cover[i] = deposit_thickness(store[i], count)
        _stream_incision(order, q, slope, recv, frac, land, z, ln, cover, k,
                         m, n, sed_k, rock_k, duration, e)
        for i in order:
            v = q[i] * slope[i] * sed_factor * duration / fcellarea
            if e[i] < v:
                v = e[i]
            if capmax < v:
                capmax = v
    maxinc = REAL(MAX_STREAM_INCREMENT) if use_law else \
        REAL(MAX_THICK_INCREMENT)
    c = np.ceil(capmax / maxinc)
    nsteps = most if c > most else int(c)
    nsteps = min(max(nsteps, 1), most)
    dt = duration / REAL(nsteps)
    # m of the reference grain
    capcoeff = np.float64(sed_factor * dt / fcellarea) / mob.max()
    work = np.zeros((4, nsed))

    loads = np.zeros((npts, nsed), top.dtype)
    fines = np.zeros((npts, nsed), top.dtype)  # fine load into the sea
    part = np.zeros(nsed, top.dtype)
    coarsepart = np.zeros(nsed, top.dtype)
    incision = np.zeros(npts, top.dtype)

    for inct in range(nsteps):
        if inct > 0:
            order = _route(top, sealevel, src, cellside, use_law, nx, ny,
                           dxs, dys, dist, q, slope, recv, frac, land, z, ln)
        if use_law:
            for i in range(npts):  # the deposits as they lie now
                cover[i] = deposit_thickness(store[i], count)
            _stream_incision(order, q, slope, recv, frac, land, z, ln, cover,
                             k, m, n, sed_k, rock_k, dt, incision)
        loads[:, :] = zero
        for i in order:
            load = loads[i]
            lay = store[i]
            if slope[i] <= 0:  # a pit: all of the load stays
                top[i] = top[i] + lay_column(lay, count, load)
                continue
            # Erode up to the capacity, or deposit what is above it
            capacity_eq = capcoeff * q[i] * slope[i]
            load_eq = capacity_filled(load, mob)
            if load_eq > capacity_eq:
                most_dep = maxinc
                if keep_slope:
                    # never above the lowest higher neighbour (so above
                    # none of the nodes the water comes from): half the
                    # rise to it at most; the rest goes on
                    ix_ = i % nx
                    iy_ = i // nx
                    for kk in range(8):
                        jx_ = ix_ + dxs[kk]
                        jy_ = iy_ + dys[kk]
                        if jx_ < 0 or jx_ >= nx or jy_ < 0 or jy_ >= ny:
                            continue
                        rise = top[jy_ * nx + jx_] - top[i]
                        if rise > zero and REAL(0.5) * rise < most_dep:
                            most_dep = REAL(0.5) * rise
                top[i] = top[i] + settle_column(
                    lay, count, load, mob, capacity_eq, most_dep, work)
                if load_eq == math.inf:  # grains that cannot move: settled
                    load_eq = capacity_filled(load, mob)
            if capacity_eq - load_eq > BALANCE * capacity_eq:
                limit = maxinc
                if use_law and incision[i] < limit:
                    limit = incision[i]
                if keep_slope:
                    # never below the lowest receiver: half the drop to it
                    # at most, so the cell does not become a pit that
                    # holds the water and the load
                    for kk in range(8):
                        if frac[8 * i + kk] <= 0:
                            continue
                        j = recv[8 * i + kk]
                        if j < 0:
                            continue
                        drop = REAL(0.5) * (top[i] - top[j])
                        if drop < limit:
                            limit = drop if drop > zero else zero
                if limit > 0:
                    if use_law:  # incision takes the bed as it lies
                        cut = cut_column(lay, count, rock[i], load, mob,
                                         capacity_eq - load_eq, limit)
                    else:
                        cut = erode_column(lay, count, rock[i], load, mob,
                                           capacity_eq - load_eq, mixing,
                                           limit, STEP, work)
                    top[i] = top[i] - cut
            if load.sum() <= 0:
                continue
            # Pass on to the lower neighbours
            for kk in range(8):
                f = frac[8 * i + kk]
                if f <= 0:
                    continue
                j = recv[8 * i + kk]
                for s_ in range(nsed):
                    part[s_] = load[s_] * f
                if j < 0:  # over the edge
                    for s_ in range(nsed):
                        lost += np.float64(part[s_]) * cellarea
                        lost_each[s_] += np.float64(part[s_]) * cellarea
                    continue
                if land[j]:  # land, further down
                    for s_ in range(nsed):
                        loads[j, s_] = loads[j, s_] + part[s_]
                    continue
                # Into the sea: coarse grains fill the water around the
                # entry up to sea level, fine ones are kept for the plume
                coarsesum = zero
                for s_ in range(nsed):
                    to_sea += np.float64(part[s_]) * cellarea
                    coarsepart[s_] = part[s_] if coarse[s_] else zero
                    coarsesum = coarsesum + coarsepart[s_]
                    if not coarse[s_]:
                        fines[j, s_] = fines[j, s_] + part[s_]
                if coarsesum <= 0:
                    continue
                jx = j % nx
                jy = j // nx
                for io in range(offx.size):
                    if not coarsesum > 0:
                        break
                    kx = jx + offx[io]
                    ky = jy + offy[io]
                    if kx < 0 or kx >= nx or ky < 0 or ky >= ny:
                        continue
                    kk2 = ky * nx + kx
                    room = sealevel - top[kk2]
                    if room <= 0:
                        continue
                    put = room if room < coarsesum else coarsesum
                    ff = put / coarsesum
                    for s_ in range(nsed):
                        part[s_] = coarsepart[s_] * ff
                    for s_ in range(nsed):
                        coarsepart[s_] = coarsepart[s_] - part[s_]
                    coarsesum = coarsesum - put
                    top[kk2] = top[kk2] + lay_column(
                        store[kk2], count, part)
                if coarsesum > 0:  # no room left near the entry
                    for s_ in range(nsed):
                        lost += np.float64(coarsepart[s_]) * cellarea
                        lost_each[s_] += np.float64(coarsepart[s_]) * \
                            cellarea
                        no_room[s_] += np.float64(coarsepart[s_]) * cellarea
        if inct == nsteps - 1:
            for i in order:
                discharge[i] = q[i]
                if q[i] > 0:
                    s = slope[i]
                    if s < REAL(MIN_SLOPE):
                        s = REAL(MIN_SLOPE)
                    v = REAL(manning) * q[i] / cellside / np.sqrt(s)
                    depth[i] = REAL(math.pow(np.float64(v), 0.6))

    # The plume: the fine load of the step spreads from each entry over the
    # sea, thinning with distance; its share beyond the grid edge is lost
    wet = np.zeros(npts, np.uint8)
    for i in range(npts):
        wet[i] = 1 if top[i] < sealevel else 0
    added = np.zeros((npts, nsed))  # fines laid on each node
    excess = np.zeros((npts, nsed))  # fines that do not fit under the sea
    for s_ in range(nsed):
        if coarse[s_]:
            continue
        lcells = plume[s_] / cellside
        rad = int(np.ceil(REAL(PLUME_REACH) * lcells))
        rad = min(rad, max(nx, ny))
        side = 2 * rad + 1
        kern = np.zeros(side * side, top.dtype)
        for dy in range(-rad, rad + 1):
            for dx in range(-rad, rad + 1):
                kern[(dy + rad) * side + dx + rad] = REAL(math.exp(
                    -math.sqrt(np.float64(dx * dx + dy * dy)) /
                    np.float64(lcells)))
        for j in range(npts):
            amount = fines[j, s_]
            if amount <= 0:
                continue
            jx = j % nx
            jy = j // nx
            wsum = 0.0
            off = 0.0
            for dy in range(-rad, rad + 1):
                ky = jy + dy
                for dx in range(-rad, rad + 1):
                    kx = jx + dx
                    w = kern[(dy + rad) * side + dx + rad]
                    if kx < 0 or kx >= nx or ky < 0 or ky >= ny:
                        off += np.float64(w)
                    elif wet[ky * nx + kx]:
                        wsum += np.float64(w)
            if wsum + off <= 0:  # the sea around the entry is full
                excess[j, s_] += np.float64(amount)
                continue
            lost += np.float64(amount) * off / (wsum + off) * cellarea
            lost_each[s_] += np.float64(amount) * off / (wsum + off) * \
                cellarea
            if wsum <= 0:
                continue
            scale = REAL(np.float64(amount) / (wsum + off))
            for dy in range(-rad, rad + 1):
                ky = jy + dy
                if ky < 0 or ky >= ny:
                    continue
                for dx in range(-rad, rad + 1):
                    kx = jx + dx
                    if kx < 0 or kx >= nx or not wet[ky * nx + kx]:
                        continue
                    th = kern[(dy + rad) * side + dx + rad] * scale
                    kk2 = ky * nx + kx
                    store[kk2, count - 1, s_] = \
                        store[kk2, count - 1, s_] + th
                    top[kk2] = top[kk2] + th
                    added[kk2, s_] += np.float64(th)

    # The fines stop at sea level. What is above it goes, with its own
    # make-up, to the nearest nodes with room, as the coarse grains do
    part64 = np.zeros(nsed)
    for i in range(npts):
        if not (wet[i] and top[i] > sealevel):
            continue
        total = 0.0
        for s_ in range(nsed):
            total += added[i, s_]
        if not total > 0:
            continue
        share = min(1.0, np.float64(top[i] - sealevel) / total)
        for s_ in range(nsed):
            x = min(added[i, s_] * share,
                    np.float64(store[i, count - 1, s_]))
            store[i, count - 1, s_] = store[i, count - 1, s_] - x
            excess[i, s_] += x
        top[i] = sealevel
    for i in range(npts):
        total = 0.0
        for s_ in range(nsed):
            total += excess[i, s_]
        if not total > 0:
            continue
        ix = i % nx
        iy = i // nx
        for io in range(offx.size):
            kx = ix + offx[io]
            ky = iy + offy[io]
            if kx < 0 or kx >= nx or ky < 0 or ky >= ny:
                continue
            kk2 = ky * nx + kx
            room = np.float64(sealevel - top[kk2])
            if room <= 0:
                continue
            ff = min(1.0, room / total)
            for s_ in range(nsed):
                part64[s_] = excess[i, s_] * ff
                excess[i, s_] -= part64[s_]
                part[s_] = part64[s_]
            top[kk2] = top[kk2] + lay_column(store[kk2], count, part)
            if ff >= 1.0:
                total = 0.0
                break
            total -= room
        if total > 0:
            for s_ in range(nsed):
                lost += excess[i, s_] * cellarea
                lost_each[s_] += excess[i, s_] * cellarea
                no_room[s_] += excess[i, s_] * cellarea

    return lost, to_sea, nsteps, np.float64(c)


# ---------------------------------------------------------------------------

def move_by_overland_flow(top, strata, cellside, timebeg, timeend,
                          sealevel, diameters, src, sed_factor, plume_length,
                          mobility, mixing_depth,
                          law=None, rock_k=None, st=None, most=None,
                          keep_slope=False, lost_each=None, no_room=None,
                          manning=MANNING):
    """The flow from the source discharge src (m3/s per node); law: stream
    power settings (k, m, n, sed_k) or None; mobility: of each sediment;
    mixing_depth: mixing layer of the sheet flow (m); rock_k: erodibility of
    the bare rock at each node / k (bedrock units; None: 1); st: the record
    of the explicit schemes (model/stability.py; None: not recorded); most:
    the largest number of increments (None: MAX_INCREMENTS); keep_slope: an
    increment never erodes a node more than half its drop to its lowest
    receiver (no pits cut by the flow); lost_each: an array, one value per
    sediment, to which the volume (m3) of each that leaves the grid is
    added (None: not kept); no_room: the same for the volume that found no
    room under the sea near where it came in (it has left the model and is
    part of lost and lost_each too); manning: Manning's n, for the depth of
    the flow only. top and strata are changed; returns
    (discharge, depth, lost, to_sea)"""
    nx, ny = top.shape
    discharge = np.zeros(nx * ny, REAL)
    depth = np.zeros(nx * ny, REAL)
    duration = REAL(REAL(timeend) - REAL(timebeg))
    shape = (nx, ny)
    if duration <= 0 or not src.max() > 0:
        return (discharge.reshape(shape, order='F'),
                depth.reshape(shape, order='F'), 0.0, 0.0)
    nsed = strata.nsed
    cellside = REAL(cellside)
    plume_length = REAL(plume_length)
    ws = [settling_velocity(diameters[i] if i < len(diameters) else 1.0)
          for i in range(nsed)]
    wmin = REAL(0.0)
    for i, w in enumerate(ws):
        wmin = w if (i == 0 or w < wmin) else wmin
    plume = np.zeros(nsed, REAL)
    coarse = np.zeros(nsed, np.bool_)
    for i, w in enumerate(ws):
        plume[i] = plume_length * wmin / w if w > 0 else plume_length
        coarse[i] = plume[i] < REAL(2.0) * cellside
    tf = np.ascontiguousarray(top.ravel(order='F'), REAL)
    sf = np.ascontiguousarray(src.ravel(order='F'), REAL)
    use_law = law is not None
    k = REAL(law.k) if use_law else REAL(0.0)
    m = REAL(law.m) if use_law else REAL(0.0)
    n = REAL(law.n) if use_law else REAL(1.0)
    sed_k = REAL(law.sed_k) if use_law else REAL(1.0)
    if use_law and rock_k is not None and rock_k.size == top.size:
        rk = np.ascontiguousarray(rock_k.ravel(order='F'), REAL)
    else:
        rk = np.ones(nx * ny, REAL)
    dist = np.array([1, 1, 1, 1, 1.41421356, 1.41421356, 1.41421356,
                     1.41421356], REAL)
    if most is None:
        most = st.cap(MAX_INCREMENTS) if st is not None else MAX_INCREMENTS
    lost, to_sea, nsteps, need = _overland(
        tf, strata.store, strata.count, strata.basement,
        copy_mobility(mobility, nsed, strata.ncopy), float(mixing_depth),
        nx, ny, cellside, duration, REAL(sealevel), sf, REAL(sed_factor),
        plume, coarse, use_law, k, m, n, sed_k, rk, _DX, _DY, dist,
        _OFFX, _OFFY, discharge, depth, int(most), bool(keep_slope),
        np.zeros(nsed) if lost_each is None else lost_each,
        np.zeros(nsed) if no_room is None else no_room, float(manning))
    if st is not None:
        st.record(5 if use_law else 4, nsteps, 0, 0, need)  # stability.py
    top[...] = tf.reshape(shape, order='F')
    return (discharge.reshape(shape, order='F'),
            depth.reshape(shape, order='F'), lost, to_sea)


def move_by_sheet_flow(top, strata, cellside, timebeg, timeend, sealevel,
                       diameters, groups, sed_factor, plume_length, mobility,
                       mixing_depth, st=None, lost_each=None, no_room=None,
                       manning=MANNING):
    """Sheet flow from the source maps of the groups; returns (discharge,
    depth, lost, to_sea); lost_each: see move_by_overland_flow"""
    nx, ny = top.shape
    time = REAL(REAL(REAL(timebeg) + REAL(timeend)) / REAL(2.0))
    src = sheet_flow_sources(groups, time, nx, ny)
    return move_by_overland_flow(top, strata, cellside, timebeg, timeend,
                                 sealevel, diameters, src, sed_factor,
                                 plume_length, mobility, mixing_depth, st=st,
                                 lost_each=lost_each, no_room=no_room,
                                 manning=manning)


@njit
def _orographic_rain(top, src, cs, q, sea, grad, windward, wx, wy):
    nx, ny = top.shape
    for iy in range(ny):
        for ix in range(nx):
            if src[ix, iy] == 0:
                continue
            x0, x1 = max(ix - 1, 0), min(ix + 1, nx - 1)
            y0, y1 = max(iy - 1, 0), min(iy + 1, ny - 1)
            sx = 0.0
            if x1 > x0:
                sx = (np.float64(top[x1, iy]) - np.float64(top[x0, iy])) / \
                    ((x1 - x0) * cs)
            sy = 0.0
            if y1 > y0:
                sy = (np.float64(top[ix, y1]) - np.float64(top[ix, y0])) / \
                    ((y1 - y0) * cs)
            h = np.float64(top[ix, iy]) - sea
            f = max(0.0, 1.0 + grad * h / 1000.0) * \
                max(0.0, 1.0 + windward * (sx * wx + sy * wy))
            src[ix, iy] = q * f


def erode_by_stream_power(top, strata, cellside, timebeg, timeend, sealevel,
                          diameters, sp, mobility, rock_k=None, st=None,
                          lost_each=None, no_room=None):
    """Stream-power erosion of the land (sp: StreamPowerSettings; rock_k:
    erodibility factor of the bare rock, None: 1); returns (discharge, lost,
    to_sea)"""
    q = float(REAL(sp.runoff)) / SECONDS_PER_YEAR * float(REAL(cellside)) * \
        float(REAL(cellside))
    src = np.where(top >= REAL(sealevel), REAL(q), REAL(0.0)).astype(REAL)
    if float(sp.rain_gradient) != 0 or float(sp.windward) != 0:
        # Orographic rain: more with height and on slopes facing the wind
        az = float(sp.wind_azimuth) * math.pi / 180.0
        wx, wy = -math.sin(az), -math.cos(az)  # Direction blown to
        _orographic_rain(top, src, np.float64(cellside), np.float64(q),
                         np.float64(sealevel), np.float64(sp.rain_gradient),
                         np.float64(sp.windward), wx, wy)
    discharge, _, lost, to_sea = move_by_overland_flow(
        top, strata, cellside, timebeg, timeend, sealevel, diameters, src,
        sp.transport, sp.plume_length, mobility, 0.0, sp, rock_k, st,
        lost_each=lost_each, no_room=no_room)
    return discharge, lost, to_sea
