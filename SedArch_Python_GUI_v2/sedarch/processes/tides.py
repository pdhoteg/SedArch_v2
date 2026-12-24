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
"""Tides ([tide]): tidal currents from the tidal prism, erosion where they are
fast, and settling of the load where the water is quiet.

Around the mean sea level the water rises and falls by range (m) every
period (h). Each node under high water stores a prism, the water it takes
between low and high water (cell area times the part of the range above
the ground). The prism drains to the open sea (nodes deeper than open_depth
below the mean sea level, or else the wet nodes on the grid edges) along
the paths of a priority flood from the open sea: each node passes its
water to the neighbours flooded before it, in proportion to their depth, so
the flow gathers in the channels; the open sea takes it in (no currents are
modelled there). The flow through a node is the prism of all the nodes
behind it over half a period, shared with its wet neighbours in four passes
(a channel is wider than one node: lateral exchange across it); its peak
velocity, pi/2 times the mean over the cross-section (cell side times the
mean water depth), at most the critical velocity sqrt(g h) (tidal flow is
subcritical), is TIDE_VELOCITY_MAP (m/s).

Where the velocity u is above the critical velocity uc of a sediment its
grains are eroded at factor * f * (u^2/uc^2 - 1) m/ka, f the fraction of
the sediment in the top layer, but not below the depth at which the peak
flow would just reach uc (the channel comes to fit the prism it carries:
the prism - cross-section relation of tidal inlets). The load is spread
over the wet nodes (a diffusion over the tidal excursion, excursion m per
half period) and settles where u is below uc, faster for faster-settling
grains: sand stays near the channels, mud reaches the tidal flats, which
build up to high water. The range is multiplied by time_curve. Nothing
crosses the grid edges; mass is kept.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .._jit import njit
from ..core.strata import (lay_column, take_sediments_column,
                           top_fractions_column)
from ..numerics import REAL
from .sheet_flow import settling_velocity

MAX_PASSES = 2000  # Spreading passes of the load, at most
TINY_LOAD = 1.0e-7  # Load (m) below which it is laid down
MIN_DEPTH = 0.1  # Smallest mean water depth (m)
SHARE_PASSES = 4  # Passes of lateral sharing of the flow
GRAVITY = 9.81  # m/s2
_DX = np.array([1, -1, 0, 0], np.int64)
_DY = np.array([0, 0, 1, -1], np.int64)


def tides_on(d) -> bool:
    return d.range > 0


@dataclass
class TideTotals:
    eroded: float = 0.0  # Volume taken up by the currents (m3)


# Priority queue of nodes: lower level first, then lower index

@njit
def _before(la, na, lb, nb):
    return la < lb or (la == lb and na < nb)


@njit
def heap_push(lev, nod, size, level, node):
    k = size
    lev[k] = level
    nod[k] = node
    while k > 0:
        p = (k - 1) // 2
        if not _before(lev[k], nod[k], lev[p], nod[p]):
            break
        lev[k], lev[p] = lev[p], lev[k]
        nod[k], nod[p] = nod[p], nod[k]
        k = p
    return size + 1


@njit
def heap_pop(lev, nod, size):
    """(level, node, new size) of the first item"""
    level, node = lev[0], nod[0]
    size -= 1
    lev[0] = lev[size]
    nod[0] = nod[size]
    k = 0
    while True:
        a = 2 * k + 1
        if a >= size:
            break
        b = a + 1
        c = a
        if b < size and _before(lev[b], nod[b], lev[a], nod[a]):
            c = b
        if not _before(lev[c], nod[c], lev[k], nod[k]):
            break
        lev[k], lev[c] = lev[c], lev[k]
        nod[k], nod[c] = nod[c], nod[k]
        k = c
    return level, node, size


@njit
def _tides(top, store, count, rock, cs, duration, sealevel, rng, factor,
           ucrit_sed, ws_sed, period, open_depth, excursion, velocity, dx,
           dy, most):
    nx, ny = top.shape
    n = nx * ny
    nsed = store.shape[2]
    flat = np.empty(n, REAL)
    for i in range(n):
        flat[i] = top[i % nx, i // nx]
    hw = REAL(sealevel + REAL(0.5) * rng)
    lw = REAL(sealevel - REAL(0.5) * rng)
    openz = REAL(sealevel - open_depth)
    area = cs * cs
    half = np.float64(period) * 3600.0 / 2.0  # Half period (s)

    # Prism of each wet node; the open sea has none
    prism = np.zeros(n)
    flow = np.zeros(n)
    rank = np.full(n, -1, np.int64)
    order = np.empty(n, np.int64)
    norder = 0
    seen = np.zeros(n, np.bool_)
    sea = np.zeros(n, np.bool_)
    lev = np.empty(n, REAL)
    nod = np.empty(n, np.int64)
    size = 0
    for i in range(n):
        z = flat[i]
        if z >= hw:
            continue
        if z < openz:
            size = heap_push(lev, nod, size, z, i)
            seen[i] = True
            sea[i] = True
        else:
            prism[i] = area * np.float64(REAL(hw - (z if z > lw else lw)))
    if size == 0:  # No open sea: the wet nodes on the edges
        for i in range(n):
            ix, iy = i % nx, i // nx
            if flat[i] < hw and (ix == 0 or iy == 0 or ix == nx - 1 or
                                 iy == ny - 1):
                size = heap_push(lev, nod, size, flat[i], i)
                seen[i] = True
                sea[i] = True
    while size > 0:
        level, node, size = heap_pop(lev, nod, size)
        rank[node] = norder
        order[norder] = node
        norder += 1
        ix, iy = node % nx, node // nx
        for d in range(4):
            jx, jy = ix + dx[d], iy + dy[d]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            j = jy * nx + jx
            if seen[j] or flat[j] >= hw:
                continue
            seen[j] = True
            size = heap_push(lev, nod, size,
                             flat[j] if flat[j] > level else level, j)
    order = order[:norder]
    # Mean water depth over the tide
    depth = np.zeros(n, REAL)
    for i in order:
        z = flat[i]
        h = REAL(REAL(0.5) * REAL(hw - (z if z > lw else lw)) +
                 (REAL(lw - z) if z < lw else REAL(0.0)))
        depth[i] = REAL(MIN_DEPTH) if h < REAL(MIN_DEPTH) else h
    # Drain the prisms back along the flood order: each node sends its flow
    # to the neighbours flooded before it, in proportion to their depth;
    # the open sea takes it in
    nb = np.empty(4, np.int64)
    w = np.empty(4)
    for k in range(norder - 1, -1, -1):
        i = order[k]
        if sea[i]:
            continue
        flow[i] += prism[i]
        ix, iy = i % nx, i // nx
        m = 0
        wsum = 0.0
        for d in range(4):
            jx, jy = ix + dx[d], iy + dy[d]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            j = jy * nx + jx
            if rank[j] < 0 or rank[j] >= rank[i]:
                continue
            nb[m] = j
            w[m] = np.float64(depth[j])
            wsum += w[m]
            m += 1
        for q in range(m):
            flow[nb[q]] += flow[i] * (w[q] / wsum)
    # The flow shares itself with the wet neighbours across the channel
    for npass in range(SHARE_PASSES):
        spread = flow.copy()
        for i in order:
            if sea[i]:
                continue
            ix, iy = i % nx, i // nx
            for d in range(4):
                jx, jy = ix + dx[d], iy + dy[d]
                if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                    continue
                j = jy * nx + jx
                if rank[j] < 0 or sea[j]:
                    continue
                spread[i] += 0.2 * (flow[j] - flow[i])
        flow = spread
    # Peak velocity over the mean depth of the cross-section (at most the
    # critical velocity sqrt(g h): tidal flow is subcritical)
    vel = np.zeros(n, REAL)
    for i in order:
        if sea[i]:
            continue  # No currents modelled in the open sea
        hd = np.float64(depth[i])
        ud = math.pi / 2 * flow[i] / half / (cs * hd)
        ucrit = math.sqrt(GRAVITY * hd)
        vel[i] = REAL(ud if ud < ucrit else ucrit)
    for i in range(n):
        velocity[i % nx, i // nx] = vel[i]

    # Erosion where the current is above the critical velocity, down to the
    # depth at which the flow would just reach it
    load = np.zeros((nsed, n), REAL)
    want = np.zeros(nsed, REAL)
    frac = np.zeros(nsed)  # Of the topmost layer with sediment
    taken = np.zeros(nsed, REAL)
    lag = np.zeros(nsed, REAL)  # Of the basement, not taken
    eroded = 0.0
    anything = False
    for i in order:
        u = vel[i]
        if sea[i] or not u > 0:
            continue
        top_fractions_column(store[i], count, rock[i], frac)
        qpeak = math.pi / 2 * flow[i] / half / cs  # Peak flow per metre
        total = REAL(0.0)
        room = REAL(0.0)
        for s in range(nsed):
            want[s] = REAL(0.0)
            uc = ucrit_sed[s]
            if not u > uc:
                continue
            want[s] = factor * REAL(frac[s]) * REAL(
                REAL(u * u) / REAL(uc * uc) - REAL(1.0)) * duration
            if not want[s] > 0:
                want[s] = REAL(0.0)
            total = total + want[s]
            r = REAL(REAL(qpeak / np.float64(uc)) - depth[i])
            if r > room:
                room = r
        if not total > 0 or not room > 0:
            continue
        scale = REAL(room / total) if total > room else REAL(1.0)
        lost = REAL(0.0)
        for s in range(nsed):
            want[s] = REAL(want[s] * scale)
            taken[s] = REAL(0.0)
        take_sediments_column(store[i], count, want, taken)
        # What the layers lack: the basement gives its own mixture, enough
        # of it for the size most wanted and no more than all that is
        # missing; what is not wanted stays as a layer (as in
        # processes/turbidity.py)
        short = 0.0
        most_of = 0.0
        for s in range(nsed):
            if want[s] > 0 and rock[i, s] > 0:
                short += want[s]
                most_of = max(most_of, want[s] / rock[i, s])
        if short > 0:
            amount = min(short, most_of)
            for s in range(nsed):
                part = rock[i, s] * amount
                got = min(part, max(want[s], 0.0)) if rock[i, s] > 0 else 0.0
                taken[s] = taken[s] + got
                lag[s] = part - got
            lay_column(store[i], count, lag)
        for s in range(nsed):
            load[s, i] = load[s, i] + taken[s]
            lost = lost + taken[s]
        if lost > 0:
            ix, iy = i % nx, i // nx
            top[ix, iy] = top[ix, iy] - lost
            flat[i] = top[ix, iy]
            eroded += np.float64(lost) * area
            anything = True
    if not anything:
        return eroded, 0, False, False

    # Spread the load over the wet nodes; it settles where the water is
    # quiet, a part each pass (passes stand for the excursion)
    step = REAL(cs / np.float64(excursion))  # Part of a half period / pass
    if step > 1:
        step = REAL(1.0)
    nxt = np.zeros(n, REAL)
    one = np.zeros(nsed, REAL)
    settle = np.ones(n, REAL)
    tiny = np.float64(REAL(REAL(TINY_LOAD) * REAL(n)))
    passes_used = 0
    unsettled = False
    for s in range(nsed):
        c = load[s].copy()
        uc = ucrit_sed[s]
        wv = ws_sed[s]
        settle[:] = REAL(1.0)
        for i in order:
            u = vel[i]
            quiet = REAL(1.0) - REAL(u * u) / REAL(uc * uc) if u < uc \
                else REAL(0.0)
            reach = wv * half / np.float64(depth[i])
            settle[i] = REAL(quiet * REAL(reach if reach < 1 else 1.0)) * step
        npass = 0
        done = False
        while npass < most and not done:
            npass += 1
            moving = 0.0
            nxt[:] = REAL(0.0)
            for i in order:
                ld = c[i]
                if ld <= 0:
                    continue
                ix, iy = i % nx, i // nx
                dep = REAL(ld * settle[i]) if top[ix, iy] < hw \
                    else REAL(0.0)
                if dep > 0:  # Not above high water
                    one[s] = dep
                    lay_column(store[i], count, one)
                    top[ix, iy] = top[ix, iy] + dep
                    ld = ld - dep
                # The rest: a fifth stays, a fifth to each wet neighbour
                part = REAL(ld / REAL(5.0))
                kept = ld
                for d in range(4):
                    jx, jy = ix + dx[d], iy + dy[d]
                    if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                        continue
                    j = jy * nx + jx
                    if not seen[j]:
                        continue
                    nxt[j] = nxt[j] + part
                    kept = kept - part
                nxt[i] = nxt[i] + kept
                moving += np.float64(ld)
            c, nxt = nxt, c
            done = moving < tiny
        passes_used = max(passes_used, npass)
        unsettled = unsettled or not done
        for i in order:  # What is still moving settles where it is
            if c[i] > 0:
                ix, iy = i % nx, i // nx
                one[s] = c[i]
                lay_column(store[i], count, one)
                top[ix, iy] = top[ix, iy] + c[i]
                c[i] = REAL(0.0)
        one[s] = REAL(0.0)
    return eroded, passes_used, unsettled, True


def move_by_tides(top, strata, cellside, timebeg, timeend, sealevel,
                  diameters, d, totals, st=None):
    """Tidal currents, erosion and settling from timebeg to timeend (ka) at
    mean sea level sealevel; returns the peak velocity (m/s). st: the
    record of the explicit schemes (model/stability.py; None: not
    recorded)"""
    nx, ny = top.shape
    velocity = np.zeros((nx, ny), REAL)
    nsed = strata.nsed
    timebeg, timeend = REAL(timebeg), REAL(timeend)
    duration = REAL(timeend - timebeg)
    if nx * ny == 0 or not duration > 0 or \
            d.critical_velocity.size != nsed:
        return velocity
    rng = REAL(d.range)
    if len(d.time_curve):
        rng = REAL(rng * d.time_curve(
            REAL(REAL(0.5) * REAL(timebeg + timeend)), 1.0))
    if not rng > 0:
        return velocity
    ws = np.array([np.float64(settling_velocity(diameters[i]))
                   for i in range(nsed)])
    most = st.cap(MAX_PASSES) if st is not None else MAX_PASSES
    eroded, used, unsettled, spread = _tides(
        top, strata.store, strata.count, strata.basement,
        np.float64(REAL(cellside)), duration,
        REAL(sealevel), rng, REAL(d.factor),
        np.asarray(d.critical_velocity, REAL), ws, REAL(d.period),
        REAL(d.open_depth), REAL(d.excursion), velocity, _DX, _DY, int(most))
    if st is not None and spread:
        st.passes(7, used, unsettled)  # tides (model/stability.py)
    totals.eroded += eroded
    return velocity
