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
"""River erosion laws that depend on the sediment load (law other than
"detachment" in [landformDynamics.rivers]).

Qs is the load arriving at a node (m3/a) and Qc = Kc (P A)^a S^b the
transport capacity (m3/a; P A the discharge in m3/a, S the slope to the
receiver).

- "capacity" (transport-limited; Whipple and Tucker 2002, eq. 4-5): each
  node takes the height at which its outflux Qc balances its inflow; it
  erodes below capacity and lays the excess down above it.
- The tools and cover laws, E = K g (P A)^m S^n with (Whipple and Tucker
  2002; Gasparini et al. 2007; Turowski et al. 2007):
    "linear_decline"  g = 1 - Qs/Qc                (W and T eq. 11)
    "parabolic"       g = 1 - 4 (Qs/Qc - 1/2)^2    (W and T eq. 13)
    "abrasion"        g = Qs/W (1 - Qs/Qc)         (Gasparini eq. 4, 27)
    "cover"           g = Qs/W exp(-Qs/Qc)         (Turowski eq. 14)
    "saltation"       g = Qs/W (1 - Qs/Qc), m = -1/4, n = -1/2
                                                   (Gasparini eq. 20)
  W = Kw (P A)^c the channel width (m). At or above capacity (Qs >= Qc)
  the bed is covered: the rock is not cut and the excess is laid down.
  Below it the loose deposits of the node are taken up first, toward the
  capacity; then the rock is cut, implicitly in the node's height (the
  slope and Qc of the new height), never below the receiver nor more
  than the capacity can carry. With no load the tools laws do not cut:
  their load comes from upstream, from creep and from loose deposits.

The heights of all nodes are found together (laws.transport), then the
columns are eroded and the load carried and laid down to them. Lakes,
pits and fixed edges are handled as for "detachment": a lake keeps what
fills it (at most lake_fill_limit per step), the rest goes on. The
floodplain keys are not used by these laws.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.packed import col_deposit_all, col_erode_thickness, col_sum
from ..numerics import REAL
from .rivers import pit_fill
from .routing import FIXED, LEAVES, NONE, is_edge, keep_top_open

LAWS = {'detachment': 0, 'capacity': 1, 'linear_decline': 2,
        'parabolic': 3, 'abrasion': 4, 'cover': 5, 'saltation': 6}
LAW_NAMES = {v: k for k, v in LAWS.items()}
DETACHMENT, CAPACITY, LINEAR, PARABOLIC, ABRASION, COVER, SALTATION = range(7)
WIDTH_LAWS = (ABRASION, COVER, SALTATION)
SALTATION_EXPONENTS = (-0.25, -0.5)  # area, slope (Gasparini et al. 2007)
LAKE_TOL = 1.0e-9
MAX_SWEEPS = 500  # passes to settle the heights
DAMP_AFTER = 50  # passes after which each height moves half way
SETTLED = 1.0e-6  # m: largest height change of a settled pass


@njit
def deposits(sed, nlay, i, nsed):
    """Thickness (m) of the layers above the rock of node i"""
    d = 0.0
    for layer in range(1, nlay[i]):
        d += np.float64(col_sum(sed[i, layer], nsed))
    return d


@njit
def rock_factor(sed, nlay, nsed, rock, sed_k, active, out):
    """Erodibility factor of every node for "detachment": that of the rock
    (rock[i]) where no deposits lie on it, sed_k where they are at least
    active (m) thick, in proportion in between (active = 0: any deposit
    counts as a full cover)"""
    for i in range(out.size):
        d = deposits(sed, nlay, i, nsed)
        if d <= 0:
            out[i] = rock[i]
        elif active <= 0 or d >= active:
            out[i] = sed_k
        else:
            w = d / active
            out[i] = rock[i] + (sed_k - rock[i]) * w


@njit
def _erode(sed, nlay, nsed, load, i, z, e, eroded):
    nl, _ = col_erode_thickness(sed[i], nlay[i], load[i], REAL(e), nsed)
    keep_top_open(sed, nlay, i, nl, nsed)
    z[i] -= e
    eroded[i] += e


@njit
def _lay(sed, nlay, nsed, load, part, i, keep, total, z, laid):
    """Lay keep (m) of the load of node i down on it; returns what was laid"""
    frac = REAL(keep / total)
    for c in range(nsed):
        part[c] = load[i, c] * frac
        load[i, c] -= part[c]
    got = np.float64(col_deposit_all(sed[i, nlay[i] - 1], part, nsed))
    z[i] += got
    laid[i] += got
    return got


@njit
def _balance(h0, hr, vin, c, dist, b):
    """Height h of a node with inflow vin (m over the cell in the step) and
    outflux c ((h - hr)/dist)^b (m in the step): h - h0 + c ((h - hr) /
    dist)^b = vin, the outflux 0 below hr"""
    h = h0 + vin
    if h <= hr or c <= 0:
        return h
    if b == 1.0:
        return (h0 + vin + c * hr / dist) / (1.0 + c / dist)
    lo = hr
    hi = h
    for _ in range(200):  # bisection: the left side grows with h
        mid = 0.5 * (lo + hi)
        if mid - h0 + c * math.pow((mid - hr) / dist, b) > vin:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1.0e-9 * (1.0 + abs(hi)):
            break
    return 0.5 * (lo + hi)


@njit
def _height(law, h0, hr, vin, soft, k, q, m, n, kc, ca, cb, kw, wexp,
            dt_a, area, dist, deposit):
    """New height of a land node of height h0 draining to height hr, with
    inflow vin (m over the cell in the step) and soft (m) of loose
    deposits"""
    htl = _balance(h0, hr, vin, kc * math.pow(q, ca) * dt_a / area, dist,
                   cb)
    if htl >= h0:  # at or over capacity: the excess is laid down
        return htl if deposit else h0
    if law == CAPACITY:
        return htl
    room = h0 - htl  # what the capacity can still take
    e = min(soft, room)  # loose deposits first
    h = h0 - e
    room -= e
    if room <= 0 or k <= 0 or h <= hr:
        return h
    # the cut: h' - h + dt E(h') = 0, E with the slope and the capacity at
    # h'; bisection over [lowest, h] (lowest: the receiver or the capacity)
    qs = (vin + e) * area / dt_a
    lo = max(hr, h - room)
    a = dt_a * k * math.pow(q, m)
    cq = kc * math.pow(q, ca)
    w = kw * math.pow(q, wexp) if law in WIDTH_LAWS else 1.0
    if lo - h + a * _rate(law, (lo - hr) / dist, qs, cq, cb, w, n) >= 0:
        return lo
    hi = h
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if mid - h + a * _rate(law, (mid - hr) / dist, qs, cq, cb, w,
                               n) > 0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1.0e-9 * (1.0 + abs(hi)):
            break
    return 0.5 * (lo + hi)


@njit
def _rate(law, s, qs, cq, cb, w, n):
    """g S^n of the law at slope s (E = K (P A)^m g S^n)"""
    if s <= 0:
        return 0.0
    x = qs / (cq * math.pow(s, cb))
    if x >= 1.0:
        return 0.0
    if law == LINEAR:
        g = 1.0 - x
    elif law == PARABOLIC:
        g = 1.0 - 4.0 * (x - 0.5) * (x - 0.5)
    elif law == COVER:
        g = qs / w * math.exp(-x)
    else:
        g = qs / w * (1.0 - x)
    return g * math.pow(s, n)


@njit
def _base(i, r, ghost, h, f, z, sea):
    """Height the node i drains to"""
    if r == LEAVES:
        return ghost[i]
    if z[r] < sea:
        return max(z[r], sea)
    if f[r] > z[r] + LAKE_TOL:
        return max(f[r], h[r])
    return h[r]


@njit
def transport(order, rcv, dist, ghost, f, z, sea, q, k, m, n, law, kc, ca,
              cb, kw, wexp, dt_a, sed, nlay, nsed, area, deposit, lake_limit,
              edge, nx, ny, to_sea, eroded, laid, change):
    """Erode, carry and lay down over dt_a years with a load-dependent law
    (see the module); k[i] the erodibility of each node; to_sea, eroded,
    laid as in rivers.carry; returns the volume (m3) leaving the grid and
    whether the heights settled (if not: shorten the step).
    change (m): the height change of each node in the last step on entry
    (the first guess), in this step on return. The new heights are found
    first by passes from the heads down, each with the inflows of the
    pass and the receivers' heights of the pass before, until they
    settle (after DAMP_AFTER passes each height moves half way to its
    new value, which damps flip-flops between passes); the columns are then eroded and the load carried and laid
    down to those heights"""
    nn = z.size
    soft = np.empty(nn)
    kind = np.zeros(nn, np.int64)  # 0 land node, 1 lake or pit, 2 fixed
    for i in range(nn):
        soft[i] = deposits(sed, nlay, i, nsed)
        r = rcv[i]
        if edge == FIXED and is_edge(i % nx, i // nx, nx, ny):
            kind[i] = 2
        elif f[i] > z[i] + LAKE_TOL or r == NONE:
            kind[i] = 1
    h = z + change  # first guess: the change of the last step
    vin = np.zeros(nn)
    settled = False
    for sweep in range(MAX_SWEEPS):
        moved = 0.0
        for i in range(nn):
            vin[i] = 0.0
        for io in range(order.size):  # upstream first
            i = order[io]
            r = rcv[i]
            out = vin[i]
            if kind[i] == 1:
                if deposit:
                    room = f[i] - z[i]
                    if lake_limit > 0:
                        room = min(room, lake_limit)
                    if r == NONE:  # pit without outlet: it keeps all
                        room = out
                    out -= min(out, max(room, 0.0))
            elif kind[i] == 0:  # the receiver's height of the last pass
                hn = _height(law, z[i], _base(i, r, ghost, h, f, z, sea),
                             vin[i], soft[i], k[i], q[i], m, n, kc, ca, cb,
                             kw, wexp, dt_a, area, dist[i], deposit)
                if sweep >= DAMP_AFTER:  # damps flip-flops
                    hn = h[i] + 0.5 * (hn - h[i])
                moved = max(moved, abs(hn - h[i]))
                h[i] = hn
                out += z[i] - hn
            if r >= 0 and z[r] >= sea and out > 0:
                vin[r] += out
        if moved < SETTLED:
            settled = True
            break
    for i in range(nn):
        change[i] = h[i] - z[i] if kind[i] == 0 else 0.0
    # Apply: erode and lay down to the heights, carry the load
    load = np.zeros((nn, nsed), REAL)
    part = np.zeros(nsed, REAL)
    lost = 0.0
    for io in range(order.size):  # upstream first
        i = order[io]
        r = rcv[i]
        total = np.float64(col_sum(load[i], nsed))
        if kind[i] == 1:
            if deposit and total > 0 and r == NONE:  # pit without outlet
                pit_fill(i, load, total, z, sea, sed, nlay, nsed, nx, ny,
                         laid)
                continue
            if deposit and total > 0:
                room = f[i] - z[i]
                if lake_limit > 0:
                    room = min(room, lake_limit)
                keep = min(total, max(room, 0.0))
                if keep > 0:
                    total -= _lay(sed, nlay, nsed, load, part, i, keep,
                                  total, z, laid)
        elif kind[i] == 0:
            dh = h[i] - z[i]
            if dh < 0:
                _erode(sed, nlay, nsed, load, i, z, -dh, eroded)
                total = np.float64(col_sum(load[i], nsed))
            elif dh > 0 and total > 0:
                total -= _lay(sed, nlay, nsed, load, part, i,
                              min(dh, total), total, z, laid)
        if total <= 0:
            continue
        if r == LEAVES or r == NONE:
            lost += total * area
        elif z[r] < sea:
            for c in range(nsed):
                to_sea[r, c] += load[i, c]
        else:
            for c in range(nsed):
                load[r, c] += load[i, c]
    return lost, settled
