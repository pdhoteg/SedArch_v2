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
"""River incision and the sediment load of the rivers.

Incision E = K (P A)^m S^n (m/a; P A the discharge in m3/a) is solved
implicitly from the outlets up (Braun and Willett 2013):
h - h0 + F (h - hr)^n = 0 with F = K dt (P A)^m / L^n, hr the new height
of the receiver (the lake level for a lake node, at least sea level for a
node draining to the sea). Nodes under a lake and fixed edge nodes do not
incise.

The load is then carried from upstream to downstream. Each node adds what
it eroded (with the composition of the eroded layers); a lake node keeps
what fills it up to the lake level (at most lake_fill_limit per step); a
node whose slope to its receiver is below floodplain_slope keeps up to
floodplain_share of the load, no more than raises its slope back to
floodplain_slope. What reaches the sea is handed to the offshore
spreading; what leaves over an edge is lost. The lowest node of a grid
without sea or open edge is the end of every river: the load that reaches
it is laid as a flat fill rising from there (pit_fill), not on that node
alone, and lake_fill_limit does not apply to it (there is nowhere further
down to pass the rest to).
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.strata import lay_column, take_column
from ..numerics import REAL
from .offshore import fill_up
from .routing import FIXED, LEAVES, NONE, is_edge

LAKE_TOL = 1.0e-9


@njit
def _implicit(h0, hr, fk, n):
    """h with h - h0 + fk (h - hr)^n = 0, by Newton from the old height"""
    if n == 1.0:
        return (h0 + fk * hr) / (1.0 + fk)
    h = h0
    for _ in range(30):
        d = max(h - hr, 0.0)
        g = h - h0 + fk * math.pow(d, n)
        dg = 1.0 + fk * n * (math.pow(d, n - 1.0) if d > 0 else 0.0)
        hn = max(hr, h - g / dg)
        if abs(hn - h) < 1.0e-6:
            h = hn
            break
        h = hn
    return h


@njit
def incise(order, rcv, dist, ghost, q, f, z, sea, k, m, n, dt_a, edge, nx,
           ny, e, cover=None, krock=None):
    """Incision (m) of every land node over dt_a years; k[i] the
    erodibility of each node. cover and krock (if given): the thickness of
    the deposits and the erodibility of the rock under them; where the
    deposits are cut through, the rock is cut at krock in the time that is
    left"""
    nn = z.size
    newh = np.empty(nn)
    for i in range(nn):
        e[i] = 0.0
        newh[i] = z[i]
    for io in range(order.size - 1, -1, -1):  # downstream first
        i = order[io]
        lake = f[i] > z[i] + LAKE_TOL
        if lake:
            newh[i] = f[i]
            continue
        r = rcv[i]
        if r == NONE:
            continue
        if r == LEAVES:
            if edge == FIXED:
                continue
            hr = ghost[i]
        elif z[r] < sea:
            hr = max(z[r], sea)
        else:
            hr = newh[r]
        h0 = z[i]
        if h0 <= hr or k[i] <= 0:
            continue
        fk = k[i] * dt_a * math.pow(q[i], m) / math.pow(dist[i], n)
        h = _implicit(h0, hr, fk, n)
        if cover is not None:
            d = cover[i]
            if d > 0 and h0 - h > d and krock[i] != k[i]:
                # tau: share of the step it takes to cut the deposits
                drop = h0 - d - hr
                if drop > 0:
                    tau = min(1.0, d / (fk * math.pow(drop, n)))
                    fr = krock[i] * dt_a * math.pow(q[i], m) / \
                        math.pow(dist[i], n)
                    h = _implicit(h0 - d, hr, fr * (1.0 - tau), n)
        newh[i] = h
        e[i] = h0 - h


@njit
def pit_fill(i, load, total, z, sea, store, count, nx, ny, laid):
    """Lay the load (n, nsed) of node i, a pit without outlet, as a flat
    fill rising from it over its lowest connected neighbours; returns the
    thickness-cells laid"""
    nn = z.size
    fresh = np.zeros((nn, load.shape[1]), REAL)
    h = z.copy()
    fill_up(h, load, i, total, sea, nx, ny, fresh)
    done = 0.0
    for j in range(nn):
        if h[j] <= z[j]:
            continue
        got = lay_column(store[j], count, fresh[j])
        z[j] += got
        laid[j] += got
        done += got
    return done


@njit
def carry(order, rcv, dist, ghost, f, z, sea, e, store, count, rock, area,
          deposit, fp_slope, fp_share, lake_limit, edge, nx, ny, to_sea,
          eroded, laid):
    """Erode e from the columns, carry the load downstream and lay part of
    it down on land; to_sea (n, nsed) gets the load reaching each sea node
    (m of thickness over one cell); eroded and laid the thickness taken
    and laid down at each node; returns the volume (m3) leaving the grid"""
    nn = z.size
    nsed = store.shape[2]
    load = np.zeros((nn, nsed), REAL)
    part = np.zeros(nsed, REAL)
    lost = 0.0
    for io in range(order.size):  # upstream first
        i = order[io]
        ix = i % nx
        iy = i // nx
        lake = f[i] > z[i] + LAKE_TOL
        if e[i] > 0:
            take_column(store[i], count, rock[i], e[i], load[i], True)
            z[i] -= e[i]
            eroded[i] += e[i]
        total = load[i].astype(np.float64).sum()
        if total <= 0:
            continue
        r = rcv[i]
        keep = 0.0
        if deposit and not (edge == FIXED and is_edge(ix, iy, nx, ny)):
            if r == NONE:  # pit without outlet
                pit_fill(i, load, total, z, sea, store, count, nx, ny, laid)
                continue
            if lake:
                room = f[i] - z[i]
                if lake_limit > 0:
                    room = min(room, lake_limit)
                keep = min(total, max(room, 0.0))
            elif fp_share > 0 and e[i] <= 0 and r != LEAVES:
                zr = z[r] - e[r] if z[r] >= sea else max(z[r], sea)
                s = (z[i] - zr) / dist[i]
                if s < fp_slope:
                    keep = min(fp_share * total,
                               (fp_slope - s) * dist[i])
                    keep = max(keep, 0.0)
        if keep > 0:
            frac = REAL(keep / total)
            for c in range(nsed):
                part[c] = load[i, c] * frac
                load[i, c] -= part[c]
            got = lay_column(store[i], count, part)
            z[i] += got
            laid[i] += got
            total -= np.float64(got)
        if total <= 0:
            continue
        if r == LEAVES:
            lost += total * area
        elif r == NONE:  # no deposition: it stays in the load (lost)
            lost += total * area
        elif z[r] < sea:
            for c in range(nsed):
                to_sea[r, c] += load[i, c]
        else:
            for c in range(nsed):
                load[r, c] += load[i, c]
    return lost
