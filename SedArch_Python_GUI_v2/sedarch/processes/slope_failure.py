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
"""Slope failure ([slope_failure]): slumps and debris flows where the ground
is steeper than it can stand, and the turbidity currents that carry their
fines on.

A node fails where the ground is steeper than its critical slope, the mean
of tan(critical_angle) of the sediments weighted by the composition of its
top layer (sand stands steeper than mud), or, with failure_depth > 0, of the
top failure_depth m of the column (a thin drape then no longer sets the
angle of the ground under it). It loses the ground above the critical slope:
the deposits only, unless bedrock = true (then the basement too, with its
fractions). The failed mass runs out down the steepest descent while the
ground is steeper than runout_angle and comes to rest where it is gentler:
each node it stops on is filled until its slope reaches runout_angle, the
rest goes on (a debris lobe with a surface at runout_angle). With
fine_diameter > 0 the grains finer than it run on as a turbidity current,
the same way, down to turbidite_angle (a thin, wide sheet beyond the lobe).

The slope is the steepness of the ground in any direction to the grid, from
the lowest neighbour along x (height a) and along y (b):
    slope^2 = (max(z - a, 0)^2 + max(z - b, 0)^2) / cellside^2,
the first-order upwind approximation of the length of a gradient (Rouy and
Tourin 1992, as given by Sethian and Vladimirsky 2000, eq. 2). It is exact
on a plane, and it looks at lower ground only, so a height where a node
stands (_stand) follows from its neighbours. The failed mass moves from node
to node along x and y in the ratio of the two drops. What it is behind on
one of them is carried along its path, as D8-LTD does with the deviation of
a drainage path from the steepest descent (Orlandini et al. 2003), so the
path keeps the direction of the slope and not that of the grid.

Removing the ground steepens the slope above the scar, so failure retreats
upslope: the nodes are visited from the highest down and the passes repeat
until nothing fails (or a pass limit). Nothing crosses the grid edges.
With submarine_only only nodes under the sea fail. The order of the nodes
and of the neighbours is fixed (ties by index; a path that starts straight
between x and y takes them in turn from node to node).

References: Rouy and Tourin (1992), SIAM J. Numer. Anal. 29, 867-884;
Sethian and Vladimirsky (2000), doi:10.1073/pnas.090060097; Orlandini et al.
(2003), doi:10.1029/2002WR001639. Tests:
validation/slope_failure_benchmarks.py.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .._jit import njit
from ..core.strata import (deposit_thickness, lay_column,
                           mean_fractions_column, take_column)
from ..numerics import REAL

MAX_PASSES = 100  # Passes over the grid in one call, at most
MIN_FAIL = 0.01  # Smallest thickness (m) that fails
TINY = 1.0e-6  # Load (m) left over that is laid down


def slope_failure_on(f) -> bool:
    return f.critical_angle.size > 0


@dataclass
class SlopeFailureTotals:
    failed: float = 0.0  # Volume that failed (m3)
    turbidite: float = 0.0  # Part of it carried on by turbidity currents
    events: float = 0.0  # Failures (a node failing once in a pass)
    unsettled: int = 0  # Calls that ended at the pass limit


def _tan_deg(deg):
    a = float(REAL(deg)) * 3.14159265358979323846 / 180.0
    return math.sin(a) / math.cos(a)


@njit
def _total(load):
    t = REAL(0.0)
    for x in load:
        t = t + x
    return t


@njit
def _lower(top, i, nx, ny):
    """Lowest neighbour of node i along x and along y (-1 where the grid
    has none; ties: the one at the larger index)"""
    ix, iy = i % nx, i // nx
    kx = ky = -1
    if ix + 1 < nx:
        kx = i + 1
    if ix > 0 and (kx < 0 or top[ix - 1, iy] < top[ix + 1, iy]):
        kx = i - 1
    if iy + 1 < ny:
        ky = i + nx
    if iy > 0 and (ky < 0 or top[ix, iy - 1] < top[ix, iy + 1]):
        ky = i - nx
    return kx, ky


@njit
def _height(top, k, nx):
    """Height of node k (infinite where there is none)"""
    return np.float64(top[k % nx, k // nx]) if k >= 0 else np.inf


@njit
def _stand(a, b, rise):
    """Height at which a node stands at a slope: the z of
    max(z - a, 0)^2 + max(z - b, 0)^2 = rise^2, with a and b the heights of
    its lowest neighbours along x and y and rise = slope x cell side"""
    low, high = min(a, b), max(a, b)
    d = high - low
    if d >= rise:
        return low + rise
    return 0.5 * (low + high + math.sqrt(2.0 * rise * rise - d * d))


@njit
def _run_out(top, store, nlay, change, load, start, tanr, cs, turn):
    """Lay load (m over one cell) down along its path from node start: it
    moves down the slope while the ground is steeper than tanr; where it is
    not, the node is filled until it is, and the rest moves on"""
    nx, ny = top.shape
    nsed = load.size
    rest = _total(load)
    if rest <= 0:
        return
    cur = start
    n = nx * ny
    part = np.zeros(nsed, REAL)
    tiny = REAL(TINY)
    rise = tanr * cs
    moves = 0
    lead = 0.0  # Moves along x the path is behind (> 0) those of the slope
    first = True  # The node that failed keeps nothing
    while moves < 4 * n and rest > tiny:
        moves += 1
        ix, iy = cur % nx, cur // nx
        kx, ky = _lower(top, cur, nx, ny)
        if kx < 0 and ky < 0:
            break
        a, b = _height(top, kx, nx), _height(top, ky, nx)
        if not first:
            cap = _stand(a, b, rise) - np.float64(top[ix, iy])
            if cap > 0:  # Fill up to the runout slope
                dep = REAL(min(cap, np.float64(rest)))
                c = iy * nx + ix
                if dep >= rest:
                    lay_column(store[c], nlay, load)
                    load[:] = REAL(0.0)
                    dep = rest
                    rest = REAL(0.0)
                else:
                    f = REAL(dep / rest)
                    for i in range(nsed):
                        part[i] = load[i] * f
                        load[i] = load[i] - part[i]
                    lay_column(store[c], nlay, part)
                    rest = _total(load)
                top[ix, iy] = top[ix, iy] + dep
                change[ix, iy] = change[ix, iy] + dep
        first = False
        # Moves along x and y in the ratio of the drops, so that the path
        # follows the steepest descent and not the grid
        z = np.float64(top[ix, iy])
        gx, gy = max(z - a, 0.0), max(z - b, 0.0)
        if gx <= 0 and gy <= 0:
            cur = kx if a < b else ky
            continue
        px = gx / (gx + gy)
        lead += px
        if gy <= 0 or (gx > 0 and (lead > 0.5 or (lead == 0.5 and turn))):
            lead -= 1.0
            cur = kx
        else:
            cur = ky
    # What is left (path limit, tiny rest) stays where the path ended
    left = _total(load)
    if left > 0:
        ix, iy = cur % nx, cur // nx
        c = iy * nx + ix
        lay_column(store[c], nlay, load)
        top[ix, iy] = top[ix, iy] + left
        change[ix, iy] = change[ix, iy] + left


@njit
def _fail(top, store, nlay, basement, change, cs, sealevel, tanc, fine,
          turbidites, tanr, tant, bedrock, submarine, most, depth):
    """Returns (failed, turbidite, events, settled, passes)"""
    nx, ny = top.shape
    nsed = store.shape[2]
    n = nx * ny
    area = cs * cs
    minfail = np.float64(REAL(MIN_FAIL))
    load = np.zeros(nsed, REAL)
    fines = np.zeros(nsed, REAL)
    frac = np.zeros(nsed, np.float64)
    flat = np.empty(n, REAL)
    failed = 0.0
    turb = 0.0
    events = 0.0
    settled = False
    npass = 0
    while npass < most and not settled:
        npass += 1
        # Highest first; equal heights by node index
        for i in range(n):
            flat[i] = -top[i % nx, i // nx]
        order = np.argsort(flat, kind='mergesort')
        settled = True
        for i in order:
            ix, iy = i % nx, i // nx
            if submarine and top[ix, iy] >= sealevel:
                continue
            kx, ky = _lower(top, i, nx, ny)
            a, b = _height(top, kx, nx), _height(top, ky, nx)
            z = np.float64(top[ix, iy])
            if z <= min(a, b):
                continue
            lay = store[i]
            rock = basement[i]
            # Critical slope of the top depth m, the basement included (depth
            # 0: of the topmost layer with sediment)
            mean_fractions_column(lay, nlay, rock, depth, frac)
            tc = 0.0
            for s in range(nsed):
                tc += frac[s] * tanc[s]
            h = z - _stand(a, b, tc * cs)  # Ground above the critical slope
            if not bedrock:  # Deposits only
                h = min(h, deposit_thickness(lay, nlay))
            if h < minfail:
                continue
            load[:] = REAL(0.0)
            hf = REAL(h)
            lost = REAL(take_column(lay, nlay, rock, hf, load, bedrock))
            if lost <= 0:
                continue
            top[ix, iy] = top[ix, iy] - lost
            change[ix, iy] = change[ix, iy] - lost
            failed += np.float64(lost) * area
            events += 1.0
            settled = False
            turn = (ix + iy) % 2 == 0
            if turbidites:
                for s in range(nsed):
                    fines[s] = load[s] if fine[s] else REAL(0.0)
                    if fine[s]:
                        load[s] = REAL(0.0)
                turb += np.float64(_total(fines)) * area
            _run_out(top, store, nlay, change, load, i, tanr, cs, turn)
            if turbidites:
                _run_out(top, store, nlay, change, fines, i, tant, cs, turn)
    return failed, turb, events, settled, npass


def fail_slopes(top, strata, cellside, sealevel, diameters, f, change,
                totals, st=None):
    """Let the oversteepened ground fail and run out at sea level sealevel.
    change (same shape as top) gets the thickness each node gained (> 0,
    deposit) or lost (< 0, scar) added to. st: the record of the explicit
    schemes (model/stability.py; None: not recorded)."""
    nx, ny = top.shape
    nsed = strata.nsed
    if nx < 1 or ny < 1 or f.critical_angle.size != nsed:
        return
    tanc = np.array([_tan_deg(a) for a in f.critical_angle], np.float64)
    fine = np.array([f.fine_diameter > 0 and
                     REAL(diameters[i]) < REAL(f.fine_diameter)
                     for i in range(nsed)], np.bool_)
    most = st.cap(MAX_PASSES) if st is not None else MAX_PASSES
    failed, turb, events, settled, npass = _fail(
        top, strata.store, strata.count, strata.basement, change,
        np.float64(REAL(cellside)), REAL(sealevel), tanc, fine,
        bool(fine.any()), _tan_deg(f.runout_angle),
        _tan_deg(f.turbidite_angle), bool(f.bedrock),
        bool(f.submarine_only), int(most),
        np.float64(f.failure_depth))
    totals.failed += failed
    totals.turbidite += turb
    totals.events += events
    if not settled:
        totals.unsettled += 1
    if st is not None:
        st.passes(8, npass, not settled)  # slope failure (stability.py)
