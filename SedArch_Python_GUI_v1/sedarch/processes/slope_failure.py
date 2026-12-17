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

A node fails where the slope to its steepest lower neighbour (four
neighbours) is above its critical slope, the mean of tan(critical_angle) of
the sediments weighted by the composition of its top layer (sand stands
steeper than mud), or, with failure_depth > 0, of the top failure_depth m
of the column (a thin drape then no longer sets the angle of the ground
under it). It loses the ground above the critical slope to that
neighbour: the deposits only, unless bedrock = true (then the basement too,
with its fractions). The failed mass runs out down the steepest path while
the ground is steeper than runout_angle and comes to rest where it is
gentler: each node it stops on is filled until its slope to its lowest
neighbour reaches runout_angle, the rest goes on (a debris lobe with a
surface at runout_angle). With fine_diameter > 0 the grains finer than it
run on as a turbidity current, the same way, down to turbidite_angle (a
thin, wide sheet beyond the lobe).

Removing the ground steepens the slope above the scar, so failure retreats
upslope: the nodes are visited from the highest down and the passes repeat
until nothing fails (or a pass limit). Nothing crosses the grid edges.
With submarine_only only nodes under the sea fail. The order of the nodes
and of the neighbours is fixed (ties by index).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .._jit import njit
from ..core.packed import (Packed, col_deposit_all, col_erode_thickness,
                           col_sum)
from ..numerics import REAL

MAX_PASSES = 100  # Passes over the grid in one call, at most
MIN_FAIL = 0.01  # Smallest thickness (m) that fails
TINY = 1.0e-6  # Load (m) left over that is laid down
_DX = np.array([1, -1, 0, 0], np.int64)
_DY = np.array([0, 0, 1, -1], np.int64)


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
def _lowest(top, i, nx, ny, dx, dy):
    """Lowest of the four neighbours of node i (-1 if none; ties: the first
    in the order +x, -x, +y, -y)"""
    ix, iy = i % nx, i // nx
    best = -1
    zbest = top[0, 0]
    for d in range(4):
        jx, jy = ix + dx[d], iy + dy[d]
        if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
            continue
        z = top[jx, jy]
        if best < 0 or z < zbest:
            best = jy * nx + jx
            zbest = z
    return best


@njit
def _run_out(top, sed, nlay, nsed, change, load, start, tanr, cs, dx, dy):
    """Lay load (m over one cell) down along the path from node start: the
    load moves to the lowest neighbour while the slope to it is above tanr;
    where it is not, the node is filled until it is, and the rest moves on
    """
    nx, ny = top.shape
    rest = col_sum(load, nsed)
    if rest <= 0:
        return
    cur = start
    n = nx * ny
    part = np.zeros(nsed, REAL)
    tiny = REAL(TINY)
    minus = REAL(-1.0)
    moves = 0
    while moves < 4 * n and rest > tiny:
        moves += 1
        ix, iy = cur % nx, cur // nx
        k = _lowest(top, cur, nx, ny, dx, dy)
        if k < 0:
            break
        zcur = np.float64(top[ix, iy])
        zlow = np.float64(top[k % nx, k // nx])
        if (zcur - zlow) / cs > tanr:
            cur = k  # Still moving
            continue
        cap = zlow + tanr * cs - zcur  # Fill up to the runout slope
        if cap > 0:
            dep = REAL(min(cap, np.float64(rest)))
            c = iy * nx + ix
            if dep >= rest:
                col_deposit_all(sed[c, nlay[c] - 1], load, nsed)
                dep = rest
                rest = REAL(0.0)
            else:
                f = REAL(dep / rest)
                for i in range(nsed):
                    part[i] = REAL(0.0) + load[i] * f
                for i in range(nsed):
                    load[i] = load[i] + part[i] * minus
                col_deposit_all(sed[c, nlay[c] - 1], part, nsed)
                rest = col_sum(load, nsed)
            top[ix, iy] = top[ix, iy] + dep
            change[ix, iy] = change[ix, iy] + dep
        cur = k
    # What is left (path limit, tiny rest) stays where the path ended
    left = col_sum(load, nsed)
    if left > 0:
        ix, iy = cur % nx, cur // nx
        c = iy * nx + ix
        col_deposit_all(sed[c, nlay[c] - 1], load, nsed)
        top[ix, iy] = top[ix, iy] + left
        change[ix, iy] = change[ix, iy] + left


@njit
def _depth_slope(col, nlay, nsed, tanc, depth, weight):
    """Mean tan(critical_angle) over the top depth m of the column (the
    basement included, as for the top layer), weighted by thickness;
    nothing there: the mean of the sediments"""
    weight[:] = 0.0
    rem = depth
    tot = 0.0
    layer = nlay
    while layer != 0 and rem > 0:
        layer -= 1
        thick = np.float64(col_sum(col[layer], nsed))
        if thick <= 0:
            continue
        take = min(thick, rem)
        for s in range(nsed):
            weight[s] += np.float64(col[layer, s]) / thick * take
        tot += take
        rem -= take
    tc = 0.0
    for s in range(nsed):
        tc += (weight[s] / tot if tot > 0 else 1.0 / nsed) * tanc[s]
    return tc


@njit
def _fail(top, sed, nlay, nsed, change, cs, sealevel, tanc, fine, turbidites,
          tanr, tant, bedrock, submarine, dx, dy, most, depth):
    """Returns (failed, turbidite, events, settled, passes)"""
    nx, ny = top.shape
    n = nx * ny
    area = cs * cs
    minfail = np.float64(REAL(MIN_FAIL))
    load = np.zeros(nsed, REAL)
    fines = np.zeros(nsed, REAL)
    weight = np.zeros(nsed, np.float64)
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
            j = _lowest(top, i, nx, ny, dx, dy)
            if j < 0:
                continue
            drop = np.float64(top[ix, iy]) - np.float64(top[j % nx, j // nx])
            if drop <= 0:
                continue
            col = sed[i]
            tc = 0.0
            if depth > 0:  # Critical slope of the top depth m (failure_depth)
                tc = _depth_slope(col, nlay[i], nsed, tanc, depth, weight)
            for s in range(nsed if depth <= 0 else 0):
                # Critical slope of the top layer (SedColumn.significant_top_frac)
                frac = REAL(1.0) / REAL(nsed)
                layer = nlay[i]
                while layer != 0:
                    layer -= 1
                    thick = col_sum(col[layer], nsed)
                    if thick <= 0:
                        continue
                    frac = col[layer, s] / thick
                    break
                tc += np.float64(frac) * tanc[s]
            h = drop - tc * cs  # Ground above the critical slope
            if not bedrock:  # Deposits only
                avail = 0.0
                for layer in range(1, nlay[i]):
                    avail += np.float64(col_sum(col[layer], nsed))
                h = min(h, avail)
            if h < minfail:
                continue
            load[:] = REAL(0.0)
            hf = REAL(h)
            nl, left = col_erode_thickness(col, nlay[i], load, hf, nsed)
            nlay[i] = nl
            lost = hf - left
            if lost <= 0:
                continue
            top[ix, iy] = top[ix, iy] - lost
            change[ix, iy] = change[ix, iy] - lost
            failed += np.float64(lost) * area
            events += 1.0
            settled = False
            if turbidites:
                for s in range(nsed):
                    fines[s] = load[s] if fine[s] else REAL(0.0)
                    if fine[s]:
                        load[s] = REAL(0.0)
                turb += np.float64(col_sum(fines, nsed)) * area
            _run_out(top, sed, nlay, nsed, change, load, j, tanr, cs, dx, dy)
            if turbidites:
                _run_out(top, sed, nlay, nsed, change, fines, j, tant, cs,
                         dx, dy)
    return failed, turb, events, settled, npass


def fail_slopes(top, columns, cellside, sealevel, diameters, f, change,
                totals, st=None):
    """Let the oversteepened ground fail and run out at sea level sealevel.
    change (same shape as top) gets the thickness each node gained (> 0,
    deposit) or lost (< 0, scar) added to. st: the record of the explicit
    schemes (model/stability.py; None: not recorded)."""
    nx, ny = top.shape
    p = Packed(columns)
    nsed = p.nsed
    if nx < 1 or ny < 1 or f.critical_angle.size != nsed:
        return
    tanc = np.array([_tan_deg(a) for a in f.critical_angle], np.float64)
    fine = np.array([f.fine_diameter > 0 and
                     REAL(diameters[i]) < REAL(f.fine_diameter)
                     for i in range(nsed)], np.bool_)
    most = st.cap(MAX_PASSES) if st is not None else MAX_PASSES
    failed, turb, events, settled, npass = _fail(
        top, p.sed, p.nlay, nsed, change, np.float64(REAL(cellside)),
        REAL(sealevel), tanc, fine, bool(fine.any()),
        _tan_deg(f.runout_angle), _tan_deg(f.turbidite_angle),
        bool(f.bedrock), bool(f.submarine_only), _DX, _DY, int(most),
        np.float64(f.failure_depth))
    p.unpack()
    totals.failed += failed
    totals.turbidite += turb
    totals.events += events
    if not settled:
        totals.unsettled += 1
    if st is not None:
        st.passes(8, npass, not settled)  # slope failure (stability.py)
