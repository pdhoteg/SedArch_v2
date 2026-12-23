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
"""Early cementation ([cementation]): grains of the sediments listed in from
turn into the cemented sediments listed in to (one each), in the layers near
the surface.

Marine cementation works on the layers within marine_depth m of the sea
floor while the water over them is at most marine_max_depth m deep (warm
shallow sea; where deposition is slow a layer stays longer in the zone and
becomes a hardground). Meteoric cementation works on the layers within
meteoric_depth m of the surface while it is above the sea. The time a node
spends in each setting is measured on the sea-level curve (SAMPLES levels
through the step). Over a time t at a rate r (1/ka) the part 1 - exp(-r t)
of the uncemented grains in the zone is cemented; a layer partly in the zone
is cemented in proportion. Thickness and the surface do not change: the
cemented grains keep their volume and take the properties of their new
sediment (its diameter for transport, its porosity for compaction, whether
it is soluble).
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.strata import layer_thickness
from ..numerics import REAL

SAMPLES = 10  # Sea levels through a step


def cementation_on(c) -> bool:
    return c.marine_rate > 0 or c.meteoric_rate > 0


def _targets(c, nsed):
    """Cemented sediment of each sediment (-1: none)"""
    to = np.full(nsed, -1, np.int64)
    for k in range(min(len(c.from_), len(c.to))):
        a, b = int(c.from_[k]) - 1, int(c.to[k]) - 1
        if 0 <= a < nsed and 0 <= b < nsed:
            to[a] = b
    return to


@njit
def _zone(col, nl, to, rate, t, depth):
    """Cement the part 1 - exp(-rate t) of the grains in the top depth m of
    the deposits of col; returns the thickness cemented (m)"""
    if not rate > 0 or not t > 0 or not depth > 0:
        return REAL(0.0)
    p = REAL(1.0 - math.exp(-np.float64(rate) * np.float64(t)))
    above = REAL(0.0)
    done = REAL(0.0)
    nsed = col.shape[1]
    layer = nl - 1
    while layer >= 0 and above < depth:
        h = REAL(layer_thickness(col, layer))
        if not h > 0:
            layer -= 1
            continue
        part = REAL(1.0) if above + h <= depth else (depth - above) / h
        for i in range(nsed):
            if to[i] >= 0 and col[layer, i] > 0:
                c = col[layer, i] * p * part
                col[layer, i] = col[layer, i] - c
                col[layer, to[i]] = col[layer, to[i]] + c
                done = done + c
        above = above + h
        layer -= 1
    return done


@njit
def _cement(top, store, nlay, to, sea, duration, met_rate, met_depth,
            mar_rate, mar_depth, mar_max, area, cemented):
    nx, ny = top.shape
    ns = sea.shape[0]
    total = 0.0
    for iy in range(ny):
        for ix in range(nx):
            z = top[ix, iy]
            dry = 0
            marine = 0
            for k in range(ns):
                if z > sea[k]:
                    dry += 1
                elif sea[k] - z <= mar_max:
                    marine += 1
            if dry == 0 and marine == 0:
                continue
            c = iy * nx + ix
            col = store[c]
            d1 = _zone(col, nlay, to, met_rate,
                       REAL(duration * REAL(dry)) / REAL(ns), met_depth)
            d2 = _zone(col, nlay, to, mar_rate,
                       REAL(duration * REAL(marine)) / REAL(ns), mar_depth)
            done = d1 + d2
            cemented[ix, iy] = cemented[ix, iy] + done
            total += np.float64(done) * area
    return total


def cement_columns(top, strata, cellside, begin, end, sealevel_curve, c,
                   cemented):
    """Cement the layers near the surface from begin to end (ka); cemented
    gets the thickness (m) cemented at each node added to; returns the
    volume cemented (m3)"""
    begin, end = REAL(begin), REAL(end)
    duration = REAL(end - begin)
    if not duration > 0:
        return 0.0
    nsed = strata.nsed
    to = _targets(c, nsed)
    sea = sealevel_curve(np.array(
        [REAL(begin + REAL(REAL(duration * REAL(i + 0.5)) / REAL(SAMPLES)))
         for i in range(SAMPLES)], REAL))
    factor = c.time_curve(REAL(REAL(0.5) * REAL(begin + end)), 1.0)
    if factor < 0:
        factor = REAL(0.0)
    cs = np.float64(REAL(cellside))
    total = _cement(top, strata.store, strata.count, to, sea, duration,
                    REAL(REAL(c.meteoric_rate) * factor),
                    REAL(c.meteoric_depth),
                    REAL(REAL(c.marine_rate) * factor), REAL(c.marine_depth),
                    REAL(c.marine_max_depth), cs * cs, cemented)
    return total


def cemented_fractions(strata, counts, c):
    """Cemented part (0 to 1) of the deposit of each step at the end of the
    run. counts[k] is the number of layers (strata.count) at the end of step
    k (k = 0: the start); the deposit of step k is what is left in the layers
    counts[k - 1] to counts[k] - 1. One slice per step (0 where nothing of
    the step is left)."""
    nsteps = len(counts) - 1
    frac = np.zeros((strata.nx, strata.ny, max(nsteps, 0)), REAL)
    cement = np.zeros(strata.nsed, np.bool_)
    for x in c.to:
        i = int(x) - 1
        if 0 <= i < strata.nsed:
            cement[i] = True
    for k in range(1, nsteps + 1):
        d = strata.deposit(counts[k - 1], counts[k])
        every = d.sum(axis=2)
        frac[:, :, k - 1] = d[:, :, cement].sum(axis=2) / \
            np.where(every > 0, every, 1.0)
    return frac
