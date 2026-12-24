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
"""Onshore drift of sediment by the waves.

Tetzlaff (2005, J. Coastal Res. 21, 610-617) moves sediment in the
direction the waves travel, in proportion to the power the waves lose
per unit area and to their celerity, because the water moves
asymmetrically under a wave; diffusion down the shoreface offsets it, so
that the shore may build out or retreat.

Here the volume carried per unit width (m2/s) is

    q = e D (c / c0) / ((rho_s - rho) g)

with D the dissipated power (W/m2) of the wave fronts, c / c0 the
celerity over its deep-water value, rho_s 2650 kg/m3 and e the onshore
efficiency (dimensionless; the paper gives no value, so it is set by the
user, 0: off). Only grain classes the waves can lift move: the Shields
number of the bottom orbital velocity, theta = f_w u_b^2 / (2 (s - 1) g
d) with f_w of Swart (1974) for a roughness of 2.5 d, must reach the
threshold of Soulsby and Whitehouse (1997). The others have no mobility
there: they stay, and armour the bed (core/exchange.py). The load moves to
the downstream neighbours (by the parts of q along x and y), in increments
of at most 0.1 m; what reaches dry land stays at the last wet node.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.exchange import STEP, copy_mobility, erode_column
from ..core.strata import lay_column
from ..numerics import REAL

G = 9.81
RHO = 1025.0
RHO_S = 2650.0
NU = 1.0e-6  # m2/s, water at 20 deg C
SECONDS_PER_KA = 1000.0 * 365.25 * 86400.0
MAX_INCREMENTS = 5000


def critical_shields(d):
    """Threshold Shields number of grains of diameter d (m), Soulsby and
    Whitehouse (1997)"""
    s = RHO_S / RHO
    dstar = d * ((s - 1.0) * G / NU ** 2) ** (1.0 / 3.0)
    return 0.30 / (1.0 + 1.2 * dstar) + 0.055 * (1.0 - math.exp(-0.020 *
                                                                dstar))


def swart(ab, ks):
    if ks <= 0 or ab <= 1.57 * ks:
        return 0.3
    return min(math.exp(5.213 * (ks / ab) ** 0.194 - 5.977), 0.3)


def mobile_classes(ubot, period, diameters_mm):
    """(nclass, nx, ny) bool: the grain classes the waves lift"""
    omega = 2.0 * math.pi / float(period)
    s = RHO_S / RHO
    out = np.zeros((len(diameters_mm),) + ubot.shape, bool)
    for i, dmm in enumerate(diameters_mm):
        d = float(dmm) * 1e-3
        thcr = critical_shields(d)
        ks = 2.5 * d
        ub = np.asarray(ubot, float)
        ab = ub / omega
        fw = np.vectorize(swart)(ab, ks) if ub.size else ub
        theta = 0.5 * fw * ub * ub / ((s - 1.0) * G * d)
        out[i] = theta >= thcr
    return out


@njit
def _drift(top, store, count, rock, mob, mixing, ncopy, cellside, duration,
           sealevel, qx, qy, mobile, lost_each, closed):
    nx, ny = top.shape
    nsed = store.shape[2]
    zero = REAL(0.0)
    qmax = zero
    active = []
    for iy in range(ny):
        for ix in range(nx):
            q = abs(qx[ix, iy]) + abs(qy[ix, iy])
            if q > 0 and top[ix, iy] < sealevel:
                active.append(iy * nx + ix)
                if q > qmax:
                    qmax = q
    lost = 0.0
    thickmax = qmax * duration / cellside
    if thickmax <= 0:
        return lost
    nsteps = int(np.ceil(thickmax / REAL(0.1)))
    nsteps = min(max(nsteps, 1), MAX_INCREMENTS)
    coeff = duration / (cellside * REAL(nsteps))
    nact = len(active)
    loads = np.zeros((nact, nsed), REAL)
    part = np.zeros(nsed, REAL)
    here = np.zeros(nsed)  # mobility at the node
    work = np.zeros((4, nsed))
    fastest = mob.max()
    cellarea = np.float64(cellside) * np.float64(cellside)
    for inct in range(nsteps):
        loads[:, :] = zero
        for ia in range(nact):
            ix = active[ia] % nx
            iy = active[ia] // nx
            if top[ix, iy] >= sealevel:
                continue
            thick = (abs(qx[ix, iy]) + abs(qy[ix, iy])) * coeff
            c = active[ia]
            # the classes the waves cannot lift stay here
            for i in range(nsed):
                here[i] = mob[i] if mobile[i // ncopy, ix, iy] else 0.0
            top[ix, iy] = top[ix, iy] - erode_column(
                store[c], count, rock[c], loads[ia], here, thick / fastest,
                mixing, thick, STEP, work)
        for ia in range(nact):
            ix = active[ia] % nx
            iy = active[ia] // nx
            vx = qx[ix, iy]
            vy = qy[ix, iy]
            speed = abs(vx) + abs(vy)
            if speed <= 0:
                continue
            for k in range(2):
                if k == 0:
                    f = abs(vx) / speed
                    ixd = ix + 1 if vx > 0 else ix - 1
                    iyd = iy
                else:
                    f = abs(vy) / speed
                    ixd = ix
                    iyd = iy + 1 if vy > 0 else iy - 1
                if f <= 0:
                    continue
                for i in range(nsed):
                    part[i] = loads[ia, i] * f
                # edges: west, east, south, north
                if (ixd < 0 and closed[0]) or (ixd >= nx and closed[1]) or \
                        (iyd < 0 and closed[2]) or (iyd >= ny and closed[3]):
                    ixd = ix  # nothing crosses a closed edge: stays here
                    iyd = iy
                if ixd < 0 or ixd >= nx or iyd < 0 or iyd >= ny:
                    for i in range(nsed):
                        lost += np.float64(part[i]) * cellarea
                        lost_each[i] += np.float64(part[i]) * cellarea
                    continue
                if top[ixd, iyd] >= sealevel:  # dry: stays here
                    ixd = ix
                    iyd = iy
                c = iyd * nx + ixd
                top[ixd, iyd] = top[ixd, iyd] + lay_column(
                    store[c], count, part)
    return lost


def drift_rate(fields, efficiency):
    """(qx, qy) in m2/ka from the wave-front fields"""
    q = float(efficiency) * fields['dissipation'] * fields['cratio'] / \
        ((RHO_S - RHO) * G) * SECONDS_PER_KA
    return (q * fields['sx']).astype(REAL), (q * fields['sy']).astype(REAL)


def drift_sediment(top, strata, cellside, timebeg, timeend, sealevel,
                   fields, efficiency, period, diameters_mm, mobility,
                   mixing_depth, lost_each=None, edges=None):
    """Move the sediment onshore (mobility: of each sediment; mixing_depth:
    mixing layer, m); returns the volume (m3) carried out over
    the grid edges. lost_each: an array, one value per sediment, to which
    the volume of each carried out is added (None: not kept)"""
    nx, ny = top.shape
    duration = REAL(REAL(timeend) - REAL(timebeg))
    if efficiency <= 0 or duration <= 0:
        return 0.0
    qx, qy = drift_rate(fields, efficiency)
    mobile = mobile_classes(fields['ubot'], period, diameters_mm)
    return _drift(top, strata.store, strata.count, strata.basement,
                  copy_mobility(mobility, strata.nsed, strata.ncopy),
                  float(mixing_depth), strata.ncopy, REAL(cellside), duration,
                  REAL(sealevel), qx, qy, mobile,
                  np.zeros(strata.nsed) if lost_each is None else lost_each,
                  np.array([e == 'closed' for e in (edges or ['open'] * 4)],
                           np.bool_))
