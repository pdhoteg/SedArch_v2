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
threshold of Soulsby and Whitehouse (1997). The rest of the eroded load
stays where it was. The load moves to the downstream neighbours (by the
parts of q along x and y), in increments of at most 0.1 m; what reaches
dry land stays at the last wet node.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.packed import (Packed, col_deposit_all, col_erode,
                           merge_top_layers)
from ..core.sediment_column import SedColumn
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
def _drift(top, sed, nlay, trans, iord, nsed, ngroup, cellside, duration,
           sealevel, qx, qy, mobile, equiv_per_thick):
    nx, ny = top.shape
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
        return False, lost
    nsteps = int(np.ceil(thickmax / REAL(0.1)))
    nsteps = min(max(nsteps, 1), MAX_INCREMENTS)
    coeff = duration / (cellside * REAL(nsteps))
    nact = len(active)
    loads = np.zeros((nact, nsed), sed.dtype)
    part = np.zeros(nsed, sed.dtype)
    stay = np.zeros(nsed, sed.dtype)
    cellarea = np.float64(cellside) * np.float64(cellside)
    for c in range(sed.shape[0]):
        nlay[c] += 2
    for inct in range(nsteps):
        loads[:, :] = zero
        for ia in range(nact):
            ix = active[ia] % nx
            iy = active[ia] // nx
            if top[ix, iy] >= sealevel:
                continue
            thick = (abs(qx[ix, iy]) + abs(qy[ix, iy])) * coeff
            c = active[ia]
            top[ix, iy] = top[ix, iy] + col_erode(
                sed[c], nlay[c], loads[ia], thick * equiv_per_thick, True,
                thick, trans, iord, nsed)
            # the classes the waves cannot lift stay here
            for i in range(nsed):
                stay[i] = zero
                if not mobile[i // ngroup, ix, iy]:
                    stay[i] = loads[ia, i]
                    loads[ia, i] = zero
            top[ix, iy] = top[ix, iy] + col_deposit_all(
                sed[c, nlay[c] - 1], stay, nsed)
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
                if ixd < 0 or ixd >= nx or iyd < 0 or iyd >= ny:
                    for i in range(nsed):
                        lost += np.float64(part[i]) * cellarea
                    continue
                if top[ixd, iyd] >= sealevel:  # dry: stays here
                    ixd = ix
                    iyd = iy
                c = iyd * nx + ixd
                top[ixd, iyd] = top[ixd, iyd] + col_deposit_all(
                    sed[c, nlay[c] - 1], part, nsed)
    merge_top_layers(sed, nlay, nsed)
    for c in range(sed.shape[0]):
        if nlay[c] >= 2:
            nlay[c] -= 1
    return True, lost


def drift_rate(fields, efficiency):
    """(qx, qy) in m2/ka from the wave-front fields"""
    q = float(efficiency) * fields['dissipation'] * fields['cratio'] / \
        ((RHO_S - RHO) * G) * SECONDS_PER_KA
    return (q * fields['sx']).astype(REAL), (q * fields['sy']).astype(REAL)


def drift_sediment(top, columns, cellside, timebeg, timeend, sealevel,
                   fields, efficiency, period, diameters_mm):
    """Move the sediment onshore; returns the volume (m3) carried out over
    the grid edges"""
    nx, ny = top.shape
    duration = REAL(REAL(timeend) - REAL(timebeg))
    if efficiency <= 0 or duration <= 0:
        return 0.0
    qx, qy = drift_rate(fields, efficiency)
    mobile = mobile_classes(fields['ubot'], period, diameters_mm)
    p = Packed(columns, extra=2)
    moved, lost = _drift(top, p.sed, p.nlay, p.trans, p.iord, p.nsed,
                         SedColumn.ngroup, REAL(cellside), duration,
                         REAL(sealevel), qx, qy, mobile,
                         REAL(REAL(1.0) / SedColumn.max_trans()))
    if moved:
        p.unpack()
    return lost
