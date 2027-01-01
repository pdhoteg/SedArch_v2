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
"""Kinematic faults (normal, reverse, strike-slip, oblique).

Each fault is a surface trace (polyline, model coordinates in m), a dip, a
rake (or a type) and a slip rate (m/ka) with an optional time curve
(multiplier). The horizontal motion of the hanging-wall side relative to
the other side is built from the rake: a dip-slip part (opening or closing
normal to the reference strike) and a strike-slip part (parallel to it).
At each trace segment the component of that motion normal to the segment
gives the vertical motion (throw = opening * tan(dip), shared between the
hanging wall and the footwall by the footwall ratio; sag = opening *
tan(dip) / 2 on each side at bends of a strike-slip fault: the drop of a
keystone between two facing faults of that dip). This is geometry, not a
published law. Each node moves with the piece of the trace nearest to it, so
the motion does not depend on the number of points the trace is drawn with.
Where the nearest point is a bend, the opening is taken normal to the line
from the bend to the node, as on an arc of no radius. The motion tapers to
zero at the fault tips.

Profile across the fault: decay (exponential on each side), inclined shear
(listric fault, antithetic shear in the hanging wall), trishear (blind
fault with a triangular shear zone ahead of its tip), elastic (Okada 1985
dislocation in a half-space), fault bend (ramp between two flats) and
detachment fold (cosine fold over a detachment).

Linkage: a fault with link_to = j hard-links to fault j once its
accumulated slip reaches link_threshold (the traces are joined across the
relay). Lateral motion: the sediment columns move horizontally with the
faults marked lateral, by whole cells; columns pulled apart share their
layers, columns pushed together join them.

The displacement per m of slip is computed once at every node (double
precision, numba kernels) and added to TECTONICS.
"""

from __future__ import annotations

import copy
import math
import sys

import numpy as np

from .._jit import njit
from ..io.numbers import format_g
from ..core.curves import Curve
from ..core.strata import layer_thickness
from ..numerics import COMPLEX, REAL

PI = 3.14159265358979323846
NEAR = 1e-6  # two distances are the same within this part of a cell
NORMAL, REVERSE, DEXTRAL, SINISTRAL, RAKE = 1, 2, 3, 4, 5
ELLIPTICAL, BELL, NONE = 1, 2, 3
DECAY, INCLINED_SHEAR, TRISHEAR, ELASTIC, FAULT_BEND, DETACHMENT_FOLD = \
    1, 2, 3, 4, 5, 6
_TYPE_NAMES = {NORMAL: 'normal', REVERSE: 'reverse',
               DEXTRAL: 'dextral strike-slip',
               SINISTRAL: 'sinistral strike-slip'}
_TAPER_NAMES = {ELLIPTICAL: 'elliptical', BELL: 'bell'}
_PROFILE_NAMES = {INCLINED_SHEAR: 'inclined shear', TRISHEAR: 'trishear',
                  ELASTIC: 'elastic dislocation',
                  FAULT_BEND: 'fault-bend fold',
                  DETACHMENT_FOLD: 'detachment fold'}


def _norm(x, y):
    return math.sqrt(x * x + y * y)


def _unit(x, y):
    n = _norm(x, y)
    return (1.0 / n * x, 1.0 / n * y) if n > 0 else (x, y)


def _hw_normal(rx, ry, hwside):
    return (hwside * ry, -hwside * rx)


class Fault:
    def __init__(self):
        self.trace = np.zeros(0, COMPLEX)
        self.factor = REAL(0)
        self.type = NORMAL
        self.rake = REAL(-90)
        self.dip = REAL(60)
        self.hwside = 1
        self.strike = REAL(0)
        self.hwdecay = REAL(4000)
        self.fwdecay = REAL(2000)
        self.fwratio = REAL(0.25)
        self.taper = ELLIPTICAL
        self.length = REAL(0)
        self.time_curve = Curve()
        self.link = -1
        self.link_threshold = REAL(0)
        self.response = np.zeros((0, 0), REAL)
        self.lateral = False
        self.latdecay = REAL(0)
        self.ux = np.zeros((0, 0), REAL)
        self.uy = np.zeros((0, 0), REAL)
        self.side = np.zeros((0, 0), np.int8)
        self.profile = DECAY
        self.detach = REAL(6000)
        self.shearangle = REAL(60)
        self.tip0 = REAL(0)
        self.tip = REAL(0)
        self.triangle = REAL(60)
        self.propagation = REAL(0)
        self.bottom = REAL(10000)
        self.flat = REAL(0)
        self.foldwidth = REAL(0)


# ---------------------------------------------------------------------------
# Profiles

@njit
def _inclined_shear_shape(x, tand, d, tans):
    """Hanging-wall subsidence at distance x from the trace, relative to
    that at the trace (listric fault, antithetic shear)"""
    if x <= 0:
        return 1.0
    k = tand / d
    lo = 0.0
    hi = x
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        f = mid + d * (1.0 - math.exp(-k * mid)) * tans - x
        if f > 0:
            hi = mid
        else:
            lo = mid
    return math.exp(-k * 0.5 * (lo + hi))


@njit
def _trishear_shape(x, sind, cosd, tip, m):
    """Vertical surface velocity at signed distance x per unit of reverse
    slip, relative to the rigid hanging wall (Zehnder and Allmendinger
    2000)"""
    tx = tip * cosd / sind
    px = x - tx
    pz = tip
    lx = -px * cosd + pz * sind
    ly = px * sind + pz * cosd
    if lx <= 0 or ly >= lx * m:
        vx = 1.0 if ly > 0 else 0.0
        vy = 0.0
    elif ly <= -lx * m:
        vx = 0.0
        vy = 0.0
    else:
        r = ly / (lx * m)
        vx = 0.5 * (r + 1.0)
        vy = 0.25 * m * (r * r - 1.0)
    return (vx * sind + vy * cosd) / sind


@njit
def _response(nx, ny, cs, px, py, dirx, diry, seglen, cum, thr, sag, dmx,
              dmy, smx, smy, setback, total, hwside, taper_kind, hwdecay,
              fwdecay, profile, hwshare, fwshare, sind, cosd, tandip,
              tanshear, tanapex, band0, band1, sheet, detach, tip,
              foldwidth, lateral, latdecay, hmx, hmy, resp, ux, uy, side):
    nseg = seglen.size
    for j in range(ny):
        for i in range(nx):
            pxi = i * cs
            pyj = j * cs
            # Closest point of the trace
            kbest = 0
            tbest = 0.0
            traw = 0.0
            d2best = -1.0
            for k in range(nseg):
                t = ((pxi - px[k]) * dirx[k] + (pyj - py[k]) * diry[k]) / \
                    seglen[k]
                tc = 0.0 if t < 0 else (1.0 if t > 1 else t)
                f = tc * seglen[k]
                qx = px[k] + f * dirx[k]
                qy = py[k] + f * diry[k]
                ex = pxi - qx
                ey = pyj - qy
                d2 = ex * ex + ey * ey
                if d2best < 0 or d2 < d2best:
                    d2best = d2
                    kbest = k
                    tbest = tc
                    traw = t
            f = tbest * seglen[kbest]
            qx = px[kbest] + f * dirx[kbest]
            qy = py[kbest] + f * diry[kbest]
            s = cum[kbest] + tbest * seglen[kbest]
            dist = math.sqrt(d2best)
            if nseg > 1 and dist <= NEAR * cs:  # on the trace
                dist = 0.0
            # Side: at an inner vertex the mean direction of both segments
            rx = dirx[kbest]
            ry = diry[kbest]
            inner = False
            sx = 0.0
            sy = 0.0
            if f <= NEAR * cs and kbest > 0:
                sx = dirx[kbest - 1] + dirx[kbest]
                sy = diry[kbest - 1] + diry[kbest]
                inner = True
            elif seglen[kbest] - f <= NEAR * cs and kbest < nseg - 1:
                sx = dirx[kbest] + dirx[kbest + 1]
                sy = diry[kbest] + diry[kbest + 1]
                inner = True
            if inner:
                n = math.sqrt(sx * sx + sy * sy)
                if n > 0:
                    rx = 1.0 / n * sx
                    ry = 1.0 / n * sy
                else:
                    rx = sx
                    ry = sy
            if math.sqrt(rx * rx + ry * ry) == 0:
                rx = dirx[kbest]
                ry = diry[kbest]
            sd = rx * (pyj - qy) - ry * (pxi - qx)
            hangingwall = sd < 0 if hwside == 1 else sd > 0
            if nseg > 1 and abs(sd) <= NEAR * cs:
                # However the line is drawn a node on it is on the footwall
                hangingwall = False
            # Throw and sag per m of slip: of the nearest piece (the mean
            # where several are as near), at a bend of the opening along the
            # line from the bend to the node
            throwunit = thr[kbest]
            sagunit = sag[kbest]
            if inner and math.hypot(sx, sy) < 2.0 - 1e-12:  # a bend
                ox = hwside * ry
                oy = -hwside * rx
                if dist > 0:
                    f = (1.0 if hangingwall else -1.0) / dist
                    ox = f * (pxi - qx)
                    oy = f * (pyj - qy)
                throwunit = (dmx * ox + dmy * oy) * tandip
                sagunit = (smx * ox + smy * oy) * tandip / 2.0
            elif nseg > 1:
                throwunit = 0.0
                sagunit = 0.0
                m = 0
                last = -2  # (pieces that meet in the nearest point count once)
                for k in range(nseg):
                    t = ((pxi - px[k]) * dirx[k] + (pyj - py[k]) *
                         diry[k]) / seglen[k]
                    tc = 0.0 if t < 0 else (1.0 if t > 1 else t)
                    f = tc * seglen[k]
                    ex = pxi - (px[k] + f * dirx[k])
                    ey = pyj - (py[k] + f * diry[k])
                    if math.sqrt(ex * ex + ey * ey) <= dist + NEAR * cs:
                        if last != k - 1 or f > NEAR * cs:
                            throwunit += thr[k]
                            sagunit += sag[k]
                            m += 1
                        last = k
                throwunit /= m
                sagunit /= m
            if setback > 0:
                # The fault at depth: nearer to the hanging wall
                beyond = 0.0
                if kbest == 0 and traw < 0:
                    beyond = -traw * seglen[0]
                elif kbest == nseg - 1 and traw > 1:
                    beyond = (traw - 1) * seglen[nseg - 1]
                across = dist
                if beyond > 0:
                    across = abs(sd)
                across = (across if hangingwall else -across) - setback
                hangingwall = across > 0
                dist = math.sqrt(beyond * beyond + across * across)
            # Along-strike taper
            decay = hwdecay if hangingwall else fwdecay
            taper = 1.0
            if taper_kind == 3:
                beyond = 0.0
                if kbest == 0 and traw < 0:
                    beyond = -traw * seglen[0]
                elif kbest == nseg - 1 and traw > 1:
                    beyond = (traw - 1) * seglen[nseg - 1]
                if beyond > 0:
                    taper = math.exp(-beyond / decay)
            else:
                u = 2.0 * s / total - 1.0
                e = 1.0 - u * u
                if e < 0:
                    e = 0.0
                taper = e * e if taper_kind == 2 else math.sqrt(e)
            # Across the fault
            expdecay = math.exp(-dist / decay)
            xs = dist if hangingwall else -dist
            band = xs >= band0 and xs < band1
            if nseg > 1 and dist == 0:  # (the footwall does not rise)
                band = False
            if profile == 5:
                dz = -throwunit if band else 0.0
                dz -= sagunit * expdecay
                resp[i, j] = dz * taper
            elif profile == 6:
                w = foldwidth
                shape = 0.5 * (1.0 + math.cos(PI * dist / w)) \
                    if dist < w else 0.0
                dz = -throwunit / sind * detach / w * shape
                dz -= sagunit * expdecay
                resp[i, j] = dz * taper
            elif profile == 2 or profile == 3:
                if profile == 2:
                    if hangingwall:
                        dz = -throwunit * hwshare * _inclined_shear_shape(
                            dist, tandip, detach, tanshear)
                    else:
                        dz = throwunit * fwshare * expdecay
                else:
                    g = _trishear_shape(dist if hangingwall else -dist, sind,
                                        cosd, tip, tanapex)
                    dz = -throwunit * hwshare * g * \
                        (expdecay if hangingwall else 1.0)
                    if not hangingwall:
                        dz += throwunit * fwshare * expdecay
                dz -= sagunit * expdecay
                resp[i, j] = dz * taper
            else:
                dz = -throwunit * hwshare if hangingwall else \
                    throwunit * fwshare
                dz -= sagunit
                resp[i, j] = dz * expdecay * taper
            # Lateral motion: half of it on each side, the other way
            if lateral:
                beyond_tip = (kbest == 0 and traw < 0) or \
                    (kbest == nseg - 1 and traw > 1)
                side[i, j] = 0 if beyond_tip else \
                    (1 if (hangingwall or sheet) else -1)
                fl = (0.5 if hangingwall else -0.5) * taper
                if profile == 5:
                    if hangingwall or sheet:
                        fl = (1.0 if band else 1.0 / cosd) * taper
                    else:
                        fl = 0.0
                elif profile == 6:
                    fl /= cosd
                if latdecay > 0:
                    fl *= math.exp(-dist / latdecay)
                ux[i, j] = fl * hmx
                uy[i, j] = fl * hmy


# ---------------------------------------------------------------------------
# Okada (1985) surface displacement of a rectangular dislocation

@njit
def _ok_i5(sd, cd, nu, xi, eta, q, r, db):
    if cd > 1e-12:
        if xi == 0:
            return 0.0
        x = math.sqrt(xi * xi + q * q)
        return (1 - 2 * nu) * 2.0 / cd * math.atan(
            (eta * (x + q * cd) + x * (r + x) * sd) / (xi * (r + x) * cd))
    return -(1 - 2 * nu) * xi * sd / (r + db)


@njit
def _ok_i4(sd, cd, nu, eta, q, r, db):
    if cd > 1e-12:
        return (1 - 2 * nu) / cd * (math.log(max(r + db, 1e-12)) -
                                    sd * math.log(max(r + eta, 1e-12)))
    return -(1 - 2 * nu) * q / (r + db)


@njit
def _ok_i1(sd, cd, nu, xi, eta, q, r):
    db = eta * sd - q * cd
    if cd > 1e-12:
        return (1 - 2 * nu) * (-xi / (cd * (r + db))) - sd / cd * \
            _ok_i5(sd, cd, nu, xi, eta, q, r, db)
    return -(1 - 2 * nu) / 2 * xi * q / ((r + db) * (r + db))


@njit
def _ok_i3(sd, cd, nu, eta, q, r):
    yb = eta * cd + q * sd
    db = eta * sd - q * cd
    le = math.log(max(r + eta, 1e-12))
    if cd > 1e-12:
        return (1 - 2 * nu) * (yb / (cd * (r + db)) - le) + sd / cd * \
            _ok_i4(sd, cd, nu, eta, q, r, db)
    return (1 - 2 * nu) / 2 * (eta / (r + db) + yb * q / ((r + db) *
                                                          (r + db)) - le)


@njit
def _ok_i2(sd, cd, nu, eta, q, r):
    return (1 - 2 * nu) * (-math.log(max(r + eta, 1e-12))) - \
        _ok_i3(sd, cd, nu, eta, q, r)


@njit
def _ok_corner(sd, cd, nu, xi, eta, q, u1, u2, u):
    r = math.sqrt(xi * xi + eta * eta + q * q)
    re = max(r + eta, 1e-12)
    rx = max(r + xi, 1e-12)
    db = eta * sd - q * cd
    at = math.atan(xi * eta / (q * r)) if q != 0 else 0.0
    i1 = _ok_i1(sd, cd, nu, xi, eta, q, r)
    # Strike slip
    xs = xi * q / (r * re) + at + i1 * sd
    ys = (eta * cd + q * sd) * q / (r * re) + q * cd / re + \
        _ok_i2(sd, cd, nu, eta, q, r) * sd
    zs = db * q / (r * re) + q * sd / re + \
        _ok_i4(sd, cd, nu, eta, q, r, db) * sd
    # Dip slip
    xd = q / r - _ok_i3(sd, cd, nu, eta, q, r) * sd * cd
    yd = (eta * cd + q * sd) * q / (r * rx) + cd * at - i1 * sd * cd
    zd = db * q / (r * rx) + sd * at - \
        _ok_i5(sd, cd, nu, xi, eta, q, r, db) * sd * cd
    c = -1.0 / (2.0 * PI)
    u[0] = c * (u1 * xs + u2 * xd)
    u[1] = c * (u1 * ys + u2 * yd)
    u[2] = c * (u1 * zs + u2 * zd)


@njit
def _ok_surface(sd, cd, nu, x, y, d, ln, w, u1, u2, u, a, b, c, e):
    p = y * cd + d * sd
    q = y * sd - d * cd
    _ok_corner(sd, cd, nu, x, p, q, u1, u2, a)
    _ok_corner(sd, cd, nu, x, p - w, q, u1, u2, b)
    _ok_corner(sd, cd, nu, x - ln, p, q, u1, u2, c)
    _ok_corner(sd, cd, nu, x - ln, p - w, q, u1, u2, e)
    for i in range(3):
        u[i] = a[i] - b[i] - c[i] + e[i]


@njit
def _elastic(nx, ny, cs, px, py, dirx, diry, seglen, cum, total, hwside,
             taper_kind, sd, cd, top, bottom, lateral, hmx, hmy, resp, ux,
             uy):
    """Response (and lateral motion) from the Okada solution, the trace cut
    into patches with the slip tapered"""
    nu = 0.25
    cotd = cd / sd
    width = (bottom - top) / sd
    plen = total / 40.0
    u = np.zeros(3)
    wa = np.zeros(3)
    wb = np.zeros(3)
    wc = np.zeros(3)
    we = np.zeros(3)
    for k in range(seglen.size):
        nsub = 1 if taper_kind == 3 else \
            max(1, int(math.ceil(seglen[k] / plen - 1e-9)))
        sl = seglen[k] / nsub
        nkx = hwside * diry[k]  # dip direction
        nky = -hwside * dirx[k]
        svx = -nky  # strike: dips to its right
        svy = nkx
        awx = -nkx
        awy = -nky
        u1 = hmx * svx + hmy * svy
        u2 = -(hmx * nkx + hmy * nky) / cd
        for m in range(nsub):
            s0 = m * sl
            smid = cum[k] + s0 + sl / 2.0
            taper = 1.0
            if taper_kind != 3:
                uu = 2.0 * smid / total - 1.0
                e = max(0.0, 1.0 - uu * uu)
                taper = e * e if taper_kind == 2 else math.sqrt(e)
            if taper <= 0:
                continue
            f = s0 if hwside > 0 else s0 + sl
            ax = px[k] + f * dirx[k]
            ay = py[k] + f * diry[k]
            g = bottom * cotd
            b0x = ax + g * nkx
            b0y = ay + g * nky
            for j in range(ny):
                for i in range(nx):
                    rx = i * cs - b0x
                    ry = j * cs - b0y
                    _ok_surface(sd, cd, nu, rx * svx + ry * svy,
                                rx * awx + ry * awy, bottom, sl, width,
                                u1 * taper, u2 * taper, u, wa, wb, wc, we)
                    resp[i, j] = resp[i, j] + REAL(u[2])
                    if lateral:
                        ux[i, j] = ux[i, j] + REAL(u[0] * svx + u[1] * awx)
                        uy[i, j] = uy[i, j] + REAL(u[0] * svy + u[1] * awy)


def fault_response(fault: Fault, nx, ny, cellside, setback=0.0) -> bool:
    """The vertical displacement per m of slip of one fault (and its
    lateral motion and sides, if lateral) on the nx x ny grid. setback: the
    fault lies this far (m) from its trace, on the hanging-wall side"""
    npts = len(fault.trace)
    cellside = REAL(cellside)
    if npts < 2 or nx <= 0 or ny <= 0 or cellside <= 0:
        return False
    nseg = npts - 1
    px = np.array([float(REAL(c.real)) for c in fault.trace])
    py = np.array([float(REAL(c.imag)) for c in fault.trace])
    seglen = np.zeros(nseg)
    cum = np.zeros(nseg)
    thr = np.zeros(nseg)
    sag = np.zeros(nseg)
    dirx = np.zeros(nseg)
    diry = np.zeros(nseg)
    total = 0.0
    for k in range(nseg):
        dx = float(px[k + 1]) - float(px[k])
        dy = float(py[k + 1]) - float(py[k])
        ln = _norm(dx, dy)
        if ln <= 0:
            return False
        seglen[k] = ln
        dirx[k] = 1.0 / ln * dx
        diry[k] = 1.0 / ln * dy
        cum[k] = total
        total += ln
    fault.length = REAL(total)

    # Horizontal motion of the hanging wall per m of slip, from the rake,
    # relative to the reference strike
    rx, ry = _unit(float(px[-1]) - float(px[0]), float(py[-1]) -
                   float(py[0]))
    if fault.strike != 0:
        az = float(fault.strike) * PI / 180.0
        rx, ry = math.sin(az), math.cos(az)
    if _norm(rx, ry) == 0:
        rx, ry = float(dirx[0]), float(diry[0])
    nrx, nry = _hw_normal(rx, ry, fault.hwside)
    rake = float(fault.rake) * PI / 180.0
    dip = float(fault.dip) * PI / 180.0
    opening = -math.sin(rake) * math.cos(dip)
    strikeslip = -math.cos(rake)
    dmx, dmy = opening * nrx, opening * nry
    smx, smy = strikeslip * nry, strikeslip * -nrx  # rotCW(nref)
    hmx, hmy = dmx + smx, dmy + smy
    tandip = math.sin(dip) / math.cos(dip)
    for k in range(nseg):
        nkx, nky = _hw_normal(float(dirx[k]), float(diry[k]), fault.hwside)
        thr[k] = (dmx * nkx + dmy * nky) * tandip
        sag[k] = (smx * nkx + smy * nky) * tandip / 2.0
    ratio = float(fault.fwratio) if fault.fwratio > 0 else 0.0
    hwshare = 1.0 / (1.0 + ratio)
    fwshare = ratio / (1.0 + ratio)
    sind, cosd = math.sin(dip), math.cos(dip)
    shear = float(fault.shearangle) * PI / 180.0
    tanshear = math.cos(shear) / math.sin(shear)
    halfapex = float(fault.triangle) * PI / 360.0
    tanapex = math.sin(halfapex) / math.cos(halfapex)
    kink = cosd / sind + sind / (1.0 + cosd)
    band0 = float(fault.flat) * kink
    band1 = float(fault.detach) * kink
    sheet = fault.profile == FAULT_BEND and fault.flat > 0
    resp = np.zeros((nx, ny), REAL)
    lateral = bool(fault.lateral)
    if lateral:
        ux = np.zeros((nx, ny), REAL)
        uy = np.zeros((nx, ny), REAL)
        side = np.zeros((nx, ny), np.int8)
    else:
        ux = np.zeros((1, 1), REAL)
        uy = np.zeros((1, 1), REAL)
        side = np.zeros((1, 1), np.int8)
    cs = float(cellside)
    _response(nx, ny, cs, px, py, dirx, diry, seglen, cum, thr, sag,
              dmx, dmy, smx, smy, float(setback), total,
              int(fault.hwside), int(fault.taper),
              float(fault.hwdecay), float(fault.fwdecay),
              int(fault.profile), hwshare, fwshare, sind, cosd, tandip,
              tanshear, tanapex, band0, band1, sheet, float(fault.detach),
              float(fault.tip), float(fault.foldwidth), lateral,
              float(fault.latdecay), hmx, hmy, resp, ux, uy, side)
    if fault.profile == ELASTIC:
        resp = np.zeros((nx, ny), REAL)
        if lateral:
            ux = np.zeros((nx, ny), REAL)
            uy = np.zeros((nx, ny), REAL)
        top = max(float(fault.tip), 0.1 * cs)
        bottom = max(float(fault.bottom), top + cs)
        _elastic(nx, ny, cs, px, py, dirx, diry, seglen, cum, total,
                 int(fault.hwside), int(fault.taper), sind, cosd, top,
                 bottom, lateral, hmx, hmy, resp, ux, uy)
    fault.response = resp
    if lateral:
        fault.ux, fault.uy, fault.side = ux, uy, side
    return True


# ---------------------------------------------------------------------------
# Linkage

def join_traces(a, b):
    """Join two fault traces into one: b is put after a along the direction
    of a, reversed if it runs the other way; where they overlap along
    strike the overlap is cut by a breaching segment from a at the start of
    b to b at the end of a. Returns (joined, reversed); joined is None if
    they cannot be joined (one inside the other along strike)"""
    if len(a) < 2 or len(b) < 2:
        return None, False
    pa = [(REAL(c.real), REAL(c.imag)) for c in a]
    pb = [(REAL(c.real), REAL(c.imag)) for c in b]
    rx, ry = _unit(float(pa[-1][0]) - float(pa[0][0]),
                   float(pa[-1][1]) - float(pa[0][1]))

    def u(pt):
        return float(pt[0]) * rx + float(pt[1]) * ry

    reversed_ = False
    if u(pb[-1]) < u(pb[0]):
        pb.reverse()
        reversed_ = True
    a_first = u(pa[0]) + u(pa[-1]) <= u(pb[0]) + u(pb[-1])
    p = pa if a_first else pb  # first
    q = pb if a_first else pa  # second
    ua = u(q[0])  # cut of the first trace
    ub = u(p[-1])  # cut of the second trace
    joined = []

    def push(pt):
        if not joined or math.hypot(float(pt[0]) - float(joined[-1][0]),
                                    float(pt[1]) - float(joined[-1][1])) \
                > 1e-3:
            joined.append(pt)

    def lerp(p0, p1, t):
        return (REAL(float(p0[0]) + t * float(REAL(p1[0] - p0[0]))),
                REAL(float(p0[1]) + t * float(REAL(p1[1] - p0[1]))))

    def result():
        if len(joined) < 2:
            return None, reversed_
        return np.array([complex(float(x), float(y)) for x, y in joined],
                        COMPLEX), reversed_

    if ua >= ub:  # no overlap: join the tips
        for pt in p:
            push(pt)
        for pt in q:
            push(pt)
        return result()
    if ua <= u(p[0]) or ub >= u(q[-1]):
        return None, reversed_
    k = 1
    while k < len(p) and u(p[k]) < ua:
        k += 1
    if k == len(p):
        return None, reversed_
    for m in range(k):
        push(p[m])
    t = (ua - u(p[k - 1])) / (u(p[k]) - u(p[k - 1]))
    push(lerp(p[k - 1], p[k], t))
    m = len(q) - 1
    while m > 0 and u(q[m - 1]) > ub:
        m -= 1
    if m == 0:
        return None, reversed_
    t = (ub - u(q[m - 1])) / (u(q[m]) - u(q[m - 1]))
    push(lerp(q[m - 1], q[m], t))
    for n in range(m, len(q)):
        push(q[n])
    return result()


# ---------------------------------------------------------------------------
# Lateral motion
#
# Columns move by whole cells, and the cells beside a line oblique to the grid
# make steps. Moved along x and along y by themselves, columns would meet at
# one step of the line and part at another, at other times, though the motion
# neither closes nor opens the ground. So the columns beside an oblique line
# are counted along it: place (the column of the grid for a line nearer to
# the x direction, the row for one nearer to y) and number of cells from the
# line. Motion along the line changes the place alone and takes each column
# to a node of its own; only the motion towards the line or away from it,
# the real closing or opening, changes the number.

def line_rows(trace, side, cs):
    """A trace oblique to the grid as (along, u, v, first, slope): along 0 if
    u is x and v is y, 1 if u is y and v is x; u, v the points (m), u rising;
    first[k]: the number in v of the first node beyond the line at place k;
    slope[k]: dv/du of the line there.
    None: parallel to the grid, or not one line along either direction"""
    x = np.array([float(REAL(c.real)) for c in trace])
    y = np.array([float(REAL(c.imag)) for c in trace])
    along = 0 if abs(x[-1] - x[0]) >= abs(y[-1] - y[0]) else 1
    for a in (along, 1 - along):
        u, v = (x, y) if a == 0 else (y, x)
        if u[-1] < u[0]:
            u, v = u[::-1], v[::-1]
        if np.all(np.diff(u) > 0):
            break
    else:
        return None
    if np.all(v == v[0]):
        return None
    s = side if a == 0 else side.T
    nu, nv = s.shape
    first = np.zeros(nu, np.int64)
    slope = np.zeros(nu)
    for k in range(nu):
        w = _line_at(u, v, len(u), k * cs) / cs
        j = min(max(np.searchsorted(u, k * cs) - 1, 0), len(u) - 2)
        slope[k] = (v[j + 1] - v[j]) / (u[j + 1] - u[j])
        r = math.floor(w + 0.5)
        if abs(w - r) > NEAR:
            first[k] = math.ceil(w)
        else:  # a node on the line lies on the side its own side says
            first[k] = r + 1 if 0 <= r < nv - 1 and s[k, r] != s[k, r + 1] \
                else r
    return a, u, v, first, slope


@njit
def _line_at(u, v, m, x):
    """v of a line of m points at x, its end pieces drawn on"""
    k = 0
    while k < m - 2 and x > u[k + 1]:
        k += 1
    return v[k] + (v[k + 1] - v[k]) * ((x - u[k]) / (u[k + 1] - u[k]))


@njit
def _from_lines(nx, ny, cs, rx, ry, px, py, line, along, us, vs, npts):
    """Take the rise of the line out of the motion made since px, py: what
    is left across is the motion away from the line"""
    for iy in range(ny):
        for ix in range(nx):
            f = line[ix, iy]
            if f < 0:
                continue
            if along[f] == 0:
                if rx[ix, iy] != px[ix, iy]:
                    ry[ix, iy] -= REAL(
                        _line_at(us[f], vs[f], npts[f], ix * cs + rx[ix, iy]) -
                        _line_at(us[f], vs[f], npts[f], ix * cs + px[ix, iy]))
            elif ry[ix, iy] != py[ix, iy]:
                rx[ix, iy] -= REAL(
                    _line_at(us[f], vs[f], npts[f], iy * cs + ry[ix, iy]) -
                    _line_at(us[f], vs[f], npts[f], iy * cs + py[ix, iy]))


@njit
def _same_side(sides, ax, ay, bx, by):
    for i in range(sides.shape[0]):
        a = sides[i, ax, ay]
        b = sides[i, bx, by]
        if a != 0 and b != 0 and a != b:
            return False
    return True


@njit
def _beside_line(nx, ny, cs, qx, qy, rx, ry, owed, along, first, slope,
                 sides):
    """(x, y, stopped, owed): node that a column beside an oblique line goes
    to, (-1, -1) off the grid. A column that comes to the line stops there and
    keeps the part of its motion along the line alone; owed (m, in the
    direction places are counted in): what of this is less than a cell"""
    u, v, nu, ru, rv = (qx, qy, nx, rx, ry) if along == 0 else \
        (qy, qx, ny, ry, rx)
    a = u + int(math.floor(np.float64(ru) / cs + 0.5))
    k = v - first[u]
    to = k + int(math.floor(np.float64(rv) / cs + 0.5))
    stopped = False
    if (k >= 0) != (to >= 0) and 0 <= a < nu:
        stop = 0 if k >= 0 else -1
        w = first[a] + stop - (1 if k >= 0 else -1)  # beyond the line
        dx, dy = (a, w) if along == 0 else (w, a)
        if dx < 0 or dx >= nx or dy < 0 or dy >= ny or \
                not _same_side(sides, qx, qy, dx, dy):
            # The point of the line nearest to where it would have come
            owed += (to - stop) * cs * slope[u] / (1 + slope[u] ** 2)
            m = int(math.floor(owed / cs + 0.5))
            owed -= m * cs
            a += m
            to = stop
            stopped = True
    if a < 0 or a >= nu:
        return -1, -1, stopped, owed
    w = first[a] + to
    return (a, w, stopped, owed) if along == 0 else (w, a, stopped, owed)


@njit
def _rest(nx, cs, q, d, rx, ry, line, along, first):
    """Motion (x, y) column q has not made yet once it stands at node d"""
    qx, qy, dx, dy = q % nx, q // nx, d % nx, d // nx
    mx = qx - dx
    my = qy - dy
    f = line[qx, qy]
    if f >= 0:
        if along[f] == 0:
            my -= first[f][qx] - first[f][dx]
        else:
            mx -= first[f][qy] - first[f][dy]
    return mx * cs + np.float64(rx[qx, qy]), my * cs + np.float64(ry[qx, qy])


@njit
def _gap_beside_line(nx, ny, cs, px, py, rx, ry, along, first, sides, src,
                     filled):
    """(gap, source) of a node beside an oblique line that no column reached:
    ground that opened at the line (or between columns), which takes its
    layers from the next column away from the line, or ground that came in
    over the edge, a copy of the column there"""
    mx = int(math.floor(np.float64(rx[px, py]) / cs + 0.5))
    my = int(math.floor(np.float64(ry[px, py]) / cs + 0.5))
    u, v, nu, nv, mu, mv = (px, py, nx, ny, mx, my) if along == 0 else \
        (py, px, ny, nx, my, mx)
    k = v - first[u]
    out = 1 if k >= 0 else -1

    def node(a, b):
        return (a, b) if along == 0 else (b, a)

    # The node its ground comes from: across the line, the ground opened here
    a = u - mu
    b = k - mv
    open_ = (b >= 0) != (k >= 0)
    inside = 0 <= a < nu and 0 <= first[a] + b < nv
    if inside and not open_:  # ... or nothing is left between here and it
        w = v
        open_ = 0 <= first[u] - (0 if k >= 0 else 1) < nv
        while open_ and (w - first[u] >= 0) == (k >= 0):
            ax, ay = node(u, w)
            open_ = not filled[ay * nx + ax]
            w -= out
    if open_:
        w = v + out
        while 0 <= w < nv:
            ax, ay = node(u, w)
            if not _same_side(sides, px, py, ax, ay):
                break
            if filled[ay * nx + ax]:
                return True, src[ay * nx + ax]
            w += out
    if inside:  # opened between columns: the one behind
        a = u - (1 if mu > 0 else 0) + (1 if mu < 0 else 0)
        b = k - (1 if mv > 0 else 0) + (1 if mv < 0 else 0)
    a = min(max(a, 0), nu - 1)
    b = min(max(first[a] + b, 0), nv - 1)
    ax, ay = node(a, b)
    if _same_side(sides, px, py, ax, ay):
        return inside, ay * nx + ax
    return inside, -1


@njit
def _lateral_sources(nx, ny, cs, rx_, ry_, sides, src, stack, thrust,
                     slipping, over, buried, line, along, first, slope,
                     owed, share, joins, moving, enters, leaves):
    """line[x, y]: the oblique line the column is counted from (-1: none),
    with along, first and slope (see line_rows); owed: see _beside_line.
    share[p]: the part of the layers of column src[p] that node p holds;
    joins[q]: the node whose column the layers of column q join (-1: none);
    moving[q]: the part of its layers that column q takes along; enters[p]:
    node p holds a copy that came in over the edge; leaves[q]: column q went
    out over the edge"""
    n = nx * ny
    nf = sides.shape[0]
    # Destination of the column of each node (-1: off the grid, or buried
    # under a hanging wall: down)
    dst = np.full(n, -1, np.int64)
    down = np.full(n, -1, np.int64)
    stopped = np.zeros(n, np.bool_)
    owes = np.zeros(n)
    for qy in range(ny):
        for qx in range(nx):
            q = qy * nx + qx
            dx = qx + int(math.floor(np.float64(rx_[qx, qy]) / cs + 0.5))
            dy = qy + int(math.floor(np.float64(ry_[qx, qy]) / cs + 0.5))
            f = line[qx, qy]
            if f >= 0:
                dx, dy, stopped[q], owes[q] = _beside_line(
                    nx, ny, cs, qx, qy, rx_[qx, qy], ry_[qx, qy],
                    owed[qx, qy], along[f], first[f], slope[f], sides)
            if dx < 0 or dx >= nx or dy < 0 or dy >= ny:
                continue
            # Never to the other side of a lateral fault. Stacking: a
            # thrust carries its hanging wall over the footwall, and the
            # footwall moving under the hanging wall is buried there
            under = False
            for i in range(nf):
                sq = sides[i, qx, qy]
                sdd = sides[i, dx, dy]
                if sq == 0 or sdd == 0 or sdd == sq:
                    continue
                if stack and thrust[i]:
                    if not slipping[i]:
                        continue
                    if sq == 1:
                        over[q] = 1
                        continue
                    under = True
                    break
                m = max(abs(qx - dx), abs(qy - dy))
                ex = dx
                ey = dy
                for t in range(1, m + 1):
                    cx = ex + int(math.floor(
                        np.float64(qx - ex) * t / m + 0.5))
                    cy = ey + int(math.floor(
                        np.float64(qy - ey) * t / m + 0.5))
                    sc = sides[i, cx, cy]
                    if sc == 0 or sc == sq:
                        dx = cx
                        dy = cy
                        break
            if under:
                down[q] = dy * nx + dx
                continue
            dst[q] = dy * nx + dx
    # Each node takes the column arriving closest to it
    best = np.zeros(n)
    for q in range(n):
        p = dst[q]
        if p < 0:
            continue
        ex, ey = _rest(nx, cs, q, p, rx_, ry_, line, along, first)
        e = ex * ex + ey * ey
        if stack and src[p] >= 0 and over[q] != over[src[p]]:
            if over[q]:  # The hanging wall covers the footwall
                src[p] = q
                best[p] = e
            continue
        if src[p] >= 0 and stopped[q] != stopped[src[p]]:
            if stopped[src[p]]:  # Ground coming after that stopped at a line
                src[p] = q
                best[p] = e
            continue
        if src[p] < 0 or e < best[p]:
            src[p] = q
            best[p] = e
    # A node no column reaches is filled by stretching the column behind it:
    # the two share its layers. Ground that comes in over the edge of the
    # grid is a copy of the column there
    parts = np.ones(n)
    gap = np.zeros(n, np.bool_)
    filled = src >= 0
    for p in range(n):
        if src[p] >= 0:
            continue
        gap[p] = True
        px = p % nx
        py = p // nx
        f = line[px, py]
        if f >= 0:
            gap[p], src[p] = _gap_beside_line(nx, ny, cs, px, py, rx_, ry_,
                                              along[f], first[f], sides,
                                              src, filled)
            continue
        if dst[p] >= 0:
            ddx = dst[p] % nx - px
            ddy = dst[p] // nx - py
        else:
            ddx = int(math.floor(np.float64(rx_[px, py]) / cs + 0.5))
            ddy = int(math.floor(np.float64(ry_[px, py]) / cs + 0.5))
        fx = px - int(math.floor(np.float64(rx_[px, py]) / cs + 0.5))
        fy = py - int(math.floor(np.float64(ry_[px, py]) / cs + 0.5))
        if fx < 0 or fx >= nx or fy < 0 or fy >= ny:
            gap[p] = False
        ux = px - (1 if ddx > 0 else 0) + (1 if ddx < 0 else 0)
        uy = py - (1 if ddy > 0 else 0) + (1 if ddy < 0 else 0)
        if (ddx == 0 and ddy == 0) or ux < 0 or ux >= nx or uy < 0 or \
                uy >= ny:
            continue
        same = True
        for i in range(nf):
            if not same:
                break
            a = sides[i, px, py]
            b = sides[i, ux, uy]
            same = a == 0 or b == 0 or a == b
        if same:
            src[p] = uy * nx + ux
    # Overridden columns covered by a hanging wall: the column that took
    # their node comes from the hanging-wall side of a lateral fault, theirs
    # from its footwall
    buried[:] = -1
    if stack:
        kept = np.zeros(n, np.bool_)
        for q in range(n):  # where it went, no other took the node
            kept[q] = dst[q] >= 0 and src[dst[q]] == q
        for q in range(n):
            if kept[q]:
                continue
            if down[q] >= 0:
                buried[q] = down[q]
                continue
            p = dst[q]
            if p < 0 or src[p] < 0:
                continue
            w = src[p]
            for i in range(nf):
                if slipping[i] and (sides[i, w % nx, w // nx] == 1 or
                                    over[w]) and \
                        sides[i, q % nx, q // nx] == -1:
                    buried[q] = p
                    break
    for p in range(n):
        if gap[p]:
            parts[p if src[p] < 0 else src[p]] += 1
    # A column whose node another one took joins its layers to those of it
    for q in range(n):
        joins[q] = -1
        leaves[q] = dst[q] < 0 and buried[q] < 0
        if dst[q] >= 0 and src[dst[q]] != q and buried[q] < 0:
            joins[q] = dst[q]
    # The rest of the motion moves with the column
    rx = rx_.copy()
    ry = ry_.copy()
    moved = False
    half = cs / 2
    for p in range(n):
        q = p if src[p] < 0 else src[p]
        src[p] = q
        d = q if dst[q] < 0 else dst[q]
        ex, ey = _rest(nx, cs, q, d, rx, ry, line, along, first)
        if dst[q] < 0 and line[q % nx, q // nx] >= 0:  # it went off the grid
            ex -= cs * math.floor(ex / cs + 0.5)
            ey -= cs * math.floor(ey / cs + 0.5)
        vx = -half if ex < -half else ex
        vx = half if half < vx else vx
        vy = -half if ey < -half else ey
        vy = half if half < vy else vy
        rx_[p % nx, p // nx] = REAL(vx)
        ry_[p % nx, p // nx] = REAL(vy)
        enters[p] = not gap[p] and dst[q] != p  # a whole copy
        share[p] = 1.0 if enters[p] else 1.0 / parts[q]
        if q != p or share[p] != 1 or joins[p] >= 0:
            moved = True
    if len(along):
        for p in range(n):
            owed[p % nx, p // nx] = owes[src[p]]
        for q in range(n):  # layers that stopped, joined to what came after
            if stopped[q] and joins[q] >= 0:
                owed[joins[q] % nx, joins[q] // nx] = owes[q]
    for q in range(n):
        moving[q] = 1.0 / parts[q]
    return moved


# ---------------------------------------------------------------------------
# Displacement below the surface (folding of buried layers)

MAX_LEVELS = 400


@njit
def disp_at(lv, slips, step, ix, iy, depth):
    """Displacement (m) of the ground at depth below node (ix, iy): the sum
    over the faults a of slips[a] times the response at that depth, linear
    between the levels lv[a, k] (depth k * step)"""
    x = max(0.0, depth) / step
    k = min(int(x), MAX_LEVELS - 2)
    f = min(x - k, 1.0)
    u = 0.0
    for a in range(lv.shape[0]):
        r = (1.0 - f) * np.float64(lv[a, k, ix, iy]) + \
            f * np.float64(lv[a, k + 1, ix, iy])
        u += np.float64(slips[a]) * r
    return u


@njit
def fold_columns(store, n, nx, ny, lv, slips, step):
    """Each buried layer thickens or thins by the difference of the
    displacements at its top and base. store, n: the layers and how many
    are in use (see Strata)"""
    for iy in range(ny):
        for ix in range(nx):
            lay = store[iy * nx + ix]
            depth = 0.0
            utop = disp_at(lv, slips, step, ix, iy, 0.0)
            for j in range(n - 1, -1, -1):
                h = layer_thickness(lay, j)
                if h <= 0:
                    continue
                ubase = disp_at(lv, slips, step, ix, iy, depth + h)
                hnew = max(0.0, h + utop - ubase)
                fct = REAL(hnew / h)
                for i in range(lay.shape[1]):
                    lay[j, i] = lay[j, i] * fct
                depth += h
                utop = ubase


@njit
def fold_horizon(top, surface, shift, cut, lv, slips, step):
    """Lower a horizon (not where cut) by the displacement at the surface
    less that at its depth"""
    nx, ny = top.shape
    for iy in range(ny):
        for ix in range(nx):
            if cut[ix, iy]:
                continue
            depth = np.float64(top[ix, iy]) - np.float64(surface[ix, iy]) + \
                np.float64(shift[ix, iy])
            if depth <= 0:
                continue
            down = disp_at(lv, slips, step, ix, iy, 0.0) - \
                disp_at(lv, slips, step, ix, iy, depth)
            shift[ix, iy] = REAL(np.float64(shift[ix, iy]) + down)


# ---------------------------------------------------------------------------

class ColumnSplit:
    """How lateral motion shares the layers of the columns (see
    _lateral_sources)"""

    def __init__(self, n):
        self.share = np.ones(n)
        self.joins = np.full(n, -1, np.int64)
        self.moving = np.ones(n)
        self.enters = np.zeros(n, np.bool_)
        self.leaves = np.zeros(n, np.bool_)
        self.under = np.full(n, -1, np.int64)  # see FaultSet.buried

    def arrays(self):
        return self.share, self.joins, self.moving, self.enters, self.leaves


class FaultSet:
    def __init__(self):
        self.faults = []
        self.slip = []  # accumulated slip of each fault (m)
        self.linked = []  # has linked to its link_to fault
        self.absorbed = []  # joined into another fault
        self.nx = self.ny = 0
        self.cellside = REAL(0)
        self.rx = self.ry = None  # lateral motion not yet moved (m);
        # beside an oblique line its part across is counted from the line
        self.rest = None  # the same after the last move
        self.owed = None  # (m) see _beside_line
        self.rows = None  # the oblique lines (see _oblique_lines)
        self.last_slip = []  # slip of the last interval (m)
        self.buried_ = np.zeros(0, np.int64)  # node an overridden column
        # lies under, or -1
        self.split = None  # how the last lateral motion shared the layers
        self.stack = False
        # Stacking: horizontal motion per m of slip of fault i of the
        # footwall nodes that hold columns of its hanging wall (None: none)
        self.carried_x = []
        self.carried_y = []
        # Displacement below the surface: grids every depth_step m
        self.depth_step = 100.0
        self.depth_resp = []
        # Thrust sequence
        self.seq_rule = 0  # 0 none, 1 slip, 2 taper
        self.seq = []  # fault indices in their order
        self.seq_slip = []  # slip of each entry (rule slip)
        self.seq_taper = 0.0  # critical taper (degrees)
        self.in_seq = []
        self.seq_pos = 0  # entry under way (slip) or front (taper)
        self.seq_acc = 0.0  # slip of the entry under way (m)
        self.seq_active = -1  # fault that slips
        self.seq_back = []  # fault has slipped out of sequence

    def size(self):
        return len(self.faults)

    def build(self, groups, nx, ny, cellside, ostr=sys.stderr,
              seq=None) -> bool:
        """The faults of the fault groups (config.FaultGroup) and their
        response on an nx x ny grid, and the thrust sequence seq
        (config.ThrustSequenceSettings); False on an invalid group"""
        self.__init__()
        self.nx, self.ny = nx, ny
        self.cellside = REAL(cellside)
        nf = len(groups)
        if nf == 0:
            return True

        def err(fid, text):
            print(f'ERROR: {fid}{text}', file=ostr)
            return False

        for i, g in enumerate(groups):
            f = Fault()
            fid = f'[[fault]] {i + 1}: '
            f.factor = REAL(g.factor)
            f.trace = g.trace
            if len(f.trace) < 2:
                return err(fid, 'trace needs at least 2 points (x y)')
            ftype = int(g.type) or NORMAL
            if ftype < NORMAL or ftype > 5:
                return err(fid, 'unknown type')
            f.type = ftype
            strikeslip = ftype in (DEXTRAL, SINISTRAL)
            f.rake = {NORMAL: REAL(-90), REVERSE: REAL(90),
                      DEXTRAL: REAL(180), SINISTRAL: REAL(0)}.get(
                          ftype, REAL(g.rake))
            dip = REAL(g.dip)
            if dip == 0:
                dip = REAL(70.0 if strikeslip else
                           (45.0 if ftype == REVERSE else 60.0))
            if dip <= 0 or dip >= 90:
                return err(fid, 'dip must be between 0 and 90 degrees')
            f.dip = dip
            f.hwside = -1 if g.hw_side < 0 else 1
            f.strike = REAL(g.strike)
            hwdecay = REAL(g.hw_decay)
            f.hwdecay = hwdecay if hwdecay > 0 else REAL(4000.0)
            fwdecay = REAL(g.fw_decay)
            f.fwdecay = fwdecay if fwdecay > 0 else \
                (f.hwdecay if strikeslip else f.hwdecay / REAL(2.0))
            ratio = REAL(g.fw_ratio)
            if ratio == 0:
                ratio = REAL(0.25)
            f.fwratio = REAL(0.0) if ratio < 0 else ratio
            taper = int(g.taper) or 1
            if taper < 1 or taper > 3:
                return err(fid, 'unknown taper')
            f.taper = taper
            f.time_curve = g.time_curve
            f.lateral = bool(g.lateral)
            f.latdecay = REAL(g.lateral_decay)
            if f.latdecay < 0:
                return err(fid, 'lateral_decay must be 0 (rigid blocks) or '
                           'more (m)')
            profile = int(g.profile) or 1
            if profile < 1 or profile > 6:
                return err(fid, 'unknown profile')
            f.profile = profile
            detach = REAL(g.detachment_depth)
            f.detach = REAL(6000.0) if detach == 0 else detach
            shear = REAL(g.shear_angle)
            f.shearangle = REAL(60.0) if shear == 0 else shear
            f.tip0 = REAL(g.tip_depth)
            f.tip = f.tip0
            apex = REAL(g.trishear_angle)
            f.triangle = REAL(60.0) if apex == 0 else apex
            f.propagation = REAL(g.propagation)
            bottom = REAL(g.bottom_depth)
            f.bottom = REAL(10000.0) if bottom == 0 else bottom
            f.flat = REAL(g.flat_depth)
            width = REAL(g.fold_width)
            f.foldwidth = REAL(2.0) * f.detach if width == 0 else width
            if not (f.flat >= 0) or not (f.foldwidth > 0) or \
                    (f.profile == FAULT_BEND and not (f.flat < f.detach)):
                return err(fid, 'flat_depth must be 0 or more and above '
                           'detachment_depth, fold_width above 0')
            if not (f.detach > 0) or not (f.shearangle > 0) or \
                    not (f.shearangle <= 90) or not (f.tip0 >= 0) or \
                    not (f.triangle > 0) or not (f.triangle < 180) or \
                    not (f.propagation >= 0) or not (f.bottom > f.tip0):
                return err(fid, 'detachment_depth must be above 0, '
                           'shear_angle above 0 and up to 90 degrees, '
                           'tip_depth 0 or more, trishear_angle between 0 '
                           'and 180 degrees, propagation 0 or more and '
                           'bottom_depth below the tip')
            if not fault_response(f, nx, ny, cellside):
                return err(fid, 'invalid trace (repeated point?)')
            link = int(REAL(g.link_to))
            if link != 0:
                if link < 1 or link > nf or link == i + 1:
                    return err(fid, 'link_to must be the number of another '
                               f'fault (1 to {nf})')
                f.link = link - 1
                f.link_threshold = REAL(g.link_threshold)
                if f.link_threshold < 0:
                    return err(fid, 'link_threshold must be 0 or more (m of '
                               'slip)')
            self.faults.append(f)
        # Linked traces must join, with the hanging wall on the same side
        for i, f in enumerate(self.faults):
            if f.link < 0:
                continue
            g = self.faults[f.link]
            fid = f'[[fault]] {i + 1}: '
            joined, reversed_ = join_traces(f.trace, g.trace)
            if joined is None:
                return err(fid, 'trace cannot be joined to that of fault '
                           f'{f.link + 1} (one lies inside the other along '
                           'strike)')
            if (-g.hwside if reversed_ else g.hwside) != f.hwside:
                return err(fid, f'hanging wall of fault {f.link + 1} is on '
                           'the other side: they cannot be linked')
        self.slip = [0.0] * nf
        self.linked = [False] * nf
        self.absorbed = [False] * nf
        self.last_slip = [REAL(0)] * nf
        self.depth_resp = [[] for _ in range(nf)]
        self.carried_x = [None] * nf
        self.carried_y = [None] * nf

        # Thrust sequence
        self.in_seq = [False] * nf
        self.seq_back = [False] * nf
        if seq is not None and seq.rule != 0:
            eid = 'ERROR: [thrust_sequence]: '
            m = len(seq.faults)
            if m < 2:
                print(eid + 'faults needs two faults or more', file=ostr)
                return False
            for k in range(m):
                x = REAL(seq.faults[k])
                if x != math.floor(x) or x < 1 or x > nf:
                    print(f'{eid}fault {format_g(x)} is not a fault (1 to '
                          f'{nf})', file=ostr)
                    return False
                fi = int(x) - 1
                if self.faults[fi].link >= 0:
                    print(f'{eid}fault {fi + 1} has link_to; a fault of the '
                          'sequence cannot link', file=ostr)
                    return False
                if seq.rule == 2 and self.in_seq[fi]:
                    print(eid + 'with rule = "taper" each fault comes once',
                          file=ostr)
                    return False
                self.in_seq[fi] = True
                self.seq.append(fi)
            if seq.rule == 1:
                ns = len(seq.slip)
                if ns != 1 and ns != m:
                    print(eid + 'slip needs one value or one per fault '
                          'listed', file=ostr)
                    return False
                for k in range(m):
                    v = float(REAL(seq.slip[0 if ns == 1 else k]))
                    if not v > 0:
                        print(eid + 'slip must be above 0', file=ostr)
                        return False
                    self.seq_slip.append(v)
            elif not (0 < seq.critical_taper < 90):
                print(eid + 'rule = "taper" needs critical_taper (degrees, '
                      'above 0 and below 90)', file=ostr)
                return False
            self.seq_rule = int(seq.rule)
            self.seq_taper = float(REAL(seq.critical_taper))
            self.seq_pos = 0
            self.seq_acc = 0.0
            self.seq_active = self.seq[0]
        if self.lateral():
            self.rx = np.zeros((nx, ny), REAL)
            self.ry = np.zeros((nx, ny), REAL)
        return True

    def _link_fault(self, i) -> bool:
        """Hard-link fault i to its link_to fault"""
        f = copy.copy(self.faults[i])
        g = self.faults[f.link]
        joined, _ = join_traces(self.faults[i].trace, g.trace)
        if joined is None:
            return False
        f.trace = joined
        if not fault_response(f, self.nx, self.ny, self.cellside):
            return False
        self.faults[i] = f
        if i < len(self.depth_resp):
            self.depth_resp[i] = []
        self.faults[f.link].factor = REAL(0)
        self.linked[i] = True
        self.absorbed[f.link] = True
        return True

    def active(self) -> bool:
        return any(f.factor != 0 for f in self.faults)

    def lateral(self) -> bool:
        return any(f.lateral for f in self.faults)

    def update_sequence(self, time, surface, log):
        """The fault of the thrust sequence that slips from time on"""
        m = len(self.seq)
        g = format_g
        if self.seq_rule == 1:
            while self.seq_pos < m - 1 and \
                    self.seq_acc >= self.seq_slip[self.seq_pos]:
                self.seq_pos += 1
                self.seq_acc = 0.0
                print(f'\n  Thrust sequence: fault '
                      f'{self.seq[self.seq_pos] + 1} takes the slip at '
                      f'{g(time)} ka', file=log)
            self.seq_active = self.seq[self.seq_pos]
            return
        # Crest of each thrust: height (mean surface) and centre
        h = [0.0] * m
        cx = [0.0] * m
        cy = [0.0] * m
        cs = float(self.cellside)
        for k in range(m):
            r = self.faults[self.seq[k]].response
            top = float(np.abs(r).max()) if r.size else 0.0
            if not top > 0:
                continue
            mask = np.abs(r.astype(np.float64)) >= 0.5 * top
            idx = np.argwhere(mask.T)  # (j, i) in the order j, then i
            n = len(idx)
            if n > 0:
                tot = sx = sy = 0.0
                for j, i in idx:
                    tot += float(surface[i, j])
                    sx += i * cs
                    sy += j * cs
                h[k] = tot / n
                cx[k] = sx / n
                cy[k] = sy / n

        def slope(a, b):  # degrees, from crest a down to b
            d = math.hypot(cx[b] - cx[a], cy[b] - cy[a])
            return math.atan2(h[a] - h[b], d) * 180.0 / PI if d > 0 else 0.0

        front = self.seq_pos
        hi = 0
        for k in range(1, front + 1):
            if h[k] > h[hi]:
                hi = k
        if front < m - 1 and slope(hi, front + 1) >= self.seq_taper:
            front += 1
            self.seq_pos = front
            self.seq_active = self.seq[front]
            print(f'\n  Thrust sequence: fault {self.seq_active + 1} starts '
                  f'at {g(time)} ka (wedge taper {g(slope(hi, front))} '
                  'degrees)', file=log)
            return
        if front > 0 and (hi == front or slope(hi, front) < self.seq_taper):
            low = 0
            for k in range(1, front):
                if h[k] < h[low]:
                    low = k
            self.seq_active = self.seq[low]
            if not self.seq_back[self.seq_active]:
                self.seq_back[self.seq_active] = True
                print(f'\n  Thrust sequence: fault {self.seq_active + 1} '
                      f'slips out of sequence from {g(time)} ka (wedge below '
                      'its critical taper)', file=log)
            return
        self.seq_active = self.seq[front]

    def sequence_by_taper(self) -> bool:
        return self.seq_rule == 2

    def add_displacement(self, tectonics, timebeg, timeend, log=sys.stdout,
                         surface=None):
        """Adds the vertical displacement between timebeg and timeend to
        tectonics in place; returns (ok, throw increment). surface: the
        surface at timebeg (thrust sequence by taper)"""
        g = format_g
        for i, f in enumerate(self.faults):
            if f.link < 0 or self.linked[i] or self.absorbed[i] or \
                    self.absorbed[f.link] or \
                    self.slip[i] < float(f.link_threshold):
                continue
            j = f.link
            if not self._link_fault(i):
                return False, np.zeros(tectonics.shape, REAL)
            print(f'\n  Fault {i + 1} linked to fault {j + 1} at '
                  f'{g(timebeg)} ka (accumulated slip = {g(self.slip[i])} '
                  f'm), joined length = {g(self.faults[i].length)} m',
                  file=log)
        if self.seq_rule != 0:
            self.update_sequence(REAL(timebeg), surface, log)
        self.last_slip = [REAL(0)] * len(self.faults)
        throwinc = np.zeros(tectonics.shape, REAL)
        timebeg = REAL(timebeg)
        timeend = REAL(timeend)
        time = (timebeg + timeend) / REAL(2.0)
        duration = timeend - timebeg
        for i, f in enumerate(self.faults):
            if f.response.shape != tectonics.shape:
                return False, throwinc
            slip = REAL(f.factor * duration) * \
                f.time_curve(time, 1.0)
            if self.seq_rule != 0 and self.in_seq[i] and \
                    i != self.seq_active:
                slip = REAL(0)
            self.last_slip[i] = REAL(slip)
            if slip == 0:
                continue
            if self.seq_rule == 1 and i == self.seq_active:
                self.seq_acc += abs(float(slip))
            # Blind fault: the tip rises by propagation x slip along the dip
            if f.propagation > 0 and f.tip0 > 0 and \
                    f.profile in (TRISHEAR, ELASTIC):
                s = self.slip[i] + 0.5 * abs(float(slip))
                tip = REAL(max(0.0, float(f.tip0) - float(f.propagation) *
                               s * math.sin(float(f.dip) * PI / 180.0)))
                if tip != f.tip:
                    f.tip = tip
                    if not fault_response(f, self.nx, self.ny,
                                          self.cellside):
                        return False, throwinc
                    self.depth_resp[i] = []
            self.slip[i] += abs(float(slip))
            throwinc += slip * f.response
            if f.lateral:
                self.rx += slip * f.ux
                self.ry += slip * f.uy
                if self.carried_x[i] is not None:
                    self.rx += slip * self.carried_x[i]
                    self.ry += slip * self.carried_y[i]
        tectonics += throwinc
        return True, throwinc

    def depth_dependent(self, i) -> bool:
        """Whether the profile of fault i moves buried ground differently
        from the surface"""
        return self.faults[i].profile in (INCLINED_SHEAR, TRISHEAR,
                                          FAULT_BEND, DETACHMENT_FOLD)

    def set_depth_step(self, step):
        self.depth_step = float(REAL(step))

    def set_stacking(self, on):
        self.stack = bool(on)

    def _build_depth(self, i, level):
        """Displacement per m of slip of fault i at depth level *
        depth_step (None if it could not be computed)"""
        g = copy.copy(self.faults[i])
        d = level * self.depth_step
        g.lateral = False
        if g.profile != TRISHEAR:
            if d >= float(g.detach):  # below the detachment: no motion
                return np.zeros((self.nx, self.ny), REAL)
            g.detach = REAL(float(g.detach) - d)
        g.flat = REAL(max(0.0, float(g.flat) - d))
        g.tip = REAL(max(0.0, float(g.tip) - d))
        # The fault lies down the dip, towards the hanging wall
        dip = float(g.dip) * PI / 180.0
        setback = 0.0 if g.profile == DETACHMENT_FOLD else \
            d * math.cos(dip) / math.sin(dip)
        if len(g.trace) == 2 and setback > 0:  # straight: the line moves
            a, b = g.trace
            nx_, ny_ = _hw_normal(*_unit(float(b.real) - float(a.real),
                                         float(b.imag) - float(a.imag)),
                                  g.hwside)
            g.trace = np.array([complex(REAL(float(c.real) + setback * nx_),
                                        REAL(float(c.imag) + setback * ny_))
                                for c in (a, b)], g.trace.dtype)
            setback = 0.0
        if not fault_response(g, self.nx, self.ny, self.cellside, setback):
            return None
        return g.response

    def depth_levels(self, i, maxdepth):
        """The response grids of fault i at the depths 0, depth_step, ...
        enough for depths up to maxdepth (a list; None on failure)"""
        lv = self.depth_resp[i]
        if not lv:
            lv.append(self.faults[i].response)
        x = max(0.0, maxdepth) / self.depth_step
        k = min(int(x), MAX_LEVELS - 2)
        while len(lv) < k + 2:
            r = self._build_depth(i, len(lv))
            if r is None:
                return None
            lv.append(r)
        return lv

    def buried(self):
        """Columns overridden by the lateral motion of the last
        lateral_sources call that a hanging wall now covers: the node each
        lies under, -1 for the others"""
        return self.buried_

    def _oblique_lines(self, idx):
        """For _lateral_sources: the oblique line the columns of each node
        are counted from (the nearest lateral fault; -1: none) and the lines
        (along, u, v, number of points, first, slope)"""
        key = [(i, self.faults[i].trace.tobytes()) for i in idx]
        if self.rows is not None and self.rows[0] == key:
            return self.rows[1]
        nx, ny = self.nx, self.ny
        cs = float(self.cellside)
        line = np.full((nx, ny), -1, np.int64)
        rows = []
        best = np.full((nx, ny), np.inf)
        # With stacked thrusts columns cross the lines
        for i in [] if self.stack else idx:
            f = self.faults[i]
            r = line_rows(f.trace, f.side, cs)
            x, y = np.meshgrid(np.arange(nx) * cs, np.arange(ny) * cs,
                               indexing='ij')
            d = np.full((nx, ny), np.inf)
            for a, b in zip(f.trace[:-1], f.trace[1:]):
                ax, ay = float(a.real), float(a.imag)
                ex, ey = float(b.real) - ax, float(b.imag) - ay
                t = ((x - ax) * ex + (y - ay) * ey) / (ex * ex + ey * ey)
                t = np.clip(t, 0, 1)
                d = np.minimum(d, np.hypot(x - ax - t * ex, y - ay - t * ey))
            near = d < best
            best = np.where(near, d, best)
            line[near] = -1 if r is None else len(rows)
            if r is not None:
                rows.append(r)
        m = max([len(r[1]) for r in rows], default=2)
        us = np.zeros((len(rows), m))
        vs = np.zeros((len(rows), m))
        first = np.zeros((len(rows), max(nx, ny)), np.int64)
        slope = np.zeros((len(rows), max(nx, ny)))
        for a, r in enumerate(rows):
            us[a, :len(r[1])] = r[1]
            vs[a, :len(r[2])] = r[2]
            first[a, :len(r[3])] = r[3]
            slope[a, :len(r[4])] = r[4]
        lines = (line, np.array([r[0] for r in rows], np.int64), us, vs,
                 np.array([len(r[1]) for r in rows], np.int64), first, slope)
        self.rows = (key, lines)
        return lines

    def lateral_sources(self):
        """(moved, src): the source node (iy * nx + ix) of every node for
        the lateral motion accumulated so far (the columns move by whole
        cells; the rest moves with them); moved is False if no column
        moves"""
        nx, ny = self.nx, self.ny
        n = nx * ny
        if self.rx is None:
            return False, np.arange(n, dtype=np.int64)
        idx = [i for i, f in enumerate(self.faults)
               if f.lateral and f.side.shape == (nx, ny) and
               not self.absorbed[i]]
        sides = np.array([self.faults[i].side for i in idx],
                         np.int8).reshape(len(idx), nx, ny)
        thrust = np.array([math.sin(float(self.faults[i].rake) * PI / 180.0)
                           > 0 for i in idx], np.bool_)
        slipping = np.array([self.last_slip[i] != 0 for i in idx], np.bool_)
        over = np.zeros(n, np.uint8)
        if self.stack:
            # Part of a sheet on the footwall
            for i in range(len(self.faults)):
                cx = self.carried_x[i]
                if cx is None or self.last_slip[i] == 0:
                    continue
                cy = self.carried_y[i]
                c = ((cx != 0) | (cy != 0)).ravel(order='F')
                over[c] = 1
        line, along, us, vs, npts, first, slope = \
            self._oblique_lines(idx)
        if len(along):
            px, py = self.rest if self.rest is not None else \
                (np.zeros((nx, ny), REAL), np.zeros((nx, ny), REAL))
            _from_lines(nx, ny, float(self.cellside), self.rx, self.ry, px,
                        py, line, along, us, vs, npts)
        if self.owed is None:
            self.owed = np.zeros((nx, ny))
        src = np.full(n, -1, np.int64)
        self.buried_ = np.full(n, -1, np.int64)
        self.split = ColumnSplit(n)
        moved = _lateral_sources(nx, ny, float(self.cellside), self.rx,
                                 self.ry, sides, src, self.stack,
                                 thrust.reshape(len(idx)),
                                 slipping.reshape(len(idx)), over,
                                 self.buried_, line, along, first,
                                 slope, self.owed, *self.split.arrays())
        if len(along):
            self.rest = self.rx.copy(), self.ry.copy()
        self.split.under = self.buried_
        if self.stack and moved:
            # A column of the hanging wall of a thrust now on its footwall
            # keeps the motion of the sheet
            for a, i in enumerate(idx):
                if not thrust[a]:
                    continue
                f = self.faults[i]
                side = f.side.ravel(order='F')
                sq = side[src]
                ox, oy = self.carried_x[i], self.carried_y[i]
                ux = f.ux.ravel(order='F')[src]
                uy = f.uy.ravel(order='F')[src]
                if ox is not None:
                    vx = np.where(sq == 1, ux, ox.ravel(order='F')[src])
                    vy = np.where(sq == 1, uy, oy.ravel(order='F')[src])
                else:
                    vx = np.where(sq == 1, ux, REAL(0))
                    vy = np.where(sq == 1, uy, REAL(0))
                foot = side == -1
                vx = np.where(foot, vx, REAL(0)).astype(REAL)
                vy = np.where(foot, vy, REAL(0)).astype(REAL)
                if np.any((vx != 0) | (vy != 0)):
                    self.carried_x[i] = vx.reshape((nx, ny), order='F')
                    self.carried_y[i] = vy.reshape((nx, ny), order='F')
                else:
                    self.carried_x[i] = self.carried_y[i] = None
        return moved, src

    def print(self, ostr=sys.stderr):
        g = format_g
        for i, f in enumerate(self.faults):
            print(f'  Fault {i + 1}: '
                  f'{_TYPE_NAMES.get(f.type, "oblique (rake)")}, rake = '
                  f'{g(f.rake)}, dip = {g(f.dip)}', file=ostr)
            print(f'    Slip rate = {g(f.factor)} m/ka, trace points = '
                  f'{len(f.trace)}, length = {g(f.length)} m', file=ostr)
            if f.strike != 0:
                print(f'    Reference strike = {g(f.strike)} degrees',
                      file=ostr)
            side = 'right' if f.hwside == 1 else 'left'
            print(f'    Hanging wall on the {side} of the trace, decay HW/FW '
                  f'= {g(f.hwdecay)}/{g(f.fwdecay)} m, footwall ratio = '
                  f'{g(f.fwratio)}, taper = '
                  f'{_TAPER_NAMES.get(f.taper, "none")}', file=ostr)
            if len(f.time_curve):
                print(f'    Time curve points = {len(f.time_curve)}',
                      file=ostr)
            if f.lateral:
                how = ('by the elastic displacement' if f.profile == ELASTIC
                       else f'decay length = {int(f.latdecay)} m'
                       if f.latdecay > 0 else 'rigid blocks')
                print(f'    Columns move laterally, {how}', file=ostr)
            if f.profile != DECAY:
                text = f'    Profile: {_PROFILE_NAMES[f.profile]}'
                if f.profile == INCLINED_SHEAR:
                    text += (f', detachment depth = {g(f.detach)} m, shear '
                             f'angle = {g(f.shearangle)} degrees')
                if f.profile == TRISHEAR:
                    text += f', apex angle = {g(f.triangle)} degrees'
                if f.profile in (TRISHEAR, ELASTIC):
                    text += (f', tip depth = {g(f.tip0)} m, P/S = '
                             f'{g(f.propagation)}')
                if f.profile == ELASTIC:
                    text += f', lower edge depth = {g(f.bottom)} m'
                if f.profile == FAULT_BEND:
                    text += (f', lower flat at {g(f.detach)} m, upper flat '
                             f'at {g(f.flat)} m')
                if f.profile == DETACHMENT_FOLD:
                    text += (f', detachment at {g(f.detach)} m, half-width '
                             f'= {g(f.foldwidth)} m')
                print(text, file=ostr)
            if f.link >= 0:
                print(f'    Hard-links to fault {f.link + 1} after '
                      f'{g(f.link_threshold)} m of slip', file=ostr)
            if f.response.size:
                print(f'    Per m of slip: max subsidence = '
                      f'{g(-f.response.min())} m, max uplift = '
                      f'{g(f.response.max())} m', file=ostr)
        if self.seq_rule != 0:
            text = ('  Thrust sequence (' +
                    ('slip' if self.seq_rule == 1 else 'taper') +
                    '): faults' + ''.join(f' {k + 1}' for k in self.seq))
            if self.seq_rule == 1:
                text += ', slip (m)' + ''.join(f' {g(v)}'
                                               for v in self.seq_slip)
            else:
                text += f', critical taper {g(self.seq_taper)} degrees'
            print(text, file=ostr)
