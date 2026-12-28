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
"""Rivers, lakes and deltas ([[channel]] groups without turbidity events;
stage 5 of the core rewrite, written from its specification of 20 and 22
December 2026).

Size and slope of the river. Q is the water discharge in flood (m3/s), Q_T
the discharge of sand and gravel in flood (solid volume, m3/s), d the mean
diameter of the sand and gravel in the load (m, at least 0.15 mm), R = 1.65,
nu = 1e-6 m2/s, Qh = Q / (sqrt(g d) d^2), P = sqrt(R g d) d / nu.
  Sand (d < 2 mm), Wilkerson and Parker (2011):
    width       B = 0.00398 Qh^0.269 P^0.494 Q^0.4 g^-0.2        (eq. 21a)
    resistance  U/u* = 0.144 P^0.197 (H/d)^0.413                 (eq. 40)
    transport   Q_T = B (0.05/C_f) theta^2.5 sqrt(R g d) d       (Engelund
                and Hansen 1967), C_f = (u*/U)^2, theta = H S/(R d)
    load in flood  Qh_T = 80.5 P^-0.633 Qh^0.602, Qh_T = Q_T/(sqrt(g d) d^2)
                (eq. 42)
  so that Q_T = K S^n, n = 2.5 - 1.663/1.913.
  Gravel (d >= 2 mm), Parker et al. (2007):
    width       B = 4.63 Qh^0.0667 Q^0.4 g^-0.2                  (eq. 10a)
    resistance  U/u* = 3.71 (H/d)^0.263                          (eq. 35)
    transport   Q_T = B 11.2 (tau - tau_c)^4.5 / tau^3 sqrt(R g d) d
                (eq. 21, Parker 1978), tau = H S/(R d),
                tau_c = 0.0143 Qh^0.0561                         (eq. 36)
    load in flood  Qh_T = 0.00330 Qh^0.551                       (eq. 37)
  In both, u* = sqrt(g H S) and Q = U B H; for a given Q_T they give the
  depth H and the slope S.

Flood share. I, the share of the time the river is in flood, is set by its
water, not by its sediment: flood_share, or else FLOOD_SHARE, the median of
201 gauged rivers (Hayden et al. 2021). The load in flood that enters is the
mean supply of sand and gravel (solid) / I, so all of the supply enters. Eq. 5
then decides: a river fed less than it can carry takes up its bed (with no
supply it only erodes), one fed more raises it. The depth and slope used for
the sub-steps, hollows, changes of course and bends are those of the load in
flood of eqs. 42 and 37 (of the water and d alone), or of the supply / I where
that is larger.

Bed. Along the course, for each cell (area dx^2, porosity p)
    (1 - p) dx^2 dz/dt = -I dQ_T/ds                                  (eq. 5)
solved fully implicitly (Newton on a three-diagonal system), with z at the
mouth held at the water level (sea or lake) and the last cell on a grid
edge held as it is (its outflow leaves the grid). On land, mud_with_sand
parts of mud are laid with each part of sand and gravel, as long as there
is mud (Parker et al. 2008, eq. 39). Where sand and gravel are laid, each
size takes a share proportional to its settling speed times its share of
the load (w_i c_i, Soulsby 1997, ch. 8); where the bed is eroded the river
takes what the layers hold (stage 2 layers, from the top down, the basement
included).

Standing water: processes/lakes.py (eq. 6, priority-flood).

Course. Steepest descent from the source, through hollows shallower than the
river (along the way the flood takes out of them), to the sea, a lake (a
hollow deeper than the river) or the grid edge; after a lake the next reach
starts at its outlet. The way down has any direction (the steepest of the
eight facets around a cell, Tarboton 1997); the course goes to one of the two
neighbours it runs between, the one that keeps it nearer to the way over all
its length (D8-LTD, Orlandini et al. 2003, factor 1), so it does not turn to
the lines of the grid. Its distance from the way starts at 0 at the source,
an outlet and the far side of a hollow, and on a course moved by its bends;
a course that goes on from the mouth or a fork takes that of its last cell.
The course is kept
until the bed of a cell on it has risen by avulsion_depths channel depths
since the course was taken (Mohrig et al. 2000); then it is taken again from
the source. A kept reach below a lake that meets the new course of a reach
above it is taken again from there: the river passes no cell twice.

Mouth. The jet of a river drops its sand in a bar in front of the mouth. The
bar grows until the water over it is less than 0.4 of the depth of the
channel; the flow then goes round it and the channel forks (Edmonds and
Slingerland 2007). The bar lies some mouth_bar_widths channel widths from the
mouth: 10, the mean of 10 river-dominated deltas (Wright et al. 1974, as given
by Fagherazzi et al. 2015). Here the fork is the last land cell of the course
when the course was taken. Each time the mouth has moved that far (one cell at
least, ASSUMED) the water leaves the course at the fork and takes the steepest
way from there. Only the way the river has built itself counts, not what the
sea level, waves, tides or other rivers moved the mouth between its turns. The
arms of a fork carry the water in turn, not together, and all start at the
same fork (ASSUMED: a course is one line of cells here).

Steps. A step of the run is split so that no cell rises by more than H in
one part and one part lays down no more than 4 H dx^2 max(1, B/dx) of
sediment in the grid. Each part takes the course again (kept unless the
river avulsed).

References
Edmonds and Slingerland (2007) J. Geophys. Res. 112, F02034.
Engelund and Hansen (1967) A monograph on sediment transport in alluvial
  streams. Teknisk Forlag, Copenhagen.
Fagherazzi et al. (2015) Rev. Geophys. 53, 642-672.
Hayden et al. (2021) Geophys. Res. Lett. 48, e2021GL092598.
Mohrig et al. (2000) GSA Bull. 112, 1787-1803.
Orlandini et al. (2003) Water Resour. Res. 39, 1144.
Parker (1978) J. Fluid Mech. 89, 127-146.
Parker et al. (2007) J. Geophys. Res. 112, F04005.
Parker et al. (2008) Sedimentology 55, 1657-1686.
Paola, Heller and Angevine (1992) Basin Res. 4, 73-90.
Soulsby (1997) Dynamics of marine sands. Thomas Telford, London.
Tarboton (1997) Water Resour. Res. 33, 309-319.
Wilkerson and Parker (2011) J. Hydraul. Eng. 137, 739-753.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .._jit import njit
from ..core.strata import (lay_column, mean_fractions_column, take_column)
from . import bends as BN
from . import lakes as L
from .wave_shoreface import settling_speed

G = 9.81
R_SUB = 1.65  # submerged specific gravity of quartz (spec, eq. 1)
NU = 1.0e-6  # m2/s
SECONDS_PER_KA = 1000.0 * 365.25 * 86400.0
POROSITY = 0.4  # without [compaction] porosity: well-sorted sand (Beard
# and Weyl 1973), the value of stage 4

MUD = 0.062e-3  # m: finer is mud (spec section 2; Wentworth 1922)
GRAVEL = 2.0e-3  # m: gravel law from here (Wentworth; spec 10.7)
FINEST = 0.15e-3  # m: d at least this (Wilkerson and Parker 2011)

# Wilkerson and Parker (2011)
WP_B, WP_BQ, WP_BP = 0.00398, 0.269, 0.494  # eq. 21a
WP_R, WP_RP, WP_RH = 0.144, 0.197, 0.413  # eq. 40
EH_ALPHA, EH_M = 0.05, 2.5  # eq. 31 (Engelund and Hansen 1967)
WP_Y, WP_YP, WP_YQ = 80.5, -0.633, 0.602  # eq. 42 (see LOAD_NOTE)
WP_FIT_Q = (12.0, 21600.0)  # m3/s, the rivers of the fit
WP_FIT_D = (0.094e-3, 0.5e-3)  # m
# Measured rivers, for the tests (eqs. 21b and 21c)
WP_H, WP_HQ, WP_HP = 22.9, -0.124, -0.310
WP_S, WP_SQ, WP_SP = 19.1, -0.394, -0.196
LOAD_NOTE = ('eq. 42 of Wilkerson and Parker (2011); their eq. 49, the '
             'same in dimensioned form, misses the factor 80.5 and has the '
             'wrong sign on the exponent of d')

# Parker et al. (2007)
PK_B, PK_BQ = 4.63, 0.0667  # eq. 10a
PK_R, PK_RH = 3.71, 0.263  # eq. 35
PK_A = 11.2  # eq. 21 (Parker 1978)
PK_T, PK_TQ = 0.0143, 0.0561  # eq. 36
PK_Y, PK_YQ = 0.00330, 0.551  # eq. 37
PK_FIT_Q = (2.7, 5440.0)
PK_FIT_D = (27e-3, 167.5e-3)

AVULSION_DEPTHS = 0.8  # Mohrig et al. (2000), weighted mean of 0.6 (50
# channels), 1.1 (30) and 0.65 (one river)
MOUTH_BAR_WIDTHS = 10.0  # channel widths from a mouth to its bar: mean of 10
# river-dominated deltas (Wright et al. 1974, in Fagherazzi et al. 2015);
# 3.5 to 12 in the simulations of Edmonds and Slingerland (2007)
MUD_WITH_SAND = 1.0  # Parker et al. (2008): "crude", the Rhine
# Share of the time in flood without flood_share: median of the flood
# intermittency of 201 gauged rivers (Hayden, Lamb and McElroy 2021; 5 to 95
# per cent of them 0.0064 to 0.73; sand beds 0.16, gravel beds 0.092, not
# told apart within their uncertainty)
FLOOD_SHARE = 0.10
# Numerical choices (spec 10.6)
RISE_DEPTHS = 1.0  # a part of a step raises no cell by more than this x H
VOLUME_DEPTHS = 4.0  # nor lays more than this x H dx^2 max(1, B/dx)
NEWTON_STEPS = 60  # and 4 more per cell: from a flat bed (no slope, no
# derivative of the load) each step of Newton carries the load one cell on
HEIGHT_TOL = 1e-12  # m, and of the height above 1 m: Newton stops at steps
# this small, and a cell this near the water level is at it (_height)
SHRINK = 0.8  # a part of a step that broke a limit is done again this much
# shorter than the limit asks
GROW = 2.0  # the next part may be this much longer
REACHES = 200  # reaches of one course, at most (a lake after a lake ...)

SAND, GRAVEL_LAW = 0, 1


# ---------------------------------------------------------------------------
# Size and slope of the river

@dataclass
class River:
    """A river of discharge Q (m3/s) and load of mean diameter d (m)"""
    q: float
    d: float
    law: int
    width: float
    ch: float  # H = ch S^-e
    e: float
    k: float  # sand: Q_T = k S^n
    n: float
    ct: float  # gravel: tau = ct S^m, Q_T = cg (tau - tau_c)^4.5 / tau^3
    m: float
    tc: float
    cg: float

    def params(self):
        return (self.law, self.k, self.n, self.ct, self.m, self.tc, self.cg)

    def depth(self, slope):
        return self.ch * slope ** -self.e

    def load(self, slope):
        return capacity(slope, *self.params())[0]

    def slope(self, load):
        """Slope at which the river carries the load (m3/s, solid)"""
        if not load > 0:
            return 0.0
        if self.law == SAND:
            return (load / self.k) ** (1.0 / self.n)
        # tau above tau_c; the load grows with S
        tlo = self.tc
        thi = self.tc * 2.0
        while _gravel(thi, self.tc, self.cg)[0] < load:
            thi *= 2.0
        for _ in range(200):
            t = 0.5 * (tlo + thi)
            if _gravel(t, self.tc, self.cg)[0] < load:
                tlo = t
            else:
                thi = t
            if thi - tlo <= 1e-15 * thi:
                break
        return (0.5 * (tlo + thi) / self.ct) ** (1.0 / self.m)

    def friction(self, slope):
        """C_f = (u*/U)^2"""
        h = self.depth(slope)
        if self.law == SAND:
            p = particle_reynolds(self.d)
            return 1.0 / (WP_R * p ** WP_RP * (h / self.d) ** WP_RH) ** 2
        return 1.0 / (PK_R * (h / self.d) ** PK_RH) ** 2


def particle_reynolds(d):
    return math.sqrt(R_SUB * G * d) * d / NU


def discharge_number(q, d):
    return q / (math.sqrt(G * d) * d * d)


def river(q, d):
    """The river of water discharge q (m3/s) in flood and load diameter d
    (m; FINEST at least); gravel law from GRAVEL"""
    d = max(float(d), FINEST)
    q = float(q)
    qh = discharge_number(q, d)
    scale = q ** 0.4 / G ** 0.2
    if d < GRAVEL:
        p = particle_reynolds(d)
        b = WP_B * qh ** WP_BQ * p ** WP_BP * scale
        a = WP_R * p ** WP_RP * d ** -WP_RH * math.sqrt(G)
        x = 1.5 + WP_RH
        ch = (q / (b * a)) ** (1.0 / x)
        e = 0.5 / x
        hx = EH_M + 2.0 * WP_RH  # Q_T ~ H^hx S^2.5
        k = (b * EH_ALPHA * (WP_R * p ** WP_RP) ** 2 * d ** (-2.0 * WP_RH) *
             (R_SUB * d) ** -EH_M * math.sqrt(R_SUB * G * d) * d * ch ** hx)
        return River(q, d, SAND, b, ch, e, k, EH_M - hx * e, 0.0, 0.0, 0.0,
                     0.0)
    b = PK_B * qh ** PK_BQ * scale
    a = PK_R * d ** -PK_RH * math.sqrt(G)
    x = 1.5 + PK_RH
    ch = (q / (b * a)) ** (1.0 / x)
    e = 0.5 / x
    return River(q, d, GRAVEL_LAW, b, ch, e, 0.0, 0.0, ch / (R_SUB * d),
                 1.0 - e, PK_T * qh ** PK_TQ,
                 PK_A * b * math.sqrt(R_SUB * G * d) * d)


def flood_load(q, d):
    """Load of sand and gravel in flood (m3/s, solid): eq. 42 of Wilkerson
    and Parker (2011), or eq. 37 of Parker et al. (2007) for gravel"""
    d = max(float(d), FINEST)
    qh = discharge_number(q, d)
    unit = math.sqrt(G * d) * d * d
    if d < GRAVEL:
        return WP_Y * particle_reynolds(d) ** WP_YP * qh ** WP_YQ * unit
    return PK_Y * qh ** PK_YQ * unit


def measured_fit(q, d):
    """Width, depth and slope of the fit to 60 sand-bed rivers (eqs. 21a to
    21c of Wilkerson and Parker 2011)"""
    qh = discharge_number(q, d)
    p = particle_reynolds(d)
    scale = q ** 0.4 / G ** 0.2
    return (WP_B * qh ** WP_BQ * p ** WP_BP * scale,
            WP_H * qh ** WP_HQ * p ** WP_HP * scale,
            WP_S * qh ** WP_SQ * p ** WP_SP)


def outside_fit(q, d):
    """Text naming where the river lies outside the measured rivers of its
    law, '' inside"""
    d = max(float(d), FINEST)
    if d < GRAVEL:
        fq, fd, who = WP_FIT_Q, WP_FIT_D, 'Wilkerson and Parker 2011'
    else:
        fq, fd, who = PK_FIT_Q, PK_FIT_D, 'Parker et al. 2007'
    out = []
    if not fq[0] <= q <= fq[1]:
        out.append(f'discharge {q:.4g} m3/s')
    if not fd[0] <= d <= fd[1]:
        out.append(f'load of mean diameter {d * 1e3:.4g} mm')
    if not out:
        return ''
    return (' and '.join(out) + f' outside the rivers measured for the '
            f'law ({who}: {fq[0]:g} to {fq[1]:g} m3/s, {fd[0] * 1e3:g} to '
            f'{fd[1] * 1e3:g} mm): the law is an extension')


@njit
def _gravel(tau, tc, cg):
    if not tau > tc:
        return 0.0, 0.0
    x = tau - tc
    q = cg * x ** 4.5 / tau ** 3
    dq = cg * (4.5 * x ** 3.5 / tau ** 3 - 3.0 * x ** 4.5 / tau ** 4)
    return q, dq


@njit
def capacity(s, law, k, n, ct, m, tc, cg):
    """Load (m3/s, solid) at slope s and its derivative"""
    if not s > 0:
        return 0.0, 0.0
    if law == 0:
        q = k * s ** n
        return q, n * q / s
    tau = ct * s ** m
    q, dq = _gravel(tau, tc, cg)
    return q, dq * m * tau / s


# ---------------------------------------------------------------------------
# Eq. 5 along a reach

@njit
def _residual(z, z0, ds, zb, fin, idt, area, bdep, bero, law, k, n, ct, m,
              tc, cg, r, f, df):
    nc = z.shape[0]
    for i in range(nc):
        lower = zb if i == nc - 1 else z[i + 1]
        f[i], df[i] = capacity((z[i] - lower) / ds[i], law, k, n, ct, m, tc,
                               cg)
    norm = 0.0
    for i in range(nc):
        up = fin if i == 0 else f[i - 1]
        dz = z[i] - z0[i]
        b = bdep if dz > 0 else bero[i]
        r[i] = area * dz / b - idt * (up - f[i])
        norm += r[i] * r[i]
    return norm


@njit
def solve_reach(z0, ds, zb, fin, idt, area, bdep, bero, law, k, n, ct, m,
                tc, cg):
    """Implicit step of eq. 5: z0 the cells (m), ds[i] the distance from cell
    i to the next (the last to the boundary, held at zb), fin the load
    coming in (m3/s solid), idt flood share times the step (s), area of a
    cell (m2), bdep and bero the volume of deposit per volume of grains laid
    down and taken up. Returns (z, net grains laid in each cell (m3), load
    leaving at the boundary (m3), Newton steps; -1: not converged).

    Eq. 5 holds the same for heights from any level. Where Newton on the
    heights given does not converge, it is solved again on the heights above
    zb (numerical): on a nearly flat reach far from the datum the rounding of
    z (about 1e-16 of |z|) is a large part of the differences between cells,
    and with it of the loads, so the residual cannot reach the tolerance.
    Heights above zb are small there and carry the differences exactly."""
    z, net, out, steps = _newton_reach(z0, ds, zb, fin, idt, area, bdep,
                                       bero, law, k, n, ct, m, tc, cg)
    if steps >= 0:
        return z, net, out, steps
    u, net2, out2, steps2 = _newton_reach(z0 - zb, ds, 0.0, fin, idt, area,
                                          bdep, bero, law, k, n, ct, m, tc,
                                          cg)
    if steps2 < 0:
        return z, net, out, steps
    for i in range(u.shape[0]):
        z[i] = u[i] + zb
    return z, net2, out2, steps2


@njit
def _newton_reach(z0, ds, zb, fin, idt, area, bdep, bero, law, k, n, ct, m,
                  tc, cg):
    """Newton for solve_reach() on the heights as given"""
    nc = z0.shape[0]
    z = z0.copy()
    r = np.empty(nc)
    f = np.empty(nc)
    df = np.empty(nc)
    lo = np.empty(nc)
    di = np.empty(nc)
    up = np.empty(nc)
    dz = np.empty(nc)
    trial = np.empty(nc)
    norm = _residual(z, z0, ds, zb, fin, idt, area, bdep, bero, law, k, n,
                     ct, m, tc, cg, r, f, df)
    scale = 0.0
    for i in range(nc):
        scale = max(scale, abs(idt * f[i]), abs(idt * fin))
    tol = (1e-13 * max(scale, area)) ** 2 * nc
    steps = 0
    for it in range(NEWTON_STEPS + 4 * nc):
        if norm <= tol:
            break
        steps += 1
        # Jacobian, three diagonals
        for i in range(nc):
            dzi = z[i] - z0[i]
            b = bdep if dzi > 0 else bero[i]
            di[i] = area / b + idt * df[i] / ds[i]
            if i > 0:
                di[i] += idt * df[i - 1] / ds[i - 1]
                lo[i] = -idt * df[i - 1] / ds[i - 1]
            else:
                lo[i] = 0.0
            up[i] = -idt * df[i] / ds[i] if i < nc - 1 else 0.0
        # Thomas
        cp = np.empty(nc)
        dp = np.empty(nc)
        cp[0] = up[0] / di[0]
        dp[0] = r[0] / di[0]
        for i in range(1, nc):
            den = di[i] - lo[i] * cp[i - 1]
            cp[i] = up[i] / den
            dp[i] = (r[i] - lo[i] * dp[i - 1]) / den
        dz[nc - 1] = dp[nc - 1]
        for i in range(nc - 2, -1, -1):
            dz[i] = dp[i] - cp[i] * dz[i + 1]
        lam = 1.0
        ok = False
        for _ in range(40):
            for i in range(nc):
                trial[i] = z[i] - lam * dz[i]
            nn = _residual(trial, z0, ds, zb, fin, idt, area, bdep, bero,
                           law, k, n, ct, m, tc, cg, r, f, df)
            if nn < norm or nn <= tol:
                ok = True
                break
            lam *= 0.5
        if not ok:
            break
        for i in range(nc):
            z[i] = trial[i]
        norm = nn
        small = True
        for i in range(nc):
            if abs(lam * dz[i]) > HEIGHT_TOL * max(1.0, abs(z[i])):
                small = False
        if small:
            break
    norm = _residual(z, z0, ds, zb, fin, idt, area, bdep, bero, law, k, n,
                     ct, m, tc, cg, r, f, df)
    net = np.empty(nc)
    for i in range(nc):
        net[i] = idt * ((fin if i == 0 else f[i - 1]) - f[i])
    if norm > max(tol, 1e-16) * 1e6:
        steps = -1
    return z, net, idt * f[nc - 1], steps


# ---------------------------------------------------------------------------
# The course

# The eight facets around a cell: numbers (in lakes.DX8, DY8) of the neighbour
# across a side and of the one across the corner beside it
FACET_SIDE = np.array([0, 0, 1, 1, 2, 2, 3, 3], np.int64)
FACET_CORNER = np.array([4, 6, 5, 7, 4, 5, 6, 7], np.int64)


@njit
def _lower(h, nx, ny, wall, stamp, x, y, z):
    """Cell (x, y) if the course may go down to it from height z, or -1"""
    if x < 0 or y < 0 or x >= nx or y >= ny:
        return -1  # only the free edge cell has such neighbours
    q = y * nx + x
    return q if wall[q] != stamp and h[q] < z else -1


@njit
def _descent(h, nx, ny, cur, wall, stamp, aside):
    """The cell after cur on a course down the surface h, by D8-LTD (Orlandini
    et al. 2003). The steepest way down is that of the steepest of the eight
    facets between a neighbour across a side and one across a corner (Tarboton
    1997). It mostly runs between the two; the one is taken that keeps the
    course nearer to the way. aside: distance (cells) of cur to the left of
    the way so far. Returns (cell, its aside); cell -1: none lower.
    A facet with only one neighbour the course may go down to, or whose slope
    points out of it, counts with the slope along its side or diagonal"""
    cx, cy = cur % nx, cur // nx
    z = h[cur]
    steepest = 0.0
    side = corner = -1
    ux = uy = 0.0  # direction of the way
    for f in range(8):
        a, b = FACET_SIDE[f], FACET_CORNER[f]
        qa = _lower(h, nx, ny, wall, stamp, cx + L.DX8[a], cy + L.DY8[a], z)
        qb = _lower(h, nx, ny, wall, stamp, cx + L.DX8[b], cy + L.DY8[b], z)
        if qa >= 0 and qb >= 0:
            s1, s2 = z - h[qa], h[qa] - h[qb]  # along the side, across it
            if s2 <= 0:
                qb = -1
            elif s2 >= s1:
                qa = -1
        if qa >= 0 and qb >= 0:
            s = math.sqrt(s1 * s1 + s2 * s2)
            t1, t2 = s1 / s, s2 / s
        elif qa >= 0:
            s, t1, t2 = z - h[qa], 1.0, 0.0
        elif qb >= 0:
            s = (z - h[qb]) / L.DIST8[b]
            t1 = t2 = 1.0 / L.DIST8[b]
        else:
            continue
        if s > steepest:
            steepest = s
            side, corner = qa, qb
            ux = t1 * L.DX8[a] + t2 * (L.DX8[b] - L.DX8[a])
            uy = t1 * L.DY8[a] + t2 * (L.DY8[b] - L.DY8[a])
    best, off = -1, 0.0
    for q in (side, corner):
        if q >= 0:
            d = aside + ux * (q // nx - cy) - uy * (q % nx - cx)
            if best < 0 or abs(d) < abs(off):
                best, off = q, d
    return best, off


@njit
def trace(h, nx, ny, cells, ncells, sea, deep, wall, stamp, mark, counter,
          region, parent, hk, ho, hc, free, aside):
    """Continue the course cells[:ncells] (cells[0] the start) over the
    surface h (flat, c = iy * nx + ix) down to standing water or the grid
    edge. Cells of the course and cells with wall[c] == stamp are not
    entered again. Returns (ncells, kind, level, outlet, next):
      kind 0  the last cell is the first one in the sea (level: sea level)
           1  the last cell is the first one in a lake deeper than deep
              (level: its outlet, which is outlet; the water goes on to
              next, -1: off the grid)
           2  the last cell is on the grid edge and the water leaves there
           3  the last cell is the first one of a lake that fills the grid
              (no outlet)
    free: a cell on the grid edge the water does not leave by (the
    source), -1: none. aside[i]: distance (cells) of cell i to the left of
    the steepest way (_descent), given for cells[:ncells]; 0 after a
    hollow"""
    for i in range(ncells):
        c = cells[i]
        wall[c] = stamp
        if h[c] < sea:
            return i + 1, 0, sea, -1, -1
    cur = cells[ncells - 1]
    n = ncells
    while True:
        if h[cur] < sea:
            return n, 0, sea, -1, -1
        cx, cy = cur % nx, cur // nx
        if (cx == 0 or cy == 0 or cx == nx - 1 or cy == ny - 1) and \
                cur != free:
            return n, 2, h[cur], -1, -1
        best, off = _descent(h, nx, ny, cur, wall, stamp, aside[n - 1])
        if best >= 0:
            aside[n] = off
            cells[n] = best
            n += 1
            wall[best] = stamp
            cur = best
            continue
        counter[0] += 1
        level, count, outlet, nxt = L.flood_from(
            h, nx, ny, cur, wall, stamp, mark, counter[0], region, parent,
            hk, ho, hc)
        if nxt == -2:
            for i in range(n):
                if h[cells[i]] < level:
                    return i + 1, 3, level, -1, -2
            return n, 3, level, -1, -2
        if level - h[cur] > deep:
            for i in range(n):
                if h[cells[i]] < level:
                    return i + 1, 1, level, outlet, nxt
            return n, 1, level, outlet, nxt
        # A shallow hollow or a flat: on through it to its outlet
        m = 0
        c = outlet
        while c != cur:
            region[m] = c  # the way back, reused as work space
            m += 1
            c = parent[c]
        for i in range(m - 1, -1, -1):
            cells[n] = region[i]
            aside[n] = 0.0
            wall[region[i]] = stamp
            n += 1
        if nxt == -1:
            return n, 2, h[outlet], -1, -1
        cells[n] = nxt
        aside[n] = 0.0
        n += 1
        wall[nxt] = stamp
        cur = nxt


@njit
def link_lengths(cells, n, nx, dx):
    """Distance from each cell of the course to the next"""
    out = np.empty(max(n - 1, 0))
    for i in range(n - 1):
        a, b = cells[i], cells[i + 1]
        if abs(a % nx - b % nx) == 1 and abs(a // nx - b // nx) == 1:
            out[i] = dx * math.sqrt(2.0)
        else:
            out[i] = dx
    return out


# ---------------------------------------------------------------------------
# Grains

@njit
def choose(amount, load, w, use, solid, out):
    """out[i]: m3 of deposit of sediment i (use[i] true) when amount m3 of
    grains (solid) are laid from the load (m3 of deposit), each in
    proportion to w_i times its grains in the load, none more than the load
    has. solid[i] = 1 - porosity. Returns the grains laid."""
    nsed = load.shape[0]
    for i in range(nsed):
        out[i] = 0.0
    left = amount
    free = np.zeros(nsed, np.bool_)
    for i in range(nsed):
        free[i] = use[i] and load[i] > 0
    laid = 0.0
    while left > 0:
        tot = 0.0
        for i in range(nsed):
            if free[i]:
                tot += w[i] * load[i] * solid[i]
        if not tot > 0:
            break
        capped = False
        for i in range(nsed):
            if free[i]:
                x = left * w[i] * load[i] * solid[i] / tot
                if x >= load[i] * solid[i]:
                    capped = True
        if not capped:
            for i in range(nsed):
                if free[i]:
                    x = left * w[i] * load[i] * solid[i] / tot
                    out[i] = x / solid[i]
            laid += left
            break
        for i in range(nsed):
            if free[i]:
                x = left * w[i] * load[i] * solid[i] / tot
                if x >= load[i] * solid[i]:
                    out[i] = load[i]
                    laid += load[i] * solid[i]
                    free[i] = False
        left = amount - laid
    return laid


@njit
def pass_grains(cells, nc, net, load, w, sg, solid, mud_ratio, store, count,
                basement, area, change, eroded, rock_cut):
    """Lay down or take up the net grains (m3, solid, of sand and gravel)
    of eq. 5 in the cells of the course, in order, from and into the load
    (m3 of deposit of each sediment). change[i]: m3 of deposit of each
    sediment laid in cell i (taken: in eroded[i], from the layers as they
    are). rock_cut: False at the cells whose rock rivers do not cut (empty: cut
    everywhere); only the deposits are taken there. The layers are not
    changed."""
    nsed = load.shape[0]
    out = np.zeros(nsed)
    mud = np.zeros(nsed, np.bool_)
    for i in range(nsed):
        mud[i] = not sg[i]
    for j in range(nc):
        for i in range(nsed):
            change[j, i] = 0.0
        eroded[j] = 0.0
        x = net[j]
        if x > 0:
            laid = choose(x, load, w, sg, solid, out)
            for i in range(nsed):
                change[j, i] = out[i]
                load[i] -= out[i]
            if mud_ratio > 0 and laid > 0:
                choose(mud_ratio * laid, load, w, mud, solid, out)
                for i in range(nsed):
                    change[j, i] += out[i]
                    load[i] -= out[i]
            for i in range(nsed):
                if load[i] < 0:
                    load[i] = 0.0
        elif x < 0:
            c = cells[j]
            lay = store[c, :count].copy()
            got = np.zeros(nsed)
            # Thickness of deposit for the grains: (1 - p) of what is there
            frac = np.zeros(nsed)
            mean_fractions_column(lay, count, basement[c], 0.0, frac)
            sol = 0.0
            for i in range(nsed):
                sol += frac[i] * solid[i]
            thick = -x / area / max(sol, 1e-12)
            eroded[j] = take_column(lay, count, basement[c], thick, got,
                                    rock_cut.size == 0 or rock_cut[c])
            for i in range(nsed):
                change[j, i] = -got[i] * area
                load[i] += got[i] * area


@njit
def bed_porosity(cells, nc, store, count, basement, solid, depth, out):
    """Volume of deposit per volume of grains of the top depth (m) of each
    cell: 1 / (1 - p)"""
    nsed = solid.shape[0]
    frac = np.zeros(nsed)
    for j in range(nc):
        c = cells[j]
        mean_fractions_column(store[c, :count], count, basement[c], depth,
                              frac)
        s = 0.0
        for i in range(nsed):
            s += frac[i] * solid[i]
        out[j] = 1.0 / max(s, 1e-12)


# ---------------------------------------------------------------------------
# State kept between parts of steps (and in checkpoints)

@dataclass
class Reach:
    cells: np.ndarray  # river cells of the course, from its start
    rise: np.ndarray  # m the river has raised each since the course was taken
    line: object = None  # bends.Line of the reach, with bends
    fork: int = -1  # number in cells of the last cell above the mouth when the
    # course was taken: from here the river goes round its mouth bar
    reached: float = 0.0  # m from the fork to the mouth when the river last
    # went round a bar
    way: float = -1.0  # m from the fork to the mouth at the end of the river's
    # last turn; below 0: not known
    aside: object = None  # distance (cells) of each cell to the left of the
    # steepest way (_descent); None: 0


@dataclass
class SourceRun:
    reaches: dict = field(default_factory=dict)  # start cell -> Reach
    dt: float = 0.0  # s, the last part of a step
    told: set = field(default_factory=set)  # messages written once
    avulsions: int = 0
    parts: int = 0
    lost: float = 0.0  # m3 out over the grid edges
    lost_each: object = None  # the same, each sediment
    rock: float = 0.0  # m3 the river took from the basement where it cut
    # through all the layers (it joins the load: laid + lost = supply + rock)
    rock_each: object = None  # the same, each sediment
    delivered: float = 0.0  # m3 of supply
    delivered_each: object = None  # the same, each sediment
    flood_time: float = 0.0  # s in flood (I x time)
    time: float = 0.0  # s
    over: int = 0  # steps with supply / I above the load of eq. 42 or 37
    bank: object = None  # bends.Bank: cells the river has reworked
    cutoffs: int = 0
    bars: int = 0  # times the river went round a mouth bar


@dataclass
class Settings:
    """What the rivers need of the run"""
    nx: int
    ny: int
    dx: float
    diameters: np.ndarray  # m
    porosity: np.ndarray
    settling: np.ndarray  # m/s
    sg: np.ndarray  # bool: sand and gravel


def settings(nx, ny, dx, diameters_mm, porosity=None):
    d = np.asarray(diameters_mm, np.float64) * 1e-3
    p = np.full(d.shape, POROSITY) if porosity is None or \
        not len(porosity) else np.asarray(porosity, np.float64)[:d.size]
    if p.size < d.size:
        p = np.resize(p, d.size)
    w = np.array([settling_speed(x) for x in d])
    return Settings(int(nx), int(ny), float(dx), d, p, w, d >= MUD)


class _Work:
    """Work arrays for one grid"""

    def __init__(self, nx, ny, nsed):
        nc = nx * ny
        self.cells = np.empty(nc + 2, np.int64)
        self.aside = np.zeros(nc + 2)
        self.wall = np.zeros(nc, np.int64)
        self.mark = np.zeros(nc, np.int64)
        self.region = np.empty(nc, np.int64)
        self.parent = np.empty(nc, np.int64)
        self.dist = np.empty(nc)
        self.spread_cells = np.empty(nc, np.int64)
        self.spread = np.empty((nc, nsed))
        self.heap = L.heap_arrays(8 * nc + 16)
        self.counter = np.zeros(1, np.int64)

    def new_stamp(self):
        self.counter[0] += 1
        return int(self.counter[0])


# ---------------------------------------------------------------------------
# One source over one step

@dataclass
class Source:
    """A source in a step: where, the water in flood and the supply"""
    cell: int
    q: float  # m3/s
    supply: np.ndarray  # m3/s of deposit (pores included), each sediment
    flood_share: float  # given; < 0: FLOOD_SHARE
    mud_ratio: float
    avulsion: float
    name: str
    bend_k: float = 0.0  # bank_migration, per year; 0: no bends
    old_speed: float = 1.0  # old_bank_speed
    bar: float = MOUTH_BAR_WIDTHS  # mouth_bar_widths


def flood_share(src: Source, st: Settings, d):
    """(I, load in flood (m3/s solid) of the supply, whether that is above
    the load of eq. 42 or 37)"""
    solid = 1.0 - st.porosity
    grains = float((src.supply * solid)[st.sg].sum())
    i = min(float(src.flood_share), 1.0) if src.flood_share > 0 \
        else FLOOD_SHARE
    qt = grains / i
    return i, qt, qt > flood_load(src.q, d)


def load_diameter(load, st: Settings):
    """Mean diameter (m) of the sand and gravel of a load (by volume of
    grains); 0 without any"""
    g = load * (1.0 - st.porosity)
    g = np.where(st.sg, g, 0.0)
    tot = g.sum()
    return float((g * st.diameters).sum() / tot) if tot > 0 else 0.0


class Course:
    """The reaches of one part of a step, as found"""

    def __init__(self):
        self.parts = []  # (start, cells, kind, level, outlet, next)


def run_source(h, strata, src: Source, sr: SourceRun, st: Settings,
               seconds, sea, work, say, rock_cut=None):
    """Move the supply of one source over seconds (s) of a step. h: the
    surface, flat (c = iy * nx + ix), changed with the layers."""
    if rock_cut is None:
        rock_cut = np.zeros(0, np.bool_)
    # Cells the other processes left at the sea level but for a rounding
    # error (see _height)
    h[np.abs(h - sea) <= HEIGHT_TOL * max(1.0, abs(sea))] = sea
    solid = 1.0 - st.porosity
    supply = np.asarray(src.supply, np.float64)
    d0 = load_diameter(supply, st)
    if not d0 > 0:
        d0 = FINEST
    i_share, qt, over = flood_share(src, st, d0)
    if over:
        sr.over += 1
        if 'over' not in sr.told:
            sr.told.add('over')
            say(f'  rivers: {src.name}: the supply of sand and gravel in '
                f'flood (supply / flood share {i_share:.3g}), {qt:.4g} m3/s '
                'of grains, is more than the load of a river of this water '
                f'and grain ({flood_load(src.q, d0):.4g} m3/s): all of it '
                'enters, and the river raises and steepens its bed')
    text = outside_fit(src.q, d0)
    if text and text not in sr.told:
        sr.told.add(text)
        say(f'  rivers: {src.name}: {text}')
    riv = river(src.q, d0)
    # Depth and slope of the river: of its water and grain, or of the supply
    # where that is more (not of a small supply: the slope would go to 0 and
    # the depth grow without end)
    s0 = riv.slope(max(qt, flood_load(src.q, d0)))
    depth = riv.depth(s0)
    dx = st.dx
    area = dx * dx
    most_rise = RISE_DEPTHS * depth
    most_volume = VOLUME_DEPTHS * depth * area * max(1.0, riv.width / dx)
    rate = float(supply.sum())
    sr.delivered += rate * seconds
    sr.delivered_each = np.asarray(supply, np.float64) * seconds + (
        sr.delivered_each if sr.delivered_each is not None else 0.0)
    sr.time += seconds
    sr.flood_time += i_share * seconds
    left = float(seconds)
    # Between its turns the mouth is moved by the sea level, by waves, tides
    # and other rivers: that is not the way the river has built
    for start, way in _mouths(h, strata, src, sr, st, riv, depth, sea, work,
                              solid, rock_cut).items():
        r = sr.reaches[start]
        if r.way >= 0:
            r.reached += way - r.way
    # Without supply the river only takes up its bed
    dt = sr.dt if sr.dt > 0 else most_volume / rate if rate > 0 else left
    while left > 0:
        dt = min(dt, left)
        if left - dt < 1e-9 * seconds:
            dt = left
        for attempt in range(60):
            p = _propose(h, strata, src, sr, st, supply * dt, i_share * dt,
                         riv, depth, sea, work, solid, rock_cut)
            ratio = max(p['rise'] / most_rise, p['volume'] / most_volume)
            if ratio <= 1.0 or dt <= 1e-6:
                break
            dt *= SHRINK / ratio
        _apply(h, strata, p, sr, st, depth * src.avulsion, rock_cut)
        if src.bend_k > 0:
            _bend(h, sr, st, src, riv, s0, dt, sea)
        sr.lost += p['lost']
        sr.bars += p['bars']
        sr.lost_each = p['each'] + (sr.lost_each if sr.lost_each is not None
                                    else 0.0)
        sr.parts += 1
        left -= dt
        sr.dt = dt * GROW if ratio < 0.5 else dt
        dt = sr.dt
    ways = _mouths(h, strata, src, sr, st, riv, depth, sea, work, solid,
                   rock_cut)
    for start, r in sr.reaches.items():
        r.way = ways.get(start, -1.0)


def _way(cells, i, n, nx, dx):
    """Distance (m) along the course cells[:n] from cell i to the last"""
    return float(link_lengths(cells[i:n], n - i, nx, dx).sum())


def _mouths(h, strata, src, sr, st, riv, depth, sea, work, solid, rock_cut):
    """Distance (m) from the fork to the mouth of each reach kept (by its
    start), on the surface as it is"""
    if not any(r.fork >= 0 for r in sr.reaches.values()):
        return {}
    p = _propose(h, strata, src, sr, st, np.zeros(strata.nsed), 0.0, riv,
                 depth, sea, work, solid, rock_cut, look=True)
    return dict(p['ways'])


def _fork_of(r, cells, n, kind, nx, dx):
    """(fork, reached) of a course of n cells that ends in standing water
    (kind 0 or 1): those kept with its reach r, or a new fork at its mouth;
    (-1, 0) for a course that ends elsewhere"""
    if kind not in (0, 1) or n < 2:
        return -1, 0.0
    if r is None or not 0 <= r.fork < n - 1:
        return n - 2, 0.0
    return r.fork, r.reached


def _free_of(cells, before, least):
    """Number of cells of a kept course up to the first that the river has
    already passed in a reach upstream (before), at least least. A course
    kept from the last part of a step can be crossed by the new course of a
    reach upstream; trace() does not enter such a cell again either. Passed
    twice, it would be eroded from the layers as they were before the reach
    upstream laid its deposit there, and the sediments taken would not be
    those in the load."""
    if not before:
        return cells.size
    hit = np.flatnonzero(np.isin(cells[least:], before))
    return least + int(hit[0]) if hit.size else cells.size


def _propose(h, strata, src, sr, st, load, idt, riv0, depth, sea, work,
             solid, rock_cut, look=False):
    """All changes of one part of a step, without changing the layers. look:
    only the courses, no way round a bar; 'ways' gives the distance from
    fork to mouth of each reach kept"""
    nx, ny = st.nx, st.ny
    area = st.dx * st.dx
    stamp = work.new_stamp()
    _close_inflow_edges(work.wall, stamp, src.cell, nx, ny)
    load = load.copy()
    start = src.cell
    prefix = None
    out = {'river': [], 'spread': [], 'lost': 0.0, 'rise': 0.0,
           'volume': 0.0, 'reaches': [], 'each': np.zeros(load.size),
           'bars': 0, 'ways': [], 'aside': []}
    before = []  # cells of the reaches upstream
    hk, ho, hc = work.heap
    for _ in range(REACHES):
        r = sr.reaches.get(start)
        cells, aside = work.cells, work.aside
        first = 0 if prefix is None else prefix.size - 1
        if r is not None and r.cells.size and (
                prefix is None or (r.cells.size >= prefix.size and
                                   (r.cells[:prefix.size] == prefix).all())):
            n = _free_of(r.cells, before, first + 1)
            cells[:n] = r.cells[:n]
            aside[:n] = 0.0 if r.aside is None else r.aside[:n]
            if n <= r.fork:  # the fork is on the part left
                r = None
        elif prefix is not None:
            cells[:prefix.size] = prefix
            aside[:prefix.size] = 0.0
            n = prefix.size
        else:
            cells[0] = start
            aside[0] = 0.0
            n = 1
        free = src.cell if prefix is None else -1
        n, kind, level, outlet, nxt = trace(
            h, nx, ny, cells, n, sea, depth, work.wall, stamp, work.mark,
            work.counter, work.region, work.parent, hk, ho, hc, free, aside)
        # The mouth bar: a mouth that has moved on by its distance is left
        # at the fork
        if look:
            if r is not None and 0 <= r.fork < n - 1 and kind in (0, 1):
                out['ways'].append((start, _way(cells, r.fork, n, nx, st.dx)))
            if kind != 1 or nxt == -1:
                break
            before.extend(cells[:n - 1].tolist())
            start = int(outlet)
            prefix = np.array([outlet, nxt], np.int64)
            continue
        fork, reached = _fork_of(r, cells, n, kind, nx, st.dx)
        if fork >= first and _way(cells, fork, n, nx, st.dx) - reached >= \
                max(src.bar * riv0.width, st.dx) * (1 - 1e-9):
            stamp = work.new_stamp()
            _close_inflow_edges(work.wall, stamp, src.cell, nx, ny)
            work.wall[before] = stamp
            n, kind, level, outlet, nxt = trace(
                h, nx, ny, cells, fork + 1, sea, depth, work.wall, stamp,
                work.mark, work.counter, work.region, work.parent, hk, ho,
                hc, free, aside)
            out['bars'] += 1
            if kind in (0, 1) and fork < n - 1:
                reached = _way(cells, fork, n, nx, st.dx)
            else:
                fork, reached = -1, 0.0
        course = cells[:n].copy()
        before.extend(course[:-1].tolist())
        river_cells = course[:-1]
        nr = river_cells.size
        dl = load_diameter(load, st)
        rv = river(riv0.q, dl) if dl > 0 else riv0
        fin = float((load * solid)[st.sg].sum()) / idt if idt > 0 else 0.0
        change = np.zeros((nr, strata.nsed))
        eroded = np.zeros(nr)
        zb = level if kind != 2 else h[course[-1]]
        if nr > 0 and idt > 0:
            z0 = h[river_cells]
            ds = link_lengths(course, n, nx, st.dx)
            bero = np.empty(nr)
            bed_porosity(river_cells, nr, strata.store, strata.count,
                         strata.basement, solid, depth, bero)
            mud_ratio = src.mud_ratio
            for _p in range(2):
                bdep = _deposit_volume(load, st, solid, mud_ratio)
                z, net, _, steps = solve_reach(
                    z0, ds, zb, fin, idt, area, bdep, bero, *rv.params())
                if steps < 0:
                    raise RuntimeError(f'rivers: {src.name}: eq. 5 has no '
                                       'solution')
                grains = float(net[net > 0].sum())
                mud = float((load * solid)[~st.sg].sum())
                if mud_ratio * grains <= mud * (1 + 1e-12) or grains <= 0:
                    break
                mud_ratio = mud / grains
            pass_grains(river_cells, nr, net, load, st.settling, st.sg,
                        solid, mud_ratio, strata.store, strata.count,
                        strata.basement, area, change, eroded, rock_cut)
            gain = change.sum(axis=1) / area
            out['rise'] = max(out['rise'], float(gain.max()))
            out['volume'] += float(change[change > 0].sum())
        out['river'].append((river_cells, change, eroded, start, zb))
        out['reaches'].append((start, river_cells, fork, reached))
        out['aside'].append(aside[:nr].copy())
        if kind == 2:
            out['lost'] += float(load.sum())
            out['each'] += load
            load[:] = 0.0
            break
        # Standing water
        keep = np.exp(-st.settling * area / riv0.q)
        used, empty = L.spread_load(
            h, nx, ny, course[-1], level, load, keep, area, work.new_stamp(),
            work.mark, work.dist, work.spread_cells, work.spread, hk, ho, hc)
        if used:
            dep = work.spread[:used].copy()
            out['spread'].append((work.spread_cells[:used].copy(), dep,
                                  level))
            out['rise'] = max(out['rise'],
                              float(dep.sum(axis=1).max()) / area)
            out['volume'] += float(dep.sum())
        if load.sum() <= 0:
            break
        if kind != 1 or nxt == -1:
            out['lost'] += float(load.sum())
            out['each'] += load  # the sea: over the edge;
            # a lake that fills the grid: nowhere else to go
            load[:] = 0.0
            break
        start = int(outlet)
        prefix = np.array([outlet, nxt], np.int64)
    else:
        out['lost'] += float(load.sum())
        out['each'] += load
    return out


INFLOW_EDGE = 2  # ASSUMED: a source this many cells or fewer from a grid
# edge comes in over it; the course does not leave the grid there again.
# Without this rule a river whose bed has risen at its source turns back out
# over the edge beside it (tests 11 and 15 of validation/river_benchmarks.py)


def _close_inflow_edges(wall, stamp, cell, nx, ny):
    ix, iy = cell % nx, cell // nx
    if ix <= INFLOW_EDGE:
        wall[np.arange(ny) * nx] = stamp
    if ix >= nx - 1 - INFLOW_EDGE:
        wall[np.arange(ny) * nx + nx - 1] = stamp
    if iy <= INFLOW_EDGE:
        wall[np.arange(nx)] = stamp
    if iy >= ny - 1 - INFLOW_EDGE:
        wall[(ny - 1) * nx + np.arange(nx)] = stamp


def _deposit_volume(load, st, solid, mud_ratio):
    """Volume of deposit per volume of sand and gravel grains laid (the mud
    with it included)"""
    wl = st.settling * load * solid
    g = np.where(st.sg, wl, 0.0)
    m = np.where(st.sg, 0.0, wl)
    v = (g / solid).sum() / g.sum() if g.sum() > 0 else 1.0 / solid[st.sg] \
        .mean() if st.sg.any() else 1.0 / (1.0 - POROSITY)
    if mud_ratio > 0 and m.sum() > 0:
        v += mud_ratio * (m / solid).sum() / m.sum()
    return float(v)


def _height(h, rise, level):
    """Height h after a change by rise (m, negative: taken up) in the water
    below level or in a reach that runs down to level; the level itself where
    the cell comes to it within the accuracy of eq. 5 as solved. The change
    is a sum over the sediments, so h + rise misses the level by a rounding
    error, and with it the cell would count as water or as land, and a filled
    flat would slope one way or the other, by the last digit (another one
    when the same sediment is counted in more parts, as with
    [provenance])."""
    z = h + rise
    if abs(z - level) <= HEIGHT_TOL * max(1.0, abs(level)):
        return level
    return z


def _apply(h, strata, p, sr, st, avulse, rock_cut):
    area = st.dx * st.dx
    store, count, rock = strata.store, strata.count, strata.basement
    nsed = strata.nsed
    got = np.zeros(nsed)
    from_rock = np.zeros(nsed)
    for cells, change, eroded, start, level in p['river']:
        for j, c in enumerate(cells):
            if eroded[j] > 0:
                got[:] = 0.0
                had = store[c, :count].sum(axis=0, dtype=np.float64)
                take_column(store[c], count, rock[c], eroded[j], got,
                            rock_cut.size == 0 or bool(rock_cut[c]))
                h[c] = _height(h[c], -got.sum(), level)
                # what the layers lacked came from the basement
                from_rock += got - (had - store[c, :count].sum(
                    axis=0, dtype=np.float64))
            elif change[j].any():
                lay_column(store[c], count, change[j] / area)
                h[c] = _height(h[c], change[j].sum() / area, level)
    for cells, dep, level in p['spread']:
        for j, c in enumerate(cells):
            lay_column(store[c], count, dep[j] / area)
            h[c] = _height(h[c], dep[j].sum() / area, level)
    if from_rock.any():
        v = np.maximum(from_rock, 0.0) * area
        sr.rock += float(v.sum())
        sr.rock_each = v + (sr.rock_each if sr.rock_each is not None
                            else 0.0)
    # The courses kept, and the changes of course
    keep = {}
    for (start, cells, fork, reached), (_, change, *_), aside in zip(
            p['reaches'], p['river'], p['aside']):
        rise = change.sum(axis=1) / area if cells.size else np.zeros(0)
        old = sr.reaches.get(start)
        prev = np.zeros(cells.size)
        if old is not None and old.cells.size:
            m = min(old.cells.size, cells.size)
            same = np.flatnonzero(old.cells[:m] != cells[:m])
            m = same[0] if same.size else m
            prev[:m] = old.rise[:m]
        rise = prev + rise
        if cells.size and rise.max() >= avulse:
            sr.avulsions += 1
            continue  # taken again from its start next time
        keep[start] = Reach(cells.copy(), rise, None, fork, reached,
                            aside=aside)
    sr.reaches = keep


# ---------------------------------------------------------------------------
# Bends on the map

def _bend(h, sr, st, src, riv, slope, seconds, sea):
    """Move the centre line of each course kept by eq. 7 (processes/bends.py)
    over seconds, and take the cells under it as the course"""
    if not slope > 0:
        return
    nx, ny, dx = st.nx, st.ny, st.dx
    if sr.bank is None:
        sr.bank = BN.Bank(-0.5 * dx, -0.5 * dx, dx, nx, ny)
    width, depth, cf = riv.width, riv.depth(slope), riv.friction(slope)
    years = seconds / (SECONDS_PER_KA / 1000.0)
    for start, r in sr.reaches.items():
        cells = r.cells
        if cells.size < 2:
            continue
        line = r.line
        if line is not None:
            seq, pos = raster(line.x, line.y, dx, nx, ny, h, sea, start)
            m = min(seq.size, cells.size)
            if m and (seq[:m] == cells[:m]).all():
                if cells.size > seq.size:  # the course went on beyond it
                    ex, ey = _centres(cells[seq.size - 1:], nx, dx)
                    keep = pos <= seq.size
                    x = np.concatenate((line.x[keep], ex[1:]))
                    y = np.concatenate((line.y[keep], ey[1:]))
                    line.x, line.y = BN.resample(x, y, line.spacing * width)
                elif cells.size < seq.size:  # the water came up the course
                    keep = pos <= cells.size
                    line.x, line.y = line.x[keep], line.y[keep]
            else:
                line = None
        if line is None:
            x, y = _centres(cells, nx, dx)
            line = BN.Line(x, y, width, depth, cf, src.bend_k,
                           src.old_speed, bank=sr.bank)
        else:
            line.b, line.h, line.cf = width, depth, cf
        n0 = len(line.cutoffs)
        line.advance(years)
        sr.cutoffs += len(line.cutoffs) - n0
        seq, _ = raster(line.x, line.y, dx, nx, ny, h, sea, start)
        rise = dict(zip(cells.tolist(), r.rise.tolist()))
        if r.fork >= 0:  # the fork goes along with the course
            c = cells[min(r.fork, cells.size - 1)]
            away = np.hypot(seq % nx - c % nx, seq // nx - c // nx)
            r.fork = int(np.argmin(away))
        r.cells = seq
        r.aside = None  # the course is that of the bends now
        r.rise = np.array([rise.get(c, 0.0) for c in seq.tolist()])
        r.line = line


def _centres(cells, nx, dx):
    return (cells % nx).astype(np.float64) * dx, \
        (cells // nx).astype(np.float64) * dx


def raster(x, y, dx, nx, ny, h, sea, start):
    """Cells under the line, from start, 8-connected, without loops, up to
    standing water (not included) or the grid edge (included). Returns
    (cells, for each point the number of cells up to it)"""
    seq = [int(start)]
    where = {int(start): 0}
    pos = np.zeros(x.size, np.int64)
    ix = np.floor(x / dx + 0.5).astype(np.int64)
    iy = np.floor(y / dx + 0.5).astype(np.int64)
    done = False
    for i in range(x.size):
        if done:
            pos[i] = len(seq) + 1
            continue
        tx, ty = int(ix[i]), int(iy[i])
        while not done:
            c = seq[-1]
            cx, cy = c % nx, c // nx
            if cx == tx and cy == ty:
                break
            cx += (tx > cx) - (tx < cx)
            cy += (ty > cy) - (ty < cy)
            if not (0 <= cx < nx and 0 <= cy < ny):
                done = True
                break
            q = cy * nx + cx
            if h[q] < sea:
                done = True
                break
            if q in where:  # a loop of cells: cut it off
                k = where[q]
                for old in seq[k + 1:]:
                    del where[old]
                del seq[k + 1:]
                pos[:i][pos[:i] > k + 1] = k + 1
                continue
            where[q] = len(seq)
            seq.append(q)
            if cx in (0, nx - 1) or cy in (0, ny - 1):
                done = True
        pos[i] = len(seq)
    return np.array(seq, np.int64), pos
