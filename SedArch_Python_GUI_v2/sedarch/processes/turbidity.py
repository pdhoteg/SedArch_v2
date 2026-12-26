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
"""Turbidity currents from a source ([[channel]] groups with event_period;
stage 5b of the core rewrite, written from its specification of 24 December
2026).

A current is layer-averaged: thickness h, velocity U, volume concentration C_i
of each size, mean turbulent kinetic energy K, width B. It is the steady
four-equation model of Parker, Fukushima and Pantin (1986), called PFP below,
integrated down a path; x is distance, S the slope, R = 1.65, w_i the settling
speed, D_i = w_i (F_i E_i - r0_i C_i) the net flux of size i from the bed into
the current (m/s), F_i the share of size i in the bed.

The state carried along the path is the water flux Q = U h B (m3/s), the
sediment flux of each size P_i = U C_i h B (m3/s of grains), U and K:

    dQ/dx   = e_w U B                                              (water)
    dP_i/dx = B D_i                               (PFP eq. 17b, per size)
    (h/U) dU/dx = N / (1 - Ri)                                (PFP eq. 17c)
      N = Ri S - e_w (1 + Ri/2) - u*^2/U^2 - R g h sum(D_i) / (2 U^3)
          + Ri (h/B) dB/dx
    dK/dx = [e_w (1 - Ri) U^2 / 2 + u*^2 - e_w K - beta K^1.5 / U
             - R g h sum(w_i C_i) / U - R g h sum(D_i) / (2 U)] / h
                                                              (PFP eq. 17d)

with Ri = R g sum(C_i) h / U^2, u*^2 = alpha K (PFP eq. 26),
e_w = 0.00153 / (0.0204 + Ri) (eq. 19), r0 = 1 + 31.5 (u*/w)^-1.46
(eq. 20), dissipation beta K^1.5 / h (eq. 29) with

    beta = [e_w (1 - Ri - 2 c/alpha) / 2 + c] / (c/alpha)^1.5     (eq. 31)

c the equilibrium bed friction c_D*. PFP's term (v_s/U) r0 (psi_e/psi - 1) Ri
is R g h D / U^3, which stays finite when a size is used up.

dB/dx: PFP are two-dimensional. For a layer of varying width, conservation of
water, sediment and momentum gives the two PFP equations with the one term in
dB/dx shown above (ASSUMED extension); the concentration and K do not change
with the width.

Entrainment of sand and coarser (0.062 mm and up): Garcia and Parker (1993)
eqs. 26 to 28 (the relation of 1991),
E = A Z^5 / (1 + A Z^5 / 0.3), A = 1.3e-7, Z = (u*/w) Rp^0.6,
Rp = sqrt(R g d) d / nu, with the skin friction velocity taken as u* (no
bedforms, ASSUMED). Below Rp of about 3.5 their data agree only partly.

Erosion of mud (finer than 0.062 mm), cohesive: the law of Partheniades (1965)
in the form of Ariathurai and Arulanandan (1978), neither read,

    E_m = M (tau_b / tau_c - 1) for tau_b > tau_c, else 0      (kg m-2 s-1)

with tau_b = rho u*^2 (Pa = kg/m3 x m2/s2), rho = 1000 kg/m3. E_m is the dry
mass of mud taken from a bed of mud alone; over the density of the grains,
rho_s = 2650 kg/m3, it is a volume of grains per area and time (m/s), the
unit of w E in eq. 9. A bed of mud and sand gives each size its share of the
bed F_i (by mass, the same as by grain volume here; ASSUMED, no share of mud
at which the whole bed turns cohesive):

    D_i = F_i E_m / rho_s - w_i r0_i C_i          for mud
    D_i = w_i (F_i E_i - r0_i C_i)                for sand and coarser

tau_c and M are keys of the group; the defaults are the geometric middle of
the ranges 0.1 to 5 Pa and 1e-5 to 5e-4 kg m-2 s-1 that Winterwerp et al.
(2012) give as typical of the literature (ASSUMED). The basement is loose
sediment to a current: its mud erodes by the same law with the same values;
a mudstone or a consolidated clay is stronger than that. Deposition of mud
stays that of eq. 9, without a critical stress (ASSUMED).

Several sizes: each has its own P_i, w_i, r0_i and F_i E_i, and the terms with
w are summed (ASSUMED extension).

Near Ri = 1 the equations for U are singular. A current that reaches
Ri = 1 - RI_GAP jumps to the subcritical state with the same water, sediment
and momentum (ASSUMED), and is carried on at that Richardson number
(U^3 = R g P / (B Ri)) until the slope can hold it supercritical again.

Water depth H (ASSUMED rules). A current under water is not thicker than
the water over it.
At the source: an inflow thicker than H is made H thick and widened from
w to w (h / H)^1.5 at the same discharges and Richardson number (with the
thickness of Ri = 0.2, h falls as w^(-2/3)). Where that is wider than the
grid, a source's first current stops the run with an error; a later one
(the water over the source has become shallower) does not form, as at a
dry source.
Along the path: where h reaches H the current fills the water column. It has
no water above it to take up (e_w = 0), and it spreads to the width
Q / (U H) at the same Q, U and sediment flux. It ends where that is wider
than the grid, or at ground at the sea surface.

Ground that rises. A current of thickness h runs at most

    h_up = U^2 / (2 g') + h / 2 = h (1 + 1 / Ri) / 2,   g' = R g sum(C_i)

up from the lowest ground it has passed: the kinetic energy of its motion
and the potential energy of its centre of mass put into height, without loss
(an upper bound; g' is its reduced gravity). At higher ground it ends and
what it carries settles there. So a current that has worn a hollow deeper
than h_up is caught in it and fills it: a current wears no closed hollow
deeper than h_up (plus the change of one part of an event), and h_up is
taken at most where the current is under water. The path is taken anew when
the bed of a cell of it has been raised or lowered by PATH_SHARE of the
inflow thickness.

Bed. Between two cells of the path, over an event of T seconds, the bed
under the width of the current gets (P_i in - P_i out) T / (1 - p) of size i,
p the porosity (PFP eq. 9 integrated). Erosion takes from the layers, size by
size, and where they lack, from the basement, which gives its own mixture;
what the current does not take of it stays as a layer.

References
Garcia and Parker (1993) J. Geophys. Res. 98, 4793-4807.
Parker, Fukushima and Pantin (1986) J. Fluid Mech. 171, 145-181.
Winterwerp, van Kesteren, van Prooijen and Jacobs (2012) J. Geophys. Res.
117, C10036.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

from ..core.strata import (lay_column, take_column, take_sediments_column,
                           top_fractions_column)
from ..errors import InputError
from . import lakes as L
from .rivers import POROSITY
from .wave_shoreface import settling_speed

G = 9.81
R_SUB = 1.65  # submerged specific gravity of quartz (PFP)
NU = 1.0e-6  # kinematic viscosity of water, m2/s (PFP: 20 degrees C)
ALPHA = 0.1  # u*^2 = alpha K (PFP, their section 9)
EW_A, EW_B = 0.00153, 0.0204  # PFP eq. 19
R0_A, R0_B = 31.5, -1.46  # PFP eq. 20
MU_LEAST = 5.0  # ASSUMED: eq. 20 is taken at u*/w not below this, the lower
# end of the range in which PFP found it to fit (their section 5); below it
# the formula grows without limit
GP_A, GP_MOST, GP_POWER = 1.3e-7, 0.3, 0.6  # Garcia and Parker (1993)
MUD = 0.062e-3  # m: finer is mud (Wentworth 1922)
RHO = 1000.0  # kg/m3, water
RHO_S = RHO * (1.0 + R_SUB)  # kg/m3, grains
MUD_STRESS = 0.7  # Pa, tau_c, ASSUMED (middle of Winterwerp et al. 2012)
MUD_RATE = 7.0e-5  # kg m-2 s-1, M, ASSUMED (the same)
CD_DEFAULT = 0.004  # c_D*: the value of PFP's example (ASSUMED as a default)
MOST_CONCENTRATION = 0.3  # ASSUMED: a denser inflow is not a dilute current
RI_INLET = 0.2  # ASSUMED: Richardson number of the inflow where
# source_thickness is not given (PFP table 1: 0.14 to 0.31 at ignition)
RI_GAP = 0.05  # ASSUMED: the current jumps at Ri = 1 - RI_GAP
SPREAD_ANGLE = 5.0  # ASSUMED: half angle of spreading where unconfined,
# degrees (no fan data used)
PATH_SHARE = 0.5  # ASSUMED: the path is taken anew when deposit or erosion
# has changed the bed of a cell of it by this share of the inflow thickness
BED_SHARE = 0.1  # ASSUMED: events are applied together only while the bed
# changes by less than this share of the thickness
LEAST_PART = 0.01  # numerical: smallest part of an event applied at once
# Numerical: the current has died below these
K_DEAD = 1.0e-7  # m2/s2
U_DEAD = 1.0e-2  # m/s
FLUX_DEAD = 1.0e-9  # sediment flux as a share of the inflow
STEP_SHARE = 0.05  # numerical: most change of U (twice this for K) in a
# step of the integration
STEP_LEAST = 1.0e-3  # m


# ---------------------------------------------------------------------------
# Closures

def water_entrainment(ri):
    """e_w, PFP eq. 19"""
    return EW_A / (EW_B + ri)


def near_bed_ratio(ustar, w):
    """r0 = c_b / C, PFP eq. 20"""
    mu = max(ustar / w, MU_LEAST)
    return 1.0 + R0_A * mu ** R0_B


def particle_reynolds(d):
    return math.sqrt(R_SUB * G * d) * d / NU


def bed_entrainment(ustar, w, rp):
    """E, Garcia and Parker (1993) eqs. 26 and 27"""
    z5 = GP_A * (ustar / w * rp ** GP_POWER) ** 5
    return z5 / (1.0 + z5 / GP_MOST)


def mud_erosion(ustar, stress, rate):
    """Volume of mud grains taken from a bed of mud alone, per area and time
    (m/s): Partheniades' law, rate (kg m-2 s-1) over the threshold stress
    (Pa)"""
    excess = RHO * ustar * ustar / stress - 1.0
    return rate * excess / RHO_S if excess > 0 else 0.0


def dissipation_coefficient(ri, cd):
    """beta, PFP eq. 31"""
    k = cd / ALPHA
    return (0.5 * water_entrainment(ri) * (1.0 - ri - 2.0 * k) + cd) / k ** 1.5


def conjugate(ri):
    """Thickness ratio h2 / h1 of a hydraulic jump that keeps the fluxes of
    water, sediment and momentum, from the state of Richardson number ri"""
    return 0.5 * (math.sqrt(1.0 + 8.0 / ri) - 1.0)


@dataclass
class Grains:
    """The sizes of a run"""
    w: list  # settling speed (m/s)
    rp: list  # particle Reynolds number
    mud: list = field(default_factory=list)  # is it cohesive; []: none is
    stress: float = MUD_STRESS  # Pa, tau_c of mud
    rate: float = MUD_RATE  # kg m-2 s-1, M of mud

    @classmethod
    def of(cls, diameters_mm):
        d = [1.0e-3 * float(x) for x in diameters_mm]
        return cls([settling_speed(x) for x in d],
                   [particle_reynolds(x) for x in d],
                   [x < MUD for x in d])


@dataclass
class State:
    """A current at a point of its path"""
    q: float  # water flux U h B (m3/s)
    u: float  # m/s
    k: float  # m2/s2
    p: list  # sediment flux of each size (m3/s of grains)
    b: float = 1.0  # width (m)
    held: float = 0.0  # Richardson number after a jump; 0: supercritical

    @property
    def h(self):
        return self.q / (self.u * self.b)

    @property
    def ri(self):
        return R_SUB * G * sum(self.p) / (self.b * self.u ** 3)


def inflow(q, p, width, thickness, cd):
    """The state at the source: water and sediment discharge q (m3/s, both
    together) with sediment p (m3/s of each size), through width x thickness.
    thickness None: that of RI_INLET. K is that of equilibrium friction,
    u*^2 = c_D* U^2 (PFP section 8)"""
    total = float(sum(p))
    if thickness is None:
        thickness = (RI_INLET * q * q * q /
                     (R_SUB * G * total * width * width)) ** (1.0 / 3.0)
    u = q / (width * thickness)
    s = State(float(q), u, cd * u * u / ALPHA, [float(x) for x in p],
              float(width))
    if s.ri >= 1.0 - RI_GAP:
        s.held = s.ri
    return s


def rates(q, u, k, p, b, held, dbdx, slope, grains, share, cd, entrain,
          filled=False):
    """The derivatives along the path (dQ, dU, dK, dP) of a state"""
    h = q / (u * b)
    c = [max(x, 0.0) / q for x in p]
    total = sum(c)
    ri = R_SUB * G * total * h / (u * u)
    ustar = math.sqrt(ALPHA * k)
    ew = 0.0 if filled else water_entrainment(ri)
    dp = []
    flux = settle = 0.0
    for i, w in enumerate(grains.w):
        up = 0.0  # from the bed, m/s of grains
        if share[i] > 0 and grains.mud and grains.mud[i]:
            up = share[i] * mud_erosion(ustar, grains.stress, grains.rate)
        elif share[i] > 0:
            up = w * share[i] * entrain(ustar, w, grains.rp[i])
        d = up - w * near_bed_ratio(ustar, w) * c[i]
        dp.append(b * d)
        flux += d
        settle += w * c[i]
    rg = R_SUB * G * h
    exchange = 0.5 * rg * flux / (u * u * u)
    dq = ew * u * b
    du = 0.0
    if not held:
        n = (ri * slope - ew * (1.0 + 0.5 * ri) - ALPHA * k / (u * u)
             - exchange + ri * h * dbdx / b)
        du = u / h * n / (1.0 - ri)
    beta = dissipation_coefficient(ri, cd)
    dk = (0.5 * ew * (1.0 - ri) * u * u + ALPHA * k - ew * k
          - beta * k ** 1.5 / u - rg * settle / u - exchange * u * u) / h
    return dq, du, dk, dp


def _rk4(s, ds, slope, dbdx, grains, share, cd, entrain, filled=False):
    """One Runge-Kutta step; None where a stage leaves the physical range"""
    def at(t, k):
        b = s.b + dbdx * t
        q, u, e, p = s.q, s.u, s.k, s.p
        if k is not None:
            q = q + t * k[0]
            u = u + t * k[1]
            e = e + t * k[2]
            p = [x + t * y for x, y in zip(p, k[3])]
        if s.held:
            tot = sum(max(x, 0.0) for x in p)
            if not tot > 0:
                return None
            u = (R_SUB * G * tot / (b * s.held)) ** (1.0 / 3.0)
        if not (q > 0 and u > 0 and b > 0):
            return None
        e = max(e, 0.0)
        if not s.held and R_SUB * G * sum(p) / (b * u ** 3) >= 1.0 - \
                0.2 * RI_GAP:
            return None
        return rates(q, u, e, p, b, s.held, dbdx, slope, grains, share, cd,
                     entrain, filled)
    k1 = at(0.0, None)
    k2 = k1 and at(0.5 * ds, k1)
    k3 = k2 and at(0.5 * ds, k2)
    k4 = k3 and at(ds, k3)
    if not k4:
        return None

    def mix(x, a, b_, c_, d):
        return x + ds / 6.0 * (a + 2.0 * b_ + 2.0 * c_ + d)
    q = mix(s.q, k1[0], k2[0], k3[0], k4[0])
    u = mix(s.u, k1[1], k2[1], k3[1], k4[1])
    k = mix(s.k, k1[2], k2[2], k3[2], k4[2])
    p = [max(mix(x, k1[3][i], k2[3][i], k3[3][i], k4[3][i]), 0.0)
         for i, x in enumerate(s.p)]
    b = s.b + dbdx * ds
    if s.held:
        tot = sum(p)
        if not tot > 0:
            return None
        u = (R_SUB * G * tot / (b * s.held)) ** (1.0 / 3.0)
    if not (q > 0 and u > 0):
        return None
    return State(q, u, max(k, 0.0), p, b, s.held)


def _jump(s):
    """The subcritical state behind a jump from state s"""
    r = s.ri
    ratio = conjugate(r)
    after = r * ratio ** 3
    return State(s.q, s.u / ratio, s.k, s.p, s.b, after)


def _release(s, slope, grains, share, cd, entrain):
    """The supercritical state of a held current where the slope can hold it
    so (dU/dx > 0 at Ri = 1 - RI_GAP), else None"""
    ri = 1.0 - RI_GAP
    tot = sum(s.p)
    if not tot > 0:
        return None
    u = (R_SUB * G * tot / (s.b * ri)) ** (1.0 / 3.0)
    d = rates(s.q, u, s.k, s.p, s.b, 0.0, 0.0, slope, grains, share, cd,
              entrain)
    if d[1] <= 0:
        return None
    return State(s.q, u, s.k, s.p, s.b, 0.0)


def _under(s, water, widest):
    """The state s in water of the given depth: a current thicker than that
    is made that thick and spread to the width that holds its fluxes. None:
    no water, or wider than widest"""
    if s.h <= water * (1.0 + 1.0e-12):
        return s
    if not water > 0:
        return None
    b = s.q / (s.u * water)
    if b > widest:
        return None
    new = replace(s, b=b)
    if s.held:
        new.held = new.ri if new.ri >= 1.0 - RI_GAP else 0.0
    return new


def run_up(s):
    """Greatest height a current can run up (m): h (1 + 1 / Ri) / 2"""
    ri = s.ri
    return 0.5 * s.h * (1.0 + 1.0 / ri) if ri > 0 else math.inf


def develop(state, length, slope, width_end, grains, share, cd,
            entrain=bed_entrainment, most_step=None, dead=0.0, water=None,
            widest=math.inf):
    """Carry a current over a reach of the given length and slope, its width
    changing linearly to width_end. most_step: longest step of the
    integration (default the thickness). dead: total sediment flux below
    which the current is over. water: the depth of water at the start of the
    reach (m; it grows by slope along it; None: no surface). widest: the
    width at which a current that fills the water ends. Returns (state,
    distance covered); a distance short of length means the current ended
    there"""
    s = state
    dbdx = (width_end - s.b) / length
    if s.held:
        free = _release(s, slope, grains, share, cd, entrain)
        if free is not None:
            s = free
    x = 0.0
    ds = None
    while length - x > 1.0e-9 * length:
        if not s.k > K_DEAD or not s.u > U_DEAD or not sum(s.p) > dead:
            return s, x
        filled = False
        if water is not None:
            here = water + slope * x
            fits = _under(s, here, widest)
            if fits is None:
                return s, x
            s = fits
            filled = s.h >= here * (1.0 - 1.0e-9)
        most = most_step or s.h
        ds = min(ds if ds else most, most, length - x)
        new = _rk4(s, ds, slope, dbdx, grains, share, cd, entrain, filled)
        ok = new is not None and \
            abs(new.u - s.u) <= STEP_SHARE * s.u and \
            abs(new.k - s.k) <= 2.0 * STEP_SHARE * s.k and \
            sum(abs(a - b) for a, b in zip(new.p, s.p)) <= \
            2.0 * STEP_SHARE * sum(s.p)
        if not ok:
            if ds > STEP_LEAST:
                ds = max(0.5 * ds, STEP_LEAST)
                continue
            if new is None:
                if not s.held and s.ri > 1.0 - 3.0 * RI_GAP:
                    s = _jump(s)
                    ds = None
                    continue
                return s, x
        x += ds
        s = new
        ds *= 1.5
        if not s.held and s.ri >= 1.0 - RI_GAP:
            s = _jump(s)
    if water is not None:  # as thick as the water at the end of the reach
        fits = _under(s, water + slope * x, widest)
        if fits is None:
            return s, x
        s = fits
    return s, length


# ---------------------------------------------------------------------------
# The current on the map. Cells are c = iy * nx + ix

_STEPS = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1),
          (-1, -1))


def _over_hollow(h, nx, ny, cells, depth, work):
    """The cells by which a current leaves the hollow at the end of cells,
    where the hollow is shallower than depth; None where it is deeper or has
    no way out, [] where it spills over the grid edge there"""
    pit = cells[-1]
    stamp = work.new_stamp()
    work.wall[cells[:-1]] = stamp
    hk, ho, hc = work.heap
    level, _, outlet, after = L.flood_from(
        h, nx, ny, pit, work.wall, stamp, work.mark, work.new_stamp(),
        work.cells, work.parent, hk, ho, hc)
    if level - h[pit] > depth or after == -2:
        return None
    way = []
    c = int(outlet)
    while c != pit and c >= 0:
        way.append(c)
        c = int(work.parent[c])
    way.reverse()
    if after >= 0:
        way.append(int(after))
    return way


def steepest_path(h, nx, ny, start, depth=0.0, work=None):
    """The cells from start down the steepest way over the 8 neighbours; on a
    flat it goes straight on, and through a hollow shallower than depth, the
    thickness of the inflow (ASSUMED), by the way out. It ends at a grid edge
    or in a deeper hollow. Returns (cells, True at a grid edge)"""
    cells = [int(start)]
    seen = {int(start)}
    last = None
    while True:
        c = cells[-1]
        ix, iy = c % nx, c // nx
        if len(cells) > 1 and (ix in (0, nx - 1) or iy in (0, ny - 1)):
            return cells, True
        best, way = 0.0, None
        for sx, sy in _STEPS:
            x, y = ix + sx, iy + sy
            if not (0 <= x < nx and 0 <= y < ny) or y * nx + x in seen:
                continue
            slope = (h[c] - h[y * nx + x]) / (math.sqrt(2.0) if sx and sy
                                              else 1.0)
            if slope > best:
                best, way = slope, (sx, sy)
        if way is None and last is not None:
            x, y = ix + last[0], iy + last[1]
            if 0 <= x < nx and 0 <= y < ny and y * nx + x not in seen \
                    and h[y * nx + x] <= h[c]:
                way = last
        if way is None:
            out = None if work is None else \
                _over_hollow(h, nx, ny, cells, depth, work)
            if out is None:
                return cells, False
            if not out:
                return cells, True
            if seen.intersection(out):
                return cells, False
            last = None
            cells.extend(out)
            seen.update(out)
            continue
        last = way
        c = (iy + way[1]) * nx + ix + way[0]
        cells.append(c)
        seen.add(c)


def footprint(h, nx, ny, c0, c1, dx, width, top):
    """The cells under a current of the given width on the way from cell c0 to
    its neighbour c1. Across the path it ends at ground above top, the upper
    surface of the current. Returns (cells, weights adding to 1, width that
    the ground leaves)"""
    ix, iy = c0 % nx, c0 // nx
    sx, sy = c1 % nx - ix, c1 // nx - iy
    if sx and sy:  # two lines of cells, so that none is left out
        anchors = [(ix, iy), (ix + sx, iy)]
        across = (-sx, sy)
        spacing = math.sqrt(2.0) * dx
    else:
        anchors = [(ix, iy)]
        across = (abs(sy), abs(sx))
        spacing = dx
    weight = {}
    widths = []
    for ax, ay in anchors:
        half = []
        for sign in (1, -1):
            reach = 0.5 * width
            j = 1
            while (j - 0.5) * spacing < 0.5 * width:
                x = ax + sign * j * across[0]
                y = ay + sign * j * across[1]
                if not (0 <= x < nx and 0 <= y < ny) or h[y * nx + x] > top:
                    reach = (j - 0.5) * spacing
                    break
                j += 1
            half.append(reach)
        lo, hi = -half[1], half[0]
        widths.append(hi - lo)
        for j in range(-int(half[1] / spacing + 0.5),
                       int(half[0] / spacing + 0.5) + 1):
            part = min(hi, (j + 0.5) * spacing) - max(lo, (j - 0.5) * spacing)
            x, y = ax + j * across[0], ay + j * across[1]
            if part > 0 and 0 <= x < nx and 0 <= y < ny:
                c = y * nx + x
                weight[c] = weight.get(c, 0.0) + part
    cells = list(weight)
    total = sum(weight.values())
    return cells, [weight[c] / total for c in cells], \
        sum(widths) / len(widths)


@dataclass
class Source:
    """A source in a step"""
    cell: int
    water: float  # m3/s
    sediment: np.ndarray  # m3/s of grains, each size
    duration: float  # s, of one event
    cd: float
    spread: float  # half angle, degrees
    width: float  # m
    thickness: float  # m; None: that of RI_INLET
    name: str
    mud_stress: float = MUD_STRESS  # Pa
    mud_rate: float = MUD_RATE  # kg m-2 s-1
    where: str = ''  # file and line of the source rows, for messages


@dataclass
class SourceRun:
    """What a source keeps from step to step. Volumes are of deposit (m3,
    pores included), each sediment"""
    path: list = field(default_factory=list)
    edge: bool = False
    rise: dict = field(default_factory=dict)  # cell of the path: m
    supplied: np.ndarray = None
    lost: np.ndarray = None
    eroded: float = 0.0
    deposited: float = 0.0
    events: float = 0.0
    parts: int = 0
    paths: int = 0
    told: set = field(default_factory=set)


class Settings:
    def __init__(self, nx, ny, dx, diameters_mm, porosity=None):
        self.nx, self.ny, self.dx = nx, ny, float(dx)
        self.grains = Grains.of(diameters_mm)
        n = len(diameters_mm)
        p = np.full(n, POROSITY) if porosity is None or not len(porosity) \
            else np.asarray(porosity, np.float64)[:n]
        self.solid = 1.0 - p


class Work:
    """Arrays for the standing water (processes/lakes.py)"""

    def __init__(self, nx, ny, nsed):
        n = nx * ny
        self.stamp = 0
        self.mark = np.zeros(n, np.int64)
        self.wall = np.zeros(n, np.int64)
        self.dist = np.zeros(n)
        self.cells = np.empty(n, np.int64)
        self.parent = np.empty(n, np.int64)
        self.deposit = np.zeros((n, nsed))
        self.heap = L.heap_arrays(8 * n + 8)

    def new_stamp(self):
        self.stamp += 1
        return self.stamp


def _bed_share(strata, cells, weights, out):
    total = np.zeros(strata.nsed)
    for c, f in zip(cells, weights):
        layer = top_fractions_column(strata.store[c], strata.count,
                                     strata.basement[c], out)
        # bare rock of erodibility 0 gives the current nothing
        if layer < 0 and strata.hard is not None and strata.hard[c]:
            continue
        total += f * out
    return total


def _take(strata, c, want):
    """Take want (m of each sediment) from column c; returns (taken, height
    lost)"""
    store, count, rock = strata.store[c], strata.count, strata.basement[c]
    left = np.asarray(want, np.float64).copy()
    taken = np.zeros_like(left)
    take_sediments_column(store, count, left, taken)
    hard = strata.hard is not None and strata.hard[c]
    short = np.zeros_like(left) if hard else np.where(rock > 0, left, 0.0)
    if short.sum() > 0:
        # The basement gives its own mixture: enough of it for the size most
        # wanted, and no more than all that is missing
        amount = min(float(short.sum()),
                     float(max(s / r for s, r in zip(short, rock) if r > 0)))
        mixture = rock * amount
        got = np.minimum(short, mixture)
        taken += got
        lay_column(store, count, mixture - got)
    return taken, float(taken.sum())


def source_state(src, depth, widest):
    """The inflow of a source under water of the given depth: (state, the
    state as asked for). The first is None where the inflow fits in the water
    at no width up to widest (see the top of the file)"""
    q = src.water + float(src.sediment.sum())
    asked = inflow(q, src.sediment, src.width, src.thickness, src.cd)
    if asked.h <= depth:
        return asked, asked
    width = src.width * (asked.h / depth) ** 1.5
    if width > widest:
        return None, asked
    return inflow(q, src.sediment, width, depth, src.cd), asked


def _integrate(h, strata, src, sr, st, sea, factor, work, apply_, start):
    """One current over its path, its bed changes for factor events. apply_:
    change the layers and h. Returns the largest change of the bed as a share
    of the thickness, and the volumes"""
    nx, ny, dx = st.nx, st.ny, st.dx
    solid = st.solid
    seconds = factor * src.duration
    scale = seconds / solid  # m3/s of grains to m3 of deposit
    s = replace(start, p=list(start.p))
    widest = max(nx, ny) * dx
    climbed = 0.0  # m up from the lowest ground passed
    grains = replace(st.grains, stress=src.mud_stress, rate=src.mud_rate)
    dead = FLUX_DEAD * float(src.sediment.sum())
    spread = 2.0 * math.tan(math.radians(src.spread))
    nsed = src.sediment.size
    out = {'ratio': 0.0, 'eroded': 0.0, 'deposited': 0.0,
           'lost': np.zeros(nsed), 'reach': 0.0}
    top_of = np.zeros(nsed)
    area = dx * dx
    path = sr.path
    stopped = None  # None: at the end of the path
    k = 0
    for k in range(len(path) - 1):
        c0, c1 = path[k], path[k + 1]
        length = dx * (math.sqrt(2.0) if abs(c1 % nx - c0 % nx) +
                       abs(c1 // nx - c0 // nx) == 2 else 1.0)
        slope = (h[c0] - h[c1]) / length
        climbed = max(0.0, climbed + float(h[c1] - h[c0]))
        if climbed > run_up(s):  # it cannot get up there
            stopped = c0
            break
        free = s.b + spread * length
        top = h[c0] + s.h
        cells, weights, room = footprint(h, nx, ny, c0, c1, dx, free, top)
        width = min(free, max(room, s.b - spread * length, min(src.width, dx)))
        share = _bed_share(strata, cells, weights, top_of)
        before = list(s.p)
        thickness = s.h
        s, gone = develop(s, length, slope, width, grains, share, src.cd,
                          dead=dead, water=sea - h[c0], widest=widest)
        out['reach'] += gone
        change = (np.asarray(before) - np.asarray(s.p)) * scale  # m3
        if apply_:
            missing = np.zeros(nsed)
            for c, f in zip(cells, weights):
                part = change * f / area
                lay = np.maximum(part, 0.0)
                want = np.maximum(-part, 0.0)
                gain = 0.0
                if lay.any():
                    lay_column(strata.store[c], strata.count, lay)
                    gain += float(lay.sum())
                    out['deposited'] += float(lay.sum()) * area
                if want.any():
                    taken, lost = _take(strata, c, want)
                    gain -= lost
                    out['eroded'] += lost * area
                    missing += (want - taken) * area
                h[c] += gain
                if c in sr.rise:
                    sr.rise[c] += gain
            if missing.any():  # the bed did not hold it: not in the current
                s.p = [max(x - m, 0.0) for x, m in zip(s.p, missing / scale)]
        moved = max((float(np.abs(change).sum()) * f / area
                     for f in weights), default=0.0)
        out['ratio'] = max(out['ratio'], moved / max(min(thickness, s.h),
                                                     1.0e-9))
        if gone < length * (1.0 - 1.0e-6):
            stopped = c0
            break
    load = np.asarray(s.p) * scale
    if stopped is None:
        stopped = path[-1]
        if sr.edge:  # it leaves the grid with what it carries
            out['lost'] += load
            return out
    # The current has ended: what it carries settles in the water around,
    # the coarsest first (processes/lakes.py); in a hollow up to its spill
    # point, else up to the top of the current
    level = h[stopped] + s.h
    ix, iy = stopped % nx, stopped // nx
    if not (ix in (0, nx - 1) or iy in (0, ny - 1)):
        hk, ho, hc = work.heap
        spill = L.flood_from(h, nx, ny, stopped, work.wall, work.new_stamp(),
                             work.mark, work.new_stamp(), work.cells,
                             work.parent, hk, ho, hc)[0]
        if spill > h[stopped]:
            level = spill
    keep = np.exp(-np.asarray(st.grains.w) * area / s.q)
    for lev in (min(level, sea), sea):
        if not load.sum() > 0:
            break
        hk, ho, hc = work.heap
        used = L.spread_load(h, nx, ny, stopped, lev, load, keep, area,
                             work.new_stamp(), work.mark, work.dist,
                             work.cells, work.deposit, hk, ho, hc)[0]
        for j in range(used):
            c = work.cells[j]
            dep = work.deposit[j] / area
            gain = float(dep.sum())
            out['ratio'] = max(out['ratio'], gain / max(s.h, 1.0e-9))
            if apply_:
                lay_column(strata.store[c], strata.count, dep)
                h[c] += gain
                out['deposited'] += gain * area
                if c in sr.rise:
                    sr.rise[c] += gain
    out['lost'] += load
    return out


def _no_room(src, sr, depth, asked, widest, say):
    """The inflow does not fit in the water over the source: an error for the
    first current of the source, else no current (said once)"""
    text = (f'{src.name}: the inflow would be '
            f'{asked.h:.3g} m thick in {depth:.3g} m '
            'of water, and would have to be wider than the grid '
            f'({widest:.3g} m) to fit in it')
    if sr.supplied is None:
        raise InputError(
            (f'{src.where}: ' if src.where else '') +
            f'[channel] sources of a turbidity current: {text}. Give a '
            'smaller water discharge or a source in deeper water')
    if 'shallow' not in sr.told:
        sr.told.add('shallow')
        say(f'  turbidity: {text}: no current while the water is so shallow')


def run_source(h, strata, src: Source, sr: SourceRun, st: Settings, events,
               sea, work, say):
    """The events of one source in a step, on the surface h (flat) and the
    layers, which are changed"""
    widest = max(st.nx, st.ny) * st.dx
    left = float(events)
    while left > 1.0e-9:
        depth = sea - float(h[src.cell])
        if not depth > 0:
            if 'dry' not in sr.told:
                sr.told.add('dry')
                say(f'  turbidity: {src.name}: the source is not under '
                    'water: no current while it is dry')
            return
        start, asked = source_state(src, depth, widest)
        if start is None:
            _no_room(src, sr, depth, asked, widest, say)
            return
        if start is not asked and 'widened' not in sr.told:
            sr.told.add('widened')
            say(f'  turbidity: {src.name}: an inflow {asked.h:.3g} m thick '
                f'does not fit in {depth:.3g} m of water; widened from '
                f'{asked.b:.3g} to {start.b:.3g} m and made {start.h:.3g} m '
                'thick')
        if sr.supplied is None:
            sr.supplied = np.zeros(src.sediment.size)
            sr.lost = np.zeros(src.sediment.size)
        if not sr.path or sr.path[0] != src.cell:
            sr.path, sr.edge = steepest_path(h, st.nx, st.ny, src.cell,
                                             start.h, work)
            sr.rise = {c: 0.0 for c in sr.path}
            sr.paths += 1
        # One event on the bed as it is, to see how much it changes it
        trial = _integrate(h, strata, src, sr, st, sea, 1.0, work, False,
                           start)
        part = left
        if trial['ratio'] * left > BED_SHARE:
            part = min(left, max(BED_SHARE / trial['ratio'], LEAST_PART))
        out = _integrate(h, strata, src, sr, st, sea, part, work, True,
                         start)
        sr.supplied += src.sediment * src.duration * part / st.solid
        sr.lost += out['lost']
        sr.eroded += out['eroded']
        sr.deposited += out['deposited']
        sr.events += part
        sr.parts += 1
        left -= part
        if 'first' not in sr.told:
            sr.told.add('first')
            say(f'  turbidity: {src.name}: inflow {start.u:.3g} m/s, '
                f'{start.h:.3g} m thick, {start.b:.3g} m wide, concentration '
                f'{sum(start.p) / start.q:.3g}, Ri {start.ri:.3g}; the first '
                f'current ran {out["reach"] / 1000.0:.3g} km')
        if max(map(abs, sr.rise.values()), default=0.0) >= \
                PATH_SHARE * start.h:
            sr.path = []  # taken anew from the source
