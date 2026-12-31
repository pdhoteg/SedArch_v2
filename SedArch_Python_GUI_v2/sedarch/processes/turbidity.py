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

    D_i = F_i E_m / rho_s - k w_i r0_i C_i        for mud
    D_i = w_i (F_i E_i - r0_i C_i)                for sand and coarser

tau_c and M are keys of the group; the defaults are the geometric middle of
the ranges 0.1 to 5 Pa and 1e-5 to 5e-4 kg m-2 s-1 that Winterwerp et al.
(2012) give as typical of the literature (ASSUMED). The basement is loose
sediment to a current: its mud erodes by the same law with the same values;
a mudstone or a consolidated clay is stronger than that.

Settling of mud. All mud that settles reaches the bed, whatever the stress,
and erosion goes on at the same time (Sanford and Halka 1993; Winterwerp 2007;
Winterwerp et al. 2012). What has just settled is loose and far weaker than
the bed below it, so the current takes it up again at the rate

    E_l = M_l (tau_b - tau_l) for tau_b > tau_l, else 0        (kg m-2 s-1)

but no more than settles. With S = sum(w_i r0_i C_i) over the sizes of mud, the
share that stays is k = max(0, 1 - E_l / (rho_s S)), the same for each size
(ASSUMED). tau_l = 0.10 Pa and M_l = 0.09 kg N-1 s-1 are the values of this law
for the mud of Lake Apopka, Florida (Mehta, Coastal Wiki, eq. 32); for other
mud they are ASSUMED. No size of floc is followed: a size settles as single
grains of its diameter do. In water without a current (clouds in basins, ends
of currents) all of it stays.

Several sizes: each has its own P_i, w_i, r0_i and F_i E_i, and the terms with
w are summed (ASSUMED extension).

Fast and slow. Near Ri = 1 the equation for U is singular. A current that
reaches Ri = 1 - RI_GAP jumps to the subcritical state with the same water,
sediment and momentum (ASSUMED). The thickness of a subcritical current
(Ri > 1) is set from downstream. It follows from the same balance of momentum,

    d(U^2 h B + g' h^2 B / 2)/dx = g' h B S - u*^2 B + (g' h^2 / 2) dB/dx,
                                                       g' = R g sum(C_i),

solved from the end of the path up (subcritical_step), while water, sediment
and K are carried down the path; the two are repeated until they agree. The
thickness at the end is that of the pond there, on open ground that of the
balance Ri S = u*^2/U^2 + e_w (1 + Ri/2), else the critical one. Where the
slope is too steep for a subcritical current it is supercritical again. A
current whose turbulence has died takes up no more water or sediment and only
settles, with the friction c U^2 (ASSUMED).

Spill over banks. In a channel, that is with ground on both sides that rises
more steeply across the path than the path falls, a current thicker than the
bank spills. Per length of bank the critical flow over a broad crest leaves,

    q = (2/3)^1.5 g'^0.5 E^1.5,   E = h - bank + (U sin a)^2 / (2 g'),

the last term at the outer bank of a bend by the angle a only (the pressure
of the flow that runs at the bank; derived, no loss). This is an upper bound
where water stands over the bank already (ASSUMED). What leaves comes from the
layer above the bank: that share of the water, and of each size the share that
the profile of Rouse (1937) has there, so mostly the fine. It keeps U and K
and goes on as a current of its own, down the surface with the current left in
the channel filling it. It may divide again. Both parts must hold at least
BRANCH_SHARE of the load of the event; until that has gathered along a bank it
stays in the channel, as it does where there is no water beyond the bank.
Parts whose ways meet go on as one. A bank is looked for within the width of
the current, at least one cell: a channel narrower than about a cell is not on
the map, and nothing spills there. Where a current divides depends on small
differences of the bed: over many events the volumes in single places are one
of several likely outcomes.

Closed basins. A current that ends in a hollow makes a cloud there. The cloud
of size i loses water with w_i A, A its area at its top (the trapping of a
basin, Lamb et al. 2006; Toniolo et al. 2006, abstracts read; Reece et al.
2024), so its top rises at Q / A - w_i until the event ends or it reaches the
sill. The sediment settles in the cloud; over a full basin's sill goes the
rest, as a current with critical flow at the sill, if it is at least
BRANCH_SHARE of the load (else it stays). The current is met by the pond at the
level of half the event (ASSUMED). Currents that end in one basin share one
cloud. A path does not go back into a basin that it has left.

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

End on open ground: what the current holds settles around, up to its top, and
what is still in the water then in proportion to the depth of the water
(ASSUMED). Only what crosses the edge of the grid is lost.

Bed. Between two cells of the path, over an event of T seconds, the bed
under the width of the current gets (P_i in - P_i out) T / (1 - p) of size i,
p the porosity (PFP eq. 9 integrated). Erosion takes from the layers, size by
size, and where they lack, from the basement, which gives its own mixture;
what the current does not take of it stays as a layer. A cell is laid up to
the top of the current at most: what finds no room there stays in the current.

References
Garcia and Parker (1993) J. Geophys. Res. 98, 4793-4807.
Lamb, Toniolo and Parker (2006) Sedimentology 53, 147-160 (abstract read).
Mehta, Sediment deposition and erosion processes, Coastal Wiki
(www.coastalwiki.org, read December 2026).
Parker, Fukushima and Pantin (1986) J. Fluid Mech. 171, 145-181.
Reece, Dorrell and Straub (2024) Nat. Commun. 15, 2075.
Rouse (1937) Trans. ASCE 102, 463-543 (not read).
Sanford and Halka (1993) Marine Geology 114, 37-57 (summaries read).
Toniolo, Lamb and Parker (2006) J. Sediment. Res. 76, 783-797 (abstract read).
Winterwerp (2007) Proc. Marine Science 8, 209-226 (first page read).
Winterwerp, van Kesteren, van Prooijen and Jacobs (2012) J. Geophys. Res.
117, C10036.
"""

from __future__ import annotations

import math
import types
from dataclasses import dataclass, field, replace

import numpy as np

from .._jit import njit
from ..core.strata import (lay_column, take_sediments_column,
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
KAPPA = 0.41  # von Karman
ROUSE_BED = 0.05  # ASSUMED: reference height of Rouse's profile over the
# thickness, the usual choice (Garcia and Parker 1993)
BRANCH_SHARE = 0.05  # ASSUMED (accuracy): smallest part of the load of an
# event followed as a current of its own
MU_LEAST = 5.0  # ASSUMED: eq. 20 is taken at u*/w not below this, the lower
# end of the range in which PFP found it to fit (their section 5); below it
# the formula grows without limit
GP_A, GP_MOST, GP_POWER = 1.3e-7, 0.3, 0.6  # Garcia and Parker (1993)
MUD = 0.062e-3  # m: finer is mud (Wentworth 1922)
RHO = 1000.0  # kg/m3, water
RHO_S = RHO * (1.0 + R_SUB)  # kg/m3, grains
MUD_STRESS = 0.7  # Pa, tau_c, ASSUMED (middle of Winterwerp et al. 2012)
MUD_RATE = 7.0e-5  # kg m-2 s-1, M, ASSUMED (the same)
# Mud that the same current has just laid: Mehta (Coastal Wiki, eq. 32,
# fitted to mud of Lake Apopka, Florida); ASSUMED for other mud. Defaults of
# [[channel]] fresh_mud_stress and fresh_mud_rate
LOOSE_STRESS = 0.10  # Pa
LOOSE_RATE = 0.09  # kg N-1 s-1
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
MOST_TURNS = 20  # numerical: turns between downstream and upstream, at most
TURNS_FREE = 6  # numerical: after these it keeps where it jumps, divides and
# ends
TURN_ERROR = 1.0e-2  # numerical: they agree to this share


# ---------------------------------------------------------------------------
# Closures

@njit
def water_entrainment(ri):
    """e_w, PFP eq. 19"""
    return EW_A / (EW_B + ri)


@njit
def near_bed_ratio(ustar, w):
    """r0 = c_b / C, PFP eq. 20"""
    mu = max(ustar / w, MU_LEAST)
    return 1.0 + R0_A * mu ** R0_B


def particle_reynolds(d):
    return math.sqrt(R_SUB * G * d) * d / NU


@njit
def bed_entrainment(ustar, w, rp):
    """E, Garcia and Parker (1993) eqs. 26 and 27"""
    z = ustar / w * rp ** GP_POWER
    z5 = GP_A * z * z * z * z * z
    return z5 / (1.0 + z5 / GP_MOST)


@njit
def mud_erosion(ustar, stress, rate):
    """Volume of mud grains taken from a bed of mud alone, per area and time
    (m/s): Partheniades' law, rate (kg m-2 s-1) over the threshold stress
    (Pa)"""
    excess = RHO * ustar * ustar / stress - 1.0
    return rate * excess / RHO_S if excess > 0 else 0.0


@njit
def mud_kept(ustar, settling, stress, rate):
    """Share of the settling mud that stays on the bed. settling: volume of
    mud grains of all sizes that reaches the bed, per area and time (m/s).
    The current takes up again what it has just laid, by
    rate (tau_b - stress), at most all of it"""
    excess = RHO * ustar * ustar - stress
    if not excess > 0:
        return 1.0
    again = rate * excess / RHO_S
    return 1.0 - again / settling if again < settling else 0.0


@njit
def dissipation_coefficient(ri, cd):
    """beta, PFP eq. 31"""
    k = cd / ALPHA
    return (0.5 * water_entrainment(ri) * (1.0 - ri - 2.0 * k) + cd) / \
        (k * math.sqrt(k))


@njit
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
    fresh_stress: float = LOOSE_STRESS  # Pa, tau_l of mud just laid
    fresh_rate: float = LOOSE_RATE  # kg N-1 s-1, M_l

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


@njit
def rates(q, u, k, p, b, held, dbdx, slope, grains, share, cd, filled, dp):
    """The derivatives along the path (dQ, dU, dK; those of P go to dp) of a
    state. grains: rows w, Rp, mud (1) or not (0), tau_c, M, tau_l, M_l"""
    h = q / (u * b)
    total = 0.0
    for i in range(p.size):
        total += max(p[i], 0.0) / q
    ri = R_SUB * G * total * h / (u * u)
    ustar = math.sqrt(ALPHA * k)
    ew = 0.0 if filled else water_entrainment(ri)
    flux = settle = mud = 0.0
    for i in range(p.size):
        if grains[2, i] > 0:
            mud += grains[0, i] * near_bed_ratio(ustar, grains[0, i]) * \
                max(p[i], 0.0) / q
    kept = mud_kept(ustar, mud, grains[5, 0], grains[6, 0]) if mud > 0 \
        else 1.0
    for i in range(p.size):
        w, c = grains[0, i], max(p[i], 0.0) / q
        up = 0.0  # from the bed, m/s of grains
        if share[i] > 0 and grains[2, i] > 0:
            up = share[i] * mud_erosion(ustar, grains[3, i], grains[4, i])
        elif share[i] > 0:
            up = w * share[i] * bed_entrainment(ustar, w, grains[1, i])
        down = w * near_bed_ratio(ustar, w) * c
        if grains[2, i] > 0:
            down *= kept
        d = up - down
        dp[i] = b * d
        flux += d
        settle += w * c
    rg = R_SUB * G * h
    exchange = 0.5 * rg * flux / (u * u * u)
    dq = ew * u * b
    du = 0.0
    if not held > 0:
        n = (ri * slope - ew * (1.0 + 0.5 * ri) - ALPHA * k / (u * u)
             - exchange + ri * h * dbdx / b)
        du = u / h * n / (1.0 - ri)
    beta = dissipation_coefficient(ri, cd)
    dk = (0.5 * ew * (1.0 - ri) * u * u + ALPHA * k - ew * k
          - beta * k * math.sqrt(k) / u - rg * settle / u
          - exchange * u * u) / h
    return dq, du, dk


@njit
def _rk4(q0, u0, k0, p0, b0, held, climb, ds, slope, dbdx, grains, share, cd,
         filled, new):
    """One Runge-Kutta step; climb: change of the Richardson number of a held
    current per m. New sediment fluxes go to new. Returns (whether all stages
    stayed in the physical range, q, u, k)"""
    n = p0.size
    dp = np.zeros((4, n))
    sq = su = sk = 0.0
    lq = lu = lk = 0.0
    p = np.empty(n)
    for m in range(4):
        x = 0.0 if m == 0 else (ds if m == 3 else 0.5 * ds)
        b = b0 + dbdx * x
        q, u, e = q0 + x * lq, u0 + x * lu, k0 + x * lk
        tot = wet = 0.0
        for i in range(n):
            p[i] = p0[i] + (x * dp[m - 1, i] if m else 0.0)
            tot += p[i]
            wet += max(p[i], 0.0)
        if held > 0:
            if not (wet > 0 and b > 0):
                return False, q0, u0, k0
            u = (R_SUB * G * wet / (b * (held + climb * x))) ** (1.0 / 3.0)
        if not (q > 0 and u > 0 and b > 0):
            return False, q0, u0, k0
        e = max(e, 0.0)
        if e > 1.0e3 * max(k0, u * u):  # the step is far too long
            return False, q0, u0, k0
        if not held > 0 and R_SUB * G * tot / (b * u * u * u) >= \
                1.0 - 0.2 * RI_GAP:
            return False, q0, u0, k0
        lq, lu, lk = rates(q, u, e, p, b, held, dbdx, slope, grains, share,
                           cd, filled, dp[m])
        f = 2.0 if m == 1 or m == 2 else 1.0
        sq += f * lq
        su += f * lu
        sk += f * lk
    q, u, k = q0 + ds / 6.0 * sq, u0 + ds / 6.0 * su, k0 + ds / 6.0 * sk
    tot = 0.0
    for i in range(n):
        new[i] = max(p0[i] + ds / 6.0 * (dp[0, i] + 2.0 * dp[1, i] +
                                         2.0 * dp[2, i] + dp[3, i]), 0.0)
        tot += new[i]
    b = b0 + dbdx * ds
    if held > 0:
        if not tot > 0:
            return False, q0, u0, k0
        u = (R_SUB * G * tot / (b * (held + climb * ds))) ** (1.0 / 3.0)
    if not (q > 0 and u > 0):
        return False, q0, u0, k0
    return True, q, u, max(k, 0.0)


@njit
def _richardson(p, b, u):
    return R_SUB * G * p.sum() / (b * u * u * u)


@njit
def _reach(q, u, k, p, b, held, length, slope, dbdx, climb, grains, share, cd,
           water, widest, most_step, dead, step_share):
    """The integration of develop(); p is changed. Returns (q, u, k, b, held,
    distance covered)"""
    x = 0.0
    ds = -1.0
    new = np.empty(p.size)
    while length - x > 1.0e-9 * length:
        if not k > K_DEAD or not u > U_DEAD or not p.sum() > dead:
            return q, u, k, b, held, x
        filled = False
        if water < np.inf:
            here = water + slope * x
            ok, b, held = _fit(q, u, p, b, held, here, widest)
            if not ok:
                return q, u, k, b, held, x
            filled = q / (u * b) >= here * (1.0 - 1.0e-9)
        most = most_step if most_step > 0 else q / (u * b)
        ds = min(ds if ds > 0 else most, most, length - x)
        rise = 0.0 if filled else climb
        ok, q1, u1, k1 = _rk4(q, u, k, p, b, held, rise, ds, slope, dbdx,
                              grains, share, cd, filled, new)
        fine = ok
        if ok:
            fine = abs(u1 - u) <= step_share * u and \
                abs(k1 - k) <= 2.0 * step_share * k and \
                np.abs(new - p).sum() <= 2.0 * step_share * p.sum()
        if not fine:
            if ds > STEP_LEAST:
                ds = max(0.5 * ds, STEP_LEAST)
                continue
            if not ok:
                ri = _richardson(p, b, u)
                if not held > 0 and ri > 1.0 - 3.0 * RI_GAP:
                    ratio = conjugate(ri)  # the current jumps
                    u, held = u / ratio, ri * ratio * ratio * ratio
                    ds = -1.0
                    continue
                return q, u, k, b, held, x
        x += ds
        q, u, k = q1, u1, k1
        p[:] = new
        b += dbdx * ds
        if held > 0:
            held += rise * ds
        ds *= 1.5
        if not held > 0:
            ri = _richardson(p, b, u)
            if ri >= 1.0 - RI_GAP:
                ratio = conjugate(ri)
                u, held = u / ratio, ri * ratio * ratio * ratio
    if water < np.inf:  # as thick as the water at the end of the reach
        ok, b, held = _fit(q, u, p, b, held, water + slope * x, widest)
        if not ok:
            return q, u, k, b, held, x
    return q, u, k, b, held, length


@njit
def _fit(q, u, p, b, held, water, widest):
    """A current thicker than the water is made that thick and spread to the
    width that holds its fluxes. Returns (False where there is no water or it
    would be wider than widest, width, held)"""
    if q / (u * b) <= water * (1.0 + 1.0e-12):
        return True, b, held
    if not water > 0:
        return False, b, held
    wide = q / (u * water)
    if wide > widest:
        return False, b, held
    if held > 0:
        ri = _richardson(p, wide, u)
        held = ri if ri >= 1.0 - RI_GAP else 0.0
    return True, wide, held


def _plain(entrain):
    """rates and _reach as plain Python with another law of entrainment (for
    tests)"""
    g = dict(globals())
    for name in ('rates', '_rk4', '_reach'):
        f = getattr(g[name], 'py_func', g[name])
        g[name] = types.FunctionType(f.__code__, g, name)
    g['bed_entrainment'] = entrain
    return g


def _table(grains, share):
    n = len(grains.w)
    mud = [float(x) for x in grains.mud] if grains.mud else [0.0] * n
    return np.array([grains.w, grains.rp, mud, [grains.stress] * n,
                     [grains.rate] * n, [grains.fresh_stress] * n,
                     [grains.fresh_rate] * n], np.float64), \
        np.array(share, np.float64)


def _release(s, slope, grains, share, cd):
    """The supercritical state of a held current where the slope can hold it
    so (dU/dx > 0 at Ri = 1 - RI_GAP), else None"""
    ri = 1.0 - RI_GAP
    tot = sum(s.p)
    if not tot > 0:
        return None
    u = (R_SUB * G * tot / (s.b * ri)) ** (1.0 / 3.0)
    d = rates(s.q, u, s.k, np.array(s.p, np.float64), s.b, 0.0, 0.0, slope,
              grains, share, cd, False, np.empty(len(s.p)))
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
            widest=math.inf, held_end=None, free=None):
    """Carry a current over a reach of the given length and slope, its width
    changing linearly to width_end. most_step: longest step of the
    integration (default the thickness). dead: total sediment flux below
    which the current is over. water: the depth of water at the start of the
    reach (m; it grows by slope along it; None: no surface). widest: the
    width at which a current that fills the water ends. held_end:
    Richardson number of a subcritical current at the end of the reach (from
    subcritical_profile; None: it keeps the one it has). free: whether a
    subcritical current becomes supercritical at the start (None: where the
    slope can hold it so). Returns (state,
    distance covered); a distance short of length means the current ended
    there"""
    s = state
    table, share = _table(grains, share)
    climb = 0.0
    if s.held and (free or free is None and (
            held_end is None or s.held <= 1.0 + 2.0 * RI_GAP)):
        fast = _release(s, slope, table, share, cd)
        if fast is not None:
            s = fast
    if s.held and held_end is not None:
        climb = (held_end - s.held) / length
    run = _reach if entrain is bed_entrainment else _plain(entrain)['_reach']
    p = np.array(s.p, np.float64)
    q, u, k, b, held, x = run(
        float(s.q), float(s.u), float(s.k), p, float(s.b), float(s.held),
        float(length), float(slope), (width_end - s.b) / length, climb, table,
        share, float(cd), math.inf if water is None else float(water),
        float(widest), float(most_step or 0.0), float(dead), STEP_SHARE)
    return State(q, u, k, p.tolist(), b, held), x


# ---------------------------------------------------------------------------
# Subcritical current, spill over banks

@njit
def critical_thickness(q, p, b):
    """Thickness at Ri = 1 (m): h^3 = q^2 / (g' b^2), g' = R g p / q"""
    return (q * q * q / (R_SUB * G * p * b * b)) ** (1.0 / 3.0)


@njit
def momentum(q, p, b, h):
    """Flux of momentum and pressure, U^2 h B + g' h^2 B / 2 (m4/s2)"""
    return q * q / (h * b) + 0.5 * R_SUB * G * p / q * h * h * b


@njit
def subcritical_step(up, down, h1, dx, fall):
    """Thickness at the upstream end of a reach from that at its downstream
    end, h1. up, down: (q, p, b, drag) there, drag = u*^2 / U^2; fall: height
    the bed loses along the reach. The balance is d(momentum)/dx = g' h B S -
    u*^2 B + g' h^2 / 2 dB/dx, with means over the reach, which keeps a level
    pond level. No subcritical solution: the critical thickness"""
    q0, p0, b0, c0 = up
    q1, p1, b1, c1 = down
    g0, g1 = R_SUB * G * p0 / q0, R_SUB * G * p1 / q1
    b = 0.5 * (b0 + b1)
    f1 = c1 * q1 * q1 / (h1 * h1 * b1)  # u*^2 B

    f1 = momentum(q1, p1, b1, h1) + 0.5 * dx * f1 - \
        0.5 * g1 * h1 * (b * fall + 0.5 * h1 * (b1 - b0))
    low = critical_thickness(q0, p0, b0)
    high = 2.0 * max(low, h1)
    found = False
    for i in range(200):
        h = low if i == 0 else (0.5 * (low + high) if found else high)
        miss = momentum(q0, p0, b0, h) - f1 + \
            0.5 * g0 * h * (b * fall + 0.5 * h * (b1 - b0)) - \
            0.5 * dx * c0 * q0 * q0 / (h * h * b0)
        if i == 0:
            if miss >= 0:
                return low
        elif miss > 0:
            high = h
            found = True
        elif found:
            low = h
        else:
            high *= 2.0
            if i > 60:
                return low
        if found and high - low <= 1.0e-10 * high:
            break
    return 0.5 * (low + high)


@njit
def share_above(z, h, w, ustar):
    """Share of the sediment of settling speed w that a current of thickness h
    carries above the height z, from the profile of Rouse (1937):
    C / C_a = ((h - y) / y  a / (h - a))^(w / (kappa u*)), a = ROUSE_BED h;
    below a the concentration is C_a. The velocity is taken as the same at
    all heights, as in the layer-averaged equations"""
    if z >= h:
        return 0.0
    if z <= 0:
        return 1.0
    power = w / (KAPPA * max(ustar, 1.0e-9))
    a = ROUSE_BED
    n = 64  # points above z, and as many below it
    parts = [0.0, 0.0]
    for m in range(2):
        lo, hi = (0.0, z / h) if m == 0 else (z / h, 1.0)
        if lo < a:
            parts[m] += min(hi, a) - lo
            lo = a
        d = (hi - lo) / n
        if d > 0:
            for i in range(n):
                y = lo + (i + 0.5) * d
                parts[m] += d * ((1.0 - y) / y * a / (1.0 - a)) ** power
    return parts[1] / (parts[0] + parts[1])


def spill_rate(gp, head):
    """Water that leaves over a bank, per length of bank (m2/s): critical flow
    over a broad crest, (2/3)^1.5 g'^0.5 head^1.5"""
    return (2.0 / 3.0) ** 1.5 * math.sqrt(gp) * head ** 1.5 \
        if head > 0 else 0.0


# ---------------------------------------------------------------------------
# The current on the map. Cells are c = iy * nx + ix

_STEPS = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1),
          (-1, -1))


def _over_hollow(h, nx, ny, cells, depth, work, full):
    """The cells by which a current leaves the hollow at the end of cells,
    where the hollow is shallower than depth; None where it is deeper or has
    no way out, [] where it spills over the grid edge there. full gets the
    cells of a hollow that is crossed"""
    pit = cells[-1]
    stamp = work.new_stamp()
    work.wall[cells[:-1]] = stamp
    hk, ho, hc = work.heap
    level, count, outlet, after = L.flood_from(
        h, nx, ny, pit, work.wall, stamp, work.mark, work.new_stamp(),
        work.cells, work.parent, hk, ho, hc)
    if level - h[pit] > depth or after == -2 or after in full:
        return None
    full.update(work.cells[:count].tolist())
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
    thickness of the inflow (ASSUMED), by the way out. A hollow that has been
    crossed is full: the path does not go back into it. It ends at a grid edge,
    in a deeper hollow, or between hollows that spill into each other, which
    are one closed basin. Returns (cells, True at a grid edge)"""
    cells = [int(start)]
    seen = {int(start)}
    full = set()
    last = None
    while True:
        c = cells[-1]
        ix, iy = c % nx, c // nx
        if len(cells) > 1 and (ix in (0, nx - 1) or iy in (0, ny - 1)):
            return cells, True
        best, way = 0.0, None
        for sx, sy in _STEPS:
            x, y = ix + sx, iy + sy
            if not (0 <= x < nx and 0 <= y < ny) or y * nx + x in seen \
                    or y * nx + x in full:
                continue
            slope = (h[c] - h[y * nx + x]) / (math.sqrt(2.0) if sx and sy
                                              else 1.0)
            if slope > best:
                best, way = slope, (sx, sy)
        if way is None and last is not None:
            x, y = ix + last[0], iy + last[1]
            if 0 <= x < nx and 0 <= y < ny and y * nx + x not in seen \
                    and y * nx + x not in full \
                    and h[y * nx + x] <= h[c]:
                way = last
        if way is None:
            out = None if work is None else \
                _over_hollow(h, nx, ny, cells, depth, work, full)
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


@njit
def footprint(h, nx, ny, c0, c1, dx, width, top):
    """The cells under a current of the given width on the way from cell c0 to
    its neighbour c1. Across the path it ends at ground above top, the upper
    surface of the current; no cell above top is under it. Returns (cells,
    weights adding to 1, width that the ground leaves)"""
    ix, iy = c0 % nx, c0 // nx
    sx, sy = c1 % nx - ix, c1 // nx - iy
    # on a diagonal two lines of cells, so that none is left out
    lines = 2 if sx != 0 and sy != 0 else 1
    ox, oy = (-sx, sy) if lines == 2 else (abs(sy), abs(sx))
    spacing = math.sqrt(2.0) * dx if lines == 2 else dx
    most = lines * (2 * int(0.5 * width / spacing + 0.5) + 1)
    cells = np.empty(most, np.int64)
    weights = np.zeros(most)
    n = 0
    room = total = 0.0
    for line in range(lines):
        ax, ay = ix, iy
        if line:  # from a cell beside the step that is under the current
            if not h[iy * nx + ix + sx] > top:
                ax = ix + sx
            elif not h[(iy + sy) * nx + ix] > top:
                ay = iy + sy
            else:  # ground above the current on both sides: a gap
                room *= lines
                break
        half = [0.0, 0.0]
        for side in range(2):
            sign = 1 - 2 * side
            reach = 0.5 * width
            j = 1
            while (j - 0.5) * spacing < 0.5 * width:
                x, y = ax + sign * j * ox, ay + sign * j * oy
                if not (0 <= x < nx and 0 <= y < ny) or h[y * nx + x] > top:
                    reach = (j - 0.5) * spacing
                    break
                j += 1
            half[side] = reach
        lo, hi = -half[1], half[0]
        room += (hi - lo) / lines
        for j in range(-int(half[1] / spacing + 0.5),
                       int(half[0] / spacing + 0.5) + 1):
            part = min(hi, (j + 0.5) * spacing) - max(lo, (j - 0.5) * spacing)
            x, y = ax + j * ox, ay + j * oy
            if part > 0 and 0 <= x < nx and 0 <= y < ny:
                cells[n] = y * nx + x  # the two lines share no cell
                weights[n] = part
                total += part
                n += 1
    return cells[:n], weights[:n] / total, room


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
    fresh_stress: float = LOOSE_STRESS  # Pa
    fresh_rate: float = LOOSE_RATE  # kg N-1 s-1


@dataclass
class SourceRun:
    """What a source keeps from step to step. Volumes are of deposit (m3,
    pores included), each sediment"""
    path: list = field(default_factory=list)
    edge: bool = False
    rise: dict = field(default_factory=dict)  # cell of the path: m
    supplied: np.ndarray = None
    lost: np.ndarray = None  # over the edges of the grid
    basins: float = 0.0  # of what is laid: settled in closed basins
    ends: float = 0.0  # and around ends on open ground
    eroded: float = 0.0
    deposited: float = 0.0
    events: float = 0.0
    parts: int = 0
    paths: int = 0
    told: set = field(default_factory=set)
    warm: dict = field(default_factory=dict)  # first cell of a path: the
    # Richardson numbers found there last, to begin the next search with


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


@njit
def _bed_share(store, count, basement, hard, cells, weights, total):
    """The mixture of the bed under a current, to total"""
    out = np.empty(total.size)
    total[:] = 0.0
    for m in range(cells.size):
        c = cells[m]
        layer = top_fractions_column(store[c], count, basement[c], out)
        # bare rock of erodibility 0 gives the current nothing
        if layer < 0 and hard.size and hard[c]:
            continue
        for i in range(total.size):
            total[i] += weights[m] * out[i]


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


@dataclass
class Current:
    """A current and the way it takes: the one of the source, or a part of it
    that left over a bank or over the sill of a basin. The solution on the bed
    as it is, found by _solve, is kept for the bed changes"""
    start: State
    path: list
    edge: bool
    seconds: float  # how long it lasts in one event
    depth: float  # hollows shallower than this are crossed (m)
    raised: np.ndarray = None  # the surface it runs over is at least this
    # high: the current left below it, a full basin
    full: np.ndarray = None  # the same of full basins alone
    into: object = None  # the current it joins at the end of its path
    rich: list = None  # Richardson number a subcritical current has at each
    # cell of the path, arriving
    end: int = 0  # index in the path of the last cell reached
    ending: str = ''  # 'edge', 'pond', 'slope', 'join'
    pit: int = -1  # lowest cell of the basin it ends in
    pond: object = None
    cuts: dict = field(default_factory=dict)  # index: list of Cut
    children: list = field(default_factory=list)
    jumps: dict = field(default_factory=dict)  # index: does it jump there
    frees: dict = field(default_factory=dict)  # index: does it turn
    # supercritical there
    joins: list = field(default_factory=list)  # (index, a current that ends
    # there in this one)
    last: State = None  # at the end of the path


@dataclass
class Cut:
    """A part of a current that leaves over a bank"""
    water: float  # share of the water
    sediment: np.ndarray  # share of each size
    child: Current


@dataclass
class Pond:
    """The cloud in the basin at the end of a path"""
    cells: np.ndarray
    where: set
    q: float  # m3/s, all the water that comes in
    height: np.ndarray  # of the bed under it when it formed (m)
    level: np.ndarray  # top of the cloud of each size at the end (m)
    sill: float  # m
    middle: float  # top after half the event, weighted by the load (m)
    out: np.ndarray = None  # share of each size that leaves over the sill
    water: float = 0.0  # m3/s over the sill
    seconds: float = 0.0  # for how long
    filling: float = 0.0  # s, how long the longest of its currents lasts
    after: int = -2  # cell beyond the sill; -1: off the grid; -2: none


def _surface(h, cur):
    return h if cur.raised is None else np.maximum(h, cur.raised)


def _floor(h, cur):
    return h if cur.full is None else np.maximum(h, cur.full)


def _direction(path, i, j, nx):
    """Unit vector from cell path[i] to cell path[j], and the length"""
    dx = path[j] % nx - path[i] % nx
    dy = path[j] // nx - path[i] // nx
    n = math.hypot(dx, dy)
    return (dx / n, dy / n, n) if n > 0 else (0.0, 0.0, 0.0)


def _bank(h, nx, ny, c, ux, uy, dx, reach, slope):
    """The bank on the side (ux, uy) of cell c: the last ground within reach
    that rises more steeply across the path than the path falls and is higher
    than all before it. Returns (height above c, cell beyond its crest; -1:
    off the grid), or None: no bank"""
    k = round(math.atan2(uy, ux) / (0.25 * math.pi))
    best, crest, x, y = _crest(
        h, nx, ny, c, round(math.cos(0.25 * math.pi * k)),
        round(math.sin(0.25 * math.pi * k)), dx, reach, slope)
    if not crest:
        return None
    if not (0 <= x < nx and 0 <= y < ny):
        return best, -1
    beyond = y * nx + x  # it has to pass this cell too
    return max(best, float(h[beyond] - h[c])), beyond


@njit
def _crest(h, nx, ny, c, sx, sy, dx, reach, slope):
    """For _bank: height, cells to the crest (0: none), the cell beyond it"""
    space = dx * math.sqrt(1.0 * sx * sx + sy * sy)
    ix, iy = c % nx, c // nx
    best, crest = 0.0, 0
    before = h[c]
    j = 1
    while (j - 0.5) * space <= reach:
        x, y = ix + j * sx, iy + j * sy
        if not (0 <= x < nx and 0 <= y < ny):
            break
        z = h[y * nx + x]
        if z - before > slope * space and z - h[c] > best:
            best, crest = z - h[c], j
        before = z
        j += 1
    return best, crest, ix + (crest + 1) * sx, iy + (crest + 1) * sy


def _branch(surface, cur, i, s, beyond, below, layer, st, work):
    """The way of what leaves over a bank at index i of a path to the cell
    beyond, over the current left in the channel, whose top is `below` above
    the path. layer: its thickness. None where it runs back along that current
    for longer than the width of it: then it has not left it"""
    nx, ny, dx = st.nx, st.ny, st.dx
    raised = np.full(surface.size, -np.inf)
    channel = set()
    path = cur.path
    for k in range(i, min(cur.end, len(path) - 1)):
        top = float(surface[path[k]]) + below
        cells = footprint(surface, nx, ny, path[k], path[k + 1], dx, s.b,
                          top)[0]
        for c in cells.tolist():
            raised[c] = max(raised[c], top)
        channel.update(cells)
    over = np.maximum(surface, raised)
    way, edge = steepest_path(over, nx, ny, beyond, layer, work)
    run = 0.0
    for a in way:
        run = run + dx if a in channel else 0.0
        if run > s.b:
            return None
    if cur.raised is not None:
        raised = np.maximum(raised, cur.raised)
    return Current(None, way, edge, cur.seconds, layer, raised, cur.full)


def _spill(surface, cur, i, s, over, length, src, st, work, least, sea):
    """What leaves the current over its banks at index i of its path. over:
    water (m3/s) that has passed over each bank and is not yet followed as a
    current of its own; it is changed. Nothing leaves to where there is no
    water for it. Returns (list of Cut, state left)"""
    nx, ny, dx = st.nx, st.ny, st.dx
    path = cur.path
    m = max(2, int(math.ceil(s.b / dx)))
    ahead = _direction(path, i, min(i + m, len(path) - 1), nx)
    back = _direction(path, max(i - m, 0), i, nx) if i else ahead
    fall = max(0.0, float(surface[path[i]] -
                          surface[path[min(i + m, len(path) - 1)]])) / \
        (max(ahead[2], 1.0) * dx)
    turn = back[0] * ahead[1] - back[1] * ahead[0]  # sine; above 0: left
    if back[0] * ahead[0] + back[1] * ahead[1] < 0:
        turn = math.copysign(1.0, turn)
    sides = []
    for sign in (1, -1):  # left, right
        b = _bank(surface, nx, ny, path[i], -sign * ahead[1],
                  sign * ahead[0], dx, max(s.b, dx), fall)
        if b is None:  # no channel
            over[0] = over[1] = 0.0
            return [], s
        sides.append((sign, b))
    cuts = []
    total = least / BRANCH_SHARE
    for n, (sign, (bank, beyond)) in enumerate(sides):
        if bank >= s.h:
            over[n] = 0.0
            continue
        gp = R_SUB * G * sum(s.p) / s.q
        head = s.h - bank
        if turn * sign < 0:  # the outer bank of a bend
            head += (s.u * turn) ** 2 / (2.0 * gp)
        over[n] += spill_rate(gp, head) * length
        top = s.q * (s.h - bank) / s.h
        part = min(1.0, over[n] / top)
        ustar = math.sqrt(max(ALPHA * s.k, 0.0))
        share = np.array([part * share_above(bank, s.h, w, ustar)
                          for w in st.grains.w])
        load = float((share * s.p).sum())
        if load * cur.seconds < BRANCH_SHARE * total or \
                (sum(s.p) - load) * cur.seconds < BRANCH_SHARE * total:
            continue
        water = part * (s.h - bank) / s.h
        below = s.h * (1.0 - water)
        if beyond < 0:
            child = Current(None, [path[i]], True, cur.seconds, s.h - bank,
                            None, cur.full)
        else:
            child = _branch(surface, cur, i, s, beyond, below, s.h - bank,
                            st, work)
        over[n] = 0.0
        if child is None:
            continue
        cut = Cut(water, share, child)
        left, child.start = _leave(s, cut)
        if beyond >= 0 and _under(
                child.start, sea - max(float(surface[beyond]),
                                       float(child.raised[beyond])),
                max(nx, ny) * dx) is None:
            continue  # no water there for it to run in
        cuts.append(cut)
        s = left
    return cuts, s


def _leave(s, cut):
    """(state left in the channel, state of what leaves): both keep the speed
    and the turbulence; the part that leaves is as thick as the layer above
    the bank"""
    p = np.asarray(s.p)
    away = p * cut.sediment
    left = replace(s, q=s.q * (1.0 - cut.water), p=list(p - away))
    width = s.b * cut.water * s.h / cut.child.depth
    gone = replace(s, q=s.q * cut.water, p=list(away), b=width, held=0.0)
    for x in (left, gone):
        x.held = x.ri if x.ri >= 1.0 - RI_GAP else 0.0
    return left, gone


def _together(a, b):
    """Two currents side by side as one: water, sediment, width and the fluxes
    of momentum and turbulence add up"""
    q = a.q + b.q
    s = State(q, (a.q * a.u + b.q * b.u) / q, (a.q * a.k + b.q * b.k) / q,
              [x + y for x, y in zip(a.p, b.p)], a.b + b.b)
    s.held = s.ri if s.ri >= 1.0 - RI_GAP else 0.0
    return s


def _meet(cuts):
    """Parts that left one current go on together where the way of a later one
    reaches the way of an earlier one. Returns the parts in the order in which
    they are to be solved: what joins comes before what it joins"""
    where = []
    for cur in cuts:
        for i, c in enumerate(cur.path):
            to = next((o for o, w in where if c in w), None)
            if to is not None:
                cur.path = cur.path[:i + 1]
                cur.edge = False
                cur.into = to
                to.joins.append((to.path.index(c), cur))
                break
        where.append((cur, set(cur.path)))
    return cuts[::-1]


def _pond(surface, cur, s, st, sea, work, least, others=()):
    """The cloud that a current s makes in the basin around cur.pit. Water
    comes in at q and leaves by settling: the cloud of size i loses w_i A, A
    its area. Its top rises at q / A - w_i until the event ends, the two are
    equal, or it reaches the sill or the sea surface. others: currents that
    have ended; those in the same basin fill it too. None: no basin there"""
    nx, ny = st.nx, st.ny
    hk, ho, hc = work.heap
    sill, count, after = L.basin(surface, nx, ny, cur.pit, sea, cur.depth,
                                 work.mark, work.new_stamp(), work.cells, hk,
                                 ho, hc)
    cells = work.cells[:count].copy()
    cells = cells[surface[cells] < sill]
    if not cells.size:
        return None
    where = set(cells.tolist())
    q, p = s.q * cur.seconds, np.asarray(s.p, float) * cur.seconds
    seconds = cur.seconds
    for x in others:
        if x is not cur and x.pit in where:
            seconds = max(seconds, x.seconds)
            q = q + x.last.q * x.seconds
            p = p + np.asarray(x.last.p) * x.seconds
    q, p = q / seconds, p / seconds
    z = surface[cells]
    order = np.argsort(z, kind='stable')
    cells, z = cells[order], z[order]
    area = st.dx * st.dx
    n = z.size
    step = np.diff(np.append(z, sill))
    wet = area * np.arange(1, n + 1)
    level, half = np.full(p.size, z[0]), np.full(p.size, z[0])
    out, times = np.zeros(p.size), np.full(p.size, seconds)
    for i, w in enumerate(st.grains.w):
        rate = q / wet - w
        stop = int(np.argmax(rate <= 0)) if (rate <= 0).any() else n
        when = np.concatenate(([0.0], np.cumsum(step[:stop] / rate[:stop])))
        tops = np.append(z, sill)[:stop + 1]
        level[i] = np.interp(seconds, when, tops)
        half[i] = np.interp(0.5 * seconds, when, tops)
        if stop == n and when[-1] < seconds and after != -2:
            out[i] = 1.0 - w * wet[-1] / q
            times[i] = when[-1]
    pond = Pond(cells, where, q, z, level, float(sill),
                float((p * half).sum() / p.sum()), after=int(after),
                filling=seconds)
    gone = p * out * (seconds - times)  # m3 of grains of an event
    if out.any() and gone.sum() >= least:
        pond.out = out * (seconds - times) / seconds
        pond.seconds = seconds - float(times.min())
        # the water that carries the grains at the concentration of the pond
        pond.water = float(gone.sum() / pond.seconds / (p[out > 0].sum() / q))
    return pond


def _march(h, strata, src, cur, st, sea, factor, work, apply_, sr, tot,
           least, solve):
    """Carry the current once down its path. solve: find anew where it
    divides and where it ends, else as kept in cur. Returns (state at the
    end, what _solve needs of each cell)"""
    nx, ny, dx = st.nx, st.ny, st.dx
    area = dx * dx
    scale = factor * cur.seconds / st.solid  # grains m3/s to deposit m3
    s = replace(cur.start, p=list(cur.start.p))
    widest = max(nx, ny) * dx
    grains = replace(st.grains, stress=src.mud_stress, rate=src.mud_rate,
                     fresh_stress=src.fresh_stress,
                     fresh_rate=src.fresh_rate)
    dead = FLUX_DEAD * float(src.sediment.sum())
    spread = 2.0 * math.tan(math.radians(src.spread))
    climb = max(cur.depth, 0.0)
    surface = _surface(h, cur)
    path = cur.path
    share = np.zeros(strata.nsed)
    hard = np.zeros(0, np.bool_) if strata.hard is None else \
        np.asarray(strata.hard, np.bool_)
    nodes = []
    climbed = 0.0
    lowest = path[0]
    over = [0.0, 0.0]
    still = False  # its turbulence has died: it only settles
    last = len(path) - 1 if solve else cur.end
    ending, pit = ('edge' if cur.edge else 'pond'), path[-1]
    if cur.into is not None:
        ending = 'join'
    k = 0
    while True:
        c0 = path[k]
        for i, other in cur.joins:
            if other.ending == 'join' and (
                    i == k or (not solve and k == last and i > k)):
                s = _together(s, other.last)
        if k:
            climbed = max(0.0, climbed + float(surface[c0] -
                                               surface[path[k - 1]]))
        if climbed == 0.0:
            lowest = c0
        # the weight of a current that has lost its sediment sets nothing
        if cur.rich is not None and k < len(cur.rich) and sum(s.p) > dead:
            u = (R_SUB * G * max(sum(s.p), 1.0e-300) /
                 (s.b * cur.rich[k])) ** (1.0 / 3.0)
            # a jump where the subcritical current below pushes harder
            if solve:
                cur.jumps[k] = bool(u < s.u and momentum(
                    s.q, sum(s.p), s.b, s.q / (s.b * u)) > momentum(
                    s.q, sum(s.p), s.b, s.h))
            if s.held or cur.jumps.get(k):
                s = replace(s, u=u, held=cur.rich[k])
        s = _under(s, sea - float(surface[c0]), widest) or s
        arrive = (s.q, sum(s.p), s.b, s.h)
        if solve and cur.pond is not None and c0 in cur.pond.where:
            deep = cur.pond.middle - float(surface[c0])
            if deep > critical_thickness(s.q, max(sum(s.p), 1.0e-300), s.b) \
                    and (s.held or momentum(s.q, sum(s.p), s.b, deep) >
                         momentum(s.q, sum(s.p), s.b, s.h)):
                ending, pit = 'pond', cur.pit
                last = k
        if solve and k < last and climbed + float(
                surface[path[k + 1]] - surface[c0]) > max(run_up(s), climb):
            ending, pit = 'pond', lowest  # it cannot get up there
            last = k
        if k >= last:
            if solve:
                for i, other in cur.joins:
                    if i > k and other.ending == 'join':  # the same basin
                        s = _together(s, other.last)
            nodes.append((arrive, arrive, ALPHA * s.k / (s.u * s.u), s.held,
                          c0))
            break
        c1 = path[k + 1]
        length = dx * (math.sqrt(2.0) if abs(c1 % nx - c0 % nx) +
                       abs(c1 // nx - c0 // nx) == 2 else 1.0)
        if solve:
            cuts, s = _spill(surface, cur, k, s, over, length, src, st, work,
                             least, sea) if not still else ([], s)
            if cuts:
                cur.cuts[k] = cuts
        elif k in cur.cuts:
            for x in cur.cuts[k]:
                s, x.child.start = _leave(s, x)
        ustar2 = src.cd if still else ALPHA * s.k / (s.u * s.u)
        nodes.append((arrive, (s.q, sum(s.p), s.b, s.h), ustar2, s.held, c0))
        slope = float(surface[c0] - surface[c1]) / length
        wide = s.b + spread * length
        top = float(surface[c0]) + s.h
        cells, weights, room = footprint(surface, nx, ny, c0, c1, dx, wide,
                                         top)
        width = min(wide, max(room, s.b - spread * length,
                              min(src.width, dx)))
        _bed_share(strata.store, strata.count, strata.basement, hard, cells,
                   weights, share)
        before = list(s.p)
        thickness = s.h
        water = sea - float(surface[c0])
        after = None
        if cur.rich is not None and k + 1 < len(cur.rich):
            after = cur.rich[k + 1]
        gone = 0.0
        if not still:
            if not solve and k in cur.frees:
                free = cur.frees[k]
            else:
                free = None
            slow = bool(s.held)
            s, gone = develop(s, length, slope, width, grains, share, src.cd,
                              dead=dead, water=water, widest=widest,
                              held_end=after, free=free)
            if solve:
                cur.frees[k] = slow and not s.held
        tot['reach'] += gone if cur is tot['first'] else 0.0
        if gone < length * (1.0 - 1.0e-6):
            if _under(s, water + slope * gone, widest) is None:
                if solve:  # no water, or too wide
                    ending, pit, last = 'slope', c0, k + 1
            else:
                still = True
            if still:
                rest = length - gone
                s = replace(s, k=0.0, b=width, u=s.q / (width * s.h), p=[
                    x * math.exp(-w * width * rest / s.q)
                    for x, w in zip(s.p, grains.w)])
                s.held = max(s.ri, 1.0)
        change = (np.asarray(before) - np.asarray(s.p)) * scale  # m3
        if apply_:
            missing = np.zeros(strata.nsed)
            gain = np.empty(cells.size)
            laid, taken = _change_cells(
                strata.store, strata.count, strata.basement, hard, cells,
                weights, change, area, np.maximum(top - h[cells], 0.0), gain,
                missing)
            tot['deposited'] += laid
            tot['eroded'] += taken
            for c, x in zip(cells.tolist(), gain.tolist()):
                h[c] += x
                if c in sr.rise:
                    sr.rise[c] += x
            # what the bed did not hold is not in the current, and what found
            # no room under its top stays in it
            if (np.abs(missing) > 1.0e-12 * np.abs(change).sum()).any():
                s.p = [max(x - m, 0.0) for x, m in zip(s.p, missing / scale)]
        moved = float(np.abs(change).sum()) * float(weights.max()) / area
        tot['ratio'] = max(tot['ratio'], moved / max(min(thickness, s.h),
                                                     1.0e-9))
        k += 1
        if ending == 'slope' and k >= last:
            nodes.append(((s.q, sum(s.p), s.b, s.h),) * 2 + (0.0, s.held,
                                                             path[k]))
            break
    if solve:
        cur.end, cur.ending = k, ending
        if ending != 'pond' or pit != cur.pit:
            cur.pond = None
        cur.pit = pit
    return s, nodes


@njit
def _change_cells(store, count, basement, hard, cells, weights, change, area,
                  room, gain, missing):
    """Lay (above 0) and take change (m3 of each sediment) over the cells by
    their weights. room: m each cell can rise, to the top of the current;
    gain: m that it rises; missing: m3 the bed did not hold, below 0: m3 that
    found no room. Returns the volumes laid and taken (m3)"""
    n = change.size
    lay, left, taken = np.zeros(n), np.zeros(n), np.zeros(n)
    deposited = eroded = 0.0
    for m in range(cells.size):
        c = cells[m]
        up = down = 0.0
        for i in range(n):
            part = change[i] * weights[m] / area
            lay[i], left[i] = max(part, 0.0), max(-part, 0.0)
            up += lay[i]
            down += left[i]
        gain[m] = 0.0
        if up > room[m]:
            fits = room[m] / up
            for i in range(n):
                missing[i] -= lay[i] * (1.0 - fits) * area
                lay[i] *= fits
            up = room[m]
        if up > 0:
            lay_column(store[c], count, lay)
            gain[m] += up
            deposited += up * area
        if not down > 0:
            continue
        for i in range(n):
            taken[i] = 0.0
            missing[i] += left[i] * area
        take_sediments_column(store[c], count, left, taken)
        rock = basement[c]
        short = most = 0.0
        if not (hard.size and hard[c]):
            for i in range(n):
                if rock[i] > 0 and left[i] > 0:
                    short += left[i]
                    most = max(most, left[i] / rock[i])
        if short > 0:
            # The basement gives its own mixture: enough of it for the size
            # most wanted, and no more than all that is missing
            amount = min(short, most)
            for i in range(n):
                got = min(left[i], rock[i] * amount)
                taken[i] += got
                lay[i] = rock[i] * amount - got
            lay_column(store[c], count, lay)
        for i in range(n):
            gain[m] -= taken[i]
            eroded += taken[i] * area
            missing[i] -= taken[i] * area
    return deposited, eroded


def subcritical_profile(nodes, surface, dx, nx, sea, last):
    """Richardson number at each cell of a path (arriving there) of the current
    if it is subcritical, from the end of the path up: the thickness of a
    subcritical current is set from downstream. last: thickness at the end.
    Where a slope is too steep for it, it is critical"""
    out = [0.0] * len(nodes)
    t = last
    for i in range(len(nodes) - 1, -1, -1):
        arrive, leave, drag, _, c = nodes[i]
        if i < len(nodes) - 1:
            n = nodes[i + 1]
            c1 = n[4]
            length = dx * (math.sqrt(2.0) if abs(c1 % nx - c % nx) +
                           abs(c1 // nx - c // nx) == 2 else 1.0)
            if leave[1] > 0 and n[0][1] > 0:
                t = subcritical_step(leave[:3] + (drag,), n[0][:3] + (n[2],),
                                     t, length, float(surface[c] -
                                                      surface[c1]))
                t *= arrive[0] / leave[0]  # before a part of it left
            else:  # all has settled: no weight sets its thickness
                t = arrive[3]
        water = sea - float(surface[c])
        if water > 0:
            t = min(t, water)
        q, p, b = arrive[:3]
        out[i] = max(1.0, R_SUB * G * p / b * (b * t / q) ** 3)
    return out


def _last_thickness(s, cur, surface, dx, nx, cd):
    """Thickness at the end of the path: the pond, else that of a steady
    subcritical current on the last slope, else the critical one"""
    c = cur.path[cur.end]
    low = critical_thickness(s.q, max(sum(s.p), 1.0e-300), s.b)
    if cur.ending == 'pond':
        return low if cur.pond is None else \
            max(low, cur.pond.middle - float(surface[c]))
    if cur.ending in ('edge', 'join') and cur.end:
        c1 = cur.path[max(cur.end - 5, 0)]
        fall = float(surface[c1] - surface[c]) / (
            dx * max(math.hypot(c % nx - c1 % nx, c // nx - c1 // nx), 1.0))
        # Ri S = drag + e_w (1 + Ri / 2)
        if 0 < fall < cd + 1.5 * water_entrainment(1.0):
            lo, hi = 1.0, 1.0e6
            for _ in range(60):
                ri = math.sqrt(lo * hi)
                if ri * fall < cd + water_entrainment(ri) * (1 + 0.5 * ri):
                    lo = ri
                else:
                    hi = ri
            return low * lo ** (1.0 / 3.0)
    return low


def _solve(h, strata, src, cur, st, sea, work, sr, tot, least):
    """Find the steady current down a path on the bed as it is. Its thickness
    where it is subcritical depends on what is downstream, and the water and
    sediment it carries on what is upstream: the two are taken in turn until
    they agree"""
    surface, floor = _surface(h, cur), _floor(h, cur)
    seen = None
    cur.rich = sr.warm.get(cur.path[0])
    for turn in range(MOST_TURNS):
        look = turn < TURNS_FREE
        if look:
            cur.cuts, cur.jumps, cur.frees = {}, {}, {}
        tot['ratio'] = 0.0
        tot['reach'] = 0.0
        s, nodes = _march(h, strata, src, cur, st, sea, 1.0, work, False, sr,
                          tot, least, look)
        if look and cur.ending == 'pond' and sum(s.p) > 0:
            low = critical_thickness(s.q, sum(s.p), s.b)
            if cur.end == len(cur.path) - 1 and cur.depth < low:
                hk, ho, hc = work.heap
                sill, _, after = L.basin(
                    surface, st.nx, st.ny, cur.pit, sea, cur.depth, work.mark,
                    work.new_stamp(), work.cells, hk, ho, hc)
                if after >= 0 and cur.depth < sill - surface[cur.pit] < low:
                    # shallower than the current is thick here: it passes
                    cur.depth = low
                    cur.path, cur.edge = steepest_path(
                        surface, st.nx, st.ny, cur.path[0], low, work)
                    cur.pond = cur.rich = None
                    continue
            pond = _pond(floor, cur, s, st, sea, work, least, tot['open'])
            if pond is not None and cur.pond is not None:
                pond.middle = 0.5 * (pond.middle + cur.pond.middle)
            cur.pond = pond
        new = subcritical_profile(nodes, surface, st.dx, st.nx, sea,
                                  _last_thickness(s, cur, surface, st.dx,
                                                  st.nx, src.cd))
        if cur.rich is not None:
            new = [(a * b if turn < 10 else a ** 0.4 * b ** 1.6) ** 0.5
                   for a, b in zip(new, cur.rich)] + \
                new[len(cur.rich):]
        cur.rich = new
        now = np.array([n[1][3] for n in nodes] + [s.q, sum(s.p)])
        same = seen is not None and seen.size == now.size and \
            bool((np.abs(now - seen) <= TURN_ERROR * np.abs(now)).all())
        seen = now
        if same:
            break
    tot['turns'] = max(tot['turns'], turn + 1)
    sr.warm[cur.path[0]] = cur.rich
    cur.children = _meet([x.child for _, c in sorted(cur.cuts.items())
                          for x in c])
    return s


@njit
def _lay_cells(store, count, cells, laid):
    for m in range(cells.size):
        lay_column(store[cells[m]], count, laid[cells[m]])


def _lay_cloud(h, strata, cur, s, st, sea, scale, work, apply_, sr, tot):
    """Lay what a current holds at the end of its path. In a basin it settles
    in the cloud: while the current runs, nearest first and the coarse first
    (eq. 6 of processes/lakes.py), and what is then still in the water, over
    the area of the cloud in proportion to its thickness there. A current that
    ended on open ground settles in the same way in the water around, up to
    its top, then up to the sea surface (ASSUMED)"""
    nx, ny = st.nx, st.ny
    area = st.dx * st.dx
    load = np.asarray(s.p) * scale
    if not load.sum() > 0:
        return
    surface = _floor(h, cur)
    pond = cur.pond
    keep = np.exp(-np.asarray(st.grains.w) * area /
                  (s.q if pond is None else pond.q))
    entry = cur.path[cur.end]
    laid = np.zeros((h.size, load.size))  # m
    wet = np.zeros(0, np.int64)
    if pond is not None:
        if not surface[entry] < pond.level.max():
            entry = cur.pit
        levels = [float(pond.level.max())]
    else:
        if not surface[entry] < sea:  # it ended before ground at the surface
            entry = cur.pit
        levels = [min(float(surface[entry]) + s.h, sea), sea]
    for level in levels:
        if not load.sum() > 0:
            break
        hk, ho, hc = work.heap
        bed = surface + laid.sum(axis=1)
        if wet.size and not bed[entry] < level:  # filled: from the deepest
            entry = int(wet[np.argmin(bed[wet])])
        used = L.spread_load(bed, nx, ny, entry, level, load, keep, area,
                             work.new_stamp(), work.mark, work.dist,
                             work.cells, work.deposit, hk, ho, hc)[0]
        if used:
            wet = work.cells[:used].copy()
            laid[wet] += work.deposit[:used] / area
    if load.sum() > 0:
        if pond is not None:
            cells, z, tops = pond.cells, pond.height, pond.level
        else:
            cells = wet if wet.size else np.array([entry])
            z, tops = surface[cells], np.full(load.size, sea)
        z = z + laid[cells].sum(axis=1)  # the water left over the new bed
        for i in range(load.size):
            if not load[i] > 0:
                continue
            deep = np.maximum(tops[i] - z, 0.0)
            if not deep.sum() > 0:
                deep = np.maximum(tops.max() - z, 0.0)
            if not deep.sum() > 0:
                deep = np.maximum(sea - z, 0.0)
            if not deep.sum() > 0:
                deep = np.ones(z.size)
            laid[cells, i] += load[i] * deep / deep.sum() / area
    gain = laid.sum(axis=1)
    tot['ratio'] = max(tot['ratio'], float(gain.max()) / max(s.h, 1.0e-9))
    if apply_:
        touched = np.flatnonzero(gain > 0)
        _lay_cells(strata.store, strata.count, touched, laid)
        h[touched] += gain[touched]
        tot['deposited'] += float(gain.sum()) * area
        for c in sr.rise:
            sr.rise[c] += float(gain[c])


def _over_sill(h, group, st, work):
    """The current that leaves a full basin over its sill, critical there.
    group: the currents that fill it"""
    pond = group[0].pond
    p = sum(np.asarray(x.last.p) * x.seconds for x in group) * pond.out / \
        pond.seconds
    b = max(x.last.b for x in group)
    full = np.full(h.size, -np.inf)
    full[pond.cells] = pond.level.max()
    for x in group:
        if x.full is not None:
            full = np.maximum(full, x.full)
    t = critical_thickness(pond.water, float(p.sum()), b)
    start = State(pond.water, pond.water / (b * t), group[-1].last.k, list(p),
                  b, 1.0)
    if pond.after < 0:
        way, edge = [group[-1].pit], True
    else:
        way, edge = steepest_path(np.maximum(h, full), st.nx, st.ny,
                                  pond.after, t, work)
    return Current(start, way, edge, pond.seconds, t, full, full)


def _close_basin(h, open_, st, sea, work, least):
    """Take the currents that end in the highest of the open basins out of the
    list open_: one cloud holds them all. Returns (they, what leaves over the
    sill or None)"""
    seed = max(open_, key=lambda x: float(h[x.pit]))
    group = [seed]
    if seed.pond is not None:
        rest = [x for x in open_ if x is not seed and x.pond is not None and
                (x.pit in seed.pond.where or seed.pit in x.pond.where)]
        group = rest + group
        if rest:
            floor = h
            for x in group:
                floor = np.maximum(floor, _floor(h, x))
            pond = _pond(floor, seed, seed.last, st, sea, work, least, rest)
            for x in group:
                x.pond = pond
    for x in group:
        open_.remove(x)
    if group[0].pond is not None and group[0].pond.water > 0:
        return group, _over_sill(h, group, st, work)
    return group, None


def _integrate(h, strata, src, sr, st, sea, factor, work, apply_, start,
               plan=None):
    """One current with all the parts it divides into, its bed changes for
    factor events. apply_: change the layers and h; plan: the currents as
    found before on the same bed. Returns the largest change of the bed as a
    share of the thickness, the volumes, and the plan: a list of a current
    that runs, or of (currents that end in a basin, what leaves it)"""
    tot = {'ratio': 0.0, 'eroded': 0.0, 'deposited': 0.0, 'reach': 0.0,
           'lost': np.zeros(src.sediment.size), 'turns': 0, 'first': None,
           'basins': 0.0, 'ends': 0.0, 'open': []}
    least = BRANCH_SHARE * float(src.sediment.sum()) * src.duration
    if plan is None:
        first = Current(start, sr.path, sr.edge, src.duration, start.h)
        todo, steps = [first], []
    else:
        first = plan[0]
        todo, steps = list(plan), plan
    tot['first'] = first
    ratio = reach = 0.0
    while todo or tot['open']:
        if todo:
            step = todo.pop(0)
        else:
            step = _close_basin(h, tot['open'], st, sea, work, least)
        if plan is None:
            steps.append(step)
        if isinstance(step, Current):
            if plan is None:
                s = _solve(h, strata, src, step, st, sea, work, sr, tot, least)
                todo.extend(step.children)
            else:
                s, _ = _march(h, strata, src, step, st, sea, factor, work,
                              apply_, sr, tot, least, False)
            step.last = s
            if step is first:
                reach = tot['reach']
            if step.ending == 'edge':
                tot['lost'] += np.asarray(s.p) * factor * step.seconds / \
                    st.solid
            elif step.ending != 'join' and plan is None:
                tot['open'].append(step)
        else:
            group, over = step
            gone = np.zeros(src.sediment.size)
            for x in group:
                p = np.asarray(x.last.p)
                if over is not None:
                    away = p * x.pond.out
                    gone += away * x.seconds
                    p = p - away
                scale = factor * x.seconds / st.solid
                tot['ends' if x.pond is None else 'basins'] += \
                    float((p * scale).sum())
                _lay_cloud(h, strata, x, replace(x.last, p=list(p)), st, sea,
                           scale, work, apply_, sr, tot)
            if over is not None:
                over.start.p = list(gone / over.seconds)
                if plan is None:
                    todo.append(over)
        ratio = max(ratio, tot['ratio'])
    tot['ratio'], tot['reach'] = ratio, reach
    tot['plan'] = steps
    return tot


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
    sr.warm = {}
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
                         start, trial['plan'])
        sr.supplied += src.sediment * src.duration * part / st.solid
        sr.lost += out['lost']
        sr.basins += out['basins']
        sr.ends += out['ends']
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
