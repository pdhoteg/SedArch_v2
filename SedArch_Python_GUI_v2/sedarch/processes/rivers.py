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

Flood share. I is the load of the mean year over the load of a year all in
flood, not the share of days above bankfull: lower water carries sediment too.
It is set by the water, not by the sediment: flood_share, or else FLOOD_SHARE,
the median flood intermittency of 201 gauged rivers (Hayden et al. 2021). The
load in flood that enters is the mean supply of sand and gravel (solid) / I,
so all of the supply enters. Eq. 5 then decides: a river fed less than it can
carry takes up its bed (with no supply it only erodes), one fed more raises it.
The depth and slope used for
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
starts at its outlet. Hollows that drain into each other, or back to the
course, are one hollow with one outlet, the lowest of all: the course goes
on over that, and a loop it has made on the way is cut off (trace). The way
down has any direction (the steepest of the eight facets around a cell,
Tarboton 1997); the course goes to one of the two neighbours it runs
between, the one that keeps it nearer to the way over all its length
(D8-LTD, Orlandini et al. 2003, factor 1), so it does not turn to the lines
of the grid. Its distance from the way starts at 0 at the source, an outlet
and the far side of a hollow, and on a course moved by its bends; a course
that goes on from the mouth or a fork takes that of its last cell. The
course is kept until the bed of a cell on it has risen by avulsion_depths
channel depths since the course was taken (Mohrig et al. 2000); then it is
taken again from the source. A kept reach below a lake that meets the new
course of a reach above it is taken again from there: the river passes no
cell twice. With bends (bank_migration) the centre line is kept from part to
part and from step to step; at a change of course the river keeps the course
and its line down to the cell that rose, and takes the steepest way from
there. A river over several cells of its width (full_width) has its own level
bed around it and must first get out of that: it goes over the nearest bank
where the ground beyond falls most steeply (way_over), and takes the steepest
way from there, which may come back to the old bed where that lies lower. With
bends it leaves at the cell that rose, without at the first cell from its
start where the way over the bank is steeper than that down the bed, as a
river of one cell does. Where no ground beside the bed is lower the river
stays, its bed rises on, and it leaves as soon as the ground allows, or at the
next cell down the course that has risen so much. With bank_height the ground
beside the river slows its bends (bends.py; by its mud with mud_bank_speed),
and the bed is all the ground they have passed over in the part (swept),
however high: what is taken from a bank is cut into the load.

Height above the plain (avulsion_above_plain). Instead of the rise since the
course was taken, the height of the bed above the plain beside it, which is
what Mohrig et al. (2000) compare with the depth: on each side the mean ground
at 2.5, 3 and 3.5 widths from the middle of the river, the lower side counts
(PLAIN_WIDTHS). The river leaves where the bed comes to stand avulsion_depths
depths above the plain; where it stood so high already when the river came, it
has to be lower first. Filling a hollow beside the river is no change then.

Full width (full_width). A river wider than a cell lays and takes over as many
cells across its course as it is wide (strips), instead of the cells of the
course only. They have one level across, z; eq. 5 is solved for z with the
grains the strip takes in when its bed comes to z (_store): cells above z are
cut into the load, cells below are filled from it. In cells that are cut while
others are filled only the sand and gravel count for eq. 5; their mud goes on
with the water. Not covered: standing water, the grid edges, cells the river
passes elsewhere, and ground higher than the depth in flood above the bed. A
river as wide as a cell or narrower is laid as before.

Belt down to the depth (belt_to_depth). The bed z is the top of the belt: at a
mouth it is held at the water level, and Karssenberg and Bridge (2008) give the
ground of the belt the height of the river (their eq. 4) and put the base of
the belt the flow depth (their eq. 6) under it. So the base here is z - H, with
H the depth in flood used for the changes of course too; depths of hollows and
rises of the bed are differences of z and do not change by it. Where the river
comes to a cell, the ground under its width down to the base joins the load and
belt is laid in its place, the same volume: sand and gravel as in the bed, mud
by mud_with_sand, both from the load. The surface stays. The sand and gravel
that takes more than the ground gives is a loss in eq. 5 (plan_belt), so a
river that fills its belt carries less on and its bed falls or rises less. It
can take no more than the supply of the part, first come first served down the
course: with too little the base reaches less deep, the ground under it stays
as it is, and the next parts go on. Each cell is worked over once while the
river stays on it, and deeper only when the bed falls (the parts of a step
follow a fall one later); a bed that rises leaves the base where it is, so the
belt gets as thick as the depth plus the rise. A river narrower than a cell
takes its share of the cell. Rock that rivers do not cut (rock_cut) is the
base where it lies higher; all other ground is worked over alike, as eq. 5
erodes it. Not worked over: standing water and the last cell on a grid edge.
Limit: H is a mean depth; the pools of bends are deeper.

Flood mud (flood_mud_length b, flood_mud_far_share C). Where the bed of the
river rises by g_c in a part of a step, the plain beside it rises by
    g = g_c C + g_c (1 - C) exp(-d / b)
(Karssenberg and Bridge 2008, eq. 14), d the distance to the nearest river
cell, taken from its edge; a cell gets the mean of the curve over its width.
g_c is the net rise (bed_rise): a cell the river has just moved to does not
count, and a fall of the bed has to be made good first. The mud comes out of
the load of the river (theirs is not in its balance), each class by its share
of the mud there; where the reach has less than that, all g fall in proportion.
The river is the course as wide as it is laid, so mud also covers the parts of
its belt it has left. No mud is laid on ground as high as the nearest river
cell, under a lake or the sea, on a side of the grid the river has left by (its
base level: raised, every later course would end higher), or where the water,
one depth above the bed, cannot come over connected ground; a plain between two
rivers belongs to the nearer. A river that does not rise leaves no mud (a
limit: its floods do). b and C are measured at few places and have no default.

Loops cut off (mud_plugs, only with bends and belt_to_depth). After a neck
cutoff the old bed of the loop fills with mud, but not within three widths of
the nearest bank of the river (Howard 1996, as given by Limaye and Lamb 2013,
section 5.1; PLUG_CLEAR and loop_cover in bends.py). The old bed is half a
width on each side of the line of the loop, from the height of the bed down to
one depth below it, and every cell counts with the part of it that is covered.
The river here has filled its bed with belt already (Belt), so the loop is
opened first: that belt goes back into the load at the cell of the course
nearest to the cutoff, no faster than the river can carry its sand in flood,
cell after cell down the loop (ASSUMED). Then the mud of the load fills it,
before any goes to the plain (ASSUMED); with too little the rest stays open and
fills in the next parts. An open loop counts as ground filled to its water
level for the course, the lakes, the strips and the plain. Limits: a cell holds
one mixture in a layer, so in a cell covered in part the mud is mixed with the
rest; reaches left at a change of course and loops the search for a course cuts
off do not fill.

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
sediment in the grid (with full_width the mean rise of a strip counts, not
that of a hollow in it). Each part takes the course again (kept unless the
river avulsed).

References
Aslan and Autin (1999) J. Sediment. Res. 69, 800-815.
Edmonds and Slingerland (2007) J. Geophys. Res. 112, F02034.
Engelund and Hansen (1967) A monograph on sediment transport in alluvial
  streams. Teknisk Forlag, Copenhagen.
Fagherazzi et al. (2015) Rev. Geophys. 53, 642-672.
Hayden et al. (2021) Geophys. Res. Lett. 48, e2021GL092598.
Howard (1996) in: Floodplain processes, 15-62. Wiley, Chichester.
Karssenberg and Bridge (2008) Sedimentology 55, 1717-1745.
Limaye and Lamb (2013) J. Geophys. Res. Earth Surf. 118, 2421-2437.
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
from .lakes import _pop, _push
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
# Flood share without flood_share: median of the flood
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
BELT_TOL = 1e-6  # of the depth: a belt this near to it is there
SHRINK = 0.8  # a part of a step that broke a limit is done again this much
# shorter than the limit asks
GROW = 2.0  # the next part may be this much longer
REACHES = 200  # reaches of one course, at most (a lake after a lake ...)

# Height of the plain beside the river (avulsion_above_plain), distances from
# the middle of the channel in widths. Near Ferriday the levees of the
# Mississippi, 1 to 2 km wide, thin to less than 1 m at 2 to 3 km (Aslan and
# Autin 1999): the plain begins about 2 widths from the bank. ASSUMED to hold
# for other rivers
PLAIN_WIDTHS = (2.5, 3.0, 3.5)
PLAIN_CLEAR = 2.0  # ASSUMED: ground nearer than this to any part of the
# course is not the plain (widths)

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
              tc, cg, r, f, df, sink):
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
        if sink is not None:
            r[i] += sink[i]
        norm += r[i] * r[i]
    return norm


@njit
def solve_reach(z0, ds, zb, fin, idt, area, bdep, bero, law, k, n, ct, m,
                tc, cg, sink=None):
    """Implicit step of eq. 5: z0 the cells (m), ds[i] the distance from cell
    i to the next (the last to the boundary, held at zb), fin the load
    coming in (m3/s solid), idt flood share times the step (s), area of a
    cell (m2), bdep and bero the volume of deposit per volume of grains laid
    down and taken up, sink the grains each cell takes besides (m3,
    plan_belt). Returns (z, net grains laid in each cell (m3), load
    leaving at the boundary (m3), Newton steps; -1: not converged).

    Eq. 5 holds the same for heights from any level. Where Newton on the
    heights given does not converge, it is solved again on the heights above
    zb (numerical): on a nearly flat reach far from the datum the rounding of
    z (about 1e-16 of |z|) is a large part of the differences between cells,
    and with it of the loads, so the residual cannot reach the tolerance.
    Heights above zb are small there and carry the differences exactly."""
    z, net, out, steps = _newton_reach(z0, ds, zb, fin, idt, area, bdep,
                                       bero, law, k, n, ct, m, tc, cg, sink)
    if steps >= 0:
        return z, net, out, steps
    u, net2, out2, steps2 = _newton_reach(z0 - zb, ds, 0.0, fin, idt, area,
                                          bdep, bero, law, k, n, ct, m, tc,
                                          cg, sink)
    if steps2 < 0:
        return z, net, out, steps
    for i in range(u.shape[0]):
        z[i] = u[i] + zb
    return z, net2, out2, steps2


@njit
def _newton_reach(z0, ds, zb, fin, idt, area, bdep, bero, law, k, n, ct, m,
                  tc, cg, sink):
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
                     ct, m, tc, cg, r, f, df, sink)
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
                           law, k, n, ct, m, tc, cg, r, f, df, sink)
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
                     ct, m, tc, cg, r, f, df, sink)
    net = np.empty(nc)
    for i in range(nc):
        net[i] = idt * ((fin if i == 0 else f[i - 1]) - f[i])
        if sink is not None:
            net[i] -= sink[i]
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
def _lower(h, nx, ny, wall, stamp, place, base, x, y, z):
    """Cell (x, y) if the course may go down to it from height z, or -1"""
    if x < 0 or y < 0 or x >= nx or y >= ny:
        return -1  # only the free edge cell has such neighbours
    q = y * nx + x
    return q if wall[q] != stamp and place[q] < base and h[q] < z else -1


@njit
def _descent(h, nx, ny, cur, wall, stamp, place, base, aside):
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
        qa = _lower(h, nx, ny, wall, stamp, place, base, cx + L.DX8[a],
                    cy + L.DY8[a], z)
        qb = _lower(h, nx, ny, wall, stamp, place, base, cx + L.DX8[b],
                    cy + L.DY8[b], z)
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


# What the search knows of a cell (place[c] - base): in a hollow already
# filled; bed of the river from before that the course no longer uses; from
# ON_COURSE on: number of the cell on the course
FILLED, LEFT, ON_COURSE = 0, 1, 2


@njit
def _basin(h, nx, ny, pit, wall, stamp, place, base, first, mark, mstamp,
           region, parent, hk, ho, hc):
    """The hollow around cell pit, as lakes.flood_from, but what the course
    has found before belongs to it: water that comes back to the course or
    into a hollow filled before has not left, the level rises on from there.
    first: cells of the course the river had before the search. Returns
    (level, cells in region, outlet, next, lowest): lowest is the deepest
    ground of the hollow, without the bed the river had before"""
    order = n = 0
    level = lowest = h[pit]
    mark[pit] = mstamp
    region[0] = cur = pit
    parent[pit] = -1
    count = 1
    x, y = pit % nx, pit // nx
    if x == 0 or y == 0 or x == nx - 1 or y == ny - 1:
        return level, count, pit, -1, lowest
    while True:
        cx, cy = cur % nx, cur // nx
        for j in range(8):
            x, y = cx + L.DX8[j], cy + L.DY8[j]
            if x < 0 or y < 0 or x >= nx or y >= ny:
                continue
            q = y * nx + x
            if mark[q] == mstamp or wall[q] == stamp:
                continue
            mark[q] = mstamp
            parent[q] = cur
            n = L._push(h[q], order, q, n, hk, ho, hc)
            order += 1
        if n == 0:
            return level, count, cur, -2, lowest
        q, key, n = L._pop(n, hk, ho, hc)
        known = place[q] - base
        if key < level and known < 0:
            return level, count, parent[q], q, lowest
        level = max(level, key)
        if known != LEFT and not ON_COURSE <= known < ON_COURSE + first:
            lowest = min(lowest, key)
        region[count] = q
        count += 1
        x, y = q % nx, q // nx
        if (x == 0 or y == 0 or x == nx - 1 or y == ny - 1) and known < 0:
            return level, count, q, -1, lowest
        cur = q


@njit
def trace(h, nx, ny, cells, ncells, sea, deep, wall, stamp, mark, counter,
          region, parent, place, hollow, hk, ho, hc, free, aside):
    """Continue the course cells[:ncells] (cells[0] the start) over the
    surface h (flat, c = iy * nx + ix) down to standing water or the grid
    edge. Cells with wall[c] == stamp are not entered. Returns (ncells, kind,
    level, outlet, next, kept):
      kind 0  the last cell is the first one in the sea (level: sea level)
           1  the last cell is the first one in a lake deeper than deep
              (level: its outlet, which is outlet; the water goes on to
              next, -1: off the grid)
           2  the last cell is on the grid edge and the water leaves there
           3  the last cell is the first one of a lake that fills the grid
              (no outlet)
    kept: how many of the cells given are still the first of the course.
    free: a cell on the grid edge the water does not leave by (the
    source), -1: none. aside[i]: distance (cells) of cell i to the left of
    the steepest way (_descent), given for cells[:ncells]; 0 after a
    hollow.
    Where nothing around is lower, the hollow is filled up to its outlet. The
    search remembers the hollows it has filled: ground that drains back into
    one of them, or to the course itself, has no way out of its own, so the
    hollows are one, filled up to their common outlet (_basin). The way to
    that outlet then leaves the course at the cell nearest to the outlet and
    the loop behind it is cut off. Every hollow filled ends in a cell not
    seen before, so the search comes to an end. Lakes are looked for last,
    when it is known what drains where.
    place, hollow: work arrays (one number; six numbers for each cell)"""
    for i in range(ncells):
        c = cells[i]
        if h[c] < sea:
            for k in range(i + 1):
                wall[cells[k]] = stamp
            return i + 1, 0, sea, -1, -1, i + 1
    counter[0] += 1
    base = counter[0] * (h.size + ON_COURSE + 1)
    for i in range(ncells):
        place[cells[i]] = base + ON_COURSE + i
    kept = n = ncells
    cur = cells[n - 1]
    lakes = 0
    kind, level = -1, sea
    while h[cur] >= sea:
        cx, cy = cur % nx, cur // nx
        if (cx == 0 or cy == 0 or cx == nx - 1 or cy == ny - 1) and \
                cur != free:
            kind, level = 2, h[cur]
            break
        best, off = _descent(h, nx, ny, cur, wall, stamp, place, base,
                             aside[n - 1])
        if best >= 0:
            aside[n] = off
            cells[n] = cur = best
            place[best] = base + ON_COURSE + n
            n += 1
            continue
        counter[0] += 1
        level, count, outlet, nxt, lowest = _basin(
            h, nx, ny, cur, wall, stamp, place, base, kept, mark, counter[0],
            region, parent, hk, ho, hc)
        if nxt == -2:
            kind, lakes = 3, 0
            break
        lowest = min(lowest, h[cur])
        for k in range(count):
            if place[region[k]] < base:
                place[region[k]] = base + FILLED
        # On to the outlet, from the last cell on the way there that is on
        # the course
        m = 0
        c = outlet
        while place[c] < base + ON_COURSE:
            region[m] = c  # the way back, reused as work space
            m += 1
            c = parent[c]
        at = place[c] - base - ON_COURSE
        for i in range(at + 1, n):
            place[cells[i]] = base + (LEFT if i < kept else FILLED)
        n = at + 1
        kept = min(kept, n)
        while lakes > 0 and hollow[lakes - 1, 5] >= at:
            lakes -= 1  # part of this one
        hollow[lakes, 0], hollow[lakes, 1] = level, lowest
        hollow[lakes, 2], hollow[lakes, 3] = float(outlet), float(nxt)
        hollow[lakes, 4], hollow[lakes, 5] = float(at), float(at + m)
        lakes += 1
        for i in range(m - 1, -1, -1):
            cells[n] = region[i]
            aside[n] = 0.0
            place[region[i]] = base + ON_COURSE + n
            n += 1
        if nxt == -1:
            kind, level = 2, h[outlet]
            break
        cells[n] = cur = nxt
        aside[n] = 0.0
        place[nxt] = base + ON_COURSE + n
        n += 1
    if kind < 0:
        kind, level = 0, sea
    # The first hollow that is a lake: the course ends there
    outlet = nxt = -1
    last = n - 1
    for i in range(lakes):
        if hollow[i, 0] - hollow[i, 1] > deep:
            kind, level = 1, hollow[i, 0]
            outlet, nxt = int(hollow[i, 2]), int(hollow[i, 3])
            last = int(hollow[i, 4])
            break
    for i in range(last + 1):
        wall[cells[i]] = stamp
    if kind == 1 or kind == 3:
        if kind == 3:
            nxt = -2
        for i in range(last + 1):
            if h[cells[i]] < level:
                last = i
                break
    return last + 1, kind, level, outlet, nxt, min(kept, last + 1)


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
                basement, area, change, eroded, rock_cut, belt=None, give=None):
    """Lay down or take up the net grains (m3, solid, of sand and gravel)
    of eq. 5 in the cells of the course, in order, from and into the load
    (m3 of deposit of each sediment). change[i]: m3 of deposit of each
    sediment laid in cell i (taken: in eroded[i], from the layers as they
    are). rock_cut: False at the cells whose rock rivers do not cut (empty: cut
    everywhere); only the deposits are taken there. belt: see swap(), one
    cell of the course one entry. give: m3 of each sediment that joins the
    load at each cell (from loops cut off, _dig). The layers are not
    changed."""
    nsed = load.shape[0]
    out = np.zeros(nsed)
    mud = np.zeros(nsed, np.bool_)
    for i in range(nsed):
        mud[i] = not sg[i]
    for j in range(nc):
        if give is not None:
            for i in range(nsed):
                load[i] += give[j, i]
        for i in range(nsed):
            change[j, i] = 0.0
        eroded[j] = 0.0
        x = net[j]
        if belt is not None and x >= 0:
            swap(j, cells[j], 0.0, belt, load, w, sg, mud, solid, mud_ratio,
                 store, count, basement, area, rock_cut)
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
            if belt is not None:
                swap(j, c, eroded[j], belt, load, w, sg, mud, solid,
                     mud_ratio, store, count, basement, area, rock_cut)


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
# The belt down to the depth of the river (belt_to_depth)

@njit
def slice_column(lay, n, rock, start, thick, share, use_rock, got, take):
    """got: m of each sediment in share of the ground between start and
    start + thick (m) under the top of the column; take: remove it, every
    layer by its own part. use_rock: the basement goes on under the layers.
    Returns the thickness (m) there is ground for."""
    nsed = lay.shape[1]
    for i in range(nsed):
        got[i] = 0.0
    skip = start
    left = thick
    for j in range(n - 1, -1, -1):
        if not left > 0:
            break
        t = 0.0
        for i in range(nsed):
            t += lay[j, i]
        if t <= skip:
            skip -= t
            continue
        part = min(t - skip, left)
        f = share if part == t else share * part / t
        for i in range(nsed):
            x = lay[j, i] * f
            got[i] += x
            if take:
                lay[j, i] = lay[j, i] - x
        skip = 0.0
        left -= part
    if use_rock and left > 0:
        for i in range(nsed):
            got[i] += rock[i] * left * share
        left = 0.0
    return thick - left


@njit
def plan_belt(group, cells, zm, deep, depth, share, have, unit, sg, solid,
              store, count, basement, area, rock_cut, plan, sink):
    """How deep the river works over the ground in this part. Cells group[i]
    to group[i + 1] lie side by side; zm: their heights; deep: how deep (m
    under the top) each is belt already. plan: m more of each, from there to
    depth under the river; sink[i]: the grains of sand and gravel (m3) that
    the belt takes more than the ground gives. The river has have (m3 of
    grains) for it: down the course each cell gets what it needs as long as
    there is any. unit: grains in a m3 of belt."""
    nsed = solid.shape[0]
    got = np.zeros(nsed)
    for i in range(group.shape[0] - 1):
        sink[i] = 0.0
        level = zm[group[i]:group[i + 1]].mean()
        for j in range(group[i], group[i + 1]):
            c = cells[j]
            plan[j] = 0.0
            need = depth - deep[j] - max(level - zm[j], 0.0)
            if need <= BELT_TOL * depth:
                continue
            for _ in range(50):
                t = slice_column(store[c], count, basement[c], deep[j], need,
                                 share, rock_cut.size == 0 or rock_cut[c],
                                 got, False)
                ask = t * share * area * unit
                for s in range(nsed):
                    if sg[s]:
                        ask -= got[s] * solid[s] * area
                if ask <= have * (1.0 + 1e-12):
                    plan[j] = need
                    sink[i] += ask
                    have = max(have - ask, 0.0)
                    break
                need *= have / ask
                if need <= BELT_TOL * depth:
                    break


@njit
def swap(j, c, cut, belt, load, w, sg, mud, solid, mud_ratio, store, count,
         basement, area, rock_cut):
    """Work over the ground of cell c (number j of the bed) after cut (m) has
    been taken from it: the ground joins the load, belt is laid from the load
    in its place, the same volume. belt: (plan, deep, rise of the bed (m),
    depth, share, start, thick, laid); start and thick (m, under the top after
    the cut) and laid (m3 of deposit, each sediment) are the result. Where the
    load has less sand than planned the river goes less deep."""
    plan, deep, rise, depth, share, start, thick, laid = belt
    nsed = solid.shape[0]
    start[j] = max(deep[j] - cut, 0.0)
    thick[j] = 0.0
    for s in range(nsed):
        laid[j, s] = 0.0
    e = min(plan[j], depth - start[j] - rise[j])
    if not e > 0:
        return
    got = np.zeros(nsed)
    lay = store[c]
    if cut > 0:
        lay = store[c, :count].copy()
        take_column(lay, count, basement[c], cut, got,
                    rock_cut.size == 0 or rock_cut[c])
    both = np.zeros(nsed)
    out = np.zeros(nsed)
    have = np.zeros(nsed)
    for _ in range(50):
        t = slice_column(lay, count, basement[c], start[j], e, share,
                         rock_cut.size == 0 or rock_cut[c], got, False)
        want = t * share * area
        if not want > 0:
            return
        for s in range(nsed):
            have[s] = load[s] + got[s] * area
        grains = want * (1.0 - POROSITY)
        vol = 0.0
        for _g in range(60):
            sand = choose(grains, have, w, sg, solid, both)
            if mud_ratio > 0 and sand > 0:
                choose(mud_ratio * sand, have, w, mud, solid, out)
                for s in range(nsed):
                    both[s] += out[s]
            vol = both.sum()
            if abs(vol - want) <= 1e-13 * want or not vol > 0 or \
                    sand < grains * (1.0 - 1e-12) and vol < want:
                break
            grains *= want / vol
        if vol >= want * (1.0 - 1e-9):
            thick[j] = t
            for s in range(nsed):
                laid[j, s] = min(both[s] * (want / vol), have[s])
                load[s] = have[s] - laid[j, s]
            return
        e *= 0.999 * vol / want
        if e <= BELT_TOL * depth:
            return


@njit
def rework(store, count, basement, rock_cut, cells, start, thick, share, laid,
           area, rock):
    """Do to the layers what swap() found: start (m) under the top now. rock:
    m3 of each sediment that came from the basement, added to. Returns the
    ground taken (m3 of each sediment)."""
    nsed = laid.shape[1]
    ground = np.zeros(nsed)
    got = np.zeros(nsed)
    was = np.zeros(nsed)
    for j in range(cells.shape[0]):
        if not thick[j] > 0:
            continue
        c = cells[j]
        for s in range(nsed):
            was[s] = store[c, :count, s].sum()
        slice_column(store[c], count, basement[c], start[j], thick[j], share,
                     rock_cut.size == 0 or rock_cut[c], got, True)
        for s in range(nsed):
            ground[s] += got[s] * area
            rock[s] += (got[s] - (was[s] - store[c, :count, s].sum())) * area
            store[c, count - 1, s] += laid[j, s] / area
    return ground


# ---------------------------------------------------------------------------
# The bed over the width of the river (full_width)

LOOKS = 4  # numerical: how often the way to look for ground the river has
# passed in one part of a step is doubled


@njit
def _claim(h, nx, ny, cells, i, r, reach2, top, level, taken, swept, best,
           owner):
    """Give the cells around course cell i to it that lie nearer to it than to
    the others (squared distance best, in cells)"""
    c = cells[i]
    cx, cy = c % nx, c // nx
    for y in range(max(cy - r, 1), min(cy + r, ny - 2) + 1):
        for x in range(max(cx - r, 1), min(cx + r, nx - 2) + 1):
            d = float((x - cx) ** 2 + (y - cy) ** 2)
            q = y * nx + x
            if d > reach2 or taken[q] or h[q] < level or d >= best[q]:
                continue
            if h[q] > h[c] + top if swept is None else not swept[q]:
                continue
            best[q] = d
            owner[q] = i


@njit
def strips(h, nx, ny, cells, ds, width, dx, top, level, taken, swept=None):
    """The cells the river covers, each with one cell of its course: (first,
    member); those of course cell i are member[first[i]:first[i + 1]], the
    course cell the first. A cell goes with the nearest course cell; each
    course cell takes the nearest, as many as the width times its length of
    the course asks, the rest of a cell carried on to the next. Not covered:
    cells taken[] already, grid edges, standing water (below level) and
    ground more than top (the depth in flood) above the course beside it.
    Where the bends have moved the river, the cells it has passed over
    (swept[]) are its bed, all of them and no others, however high: what it
    takes from its banks is cut."""
    n = cells.shape[0]
    half = 0.5 * width / dx + 1.0
    r = int(math.ceil(half))
    best = np.full(nx * ny, np.inf)
    owner = np.full(nx * ny, -1)
    for i in range(n):
        if swept is None or not swept[cells[i]]:
            _claim(h, nx, ny, cells, i, r, half * half, top, level, taken,
                   None, best, owner)
    if swept is not None:  # the cells the river has passed, however far
        for _ in range(LOOKS):
            for i in range(n):
                if swept[cells[i]]:
                    _claim(h, nx, ny, cells, i, r, float(r * r), top, level,
                           taken, swept, best, owner)
            missed = False
            for q in range(nx * ny):
                if swept[q] and owner[q] < 0 and not taken[q] and \
                        h[q] >= level and 0 < q % nx < nx - 1 and \
                        0 < q // nx < ny - 1:
                    missed = True
                    break
            if not missed:
                break
            r *= 2
    first = np.zeros(n + 1, np.int64)
    member = np.empty(n * (2 * r + 1) ** 2 if n < 64 else nx * ny + n,
                      np.int64)
    carry = 0.0
    most = max(1.0, 0.5 * width / dx)  # numerical: no more is made up for
    k = 0
    near = np.empty((2 * r + 1) ** 2, np.int64)
    dist = np.empty((2 * r + 1) ** 2)
    for i in range(n):
        c = cells[i]
        cx, cy = c % nx, c // nx
        member[k] = c
        k += 1
        m = 0
        for oy in range(-r, r + 1):
            for ox in range(-r, r + 1):
                x, y = cx + ox, cy + oy
                if x < 1 or y < 1 or x >= nx - 1 or y >= ny - 1:
                    continue
                q = y * nx + x
                if owner[q] == i:
                    near[m] = q
                    dist[m] = best[q]
                    m += 1
        way = 0.5 * (ds[max(i - 1, 0)] + ds[i])
        want = width * way / (dx * dx) + carry
        take = min(max(int(math.floor(want + 0.5)) - 1, 0), m)
        if swept is not None and swept[c]:
            take = m
            want = 1.0 + take  # nothing is carried on
        order = np.argsort(dist[:m], kind='mergesort')
        for j in range(take):
            member[k] = near[order[j]]
            k += 1
        carry = min(max(want - 1.0 - take, -most), most)
        first[i + 1] = k
    return first, member[:k].copy()


@njit
def way_over(h, nx, ny, cells, n, bed, shut, half):
    """The way over the bank out of a bed several cells wide, from cell
    cells[n - 1] of the course: (cells of it, fall over the bank (m per cell
    side)); the last cell is the first beyond the bed, those before it cross
    the bed. It is the one beside the bed to which the ground falls most
    steeply from the river, whose height is that of the course cell. Looked at
    is the bank nearest to the course cell: the bed up to half (cells) from
    it, or twice, four times ... that where no edge of the bed is as near.
    bed[], shut[]: the bed; cells not to be entered. No cells: none beside"""
    c0 = cells[n - 1]
    x0, y0 = c0 % nx, c0 // nx
    size = 8 * int(bed.sum()) + 9
    hk, ho = np.empty(size), np.empty(size, np.int64)
    hc = np.empty(size, np.int64)
    parent = np.full(nx * ny, -1)
    while True:
        far = np.full(nx * ny, np.inf)
        for i in range(n - 1):
            far[cells[i]] = -1.0  # the course down to here
        far[c0] = 0.0
        m = order = 0
        m = L._push(0.0, order, c0, m, hk, ho, hc)
        steepest, near = -np.inf, np.inf
        end = last = -1
        edge = more = False
        while m > 0:
            c, d, m = L._pop(m, hk, ho, hc)
            if d > far[c]:
                continue
            cx, cy = c % nx, c // nx
            for j in range(8):
                x, y = cx + L.DX8[j], cy + L.DY8[j]
                if x < 0 or y < 0 or x >= nx or y >= ny:
                    continue
                q = y * nx + x
                off = float((x - x0) ** 2 + (y - y0) ** 2)
                if bed[q]:
                    if off > half * half:
                        more = True
                    elif not shut[q] and d + L.DIST8[j] < far[q] - 1e-9:
                        far[q] = d + L.DIST8[j]
                        parent[q] = c
                        order += 1
                        m = L._push(far[q], order, q, m, hk, ho, hc)
                    continue
                if shut[q]:
                    continue
                edge = True
                if far[q] < 0:
                    continue
                s = (min(h[c], h[c0]) - h[q]) / L.DIST8[j]
                if s > steepest or (s == steepest and off < near):
                    steepest, near = s, off
                    end, last = q, c
        if edge or not more:
            break
        half *= 2.0
    if end < 0:
        return np.empty(0, np.int64), -np.inf
    k = 1
    c = last
    while c != c0:
        k += 1
        c = parent[c]
    way = np.empty(k, np.int64)
    way[k - 1] = end
    c = last
    for i in range(k - 2, -1, -1):
        way[i] = c
        c = parent[c]
    return way, steepest


@njit
def _store(z, i, first, zm, sand, full, unit):
    """Grains (m3, solid) stored in strip i when its bed comes to z, and the
    derivative: filled cells hold unit (m3 of grains per m); cells cut give
    the sand and gravel they hold (their mud goes on with the water), and
    below the lowest of the strip all their grains, as in _residual"""
    low = np.inf
    for j in range(first[i], first[i + 1]):
        low = min(low, zm[j])
    v = 0.0
    dv = 0.0
    for j in range(first[i], first[i + 1]):
        if z > zm[j]:
            v += (z - zm[j]) * unit
            dv += unit
        elif z >= low:
            v -= (zm[j] - z) * sand[j]
            dv += sand[j]
        else:
            v -= (zm[j] - low) * sand[j] + (low - z) * full[j]
            dv += full[j]
    if z == low:  # on the lowest cell: up or down
        dv = max(dv, unit)
    return v, dv


@njit
def _strip_residual(z, first, zm, sand, full, unit, ds, zb, fin, idt, law, k,
                    n, ct, m, tc, cg, r, f, df, dv, sink):
    nc = z.shape[0]
    norm = 0.0
    for i in range(nc):
        lower = zb if i == nc - 1 else z[i + 1]
        f[i], df[i] = capacity((z[i] - lower) / ds[i], law, k, n, ct, m, tc,
                               cg)
    for i in range(nc):
        up = fin if i == 0 else f[i - 1]
        v, dv[i] = _store(z[i], i, first, zm, sand, full, unit)
        r[i] = v - idt * (up - f[i])
        if sink is not None:
            r[i] += sink[i]
        norm += r[i] * r[i]
    return norm


@njit
def solve_strips(first, zm, sand, full, unit, ds, zb, fin, idt, area, law, k,
                 n, ct, m, tc, cg, sink=None):
    """Eq. 5 with a bed level over the width: as solve_reach(), the grains of
    a cell replaced by those of its strip (_store). zm: heights of the
    members. Returns (z of each strip, Newton steps; -1: not converged)"""
    nc = first.shape[0] - 1
    z = np.empty(nc)
    for i in range(nc):
        z[i] = zm[first[i]:first[i + 1]].mean()
    r, f, df, dv = np.empty(nc), np.empty(nc), np.empty(nc), np.empty(nc)
    dz, trial, cp, dp = np.empty(nc), np.empty(nc), np.empty(nc), np.empty(nc)
    norm = _strip_residual(z, first, zm, sand, full, unit, ds, zb, fin, idt,
                           law, k, n, ct, m, tc, cg, r, f, df, dv, sink)
    scale = abs(idt * fin)
    for i in range(nc):
        scale = max(scale, abs(idt * f[i]))
    tol = (1e-12 * max(scale, area)) ** 2 * nc
    steps = 0
    for it in range(NEWTON_STEPS + 4 * nc):
        if norm <= tol:
            break
        steps += 1
        for i in range(nc):
            di = dv[i] + idt * df[i] / ds[i]
            lo = 0.0
            if i > 0:
                lo = -idt * df[i - 1] / ds[i - 1]
                di -= lo
            up = -idt * df[i] / ds[i] if i < nc - 1 else 0.0
            den = di - (lo * cp[i - 1] if i > 0 else 0.0)
            cp[i] = up / den
            dp[i] = (r[i] - (lo * dp[i - 1] if i > 0 else 0.0)) / den
        dz[nc - 1] = dp[nc - 1]
        for i in range(nc - 2, -1, -1):
            dz[i] = dp[i] - cp[i] * dz[i + 1]
        lam = 1.0
        ok = False
        for _ in range(40):
            for i in range(nc):
                trial[i] = z[i] - lam * dz[i]
            nn = _strip_residual(trial, first, zm, sand, full, unit, ds, zb,
                                 fin, idt, law, k, n, ct, m, tc, cg, r, f,
                                 df, dv, sink)
            if nn < norm or nn <= tol:
                ok = True
                break
            lam *= 0.5
        if not ok:
            break
        small = True
        for i in range(nc):
            if abs(lam * dz[i]) > HEIGHT_TOL * max(1.0, abs(z[i])):
                small = False
            z[i] = trial[i]
        norm = nn
        if small:
            break
    norm = _strip_residual(z, first, zm, sand, full, unit, ds, zb, fin, idt,
                           law, k, n, ct, m, tc, cg, r, f, df, dv, sink)
    if norm > max(tol, 1e-16) * 1e8:
        steps = -1
    return z, steps


@njit
def pass_strips(first, member, zm, z, unit, load, w, sg, solid, mud_ratio,
                store, count, basement, area, rock_cut, cut, lay,
                belt=None, give=None):
    """As pass_grains() for strips with their beds to come to z: in order down
    the course, what stands above z joins the load (cut: m, of each member),
    then the cells below it are filled from the load (lay: m3 of deposit of
    each sediment)."""
    nsed = load.shape[0]
    out = np.zeros(nsed)
    both = np.zeros(nsed)
    mud = np.zeros(nsed, np.bool_)
    for i in range(nsed):
        mud[i] = not sg[i]
    for i in range(first.shape[0] - 1):
        if give is not None:
            for s in range(nsed):
                load[s] += give[i, s]
        deep = 0.0
        for j in range(first[i], first[i + 1]):
            cut[j] = 0.0
            for s in range(nsed):
                lay[j, s] = 0.0
            if z[i] > zm[j]:
                deep += z[i] - zm[j]
            elif z[i] < zm[j]:
                c = member[j]
                got = np.zeros(nsed)
                cut[j] = take_column(store[c, :count].copy(), count,
                                     basement[c], zm[j] - z[i], got,
                                     rock_cut.size == 0 or rock_cut[c])
                for s in range(nsed):
                    load[s] += got[s] * area
        if belt is not None:
            for j in range(first[i], first[i + 1]):
                swap(j, member[j], cut[j], belt, load, w, sg, mud, solid,
                     mud_ratio, store, count, basement, area, rock_cut)
        if not deep > 0:
            continue
        laid = choose(deep * unit, load, w, sg, solid, both)
        for s in range(nsed):
            load[s] -= both[s]
        if mud_ratio > 0 and laid > 0:
            choose(mud_ratio * laid, load, w, mud, solid, out)
            for s in range(nsed):
                both[s] += out[s]
                load[s] -= out[s]
        for s in range(nsed):
            if load[s] < 0:
                load[s] = 0.0
        for j in range(first[i], first[i + 1]):
            if z[i] > zm[j]:
                for s in range(nsed):
                    lay[j, s] = both[s] * (z[i] - zm[j]) / deep


@njit
def sand_of(cells, nc, store, count, basement, solid, sg, depth, out):
    """Sand and gravel (m3, solid) per m3 of deposit in the top depth (m) of
    each cell"""
    nsed = solid.shape[0]
    frac = np.zeros(nsed)
    for j in range(nc):
        c = cells[j]
        mean_fractions_column(store[c, :count], count, basement[c], depth,
                              frac)
        out[j] = 0.0
        for i in range(nsed):
            if sg[i]:
                out[j] += frac[i] * solid[i]


# ---------------------------------------------------------------------------
# The plain beside the river (avulsion_above_plain)

@njit
def plain_beside(h, nx, ny, cells, width, dx, sea, at, clear):
    """Height (m) of the plain beside each cell of a course: on each side the
    mean of the ground (or of the water, at sea) at the distances at (widths,
    on a line across the course), then the lower side. Points off the grid or
    nearer than clear widths to the course do not count; without any, nan"""
    n = cells.shape[0]
    close = np.zeros(nx * ny, np.bool_)
    far = max(clear * width / dx, 1.5)
    r = int(far)
    for i in range(n):
        cx, cy = cells[i] % nx, cells[i] // nx
        for y in range(max(cy - r, 0), min(cy + r + 1, ny)):
            for x in range(max(cx - r, 0), min(cx + r + 1, nx)):
                if (x - cx) ** 2 + (y - cy) ** 2 < far * far:
                    close[y * nx + x] = True
    along = max(int(2.0 * width / dx + 0.5), 2)  # the course's direction
    out = np.full(n, np.nan)
    for i in range(n):
        a, b = cells[max(i - along, 0)], cells[min(i + along, n - 1)]
        ux, uy = float(b % nx - a % nx), float(b // nx - a // nx)
        u = math.hypot(ux, uy)
        if not u > 0:
            continue
        for side in (-1.0, 1.0):
            tot, cnt = 0.0, 0
            for j in range(at.shape[0]):
                # at least two cells, one more for each distance
                d = side * max(at[j] * width / dx, 2.0 + j)
                x = int(math.floor(cells[i] % nx - d * uy / u + 0.5))
                y = int(math.floor(cells[i] // nx + d * ux / u + 0.5))
                if x < 0 or y < 0 or x >= nx or y >= ny:
                    continue
                q = y * nx + x
                if not close[q]:
                    tot += max(h[q], sea)
                    cnt += 1
            if cnt and not out[i] <= tot / cnt:
                out[i] = tot / cnt
    return out


# ---------------------------------------------------------------------------
# Flood mud on the plain (flood_mud_length)

@njit
def pond(h, nx, ny, entry, level, wet):
    """Mark in wet the water below level that is connected to the cell
    entry"""
    if wet[entry] or not h[entry] < level:
        return
    stack = [entry]
    wet[entry] = True
    while len(stack):
        c = stack.pop()
        cx, cy = c % nx, c // nx
        for y in range(max(cy - 1, 0), min(cy + 2, ny)):
            for x in range(max(cx - 1, 0), min(cx + 2, nx)):
                q = y * nx + x
                if not wet[q] and h[q] < level:
                    wet[q] = True
                    stack.append(q)


@njit
def flooded(h, nx, ny, seeds, level, back, own, deep, sea, wet, far, hk, ho,
            hc):
    """The plain the floods of a river reach: (cells, the river cell nearest
    to each (its number in seeds), distance between their middles (cells)).
    seeds: river cells with the height of their beds (level); the first own
    of them are this river's, the others those of other rivers, back (cells)
    behind their banks: cells nearest to those are not returned. The water
    stands deep above the bed and passes only over ground below that, dry
    before (wet, sea); farther than far cells it is not followed."""
    n = 0
    order = 0
    best = np.full(nx * ny, np.inf)
    owner = np.full(nx * ny, -1)
    done = np.zeros(nx * ny, np.bool_)
    shut = wet | (h < sea)  # no water comes here (any more)
    sx, sy = seeds % nx, seeds // nx
    for i in range(seeds.shape[0]):
        c = seeds[i]
        if -back[i] < best[c]:
            best[c] = -back[i]
            owner[c] = i
            n = _push(best[c], order, c, n, hk, ho, hc)
            order += 1
    bed = np.zeros(nx * ny, np.bool_)
    bed[seeds] = True
    shut[seeds] = True
    cells = np.empty(nx * ny, np.int64)
    k = 0
    while n > 0:
        c, d, n = _pop(n, hk, ho, hc)
        if done[c]:
            continue
        done[c] = shut[c] = True
        i = owner[c]
        if i < own and not bed[c]:
            cells[k] = c
            k += 1
        cy = c // nx
        cx = c - cy * nx
        top = level[i] + deep
        for y in range(max(cy - 1, 0), min(cy + 2, ny)):
            for x in range(max(cx - 1, 0), min(cx + 2, nx)):
                q = y * nx + x
                if shut[q] or not h[q] < top:
                    continue
                e = math.sqrt((x - sx[i]) ** 2 + (y - sy[i]) ** 2) - back[i]
                if e < best[q] and e <= far:
                    best[q] = e
                    owner[q] = i
                    n = _push(e, order, q, n, hk, ho, hc)
                    order += 1
    out = np.empty(k)
    near = np.empty(k, np.int64)
    for j in range(k):
        near[j] = owner[cells[j]]
        out[j] = best[cells[j]]
    return cells[:k].copy(), near, out


@njit
def lay_cells(h, store, count, cells, dep):
    """Lay dep (m, each sediment) on the cells"""
    for j in range(cells.shape[0]):
        lay_column(store[cells[j]], count, dep[j])
        h[cells[j]] += dep[j].sum()


def bed_rise(own, group, cells, nc, before):
    """Net rise of the river (m) at each of its cells, and what each still has
    to make good. own: rise of each cell in this part; cells group[i] to
    group[i + 1] lie side by side; before: (cells, owed) of the last part.
    Over the width the mean of the cells that were its bed already counts (a
    cell the river has just moved to is filled or cut to the level of the
    bed: no rise of the river). A fall is owed: the bed has to come back to
    where it was before it rises again. The rule of the plain is one of net
    rise over centuries, and the bed of a river that moves over the cells goes
    up and down by its slope over a cell all the time."""
    old = np.zeros(nc, np.bool_)
    owe = np.zeros(nc)
    old[before[0]] = True
    owe[before[0]] = before[1]
    old = old[cells]
    n = np.add.reduceat(old.astype(float), group[:-1])
    v = np.add.reduceat(np.where(old, own - owe[cells], 0.0), group[:-1])
    net = np.repeat(v / np.maximum(n, 1.0), np.diff(group))
    return np.maximum(net, 0.0), np.maximum(-net, 0.0)


def sides_of(cell, nx, ny):
    """The sides of the grid (west, east, south, north) the cell lies on"""
    ix, iy = cell % nx, cell // nx
    return {s for s, on in enumerate((ix == 0, ix == nx - 1, iy == 0,
                                      iy == ny - 1)) if on}


def plain_share(d, dx, length, share):
    """Rise of the plain per rise of the river (eq. 14 of Karssenberg and
    Bridge 2008), the mean over a cell of dx whose middle is d (m) from the
    middle of the nearest river cell; the distance counts from the edge of
    that cell"""
    x = dx / length
    return share + (1.0 - share) * np.exp(-np.maximum(d - dx, 0.0) / length) \
        * -math.expm1(-x) / x


FAR = 40.0  # numerical: without a far share the plain is followed for this
# many lengths (exp(-40) = 4e-18)


def flood_mud(h, st, src, load, river_cells, gain, others, wet, sea, depth,
              work, leaves=()):
    """Mud that the floods of one part of a step lay beside a reach, taken
    from load (m3 of deposit, each sediment). gain: rise (m) of the bed under
    each of river_cells: (of the river there, of the cell itself). others:
    (cells, width (m)) of rivers whose plains are not this one's. leaves: the
    sides of the grid the river goes over; they are its base level and get no
    mud (it would raise the outlets of its later courses). Returns
    (cells, m3 of each sediment laid on each, m3 asked for)"""
    none = np.zeros(0, np.int64), np.zeros((0, load.size)), 0.0
    mud = np.where(st.sg, 0.0, load)
    have = float(mud.sum())
    rise, own = gain
    if not have > 0 or not (rise > 0).any():
        return none
    dx = st.dx
    seeds = np.concatenate([river_cells] + [c for c, _ in others])
    level = np.concatenate([h[river_cells] + own] + [h[c] for c, _ in others])
    back = np.concatenate([np.zeros(river_cells.size)] + [
        np.full(c.size, max(0.5 * w / dx - 0.5, 0.0)) for c, w in others])
    far = np.inf if src.plain_share > 0 else FAR * src.plain_length / dx + 2.0
    cells, near, d = flooded(h, st.nx, st.ny, seeds, level, back,
                             river_cells.size, depth, sea, wet, far,
                             *work.heap)
    g = np.maximum(rise[near], 0.0) * plain_share(
        d * dx, dx, src.plain_length, src.plain_share)
    g = np.minimum(g, level[near] - h[cells])  # not above the river
    use = g > 0
    ix, iy = cells % st.nx, cells // st.nx
    for s, on in enumerate((ix == 0, ix == st.nx - 1, iy == 0,
                            iy == st.ny - 1)):
        if s in leaves:
            use &= ~on
    cells, g = cells[use], g[use]
    asked = float(g.sum()) * dx * dx
    if not asked > 0:
        return none
    laid = min(asked, have)
    each = mud * (laid / have)
    dep = np.outer(g / g.sum(), each)
    load -= each
    np.maximum(load, 0.0, out=load)
    return cells, dep, asked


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
    perched: object = None  # bool, each cell: the bed stood avulsion_depths
    # above the plain already when last seen (avulsion_above_plain)
    over: object = None  # after a change of course of a river wider than a
    # cell: the cells of the bed it leaves over the bank (way_over)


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
    bank: object = None  # bends.Bank: ground the river has worked over
    swept: object = None  # flat bool: cells the bends have passed over in the
    # last part (bank_height)
    cutoffs: int = 0
    bars: int = 0  # times the river went round a mouth bar
    jumps: int = 0  # parts of steps in which the course jumped (_jumped)
    jumps_change: int = 0  # of them after a change of course
    jumps_bar: int = 0  # of them round a mouth bar
    last: object = None  # (cells of the course at the end of the last part,
    # did it change its course then)
    bed: object = field(default_factory=lambda: (np.zeros(0, np.int64),
                                                 np.zeros(0)))
    # the bed in the last part of a step and what it has fallen (bed_rise)
    leaves: set = field(default_factory=set)  # sides of the grid the river
    # has gone over (sides_of)
    belt: object = None  # (cells of the bed in the last part, m of belt under
    # each, s since the river came to it, inf: at depth) (belt_to_depth)
    worked: float = 0.0  # m3 of ground worked over into belt
    worked_sand: float = 0.0  # m3 of sand and gravel that took from the load
    stays: int = 0  # times the river came to a cell
    full: int = 0  # times it had worked the cell down to its depth
    full_time: float = 0.0  # s, how long those took, added up
    plain: float = 0.0  # m3 of flood mud laid on the plain
    plain_asked: float = 0.0  # m3 the plain would have taken
    plain_short: int = 0  # parts with less mud than that in the load
    loops: list = field(default_factory=list)  # Loop: loops cut off that have
    # not filled yet (mud_plugs)
    dig_left: float = 0.0  # m3 of grains of sand and gravel dug out of loops
    # beyond (below 0) what the river carries so far
    plugs: int = 0  # loops that have filled
    plug_mud: float = 0.0  # m3 of mud laid in them
    plug_dug: float = 0.0  # m3 of belt dug out of them
    plug_back: float = 0.0  # m3 of loops the river took again before
    plug_time: float = 0.0  # s from the cutoff until full, added up
    plug_longest: float = 0.0  # s, the longest


@dataclass
class Loop:
    """A loop cut off, while its old bed fills with mud (mud_plugs)"""
    start: int  # the reach it was cut from
    neck: tuple  # (x, y) of the cutoff, in cells
    cells: np.ndarray  # down the loop
    share: np.ndarray  # part of each cell that is old bed
    start_at: np.ndarray  # m from the top of the ground to the old bed
    thick: np.ndarray  # m from there to the bottom of the river
    want: np.ndarray  # m of mud each cell takes yet; nan: not dug out yet
    stock: object = None  # m of layers in each cell when the river last left
    age: float = 0.0  # s since the cutoff

    def is_open(self):
        return self.want > 0  # False for nan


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
        self.place = np.zeros(nc, np.int64)
        self.hollow = np.empty((nc + 2, 6))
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
    full_width: bool = False  # full_width: the bed as wide as the river
    above_plain: bool = False  # avulsion_above_plain
    plain_length: float = 0.0  # m, flood_mud_length; 0: no flood mud
    plain_share: float = 0.0  # flood_mud_far_share
    to_depth: bool = False  # belt_to_depth
    bank_height: bool = False  # bank_height
    mud_speed: float = 1.0  # mud_bank_speed
    plugs: bool = False  # mud_plugs


def flood_share(src: Source, st: Settings, d):
    """(I, load in flood (m3/s solid) of the supply, whether that is above
    the load of eq. 42 or 37)"""
    solid = 1.0 - st.porosity
    grains = float((src.supply * solid)[st.sg].sum())
    i = min(float(src.flood_share), 1.0) if src.flood_share > 0 \
        else FLOOD_SHARE
    qt = grains / i
    return i, qt, qt > flood_load(src.q, d)


def belt_mud(src: Source, st: Settings):
    """Share of mud in the height (pores included) of the belt the river lays:
    mud_ratio parts of grains with each part of sand and gravel, both with the
    pores of those in the supply"""
    supply = np.asarray(src.supply, np.float64)
    part = []  # m3 of deposit per m3 of grains
    for which in (st.sg, ~st.sg):
        grains = float((supply * (1.0 - st.porosity))[which].sum())
        if grains > 0:
            part.append(float(supply[which].sum()) / grains)
        else:
            part.append(float((1.0 / (1.0 - st.porosity[which])).mean())
                        if which.any() else 1.0)
    mud = src.mud_ratio * part[1]
    return mud / (part[0] + mud)


def courses(sr: SourceRun, src: Source, st: Settings):
    """(cells, width (m)) of each reach a source keeps"""
    w = river(src.q, load_diameter(np.asarray(src.supply), st)).width
    return [(r.cells, w) for r in sr.reaches.values() if r.cells.size]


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
               seconds, sea, work, say, rock_cut=None, others=()):
    """Move the supply of one source over seconds (s) of a step. h: the
    surface, flat (c = iy * nx + ix), changed with the layers. others: (cells,
    width (m)) of the courses of the other sources (flood mud)."""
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
    _others_filled(sr, strata)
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
                         riv, depth, sea, work, solid, rock_cut,
                         others=others)
            ratio = max(p['rise'] / most_rise, p['volume'] / most_volume)
            p['seconds'] = dt
            if ratio <= 1.0 or dt <= 1e-6:
                break
            dt *= SHRINK / ratio
        now = np.concatenate([q[1] for q in p['reaches']])
        if sr.last is not None and _jumped(
                sr.last[0], now, nx=st.nx, far=JUMP_WIDTHS *
                max(riv.width / dx, 1.0), sea=p['sea']):
            sr.jumps += 1
            if sr.last[1]:
                sr.jumps_change += 1
            elif p['bars']:
                sr.jumps_bar += 1
        changes = sr.avulsions
        _apply(h, strata, p, sr, st, depth * src.avulsion, rock_cut, src,
               riv.width, sea)
        if src.bend_k > 0:
            _bend(h, sr, st, src, riv, s0, dt, sea, p, strata, rock_cut)
        changed = sr.avulsions > changes
        if src.bend_k > 0 and not changed and sr.reaches:
            now = np.concatenate([r.cells for r in sr.reaches.values()])
        sr.last = now, changed
        sr.lost += p['lost']
        sr.bars += p['bars']
        sr.leaves |= p['leaves']
        if p['belt']:
            _keep_belt(sr, p['belt'], dt, depth, st)
        if p['bed']:
            sr.bed = tuple(np.concatenate(x) for x in zip(*p['bed']))
        sr.plain += p['mud'][0]
        sr.plain_asked += p['mud'][1]
        sr.plain_short += p['mud'][0] < p['mud'][1] * (1 - 1e-12)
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
    for lp in sr.loops:
        lp.stock = _stock(strata, lp.cells)


JUMP_WIDTHS = 5.0  # a course this many widths (cells, on cells wider than the
# river) away over at least that length has jumped; only for the log


@njit
def _beyond(a, b, nx, far):
    """How many of the cells a are farther than far (cells) from all of b"""
    n = 0
    at = 0
    for c in a:
        x, y = c % nx, c // nx
        for k in range(b.size):  # beginning where the last one was near
            j = at + k
            if j >= b.size:
                j -= b.size
            dx, dy = b[j] % nx - x, b[j] // nx - y
            if dx * dx + dy * dy <= far * far:
                at = j
                break
        else:
            n += 1
    return n


def _jumped(old, new, nx, far, sea):
    """Has the course jumped from the cells old to the cells new, for more
    than far cells? Not where it only goes on beyond its old end, or ends
    sooner in the sea (sea)."""
    if not old.size or not new.size:
        return False
    left = _beyond(old, new, nx, far) > far
    return left and (not sea or _beyond(new, old, nx, far) > far)


def _keep_belt(sr, belts, dt, depth, st):
    """Keep how deep the belt is under each cell of the bed, and add up"""
    cells = np.concatenate([b['cells'] for b in belts])
    deep = np.concatenate([b['deep'] for b in belts])
    age = np.zeros(st.nx * st.ny) - 1.0
    if sr.belt is not None:
        age[sr.belt[0]] = sr.belt[2]
    age = age[cells]
    sr.stays += int((age < 0).sum())
    age = np.where(age < 0, 0.0, age) + np.where(np.isfinite(age), dt, 0.0)
    # Down to the depth, or on rock that does not wear: once per stay
    done = np.isfinite(age) & (deep >= depth * (1.0 - 2.0 * BELT_TOL))
    sr.full += int(done.sum())
    sr.full_time += float(age[done].sum())
    sr.belt = cells, deep, np.where(done, np.inf, age)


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


def _leave(h, st, src, cells, n, bed, before, width):
    """way_over() for a river of width (m) that leaves its bed at cell n - 1
    of its course; before: cells of the reaches upstream. The edge of the
    grid is no bank: at its end the river would leave its bed for the cell
    beside its own outlet"""
    wall = np.zeros((st.ny, st.nx), np.bool_)
    wall[[0, -1]] = wall[:, [0, -1]] = True
    wall = wall.ravel()
    wall[np.asarray(before, np.int64)] = True
    own = np.zeros(h.size, np.bool_)
    own[bed] = True
    return way_over(h, st.nx, st.ny, cells, n, own, wall,
                    0.5 * width / st.dx + 1.0)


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
             solid, rock_cut, look=False, others=()):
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
    hw = _water_top(h, sr)  # lakes in loops cut off count as ground
    out = {'river': [], 'spread': [], 'lost': 0.0, 'rise': 0.0,
           'volume': 0.0, 'reaches': [], 'each': np.zeros(load.size),
           'bars': 0, 'ways': [], 'aside': [], 'strips': [],
           'plain': [], 'mud': [0.0, 0.0], 'leaves': set(),
           'bed': [], 'belt': [], 'sea': False, 'dug': [], 'plugs': [],
           'dig_left': sr.dig_left}
    wide = src.full_width and riv0.width > st.dx and not look
    taken = np.zeros(nx * ny, np.bool_) if wide else None
    deep = None
    if src.to_depth and not look:
        deep = np.zeros(nx * ny)
        if sr.belt is not None:
            deep[sr.belt[0]] = sr.belt[1]
    muddy = src.plain_length > 0 and not look
    if muddy:  # lakes, and the plain of the reaches upstream
        wet = np.zeros(nx * ny, np.bool_)
        rivals = list(others)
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
            if r.over is not None and n == r.cells.size:  # over the bank
                way, _ = _leave(hw, st, src, cells, n, r.over, before,
                                riv0.width)
                cells[n:n + way.size] = way
                aside[n:n + way.size] = 0.0
                n += way.size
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
        n, kind, level, outlet, nxt, kept = trace(
            hw, nx, ny, cells, n, sea, depth, work.wall, stamp, work.mark,
            work.counter, work.region, work.parent, work.place, work.hollow,
            hk, ho, hc, free, aside)
        if r is not None and kept <= r.fork:  # a loop with it is cut off
            r = None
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
            n, kind, level, outlet, nxt, kept = trace(
                hw, nx, ny, cells, fork + 1, sea, depth, work.wall, stamp,
                work.mark, work.counter, work.region, work.parent,
                work.place, work.hollow, hk, ho, hc, free, aside)
            out['bars'] += 1
            if kind in (0, 1) and fork < min(kept, n - 1):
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
        strip = belt = None
        if wide and nr > 0 and idt > 0:
            taken[course] = True
            if kind == 1 and nxt >= 0:  # the next reach starts there
                taken[[outlet, nxt]] = True
            strip, rise = _wide_bed(h, strata, src, st, load, course, zb,
                                    level if kind != 2 else -np.inf, fin,
                                    idt, depth, rv, taken, solid, rock_cut,
                                    nx, ny, change, deep, sr.swept, hw,
                                    lambda bed: _dig(
                                        h, strata, sr, st, riv0, depth, start,
                                        course, bed, before, sea, idt,
                                        rock_cut, out))
            if deep is not None:
                belt = strip[4]
                strip = strip[:4]
            work.wall[strip[1]] = stamp
            before.extend(strip[1].tolist())
            _shut(out, work.wall, stamp, before, taken)
            out['rise'] = max(out['rise'], float(rise.max()))
            out['volume'] += float((np.maximum(rise, 0.0) *
                                    np.diff(strip[0])).sum()) * area
        elif nr > 0 and idt > 0:
            z0 = h[river_cells]
            ds = link_lengths(course, n, nx, st.dx)
            bero = np.empty(nr)
            bed_porosity(river_cells, nr, strata.store, strata.count,
                         strata.basement, solid, depth, bero)
            mud_ratio = src.mud_ratio
            give = _dig(h, strata, sr, st, riv0, depth, start, course,
                        river_cells, before + ([outlet, nxt] if kind == 1
                                               else []), sea, idt, rock_cut,
                        out)
            for _p in range(2):
                bdep = _deposit_volume(load, st, solid, mud_ratio)
                sink = None
                if deep is not None:
                    group = np.arange(nr + 1)
                    belt = _new_belt(river_cells, deep, min(
                        riv0.width / st.dx, 1.0), strata.nsed)
                    sink = np.zeros(nr)
                    plan_belt(group, river_cells, z0, belt['was'], depth,
                              belt['share'], fin * idt, 1.0 / bdep, st.sg,
                              solid, strata.store, strata.count,
                              strata.basement, area, rock_cut, belt['plan'],
                              sink)
                if give is not None:
                    sink -= (give * solid)[:, st.sg].sum(axis=1)
                z, net, _, steps = solve_reach(
                    z0, ds, zb, fin, idt, area, bdep, bero, *rv.params(),
                    sink)
                if steps < 0:
                    raise RuntimeError(f'rivers: {src.name}: eq. 5 has no '
                                       'solution')
                grains = float(net[net > 0].sum())
                mud = float((load * solid)[~st.sg].sum())
                if give is not None:
                    mud += float((give * solid)[:, ~st.sg].sum())
                if mud_ratio * grains <= mud * (1 + 1e-12) or grains <= 0:
                    break
                mud_ratio = mud / grains
            pass_grains(river_cells, nr, net, load, st.settling, st.sg,
                        solid, mud_ratio, strata.store, strata.count,
                        strata.basement, area, change, eroded, rock_cut,
                        _swap_of(belt, z - z0, depth), give)
            _shut(out, work.wall, stamp, before, taken)
            if belt is not None:
                _belt_after(belt, np.maximum(change.sum(axis=1) / area, 0.0))
            gain = change.sum(axis=1) / area
            out['rise'] = max(out['rise'], float(gain.max()))
            out['volume'] += float(change[change > 0].sum())
        if sr.loops and nr > 0 and idt > 0:
            _fill_loops(sr, st, load, start, river_cells if strip is None
                        else strip[1], out)
        if muddy and nr > 0 and idt > 0:
            if kind == 1:
                pond(hw, nx, ny, int(course[-1]), level, wet)
            if strip is None:
                bed, group = river_cells, np.arange(nr + 1)
                own = change.sum(axis=1) / area - eroded
            else:
                group, bed = strip[0], strip[1]
                own = strip[3].sum(axis=1) / area - strip[2]
            rise, owed = bed_rise(own, group, bed, nx * ny, sr.bed)
            out['bed'].append((bed, owed))
            mc, dep, asked = flood_mud(hw, st, src, load, bed, (rise, own),
                                       rivals, wet, sea, depth, work,
                                       sr.leaves | (
                                           sides_of(int(course[-1]), nx, ny)
                                           if kind == 2 else set()))
            rivals.append((bed, 0.0))
            if mc.size:
                wet[mc] = True
                out['plain'].append((mc, dep))
                out['mud'][0] += float(dep.sum())
                out['mud'][1] += asked
        out['river'].append((river_cells, change, eroded, start, zb))
        out['strips'].append(strip)
        if belt is not None:
            out['belt'].append(belt)
        out['reaches'].append((start, river_cells, fork, reached))
        out['aside'].append(aside[:nr].copy())
        if kind == 2:
            out['leaves'] = sides_of(int(course[-1]), nx, ny)
            out['lost'] += float(load.sum())
            out['each'] += load
            load[:] = 0.0
            break
        out['sea'] = kind == 0
        # Standing water
        keep = np.exp(-st.settling * area / riv0.q)
        used, empty = L.spread_load(
            hw, nx, ny, course[-1], level, load, keep, area, work.new_stamp(),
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


def _wide_bed(h, strata, src, st, load, course, zb, level, fin, idt, depth,
              rv, taken, solid, rock_cut, nx, ny, change, deep=None,
              swept=None, hw=None, dig=None):
    """The bed of a reach over the width of the river. load is passed down.
    Returns ((first, member, cut, lay), rise of the bed of each strip (m))
    and puts the mean change of each strip in change, as if it were the
    course cell's (m3 of deposit in one cell). hw: the surface with the water
    in loops cut off; dig(bed): what those give to the load (_dig)"""
    area = st.dx * st.dx
    cells = course[:-1]
    ds = link_lengths(course, course.size, nx, st.dx)
    first, member = strips(h if hw is None else hw, nx, ny, cells, ds,
                           rv.width, st.dx, depth, level, taken, swept)
    give = None if dig is None else dig(np.concatenate((
        member, np.flatnonzero(taken))))
    taken[member] = True
    zm = h[member]
    full, sand = np.empty(member.size), np.empty(member.size)
    bed_porosity(member, member.size, strata.store, strata.count,
                 strata.basement, solid, depth, full)
    full = area / full
    sand_of(member, member.size, strata.store, strata.count, strata.basement,
            solid, st.sg, depth, sand)
    sand *= area
    mud = float((load * solid)[~st.sg].sum())
    if give is not None:
        mud += float((give * solid)[:, ~st.sg].sum())
    mud_ratio = src.mud_ratio
    for _ in range(2):
        unit = area / _deposit_volume(load, st, solid, mud_ratio)
        sink = None
        if deep is not None:
            belt = _new_belt(member, deep, 1.0, strata.nsed)
            sink = np.zeros(cells.size)
            plan_belt(first, member, zm, belt['was'], depth, 1.0, fin * idt,
                      unit / area, st.sg, solid, strata.store, strata.count,
                      strata.basement, area, rock_cut, belt['plan'], sink)
            if give is not None:
                sink -= (give * solid)[:, st.sg].sum(axis=1)
        z, steps = solve_strips(first, zm, sand, full, unit, ds, zb, fin, idt,
                                area, *rv.params(), sink)
        if steps < 0:  # as solve_reach(): on the heights above zb
            z, steps = solve_strips(first, zm - zb, sand, full, unit, ds, 0.0,
                                    fin, idt, area, *rv.params(), sink)
            z += zb
        if steps < 0:
            raise RuntimeError(f'rivers: {src.name}: eq. 5 has no solution '
                               'over the width of the river')
        fill = np.maximum(np.repeat(z, np.diff(first)) - zm, 0.0)
        grains = float(fill.sum()) * unit
        if mud_ratio * grains <= mud * (1 + 1e-12) or grains <= 0:
            break
        mud_ratio = mud / grains
    cut, lay = np.zeros(member.size), np.zeros((member.size, strata.nsed))
    pass_strips(first, member, zm, z, unit, load, st.settling, st.sg, solid,
                mud_ratio, strata.store, strata.count, strata.basement, area,
                rock_cut, cut, lay, None if deep is None else _swap_of(
                    belt, np.repeat(z, np.diff(first)) - zm, depth), give)
    dz = lay.sum(axis=1) / area - cut
    rise = np.add.reduceat(dz, first[:-1]) / np.diff(first)
    change[:, 0] = rise * area
    if deep is None:
        return (first, member, cut, lay), rise
    _belt_after(belt, lay.sum(axis=1) / area)
    return (first, member, cut, lay, belt), rise


def _new_belt(cells, deep, share, nsed):
    """The belt under the cells of the bed in one part (belt_to_depth)"""
    n = cells.size
    return {'cells': cells, 'was': deep[cells], 'share': float(share),
            'plan': np.zeros(n), 'start': np.zeros(n), 'thick': np.zeros(n),
            'laid': np.zeros((n, nsed))}


def _swap_of(belt, rise, depth):
    """What swap() needs of it; rise (m) of the bed at each cell"""
    if belt is None:
        return None
    return (belt['plan'], belt['was'], np.maximum(rise, 0.0), float(depth),
            belt['share'], belt['start'], belt['thick'], belt['laid'])


def _belt_after(belt, up):
    """Depth of the belt under each cell after the part: up (m) laid on it"""
    belt['deep'] = belt['start'] + belt['thick'] + up




# ---------------------------------------------------------------------------
# Mud in loops cut off (mud_plugs)

def _stock(strata, cells):
    return strata.store[cells, :strata.count].sum(axis=(1, 2),
                                                  dtype=np.float64)


def _others_filled(sr, strata):
    """What other processes have laid in the open loops since the river's last
    turn fills them too"""
    for lp in sr.loops:
        if lp.stock is None or not lp.is_open().any():
            continue
        more = np.maximum(_stock(strata, lp.cells) - lp.stock, 0.0)
        lp.want = np.where(lp.is_open(), np.maximum(lp.want - more, 0.0),
                           lp.want)


def _water_top(h, sr):
    """The surface with the water in the loops cut off (up to their old bed):
    h itself without any. The search for the course, the plain and lakes take
    it: such a lake is no way for the river and no lake on its course."""
    if not any(lp.is_open().any() for lp in sr.loops):
        return h
    hw = h.copy()
    for lp in sr.loops:
        m = lp.is_open()
        np.add.at(hw, lp.cells[m], lp.want[m])
    return hw


def _loops_of(sr, start):
    """(number, loop) of those that belong to the reach from start; a loop
    whose reach is gone goes with the first"""
    first = next(iter(sr.reaches), start)
    return [(i, lp) for i, lp in enumerate(sr.loops) if lp.start == start or (
        lp.start not in sr.reaches and start == first)]


def _dig(h, strata, sr, st, riv, depth, start, course, bed, barred, sea, idt,
         rock_cut, out):
    """Open the old beds of loops cut off. The model lays a river's bed full of
    belt at once, so a loop has none of the water that stands in it in nature:
    what is in the old bed down to the bottom of the river goes back to the
    load, at the cell of the course nearest to the cutoff, and leaves a lake.
    No faster than the river can carry the sand of it in flood (ASSUMED; the
    rule of Howard fills a loop at once), cell after cell down the loop,
    the oldest loop first. Not in the bed of the river (bed, barred). Returns
    m3 of each sediment for each cell of the course; None: nothing."""
    if not sr.loops:
        return None
    ours = _loops_of(sr, start)
    if not any(np.isnan(lp.want).any() for _, lp in ours):
        return None
    area, solid = st.dx * st.dx, 1.0 - st.porosity
    carried = riv.load((riv.ch / depth) ** (1.0 / riv.e)) * idt
    left = min(out['dig_left'], 0.0) + carried
    no = np.zeros(h.size, np.bool_)
    no[course] = True
    no[bed] = True
    b = np.asarray(barred, np.int64)
    no[b[b >= 0]] = True
    for q in out['dug']:
        no[q[1]] = True
    n = course.size - 1
    give = np.zeros((n, strata.nsed))
    got = np.zeros(strata.nsed)
    cx, cy = course[:n] % st.nx, course[:n] // st.nx
    for i, lp in ours:
        at = int(np.argmin(np.hypot(cx - lp.neck[0], cy - lp.neck[1])))
        cells, each, which = [], [], []
        for k in np.flatnonzero(np.isnan(lp.want)):
            if not left > 0:
                break
            c = lp.cells[k]
            if no[c] or h[c] < sea:
                continue
            slice_column(strata.store[c], strata.count, strata.basement[c],
                         lp.start_at[k], lp.thick[k], lp.share[k],
                         rock_cut.size == 0 or bool(rock_cut[c]), got, False)
            no[c] = True
            cells.append(c)
            which.append(k)
            each.append(float(got.sum()))
            give[at] += got * area
            left -= float((got * solid)[st.sg].sum()) * area
        if cells:
            out['dug'].append((i, np.array(cells), np.array(which),
                               np.array(each)))
    out['dig_left'] = left
    return give if give.any() else None


def _shut(out, wall, stamp, before, taken):
    """The cells dug out in this part are no ground for the reaches below"""
    for _, cells, _, _ in out['dug']:
        wall[cells] = stamp
        before.extend(cells.tolist())
        if taken is not None:
            taken[cells] = True


def _fill_loops(sr, st, load, start, bed, out):
    """Lay the mud of the load in the open loops of the reach, those opened in
    this part too, up to their old bed: as much as there is, in every cell the
    same share of what it takes yet"""
    ours = []
    total = 0.0
    now = {i: (which, each) for i, _, which, each in out['dug']}
    for i, lp in _loops_of(sr, start):
        want = np.where(lp.is_open(), lp.want, 0.0)
        if i in now:
            want[now[i][0]] = now[i][1]
        want[np.isin(lp.cells, bed)] = 0.0  # the river is back
        if want.any():
            ours.append((i, want))
            total += float(want.sum()) * st.dx * st.dx
    mud = np.where(st.sg, 0.0, load)
    have = float(mud.sum())
    if not total > 0 or not have > 0:
        return
    part = min(have / total, 1.0)
    each = mud * min(total / have, 1.0)
    for i, want in ours:
        out['plugs'].append((i, want * part, part >= 1.0, np.outer(
            want * st.dx * st.dx / total, each)))
    load -= each
    np.maximum(load, 0.0, out=load)


def _open_loops(h, strata, p, sr, st, rock_cut):
    """Take what _dig() found out of the layers"""
    rock = strata.basement
    got, from_rock = np.zeros(strata.nsed), np.zeros(strata.nsed)
    for i, cells, which, _ in p['dug']:
        lp = sr.loops[i]
        for c, k in zip(cells, which):
            was = strata.store[c, :strata.count].sum(axis=0, dtype=np.float64)
            slice_column(strata.store[c], strata.count, rock[c],
                         lp.start_at[k], lp.thick[k], lp.share[k],
                         rock_cut.size == 0 or bool(rock_cut[c]), got, True)
            from_rock += got - (was - strata.store[c, :strata.count].sum(
                axis=0, dtype=np.float64))
            lp.want[k] = got.sum()
            h[c] -= lp.want[k]
            sr.plug_dug += lp.want[k] * st.dx * st.dx
        if strata.reworked is None:
            strata.reworked = np.zeros(h.size, np.bool_)
        strata.reworked[cells] = True
    sr.dig_left = p['dig_left']
    return from_rock


def _close_loops(h, strata, p, sr, st):
    """Lay the mud of _fill_loops(); the cells the river has come back to are
    its bed again, and full loops are done"""
    area = st.dx * st.dx
    for i, laid, full, dep in p['plugs']:
        lp = sr.loops[i]
        m = laid > 0
        lay_cells(h, strata.store, strata.count, lp.cells[m], dep[m] / area)
        lp.want[m] = 0.0 if full else np.maximum(lp.want[m] - laid[m], 0.0)
        sr.plug_mud += float(dep.sum())
    bed = np.concatenate([cells if strip is None else strip[1] for
                          (cells, *_), strip in zip(p['river'],
                                                    p['strips'])] +
                         [np.zeros(0, np.int64)])
    keep = []
    for lp in sr.loops:
        # In the first part after the cutoff the ground passed over before it,
        # the loop too, is still the bed
        m = np.isin(lp.cells, bed) & ~(lp.want <= 0) & (lp.age > 0)
        lp.age += p['seconds']
        if m.any():
            lost = np.where(np.isnan(lp.want), lp.share * lp.thick, lp.want)
            sr.plug_back += float(lost[m].sum()) * area
            lp.want[m] = 0.0
        if (lp.want <= 0).all():
            sr.plugs += 1
            sr.plug_time += lp.age
            sr.plug_longest = max(sr.plug_longest, lp.age)
        else:
            keep.append(lp)
    sr.loops = keep


def _new_loops(h, line, start, sr, st, p, depth, sea):
    """The loops the bends have just cut off, as Loop"""
    nx, ny, dx = st.nx, st.ny, st.dx
    bed = np.concatenate([cells if strip is None else strip[1] for
                          (cells, *_), strip in zip(p['river'],
                                                    p['strips'])])
    for loop, after, width, _ in line.loops:
        cells, share, _ = BN.loop_cover(loop, after, width, dx, nx, ny)
        ix, iy = cells % nx, cells // nx
        use = (h[cells] >= sea) & (ix > 0) & (ix < nx - 1) & (iy > 0) & \
            (iy < ny - 1)
        cells, share = cells[use], share[use]
        if not cells.size:
            continue
        near = np.empty(cells.size, np.int64)
        for k, c in enumerate(cells):  # the old bed beside each cell
            near[k] = bed[np.argmin((bed % nx - c % nx) ** 2 +
                                    (bed // nx - c // nx) ** 2)]
        up = h[cells] - h[near]
        thick = np.maximum(depth - np.maximum(-up, 0.0), 0.0)
        sr.loops.append(Loop(
            start, (loop[0][0] / dx, loop[1][0] / dx), cells, share,
            np.maximum(up, 0.0), thick,
            np.where(thick > 0, np.nan, 0.0)))
    line.loops = []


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


@njit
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


@njit
def _total_short(a, first, n):
    """_total of up to 128 numbers"""
    s = 0.0
    m = 0
    if n >= 8:
        m = n - n % 8
        r = np.zeros(8)
        for i in range(0, m, 8):
            for k in range(8):
                r[k] += a[first + i + k]
        s = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]))
    for i in range(first + m, first + n):
        s += a[i]
    return s


@njit
def _total(a, n):
    """Sum of the first n of a, added in the order numpy's sum adds: more
    than 128 numbers in two halves, each half in the same way"""
    if n <= 128:
        return _total_short(a, 0, n)
    first, size = np.zeros(130, np.int64), np.zeros(130, np.int64)
    part = np.zeros(130)
    size[0] = n
    todo, have = 1, 0
    while todo > 0:
        todo -= 1
        f, m = first[todo], size[todo]
        if m < 0:  # both halves are there
            have -= 1
            part[have - 1] += part[have]
        elif m <= 128:
            part[have] = _total_short(a, f, m)
            have += 1
        else:
            half = m // 2
            half -= half % 8
            size[todo] = -1
            first[todo + 1], size[todo + 1] = f + half, m - half
            first[todo + 2], size[todo + 2] = f, half
            todo += 3
    return part[0]


@njit
def _held(lay, n, out):
    """out: m of each sediment in the n layers of a column, added as numpy
    adds them"""
    if lay.shape[1] == 1:
        out[0] = _total(lay[:, 0], n)
        return
    out[:] = 0.0
    for j in range(n):
        for i in range(out.shape[0]):
            out[i] += lay[j, i]


@njit
def _change_bed(h, store, count, basement, rock_cut, cells, cut, lay, area,
                level, cutting, laying, from_rock):
    """Take cut (m) from the layers of the cells of the bed (cutting), or lay
    lay (m3 of each sediment) on them where nothing is cut (laying), one cell
    after the other. from_rock (m of each sediment): what the layers lacked
    and the basement gave is added"""
    nsed = store.shape[2]
    got, had, left = np.zeros(nsed), np.zeros(nsed), np.zeros(nsed)
    for j in range(cells.shape[0]):
        c = cells[j]
        if cut[j] > 0:
            if not cutting:
                continue
            got[:] = 0.0
            _held(store[c], count, had)
            take_column(store[c], count, basement[c], cut[j], got,
                        rock_cut.size == 0 or rock_cut[c])
            h[c] = _height(h[c], -_total(got, nsed), level)
            _held(store[c], count, left)
            for i in range(nsed):
                from_rock[i] += got[i] - (had[i] - left[i])
        elif laying:
            some = False
            for i in range(nsed):
                some |= lay[j, i] != 0
            if some:
                for i in range(nsed):
                    got[i] = lay[j, i] / area
                lay_column(store[c], count, got)
                h[c] = _height(h[c], _total(lay[j], nsed) / area, level)


def _apply(h, strata, p, sr, st, avulse, rock_cut, src, width, sea):
    area = st.dx * st.dx
    store, count, rock = strata.store, strata.count, strata.basement
    nsed = strata.nsed
    got = np.zeros(nsed)
    from_rock = _open_loops(h, strata, p, sr, st, rock_cut) if p['dug'] \
        else np.zeros(nsed)
    # With a belt: first what is cut, then the belt in the ground, then what
    # is laid on it (the ground was looked at in this order)
    for cutting, laying in ((True, False), (False, True)) if p['belt'] else (
            (True, True),):
        for (cells, change, eroded, start, level), strip in zip(p['river'],
                                                                p['strips']):
            member, cut, lay = (cells, eroded, change) if strip is None \
                else strip[1:]
            _change_bed(h, store, count, rock, rock_cut, member, cut, lay,
                        area, float(level), cutting, laying, from_rock)
        if not cutting:
            continue
        for b in p['belt']:
            got[:] = 0.0
            ground = rework(store, count, rock, rock_cut, b['cells'],
                            b['start'], b['thick'], b['share'], b['laid'],
                            area, got)
            from_rock += got / area
            if strata.reworked is None:
                strata.reworked = np.zeros(h.size, np.bool_)
            strata.reworked[b['cells'][b['thick'] > 0]] = True
            sr.worked += float(b['laid'].sum())
            sr.worked_sand += float((b['laid'].sum(axis=0) -
                                     ground)[st.sg].sum())
    for cells, dep in p['plain']:
        lay_cells(h, store, count, cells, dep / area)
    for cells, dep, level in p['spread']:
        _change_bed(h, store, count, rock, rock_cut, cells,
                    np.zeros(len(cells)), dep, area, float(level), False,
                    True, from_rock)
    if sr.loops:
        _close_loops(h, strata, p, sr, st)
    if from_rock.any():
        v = np.maximum(from_rock, 0.0) * area
        sr.rock += float(v.sum())
        sr.rock_each = v + (sr.rock_each if sr.rock_each is not None
                            else 0.0)
    # The courses kept, and the changes of course
    keep = {}
    before = []
    for (start, cells, fork, reached), (_, change, *_), aside, strip in zip(
            p['reaches'], p['river'], p['aside'], p['strips']):
        rise = change.sum(axis=1) / area if cells.size else np.zeros(0)
        old = sr.reaches.get(start)
        prev = np.zeros(cells.size)
        if old is not None and old.cells.size:
            m = min(old.cells.size, cells.size)
            same = np.flatnonzero(old.cells[:m] != cells[:m])
            m = same[0] if same.size else m
            prev[:m] = old.rise[:m]
        rise = prev + rise
        at, perched = -1, None
        if src.above_plain:
            now, perched = _perched(_water_top(h, sr), st, cells, old,
                                    avulse, width, sea)
        else:
            now = np.flatnonzero(rise >= avulse)
        over = None
        if strip is None:
            at = int(now[0]) if now.size else -1
        elif now.size:
            # Out of a bed of several cells only over a bank with lower
            # ground behind it; elsewhere the river stays, and tries again
            top = _water_top(h, sr)
            if perched is not None:
                perched[now] = False  # it tries again there
            least = np.zeros(cells.size)
            if not src.bend_k > 0:
                # Looked for from its start, as in a bed of one cell: where
                # the way over the bank is steeper than that down the bed
                now = np.arange(cells.size - 1)
                x, y = cells % st.nx, cells // st.nx
                least = np.maximum((top[cells[:-1]] - top[cells[1:]]) /
                                   np.hypot(np.diff(x), np.diff(y)), 0.0)
            if start != src.cell:
                now = now[now > 0]  # the outlet of a lake stays
            for i in now:
                if _leave(top, st, src, cells, int(i) + 1, strip[1], before,
                          width)[1] > least[i]:
                    at, over = int(i), strip[1].copy()
                    if not src.bend_k > 0:
                        rise[:] = 0.0
                    break
        before.extend(cells.tolist() if strip is None else strip[1].tolist())
        line = None if old is None else old.line
        if at >= 0:
            sr.avulsions += 1
            if not src.bend_k > 0 and over is None:
                continue  # taken again from its start next time
            # The course is kept down to where the river leaves it, and taken
            # again from there
            cells, rise, aside = cells[:at + 1], rise[:at + 1], \
                aside[:at + 1]
            rise[at] = 0.0
            fork, reached = -1, 0.0
            if perched is not None:
                perched = perched[:at + 1]
                perched[at] = True
        keep[start] = Reach(cells.copy(), rise, line, fork, reached,
                            aside=aside, perched=perched, over=over)
    sr.reaches = keep


def _perched(h, st, cells, old, avulse, width, sea):
    """(numbers of the cells of the course where the bed has come to stand
    avulse (m) or more above the plain beside it; for each cell whether it
    stands so high now). A cell that stood so high when the river came to
    it, or where the river has just left its course, counts only once it has
    been lower."""
    if not cells.size:
        return np.zeros(0, np.int64), np.zeros(0, bool)
    plain = plain_beside(h, st.nx, st.ny, cells, width, st.dx, sea,
                         np.array(PLAIN_WIDTHS), PLAIN_CLEAR)
    high = h[cells] - plain >= avulse  # False for nan
    if old is None or old.perched is None:
        return np.zeros(0, np.int64), high
    m = min(old.cells.size, cells.size)
    other = np.flatnonzero(old.cells[:m] != cells[:m])
    m = int(other[0]) if other.size else m
    now = np.flatnonzero(high[:m] & ~old.perched[:m])
    return now, high


# ---------------------------------------------------------------------------
# Bends on the map

def _bend(h, sr, st, src, riv, slope, seconds, sea, p=None, strata=None,
          rock_cut=None):
    """Move the centre line of each course kept by eq. 7 (processes/bends.py)
    over seconds, and take the cells under it as the course. p: the part just
    done (the cells of the bed; needed with bank_height and mud_speed)"""
    if not slope > 0:
        return
    nx, ny, dx = st.nx, st.ny, st.dx
    if sr.bank is None and src.old_speed != 1.0:
        sr.bank = BN.Bank(-0.5 * dx, -0.5 * dx, dx, nx, ny)
    width, depth, cf = riv.width, riv.depth(slope), riv.friction(slope)
    years = seconds / (SECONDS_PER_KA / 1000.0)
    ground = None
    if src.bank_height or src.mud_speed < 1.0:
        level = np.full(h.size, np.nan)
        for (cells, *_), strip in zip(p['river'], p['strips']):
            bed = cells if strip is None else strip[1]
            level[bed] = h[bed]
        rock = None
        if src.bank_height and rock_cut.size and not rock_cut.all():
            rock = np.where(rock_cut, -np.inf, h - strata.store[
                :, :strata.count].sum(axis=(1, 2)))
        layers = None
        if src.mud_speed < 1.0:
            layers = BN.Layers(
                strata.store, strata.count, strata.basement, rock_cut,
                ~st.sg, belt_mud(src, st), src.mud_speed)
        ground = BN.Ground(h, level, dx, nx, ny, rock, src.bank_height,
                           layers)
        if src.bank_height:
            sr.swept = ground.swept
    for start, r in sr.reaches.items():
        cells = r.cells
        if cells.size < 2:
            continue
        line = r.line
        if line is None or not _fit(line, cells, h, st, sea, start, width):
            x, y = _centres(cells, nx, dx)
            line = BN.Line(x, y, width, depth, cf, src.bend_k,
                           src.old_speed, bank=sr.bank)
        else:
            line.b, line.h, line.cf = width, depth, cf
        n0 = len(line.cutoffs)
        line.keep_loops = src.plugs
        line.advance(years, ground)
        sr.cutoffs += len(line.cutoffs) - n0
        if line.loops:
            _new_loops(h, line, start, sr, st, p, depth, sea)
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
        if r.perched is not None:  # a cell new to the course takes it from
            # the cell upstream
            was = dict(zip(cells.tolist(), r.perched.tolist()))
            new, last = [], False
            for c in seq.tolist():
                last = was.get(c, last)
                new.append(last)
            r.perched = np.array(new, bool)


def _fit(line, cells, h, st, sea, start, width):
    """Make the centre line follow the course: it stays as far as the course
    runs under it; from there on it is drawn anew, through the middle of the
    cells. False where nothing of it can stay."""
    seq, pos = raster(line.x, line.y, st.dx, st.nx, st.ny, h, sea, start)
    m = min(seq.size, cells.size)
    other = np.flatnonzero(seq[:m] != cells[:m])
    m = int(other[0]) if other.size else m
    if m == seq.size and m == cells.size:
        return True
    beyond = np.flatnonzero(pos > m)
    n = int(beyond[0]) if beyond.size else pos.size
    ex, ey = _centres(cells[m:], st.nx, st.dx)
    x = np.concatenate((line.x[:n], ex))
    y = np.concatenate((line.y[:n], ey))
    if n < 2 or x.size < 3:  # too short for a direction and a curvature
        return False
    line.x, line.y = BN.resample(x, y, line.spacing * width)
    return line.x.size >= 3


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
