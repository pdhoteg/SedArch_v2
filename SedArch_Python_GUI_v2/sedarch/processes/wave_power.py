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
"""Waves averaged over a model step ([wave_fronts] transport = "average"):
the power they spend on the bed, the thickness of the bed they set in motion
and the sediment they carry down the slope.

Power. A source of significant height Hs (2 x its amplitude, times the factor
of its group and its time curve) and period T comes in from deep water and
travels along the rays of the wave field (times of arrival of wave_fronts.py,
which bend the rays by refraction). Its power per metre of crest is

    F = E c_g,   E = rho g Hrms^2 / 8,   Hrms = Hs / sqrt(2)            (1)

(Soulsby 1997, ch. 4), c_g from linear wave theory, omega^2 = g k tanh(k h).
Along the way

    dF/ds = -D_f - D_b                                                  (2)

Friction (Madsen 1994, as measured by Lowe et al. 2005, eq. 9, with the
energy dissipation factor equal to the friction factor):

    D_f = rho f_w u_b^3 / 4,   u_b = pi Hrms / (T sinh(k h))            (3)

    f_w = 0.00251 exp(5.21 r^-0.19)  for r > 1.57,  0.3 below,
    r = A / k_s,  A = u_b T / (2 pi)                                    (4)

(Swart 1974, as given by Soulsby 1997, eqs. 60a and 60b). Soulsby's eq. 62a,
1.39 (A / z0)^-0.52, was rejected: for the reef flat measured by Lowe et al.
(2005, table 3: u_b 0.27 m/s, omega 1.00 1/s, k_w 0.16 m, f_w 0.28) it gives
0.18, Swart 0.28. The
roughness k_s is that of the median grain of the mixing layer: 2.5 times its
diameter (Soulsby 1997, flat bed) or its [sediments] roughness. Eq. 2 with
D_f is integrated along the way through a cell by fourth-order Runge-Kutta
steps that each take at most a tenth of F.

Breaking (Thornton and Guza 1983, inner surf zone): Hrms <= gamma h, gamma =
0.42 (5). Where the power arriving at a cell would give a larger Hrms, the
excess is lost there (D_b). The first cell of land takes all that is left.

The energy map (WAVE_ERG_MAP) is the power lost per area, D_f + D_b (W/m2),
times a reference length of 100 m, so in W/m whatever the size of the cells.
WAVE_HEIGHT is the local Hs where the waves leave a cell, the largest of all
sources.

Bed in motion. The waves carry the composition of the top

    S = max(S_bio, S_surf)                                              (6)

of the bed. S_bio is [sediments] mixing_depth, by default 0.1 m: the depth
mixed by burrowing animals, 9.8 +- 4.5 cm worldwide whatever the depth of the
water or the rate of sedimentation (Boudreau 1998). S_surf = 1.86 Hb tan(beta)
in cells where the waves break (eq. 5 limits their height), with Hb the local
Hs and tan(beta) the slope of the bed (Ferreira et al. 2000), and 0 where they
do not break (much smaller outside the breakers: King 1951).

Transport. The slope terms of the energetics model of Bailard (1981, eq. 11)
give the bulk volume flux of size i

    q_i = -K_i F_i grad z                                               (7)

    K_i = rho c_f [eps_B <|u|^3> / tan^2 phi + eps_S^2 <|u|^5> / W_i^2]
          / ((rho_s - rho) g (1 - p_i))                                 (8)

c_f = f_w / 2, eps_B = 0.21, eps_S = 0.025, tan phi = 0.63 (Bailard 1981);
for a velocity u_b sin(omega t), <|u|^3> = 4 u_b^3 / (3 pi) and <|u|^5> =
16 u_b^5 / (15 pi). W_i is the settling speed of the size (Soulsby 1997, eq.
102), at least that of 0.0625 mm (see sediment_constants), rho_s = 2650
kg/m3 (quartz), p_i the porosity at the surface of [compaction], or 0.4
without it: a well-sorted sand (Beard and Weyl 1973 give 0.28 to 0.42 from
very poorly to extremely well sorted sand). F_i is the
share of size i in the top S of the bed that the sediment leaves. Several
sources add their K, each times the sed_factor of its group. On a face
between two cells K is the harmonic mean of the K of both: 0 next to land,
where u_b = 0, so the waves carry nothing on to land and build no bed above
the sea.

Eq. 7 is solved implicitly by the scheme of slope dispersion
(slope_diffusion.py: the surface at the end of a sub-step in the fluxes, by
conjugate gradients preconditioned by a modified incomplete Cholesky
factor, Gustafsson 1978, then the sizes in the order of falling surface,
Rivenaes 1992), with S as the mixing layer of each cell, closed grid edges
and the rock law below. A model step is split into sub-steps
in which no surface changes by more than CHANGE times its S and no cell
sends out more than THROUGH times its S, found from one implicit step over
the whole model step; each solve starts from the last. The second limit is
checked again in each sub-step, from the conductances of its surface, and
the time left is split further where a cell would send out more. Without it
a bed that is nearly flat under a large K (mud in shallow water) passes many
times its S through a cell in one sub-step: the cell is made bare, its rock
is worn for all it sends out and the inflow fills it again, so that tens of
metres of rock go under a flat bed and the surface turns into a
checkerboard (example 54, step 2; validation/wave_power_benchmarks.py).

The surface h* is solved with the shares F_i known at that moment; the sizes
are then laid with new shares, so the bed that is laid is not h*. Where much
sediment passes through a cell a small change of its mud share leaves metres
behind or takes them away, and on bare rock, where all shares are 0, the
forecast foresees no change at all. So the bed that a sub-step lays is tested
before it is kept:

    1. no cell stands more than STAND_OUT times its S above, or below, both
       its own height before the sub-step and all its neighbours after it;
    2. no cell changes by more than CHANGE times its S.

The first follows from the implicit equation itself: h* of a cell is a mean,
with weights of 0 or more, of its height before and of h* of its neighbours,
so it cannot lie outside them. A sub-step that fails is taken again with half
the time; after GOOD_PARTS good ones in a row the time is doubled again, up
to its first length. This must end: a bed that changes by less than S meets
both. The tests find beds that stand out, not the ordinary error of an
implicit step in time, which can reach 0.5 m, and 1.8 m in the largest case
seen, on steep slopes that fill by tens of metres in a step.

Rock. Where the sediment of a cell is used up, the rock below it lies bare.
Submarine erosion of bedrock is proportional to the square of the largest
orbital velocity V at the bed (Zenkovitch 1967, as used by Trenhaile and
Layzell 1980, p. 209, eq. 3):

    E = k V^2                                                           (9)

k depends on the hardness of the rock. V is that of linear wave theory for
the significant height Hs = sqrt(2) Hrms, sqrt(2) u_b of eq. 3; in shallow
water V^2 = g Hs^2 / (4 h), the isolated-wave form of Trenhaile and Layzell
(eq. 4, after Bagnold 1963). V^2 is summed over the sources (their factor
and time curve are in Hs; their sed_factor, a multiplier of the movement of
sand, is not). In a sub-step dt a bare cell loses the smaller of k V^2 dt
and the rock that the drop of the surface could carry away as grains of the
fractions of the basement (the rule of slope dispersion, slope_diffusion.py):
the rock law limits how fast rock is worn, eq. 7 how fast it is taken away.
Worn rock becomes sediment with the fractions of the basement ([sediments]
base_fractions; ASSUMED: rock is ground to the grain classes of the run in
those shares). The rock is left out of the conductances of the implicit
surface h*: it is worn on the slope of the surface of the sediment.

k ([sediments] rock_wear, m/ka per (m/s)^2; default ROCK_WEAR, ASSUMED):
0.06 mm/a, the submarine downwearing immediately below low tide in the Vale
of Glamorgan (Trenhaile and Layzell 1980, p. 209, from the formula of
Zenkovitch 1967; less than 1 mm/a on the shore platforms of southern
Britain, and a few tenths of a mm/a in the calcareous rocks of the Black
Sea, p. 210, where abrasion is "active and pronounced"), at 1 m below the
sea under waves at the limit of eq. 5: Hs = sqrt(2) GAMMA h, V^2 = g Hs^2 /
(4 h) = 0.865 (m/s)^2, so k = 0.06 m/ka / 0.865 = 0.0693 m/ka per (m/s)^2.
The rates the paper gives span 0.06 to 1 mm/a, k up to 17 times larger. The
depth that goes with the rate (immediately below low tide, taken as 1 m) is
ASSUMED. [sediments] loose_basement = true wears the rock as fast as grains
of its fractions would move, the rule before the wear rate.

Left out: the onshore push of asymmetric waves (Bailard's <|u|^2 u> terms)
and longshore drift.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..numerics import REAL
from .slope_diffusion import (PASSES, ROUNDING, SOLVER_ERROR, _balance,
                              _end_mixing, _mixing_layer, _rock_rate)
from .wave_drift import RHO_S, SECONDS_PER_KA
from .wave_fronts import (FILM, G, PI, RHO, _fast_marching, _seeds, _share,
                          celerities, crest_normal, crest_slopes, entry_edges)
from .wave_shoreface import FINEST, settling_speed

GAMMA = 0.42  # Hrms / h in the inner surf zone (Thornton and Guza 1983)
FW_MOST = 0.3  # Swart (1974); Soulsby (1997) eq. 60a
SWART_LEAST = 1.57  # r of eq. 4 below which f_w = FW_MOST (eq. 60a)
SURF = 1.86  # S_surf / (Hb tan beta) (Ferreira et al. 2000)
EPS_B = 0.21  # Bailard (1981)
EPS_S = 0.025  # Bailard (1981)
TAN_PHI = 0.63  # Bailard (1981)
POROSITY = 0.4  # well-sorted sand (Beard and Weyl 1973)
ROUGHNESS = 2.5  # k_s / grain diameter, flat bed (Soulsby 1997)
REFERENCE_LENGTH = 100.0  # m, of the energy map
# Largest change of the surface of a cell in a sub-step of eq. 7, over its
# S (ASSUMED, for speed: on example 09 the bed is within 7 % of the mean
# change of sub-steps of S, at half the time; inf, one implicit step per
# model step, lets wet cells rise above the sea)
CHANGE = 16.0
# Most thickness a cell sends out in one sub-step, in times its S (ASSUMED:
# a numerical limit, not a property of nature, chosen between cost and
# accuracy. Against 16 times S the surface after one call is within 2.1 cm
# (99 %) and 3.5 cm (largest) on a flat muddy bed under 1 m waves, test 10 of
# validation/wave_power_benchmarks.py, but only within 8 to 12 cm (99 %) and
# 31 to 56 cm (largest) in single steps of examples 05 and 49. It makes
# "average" waves 4 to 25 times slower than one implicit sub-step per CHANGE
# alone. Whole runs with different limits can end metres apart, as small
# differences grow over the steps; docs/ENGINE.md)
THROUGH = 64.0
# Most sub-steps of one call: beyond, the step is too long to be solved
# (a guard only, never reached in the examples)
MOST_PARTS = 1000000
# Most a cell of the laid bed stands out from its own height before and its
# neighbours, in times its S (ASSUMED: S is mixed as one layer, so detail
# below it has no meaning in the model)
STAND_OUT = 1.0
# Good sub-steps in a row after which a time that was halved is doubled
# again (ASSUMED: doubled after every one, step 2 of example 49 takes four
# times the sub-steps)
GOOD_PARTS = 4
# Most times the time of a sub-step is halved (a guard only: a billionth of
# its first length; step 1 of example 49 needs 16)
MOST_HALVINGS = 30
# k of eq. 9 (m/ka per (m/s)^2): 0.06 mm/a at h = 1 m under waves at the
# breaking limit, V^2 = g (sqrt(2) GAMMA h)^2 / (4 h) (Trenhaile and Layzell
# 1980, p. 209). ASSUMED; [sediments] rock_wear
ROCK_WEAR_RATE = 0.06  # m/ka (0.06 mm/a)
ROCK_WEAR_DEPTH = 1.0  # m
ROCK_WEAR = ROCK_WEAR_RATE / (G * (math.sqrt(2.0) * GAMMA *
                                   ROCK_WEAR_DEPTH) ** 2 /
                              (4.0 * ROCK_WEAR_DEPTH))
# What a sub-step does to a cell: nothing, lays or takes sediment, leaves rock
UNTOUCHED, COVERED, BARE = 0, 1, 2

_FX = np.array([1, -1, 0, 0], np.int64)
_FY = np.array([0, 0, 1, -1], np.int64)


def deep_water_power(height, period):
    """Eq. 1 in deep water (W per m of crest); height: Hs (m)"""
    return RHO * G ** 2 * float(height) ** 2 * float(period) / (64.0 * PI)


@njit
def friction_factor(ub, period, ks):
    """f_w of eq. 4"""
    if not ub > 0 or not ks > 0:
        return FW_MOST
    r = ub * period / (2.0 * PI) / ks
    if r <= SWART_LEAST:
        return FW_MOST
    return 0.00251 * math.exp(5.21 * r ** -0.19)


def friction_factors(ub, period, ks):
    """f_w of eq. 4 for maps of u_b and k_s"""
    ub, ks = np.asarray(ub, np.float64), np.asarray(ks, np.float64)
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        r = ub * float(period) / (2.0 * PI) / ks
        f = 0.00251 * np.exp(5.21 * r ** -0.19)
    return np.where((ub > 0) & (ks > 0) & (r > SWART_LEAST), f, FW_MOST)


@njit
def _orbital(f, beta):
    """u_b (m/s) for the power f (W per m of crest); beta: u_b / sqrt(f)"""
    return beta * math.sqrt(f) if f > 0 else 0.0


@njit
def _friction(f, beta, period, ks):
    """D_f (W/m2) of eq. 3 at the power f"""
    u = _orbital(f, beta)
    return 0.25 * RHO * friction_factor(u, period, ks) * u ** 3


@njit
def _rubbed(f, beta, period, ks, length):
    """Power left after the way length (m) with friction alone, eq. 2"""
    if not f > 0 or not beta > 0 or not length > 0:
        return f
    s = 0.0
    for _ in range(100000):
        d = _friction(f, beta, period, ks)
        if not d > 0:
            return f
        ds = min(length - s, 0.1 * f / d)
        k1 = d
        k2 = _friction(max(f - 0.5 * ds * k1, 0.0), beta, period, ks)
        k3 = _friction(max(f - 0.5 * ds * k2, 0.0), beta, period, ks)
        k4 = _friction(max(f - ds * k3, 0.0), beta, period, ks)
        f = max(f - ds * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0, 0.0)
        s += ds
        if s >= length:
            break
    return f


@njit
def _through(p, across, cellside, most, beta, period, ks):
    """Power p (W per m of cell side) that enters a cell: (what leaves it,
    W per m of cell side, and whether the waves break there)"""
    f = p / across
    broke = f > most
    if broke:
        f = most
    return _rubbed(f, beta, period, ks, cellside / across) * across, broke


@njit
def _spend(t, slope, wet, most, beta, ks, period, cellside, f0, incos, side,
           px, py, order, spent, sx, sy, flux, out, broke, arrive):
    """Carry the power from cell to cell in the order of arrival, shared out
    over the faces as in wave_fronts.py. most: the power of eq. 5 (W per m of
    crest); beta: u_b / sqrt(F). Over the edge whose inward normal is face f
    of a cell comes in incos[ix, iy, f] times f0, or, where side[ix, iy, f],
    what the cell passes on over the opposite face, at most f0 along that
    axis. Fills spent (W/m2), the direction (sx, sy), flux and out (W per m
    of crest where the waves enter a cell, after breaking, and leave it),
    broke and arrive (as flux, but before breaking). Returns the power (W) that came in and that left over the edges"""
    nx, ny = t.shape
    big = 1e299
    came = left = 0.0
    for iy in range(ny):
        for ix in range(nx):
            if t[ix, iy] < big:
                sx[ix, iy], sy[ix, iy] = crest_normal(slope, ix, iy, px, py)
    inflow = np.zeros((nx, ny))
    for o in range(order.shape[0]):
        ix, iy = order[o] % nx, order[o] // nx
        if t[ix, iy] >= big or not wet[ix, iy]:
            continue
        w = again = again_most = 0.0
        for f in range(4):
            a = _share(t, slope, ix, iy, _FX[f], _FY[f])
            w += a
            jx, jy = ix - _FX[f], iy - _FY[f]
            if not (0 <= jx < nx and 0 <= jy < ny):
                if side[ix, iy, f]:
                    again += a
                    again_most += f0 * max(sx[ix, iy] * _FX[f] +
                                           sy[ix, iy] * _FY[f], 0.0)
                else:
                    inflow[ix, iy] += f0 * incos[ix, iy, f]
                    came += f0 * incos[ix, iy, f] * cellside
        p = inflow[ix, iy]
        if not p > 0:
            continue
        across = abs(sx[ix, iy]) + abs(sy[ix, iy])  # Width of the ray / cell
        args = (most[ix, iy], beta[ix, iy], period, ks[ix, iy])
        sent, b = _through(p, across, cellside, *args)
        if again > 0:  # The same cell outside the side edge, before it
            r = (sent / p) * again / w
            x = min(r * p / (1.0 - r), again_most) if r < 1 else again_most
            p += x
            came += x * cellside
            sent, b = _through(p, across, cellside, *args)
        flux[ix, iy] = min(p / across, most[ix, iy])
        arrive[ix, iy] = p / across
        out[ix, iy] = sent / across
        broke[ix, iy] = b
        if not w > 0:
            sent = 0.0
        spent[ix, iy] += (p - sent) / cellside
        for f in range(4):
            a = _share(t, slope, ix, iy, _FX[f], _FY[f])
            if not a > 0:
                continue
            x = sent * a / w
            jx, jy = ix + _FX[f], iy + _FY[f]
            if not (0 <= jx < nx and 0 <= jy < ny):
                left += x * cellside
            elif wet[jx, jy]:
                inflow[jx, jy] += x
            else:
                spent[jx, jy] += x / cellside
    return came, left


def spend_power(top, cellside, sealev, azimuth, height, period, ks):
    """One source: azimuth (degrees from north it comes from), Hs in deep
    water (m), period (s), roughness k_s (m, a map or one value). Returns a
    dict: 'spent' (W/m2), its direction 'sx', 'sy', 'flux' and 'out' (W per
    m of crest where the waves enter a cell, after breaking, and where they
    leave it), 'arrive' (as 'flux', before breaking), 'time' (s, of arrival),
    'broke', 'ub' (m/s,
    where they leave), 'fw', 'height' (Hs, m, where they leave) and the power
    (W) that 'came' in and 'left' over the edges of the grid"""
    top = np.asarray(top, np.float64)
    shape = top.shape
    depth = float(sealev) - top
    depth[depth < FILM] = 0.0
    wet = depth > 0
    out = {n: np.zeros(shape) for n in ('spent', 'sx', 'sy', 'flux', 'out',
                                        'ub', 'fw', 'height', 'arrive')}
    out['broke'] = np.zeros(shape, np.bool_)
    out['came'] = out['left'] = 0.0
    k, c, cg = celerities(depth, period)
    a = math.radians(float(azimuth))
    px, py = -math.sin(a), -math.cos(a)
    main = entry_edges(azimuth, depth)[1]
    seeds, t0, rows = _seeds(wet, float(cellside), px, py, c, main)
    if not rows:
        return out
    t = _fast_marching(c, wet, float(cellside), t0, seeds)
    incos = np.zeros(shape + (4,))
    side = np.zeros(shape + (4,), np.bool_)
    for ix, iy, a1, a2, cs, first in rows:
        f = ((1, 0), (-1, 0), (0, 1), (0, -1)).index((a1, a2))
        incos[ix, iy, f] = cs
        side[ix, iy, f] = not first
    slope = crest_slopes(t, wet, c, float(cellside), 1e299)
    out['slope'] = slope
    order = np.argsort(t.T, axis=None, kind='stable')
    with np.errstate(over='ignore', divide='ignore', invalid='ignore'):
        cg = np.where(wet, cg, np.inf)
        most = RHO * G * (GAMMA * depth) ** 2 / 8.0 * cg
        kh = np.minimum(k * depth, 700.0)
        beta = np.where(wet, PI * np.sqrt(8.0 / (RHO * G * cg)) /
                        (float(period) * np.sinh(np.maximum(kh, 1e-300))),
                        0.0)
    ks = np.broadcast_to(np.asarray(ks, np.float64), shape).copy()
    out['came'], out['left'] = _spend(
        t, slope, wet, most, beta, ks, float(period), float(cellside),
        deep_water_power(height, period), incos, side, px, py, order,
        out['spent'], out['sx'], out['sy'], out['flux'], out['out'],
        out['broke'], out['arrive'])
    out['time'] = t
    out['ub'] = beta * np.sqrt(out['out'])
    out['fw'] = friction_factors(out['ub'], float(period), ks)
    with np.errstate(divide='ignore', invalid='ignore'):
        out['height'] = np.where(wet, np.sqrt(16.0 * out['out'] /
                                              (RHO * G * cg)), 0.0)
    return out


def bed_slope(top, cellside):
    """tan(beta): size of the gradient of the surface, by central
    differences, one-sided at the grid edges"""
    z = np.asarray(top, np.float64)
    gx = np.gradient(z, float(cellside), axis=0) if z.shape[0] > 1 else 0 * z
    gy = np.gradient(z, float(cellside), axis=1) if z.shape[1] > 1 else 0 * z
    return np.hypot(gx, gy)


def wave_power(top, cellside, sealev, time, groups, roughness=None):
    """All sources of the wave groups (config.WaveGroup) at time (ka) over
    the surface top; roughness: k_s (m; a map or one value; None: that of
    0.25 mm sand). Returns a dict: 'energy' (W/m), its vector 'ex', 'ey',
    'height' (Hs, m, largest of any source), 'ub' (u_b of eq. 3, m/s, largest
    of any source, where the waves leave a cell), 'surf' (S_surf, m, largest of
    any source), 'u3' and 'u5': the sums over the sources of sed_factor f_w
    u_b^3 and sed_factor f_w u_b^5 for eq. 8, 'v2': the sum of V^2 =
    2 u_b^2 for eq. 9 ((m/s)^2) over the groups with sed_factor above 0,
    and the power (W) that 'came' and 'left'"""
    shape = np.shape(top)
    ks = ROUGHNESS * 0.25e-3 if roughness is None else roughness
    out = {n: np.zeros(shape) for n in ('energy', 'ex', 'ey', 'height', 'ub',
                                        'surf', 'u3', 'u5', 'v2')}
    out['came'] = out['left'] = 0.0
    slope = None
    for g in groups:
        src = np.asarray(g.sources, np.float64)
        if not float(g.factor) > 0 or src.ndim != 2:
            continue
        size = float(g.factor) * float(g.time_curve(REAL(time), 1.0))
        for azimuth, amplitude, period in src.T:
            hs = 2.0 * amplitude * size
            if not hs > 0:
                continue
            w = spend_power(top, cellside, sealev, azimuth, hs, period, ks)
            energy = w['spent'] * REFERENCE_LENGTH
            out['energy'] += energy
            out['ex'] += energy * w['sx']
            out['ey'] += energy * w['sy']
            for n in ('height', 'ub'):
                out[n] = np.maximum(out[n], w[n])
            if w['broke'].any():
                if slope is None:
                    slope = bed_slope(top, cellside)
                out['surf'] = np.maximum(out['surf'], np.where(
                    w['broke'], SURF * w['height'] * slope, 0.0))
            f = float(g.sed_factor) * w['fw']
            out['u3'] += f * w['ub'] ** 3
            out['u5'] += f * w['ub'] ** 5
            if float(g.sed_factor) > 0:  # a group that moves nothing
                out['v2'] += 2.0 * w['ub'] ** 2  # wears no rock
            out['came'] += w['came']
            out['left'] += w['left']
    return out


def transport_rates(u3, u5, settling, porosity):
    """K_i of eq. 8 (m2/ka), (nsed, nx, ny); u3, u5 of wave_power; settling
    (m/s) and porosity: one per sediment"""
    w = np.asarray(settling, np.float64)
    p = np.asarray(porosity, np.float64)
    bed = EPS_B * 4.0 / (3.0 * PI) / TAN_PHI ** 2 * np.asarray(u3)
    suspended = EPS_S ** 2 * 16.0 / (15.0 * PI) * np.asarray(u5)
    scale = RHO * 0.5 / ((RHO_S - RHO) * G * (1.0 - p)) * SECONDS_PER_KA
    return scale[:, None, None] * (bed[None] + suspended[None] /
                                   w[:, None, None] ** 2)


def sediment_constants(diameters, porosity=None):
    """Settling speed (m/s) and porosity of each sediment; diameters in mm,
    porosity: those of [compaction] at the surface or None. Grains finer
    than FINEST (0.0625 mm, sand and silt, Wentworth 1922) settle as fast as
    those of FINEST here: the slope term of eq. 8 holds only while
    u_b tan(beta) / W is well below 1, which fails for mud"""
    d = np.asarray(diameters, np.float64) * 1e-3
    w = np.array([settling_speed(max(x, FINEST * 1e-3)) for x in d])
    p = np.full(d.shape, POROSITY) if porosity is None or not len(porosity) \
        else np.asarray(porosity, np.float64)
    return w, p


@njit
def _median_roughness(store, n, basement, depth, order, rough, out):
    """k_s of the median grain of the top depth of every cell (rock for what
    the cover lacks); order: the sediments from fine to coarse"""
    nsed = store.shape[2]
    mix = np.zeros(nsed)
    for c in range(store.shape[0]):
        _mixing_layer(store[c], n, depth, mix, False)
        total = 0.0
        for i in range(nsed):
            total += mix[i]
        lack = max(depth - total, 0.0)
        whole = total + lack
        s = 0.0
        out[c] = rough[order[nsed - 1]]
        for j in range(nsed):
            i = order[j]
            s += mix[i] + lack * basement[c, i]
            if s >= 0.5 * whole:
                out[c] = rough[i]
                break


def median_roughness(strata, diameters, depth, given=None):
    """Map of k_s (m): the roughness of the median grain of the top depth
    (m) of the bed, 2.5 x its diameter (mm) or given (m, one per sediment)"""
    d = np.asarray(diameters, np.float64)
    rough = ROUGHNESS * d * 1e-3 if given is None else \
        np.asarray(given, np.float64)
    out = np.zeros(strata.ncol)
    _median_roughness(strata.store, strata.count, strata.basement,
                      float(depth), np.argsort(d, kind='stable'), rough, out)
    return strata.as_map(out) if hasattr(strata, 'as_map') else out


@njit
def _start(store, n, depth, mix, share):
    """The top S of every cell, not yet taken from the layers, and its
    shares; where the cover is thinner they add to less than 1"""
    for c in range(store.shape[0]):
        _mixing_layer(store[c], n, depth[c], mix[c], False)
        for i in range(mix.shape[1]):
            share[c, i] = mix[c, i] / depth[c]


@njit
def _conductances(h, lam, kx, ky, share, basement, cx, cy, loose):
    """cx, cy: dt/dx^2 times the K of the mixture on each face, with the
    shares of the higher cell; loose: bare rock counts as grains of its
    fractions (else it is left out)"""
    nx, ny = h.shape
    nsed = kx.shape[0]
    ki = np.zeros(nsed)
    for ix in range(nx):
        for iy in range(ny):
            for d in (0, 2):
                jx, jy = ix + _FX[d], iy + _FY[d]
                if jx >= nx or jy >= ny:
                    continue
                c = iy * nx + ix if h[ix, iy] >= h[jx, jy] else jy * nx + jx
                t = cover = 0.0
                for i in range(nsed):
                    ki[i] = kx[i, ix, iy] if d == 0 else ky[i, ix, iy]
                    t += ki[i] * share[c, i]
                    cover += share[c, i]
                if cover < 1.0 and loose:
                    t += (1.0 - cover) * _rock_rate(basement[c], ki)
                if d == 0:
                    cx[ix, iy] = lam * t
                else:
                    cy[ix, iy] = lam * t


@njit
def _carry(order, hs, h, lam, kx, ky, store, n, basement, depth, mix, mixed,
           share, inflow, hnew, cap, high, found):
    """The sizes, cell by cell in the order of falling hs (the surface at
    the end of the step): each has all its inflow before it sends sediment on
    to its lower neighbours (Rivenaes 1992, eqs. 6 to 8 and 15, through
    slope_diffusion._balance). cap: the most rock (m) each cell (in the
    order of the columns) can lose, eq. 9 (inf: loose). high: for each column
    a number of layers above which all are empty (brought up to date here).
    hnew: the surface these flows leave; found: what _lay_down() needs to
    lay that bed. Returns the thickness moved, summed"""
    way, layer, share_of_layer, laid, sent_on = found
    way[:] = UNTOUCHED
    nx, ny = h.shape
    nsed = kx.shape[0]
    g = np.zeros(nsed)
    face = np.zeros((4, nsed))
    amount = np.zeros(nsed)
    room = np.zeros(nsed)
    inflow[:] = 0.0
    moved = 0.0
    for o in order:
        ix, iy = o // ny, o % ny
        c = iy * nx + ix
        arrived = 0.0
        # A neighbour outside the grid is the cell itself: no drop, no flux
        west, east = max(ix - 1, 0), min(ix + 1, nx - 1)
        south, north = max(iy - 1, 0), min(iy + 1, ny - 1)
        at = hs[ix, iy]
        d0 = max(at - hs[east, iy], 0.0)
        d1 = max(at - hs[west, iy], 0.0)
        d2 = max(at - hs[ix, north], 0.0)
        d3 = max(at - hs[ix, south], 0.0)
        out = 0.0
        for i in range(nsed):
            arrived += inflow[c, i]
            f0 = lam * kx[i, ix, iy] * d0
            f1 = lam * kx[i, west, iy] * d1
            f2 = lam * ky[i, ix, iy] * d2
            f3 = lam * ky[i, ix, south] * d3
            face[0, i], face[1, i], face[2, i], face[3, i] = f0, f1, f2, f3
            g[i] = f0 + f1 + f2 + f3
            out += g[i]
        hnew[ix, iy] = h[ix, iy]
        if not out > 0 and not arrived > 0:
            continue
        lay = store[c]
        top = high[c]
        while top > 0:
            full = False
            for i in range(nsed):
                full |= lay[top - 1, i] != 0
            if full:
                break
            top -= 1
        high[c] = top
        if not mixed[c]:
            _mixing_layer(lay, top, depth[c], mix[c], True)
            mixed[c] = True
        for i in range(nsed):
            amount[i] = mix[c, i] + inflow[c, i]
        j, part, deposit, worn, bare = _balance(
            lay, top, basement[c], depth[c], amount, g, room, share[c], cap[c])
        way[c] = BARE if bare else COVERED
        layer[c], share_of_layer[c], laid[c] = j, part, deposit
        gone = 0.0
        for i in range(nsed):
            sent = 0.0
            if g[i] > 0:
                rock = worn * basement[c, i]
                f = share[c, i]
                x0, x1 = f * face[0, i], f * face[1, i]
                x2, x3 = f * face[2, i], f * face[3, i]
                sent = x0 + x1 + x2 + x3
                if rock > 0:
                    x0 += rock * (face[0, i] / g[i])
                    x1 += rock * (face[1, i] / g[i])
                    x2 += rock * (face[2, i] / g[i])
                    x3 += rock * (face[3, i] / g[i])
                inflow[iy * nx + east, i] += x0
                inflow[iy * nx + west, i] += x1
                inflow[north * nx + ix, i] += x2
                inflow[south * nx + ix, i] += x3
                gone += sent + rock
            sent_on[c, i] = sent
        moved += gone
        hnew[ix, iy] = h[ix, iy] + arrived - gone
    return moved


@njit
def _lay_down(store, n, mix, share, inflow, high, found):
    """The bed of the last _carry(): what each cell kept goes into its mixing
    layer and, above that, into the top layer of the strata; a cell that
    lost more takes it from the layers below"""
    way, layer, share_of_layer, laid, sent_on = found
    for c in range(store.shape[0]):
        if way[c] == UNTOUCHED:
            continue
        lay = store[c]
        top = high[c]
        j, part, deposit = layer[c], share_of_layer[c], laid[c]
        for i in range(store.shape[2]):
            if way[c] == BARE:
                mix[c, i] = 0.0
                for m in range(top):
                    lay[m, i] = REAL(0.0)
                continue
            amount = mix[c, i] + inflow[c, i]
            x = amount - sent_on[c, i]
            for m in range(j + 1, top):
                x += np.float64(lay[m, i])
                lay[m, i] = REAL(0.0)
            if part > 0:
                old = np.float64(lay[j, i])
                lay[j, i] = REAL(old - old * part)
                x += old - np.float64(lay[j, i])
            if deposit > 0:
                high[c] = n
                old = np.float64(lay[n - 1, i])
                lay[n - 1, i] = REAL(old + share[c, i] * deposit)
                x -= np.float64(lay[n - 1, i]) - old
            mix[c, i] = x if x > ROUNDING * amount else 0.0


@njit
def _stands_out(h, new, s):
    """The most a cell of the surface new lies above, or below, both its
    height h before and all its neighbours in new, and the most a cell
    changes; both in times its S (s)"""
    nx, ny = h.shape
    out = change = 0.0
    for ix in range(nx):
        for iy in range(ny):
            low = high = h[ix, iy]
            at = new[ix, iy]
            change = max(change, abs(at - low) / s[ix, iy])
            for d in range(4):
                jx, jy = ix + _FX[d], iy + _FY[d]
                if 0 <= jx < nx and 0 <= jy < ny:
                    low = min(low, new[jx, jy])
                    high = max(high, new[jx, jy])
            out = max(out, (at - high) / s[ix, iy], (low - at) / s[ix, iy])
    return out, change


@njit
def _times(v, cx, cy, out):
    """out = v + sum over the faces of c (v - v of the neighbour)"""
    nx, ny = v.shape
    for ix in range(nx):
        for iy in range(ny):
            x = v[ix, iy]
            t = x
            if ix > 0:
                t += cx[ix - 1, iy] * (x - v[ix - 1, iy])
            if ix < nx - 1:
                t += cx[ix, iy] * (x - v[ix + 1, iy])
            if iy > 0:
                t += cy[ix, iy - 1] * (x - v[ix, iy - 1])
            if iy < ny - 1:
                t += cy[ix, iy] * (x - v[ix, iy + 1])
            out[ix, iy] = t


@njit
def _factor(cx, cy, d):
    """d: the pivots of the modified incomplete Cholesky factor of 1 + A
    (Gustafsson 1978), cells in the order of the storage, each row keeping
    the sum of its row of 1 + A"""
    nx, ny = cx.shape
    for ix in range(nx):
        for iy in range(ny):
            x = 1.0
            if ix > 0:
                x += cx[ix - 1, iy]
            if ix < nx - 1:
                x += cx[ix, iy]
            if iy > 0:
                x += cy[ix, iy - 1]
            if iy < ny - 1:
                x += cy[ix, iy]
            if ix > 0:
                e = cx[ix - 1, iy]
                f = cy[ix - 1, iy] if iy < ny - 1 else 0.0
                x -= e * (e + f) / d[ix - 1, iy]
            if iy > 0:
                e = cy[ix, iy - 1]
                f = cx[ix, iy - 1] if ix < nx - 1 else 0.0
                x -= e * (e + f) / d[ix, iy - 1]
            d[ix, iy] = x


@njit
def _down(r, cx, cy, d, z, ix, first, end):
    """The first half of _precondition for the cells first to end - 1 of row
    ix"""
    for iy in range(first, end):
        t = r[ix, iy]
        if ix > 0:
            t += cx[ix - 1, iy] * z[ix - 1, iy]
        if iy > 0:
            t += cy[ix, iy - 1] * z[ix, iy - 1]
        z[ix, iy] = t / d[ix, iy]


@njit
def _up(cx, cy, d, z, ix, first, end):
    """The second half of _precondition for the cells end - 1 down to first
    of row ix"""
    nx, ny = z.shape
    for iy in range(end - 1, first - 1, -1):
        t = 0.0
        if ix < nx - 1:
            t += cx[ix, iy] * z[ix + 1, iy]
        if iy < ny - 1:
            t += cy[ix, iy] * z[ix, iy + 1]
        z[ix, iy] += t / d[ix, iy]


@njit
def _precondition(r, cx, cy, d, z):
    """z = M^-1 r with M = (D - E) D^-1 (D - E^T) of _factor. A cell needs
    its neighbours in the row before and in its own row, so along a row each
    cell waits for the division of the last. Four rows go together, each one
    cell behind the row before it: the four divisions run side by side, and
    every number is the same as row by row (this is the innermost loop of the
    waves and of slope dispersion)."""
    nx, ny = r.shape
    _down(r, cx, cy, d, z, 0, 0, ny)
    ix = 1
    while ny > 4 and ix + 4 <= nx:
        for k in range(4):
            _down(r, cx, cy, d, z, ix + k, 0, 4 - k)
        r0, r1, r2, r3 = r[ix, 4:], r[ix + 1, 3:], r[ix + 2, 2:], r[ix + 3, 1:]
        x0, x1 = cx[ix - 1, 4:], cx[ix, 3:]
        x2, x3 = cx[ix + 1, 2:], cx[ix + 2, 1:]
        y0, y1, y2, y3 = cy[ix, 3:], cy[ix + 1, 2:], cy[ix + 2, 1:], cy[ix + 3]
        d0, d1, d2, d3 = d[ix, 4:], d[ix + 1, 3:], d[ix + 2, 2:], d[ix + 3, 1:]
        z0, z1, z2, z3 = z[ix, 4:], z[ix + 1, 3:], z[ix + 2, 2:], z[ix + 3, 1:]
        above = z[ix - 1, 4:]
        p0, p1, p2, p3 = z[ix, 3], z[ix + 1, 2], z[ix + 2, 1], z[ix + 3, 0]
        for j in range(ny - 4):
            p3 = (r3[j] + x3[j] * p2 + y3[j] * p3) / d3[j]
            p2 = (r2[j] + x2[j] * p1 + y2[j] * p2) / d2[j]
            p1 = (r1[j] + x1[j] * p0 + y1[j] * p1) / d1[j]
            p0 = (r0[j] + x0[j] * above[j] + y0[j] * p0) / d0[j]
            z0[j], z1[j], z2[j], z3[j] = p0, p1, p2, p3
        for k in range(1, 4):
            _down(r, cx, cy, d, z, ix + k, ny - k, ny)
        ix += 4
    while ix < nx:
        _down(r, cx, cy, d, z, ix, 0, ny)
        ix += 1
    _up(cx, cy, d, z, nx - 1, 0, ny)
    ix = nx - 2
    n = ny - 4
    while ny > 4 and ix >= 3:
        for k in range(4):
            _up(cx, cy, d, z, ix - k, n + k, ny)
        x0, x1, x2, x3 = cx[ix], cx[ix - 1, 1:], cx[ix - 2, 2:], cx[ix - 3, 3:]
        y0, y1, y2, y3 = cy[ix], cy[ix - 1, 1:], cy[ix - 2, 2:], cy[ix - 3, 3:]
        d0, d1, d2, d3 = d[ix], d[ix - 1, 1:], d[ix - 2, 2:], d[ix - 3, 3:]
        z0, z1, z2, z3 = z[ix], z[ix - 1, 1:], z[ix - 2, 2:], z[ix - 3, 3:]
        above = z[ix + 1]
        p0, p1 = z[ix, n], z[ix - 1, n + 1]
        p2, p3 = z[ix - 2, n + 2], z[ix - 3, n + 3]
        for j in range(n - 1, -1, -1):
            p3 = z3[j] + (0.0 + x3[j] * p2 + y3[j] * p3) / d3[j]
            p2 = z2[j] + (0.0 + x2[j] * p1 + y2[j] * p2) / d2[j]
            p1 = z1[j] + (0.0 + x1[j] * p0 + y1[j] * p1) / d1[j]
            p0 = z0[j] + (0.0 + x0[j] * above[j] + y0[j] * p0) / d0[j]
            z0[j], z1[j], z2[j], z3[j] = p0, p1, p2, p3
        for k in range(1, 4):
            _up(cx, cy, d, z, ix - k, 0, k)
        ix -= 4
    while ix >= 0:
        _up(cx, cy, d, z, ix, 0, ny)
        ix -= 1


@njit
def _solve(h, cx, cy, goal_least, start):
    """h* of the implicit step, (1 + A) h* = h with A the face conductances
    cx, cy (only the faces inside the grid are read), by conjugate gradients
    with the modified incomplete Cholesky factor as preconditioner. The rows
    of the matrix add to 1 and all but its diagonal is 0 or less, so the
    error of h* is nowhere larger than the largest residual. start: the
    first guess. Returns (h*, the largest residual, whether it was solved)"""
    nx, ny = h.shape
    d = np.empty((nx, ny))
    _factor(cx, cy, d)
    x = start.copy()
    ap = np.empty((nx, ny))
    _times(x, cx, cy, ap)
    r = h - ap
    most = 0.0
    for ix in range(nx):
        for iy in range(ny):
            most = max(most, abs(r[ix, iy]))
    goal = max(goal_least, 1e-16 * most)
    z = np.empty((nx, ny))
    _precondition(r, cx, cy, d, z)
    p = z.copy()
    rz = np.sum(r * z)
    for _ in range(10 * h.size + 100):
        if not most > goal:
            return x, most, True
        _times(p, cx, cy, ap)
        a = rz / np.sum(p * ap)
        most = 0.0
        for ix in range(nx):
            for iy in range(ny):
                x[ix, iy] += a * p[ix, iy]
                r[ix, iy] -= a * ap[ix, iy]
                most = max(most, abs(r[ix, iy]))
        _precondition(r, cx, cy, d, z)
        new = np.sum(r * z)
        b = new / rz
        for ix in range(nx):
            for iy in range(ny):
                p[ix, iy] = z[ix, iy] + b * p[ix, iy]
        rz = new
    return x, most, False


def solve_surface(h, cx, cy, start=None):
    """The surface at the end of an implicit step (h*, m); cx, cy: dt/dx2
    times K on the faces, (nx, ny) with the last row and column unused;
    start: the first guess (default h)"""
    h = np.asarray(h, np.float64)
    hs, most, solved = _solve(h, cx, cy, SOLVER_ERROR,
                              h if start is None else start)
    if not solved:
        raise ArithmeticError('waves: the surface was not solved (error '
                              f'{most:.1e} m)')
    return hs


@njit
def _sort_again(key, order):
    """order: cells sorted by rising key, those with the same key by their
    number, starting from an order that was right for a key much like it.
    Returns False when that takes too long (order is then of no use)"""
    left = 8 * order.size
    for a in range(1, order.size):
        o = order[a]
        x = key[o]
        b = a - 1
        while b >= 0:
            q = order[b]
            if not (key[q] > x or (key[q] == x and q > o)):
                break
            order[b + 1] = q
            b -= 1
        order[b + 1] = o
        left -= a - 1 - b
        if left < 0:
            return False
    return True


def falling_order(hs, last=None):
    """The cells in the order of falling hs, those of the same height by
    their number; last: the order of a surface much like it (changed)"""
    key = -hs.ravel()
    if last is not None and _sort_again(key, last):
        return last
    return np.argsort(key, kind='stable')


def _harmonic(a, b):
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where((a > 0) & (b > 0), 2.0 * a * b / (a + b), 0.0)


@njit
def _outflow(hs, cx, cy, out):
    """out: the thickness (m) each cell sends to its lower neighbours in an
    implicit step, sum over its faces of the conductance times the drop of
    hs (cx, cy: dt/dx2 times K of the mixture on the faces)"""
    nx, ny = hs.shape
    out[:, :] = 0.0
    for ix in range(nx):
        for iy in range(ny):
            if ix < nx - 1:
                d = hs[ix, iy] - hs[ix + 1, iy]
                if d > 0:
                    out[ix, iy] += cx[ix, iy] * d
                else:
                    out[ix + 1, iy] -= cx[ix, iy] * d
            if iy < ny - 1:
                d = hs[ix, iy] - hs[ix, iy + 1]
                if d > 0:
                    out[ix, iy] += cy[ix, iy] * d
                else:
                    out[ix, iy + 1] -= cy[ix, iy] * d


def carry_by_waves(top, strata, cellside, begin, end, rates, motion,
                   change=CHANGE, through=None, wear=None):
    """Eq. 7 from begin to end (ka); top and the strata are changed. rates:
    K_i (m2/ka, (nsed, nx, ny)) of transport_rates; motion: S (m), a map.
    The time is split into implicit sub-steps in which the surface of no cell
    changes by more than change times its S, no cell sends out more than
    through (default THROUGH) times its S and no cell stands out from its
    surroundings by more than STAND_OUT times its S. wear: k V^2 of eq. 9
    (m/ka), a map: the most a bare cell loses of its rock per ka; None: the
    rock is loose, worn as fast as grains of its fractions would move (the
    rule before the wear rate). Returns (thickness moved between cells, summed
    (m), sub-steps)"""
    through = THROUGH if through is None else float(through)
    begin, end = float(begin), float(end)
    rates = np.asarray(rates, np.float64)
    if not end > begin or top.size < 2 or not (rates > 0).any():
        return 0.0, 0
    strata._needs_layer()
    shape = (strata.nx, strata.ny)
    nsed, n = strata.nsed, strata.count
    kx = np.zeros((nsed,) + shape)
    ky = np.zeros((nsed,) + shape)
    kx[:, :-1] = _harmonic(rates[:, :-1], rates[:, 1:])
    ky[:, :, :-1] = _harmonic(rates[:, :, :-1], rates[:, :, 1:])
    s_map = np.asarray(motion, np.float64)
    depth = np.ascontiguousarray(s_map.T).ravel()
    loose = wear is None
    if loose:
        rock_rate = np.full(strata.ncol, np.inf)
    else:
        rock_rate = np.ascontiguousarray(np.broadcast_to(
            np.asarray(wear, np.float64), shape).T).ravel()
        if not (rock_rate >= 0).all():
            raise ValueError('waves: the rate of wear of rock must be 0 or '
                             'more')
    h = np.array(top, np.float64)
    area = float(cellside) ** 2
    mix = np.zeros((strata.ncol, nsed))
    share = np.zeros((strata.ncol, nsed))
    inflow = np.zeros((strata.ncol, nsed))
    mixed = np.zeros(strata.ncol, np.bool_)
    high = np.full(strata.ncol, n, np.int64)
    order = None
    _start(strata.store, n, depth, mix, share)
    cx, cy = np.zeros(shape), np.zeros(shape)
    out = np.zeros(shape)
    found = (np.zeros(strata.ncol, np.int64), np.zeros(strata.ncol, np.int64),
             np.zeros(strata.ncol), np.zeros(strata.ncol),
             np.zeros((strata.ncol, nsed)))
    # The time of the sub-steps, from the surface of one implicit step over
    # the whole time
    whole = time_left = end - begin
    _conductances(h, whole / area, kx, ky, share, strata.basement, cx, cy,
                  loose)
    hs = solve_surface(h, cx, cy)
    _outflow(hs, cx, cy, out)
    need = max(float((np.abs(hs - h) / s_map).max()) / change,
               float((out / s_map).max()) / through)
    dt = whole / max(math.ceil(need * (1 - 1e-9)), 1)
    rate = (hs - h) / whole  # of the surface, for the first guess
    used = halved = good = 0
    moved = 0.0
    while time_left > 1e-12 * whole:
        if time_left < dt * (1 + 1e-9):  # no sliver is left to rounding
            dt = time_left
        lam = dt / area
        _conductances(h, lam, kx, ky, share, strata.basement, cx, cy, loose)
        hs = solve_surface(h, cx, cy, h + rate * dt)
        # The throughput of the cells in this sub-step, from the conductances
        # of its surface: the time left is split into more parts where a cell
        # would send out more than through times its S
        _outflow(hs, cx, cy, out)
        q = float((out / s_map).max()) / through
        if q > 1.0:
            parts = math.ceil(time_left / dt * q * (1 - 1e-9))
            if used + parts > MOST_PARTS:
                raise ArithmeticError(
                    f'waves: more than {MOST_PARTS} sub-steps needed')
            dt = time_left / parts
            continue
        cap = rock_rate * dt
        before = share.copy()
        at = h
        for p in range(PASSES):
            if p > 0:  # else solved above
                _conductances(at, lam, kx, ky, share, strata.basement, cx,
                              cy, loose)
                hs = solve_surface(h, cx, cy, hs)
            order = falling_order(hs, order)
            new = np.empty(shape)
            m = _carry(order, hs, h, lam, kx, ky, strata.store, n,
                       strata.basement, depth, mix, mixed, share, inflow, new,
                       cap, high, found)
            at = new
        stands, changed = _stands_out(h, new, s_map)
        if stands > STAND_OUT or changed > change:
            if halved == MOST_HALVINGS:
                raise ArithmeticError(
                    'waves: after the time of a sub-step was halved '
                    f'{MOST_HALVINGS} times the bed still stands out by '
                    f'{stands:.1f} and changes by {changed:.1f} times its '
                    'layer in motion')
            share[:] = before
            dt *= 0.5
            halved += 1
            good = 0
            continue
        _lay_down(strata.store, n, mix, share, inflow, high, found)
        rate = (hs - h) / dt
        h = new
        moved += m
        time_left -= dt
        used += 1
        good += 1
        if halved and good == GOOD_PARTS:
            dt *= 2.0
            halved -= 1
            good = 0
    _end_mixing(strata.store, n, mix, mixed)
    touched = strata.as_map(mixed)
    top[touched] = h[touched]
    return moved, used


def rock_wear(v2, k=None):
    """E of eq. 9 (m/ka) for V^2 (m/s)^2 of wave_power; k in m/ka per
    (m/s)^2 (None: ROCK_WEAR)"""
    k = ROCK_WEAR if k is None or k < 0 else float(k)
    return k * np.asarray(v2, np.float64)


def bed_in_motion(surf, mixing_depth):
    """S of eq. 6 (m)"""
    return np.maximum(np.asarray(surf, np.float64), float(mixing_depth))
