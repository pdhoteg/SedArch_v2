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
"""Longshore currents and the sand they drive ([wave_currents]).

Current (Longuet-Higgins 1970, parts 1 and 2). At the breaker line, with the
breaking height H_b, the depth there h_b = H_b / gamma_b, the slope s of the
sea floor and the angle theta_b between the crests and the contours

    v0 = (5 pi / 8) (alpha / C) sqrt(g h_b) s sin theta_b             (1)

(part 2, eq. 10; part 1, eq. 55). Across the shore, with X = x / x_b = h /
h_b on a slope of s (0 at the shore, 1 at the breaker) and V = v / v0,

    V = A X + B1 X^p1   (0 < X < 1),   V = B2 X^p2   (X > 1)          (2)

    A = 1 / (1 - 5 P / 2),  p1,2 = -3/4 +- sqrt(9/16 + 1/P),
    B1 = (p2 - 1) A / (p1 - p2),  B2 = (p1 - 1) A / (p1 - p2)         (3)

(part 2, eqs. 15, 20, 21 and 22). P = (pi / 2) s N / (alpha C) is the mixing
parameter (eq. 12); it is given ([wave_currents] mixing, 0.2 by default,
ASSUMED), below the 2/5 of eq. 27. alpha = 0.41 (the paper, from the theory
of the solitary wave) and C = 0.010 (the paper's fit to measurements).

Transport (CERC 1984, as given by Mil-Homens 2016, eq. 2.1): all of the sand
moved along a shore, as solid volume,

    Q = k rho sqrt(g) H_sb^(5/2) sin(2 theta_b)
        / (16 sqrt(gamma_b) (rho_s - rho))                            (5)

with k = 0.39 for the significant breaking height H_sb, rho = 1025 and rho_s
= 2650 kg/m3; the bed of a class of porosity p takes 1 / (1 - p) times it.

Breaking waves from the wave model of the run (ASSUMED throughout). The wave
model gives, at every cell, the power F per metre of crest that comes in
(E c_g, E = rho g Hrms^2 / 8), the direction of the crests and the speed c of
the wave. Where its waves begin to break they are read, and they are carried
on shoreward along its rays to the other breaking cells. "Begin to break" is
the model's own: the depth limit of transport = "average" (Hrms = 0.42 h),
or, for "shoreface", a share of breaking waves of at least exp(-2), the share
of a Rayleigh sea above its significant height. Outside the breakers a cell
reads its own waves. The breaking height follows from F by linear shallow
water theory (Mil-Homens eqs. 2.13 and 2.14, with E = rho g H_s^2 / 16 for
the energy of a sea of significant height H_s):

    H_sb = (16 F sqrt(gamma_b) / (rho g^(3/2)))^(2/5)

and the angle of the crests at h_b by Snell's law (part 1, eq. 2),
sin theta_b = sin theta sqrt(g h_b) / c. So the two wave models, which give
significant and root-mean-square heights, need no other conversion.

Contour direction and slope are those of the sea floor after smoothing with a
standard deviation of SMOOTHING metres (ASSUMED). Waves that travel away
from the shore of a cell, and cells with less than LEAST_SLOPE, drive
nothing there.

Sharing (ASSUMED). Q is spread over the cross-shore direction in proportion
to eq. 2: a cell takes the part of the integral of V that falls within one
cell width around its place x = h / s, the cell next to land from x = 0, so
that a surf zone narrower than a cell is all in that cell. The current of
eq. 1 and 2 is that of the cell. On a uniform beach this gives all of Q, the
tail of V beyond the breakers too. What would go to land or over a closed
edge goes the other way along the grid, or nowhere if both ways are shut.
The depths a cell spans are h -+ s d / 2; the upper one counts as at least
h / 2 (the same as h - s d / 2 on a plane beach). In a cell next to land it
is 0 up to the largest depth such a cell has on a plane beach, s d, and
h - s d beyond: a cell that has deepened in front of a wall leaves the surf
zone little by little, as any other cell does. A cell whose upper depth is at
or below REACH h_b moves nothing; Q is spread over the profile out to X =
REACH (all ASSUMED; the tail beyond holds 1.5 %). Without this a hole in the
bed, with its steep sides, takes a full share of the surf zone and is dug
ever deeper.

Drift between cells. The bed changes by dz/dt = -div q / (1 - p), with q a
function of the depth and of the slope of the smoothed bed. Where q falls as
the bed rises (in the inner surf zone, where the current grows with depth)
bed waves run against the drift, at dq/dz / (1 - p). A cell that sends its
own q to the next then takes the difference from the wrong side, and any
unevenness grows at the rate 2 |dq/dz| / (d (1 - p)), d the cell width, at
every length of the sub-step. So q is taken at the faces between the cells,
by the flux of Godunov (1959; LeVeque 2002, section 12.5) for the depths on
the two sides: the least q between them if the bed rises along the face, the
most if it falls. That is the q of the side from which the bed waves come.
The depths are carried to the face with the slope of the smoothed bed, so
that the two are equal on a plane beach and the drift there is that of eq. 5.
The slope at a face is that between its two cells; the waves are those of the
two cells, half each. The sand is still taken from the cell up the drift.
What is turned at land goes on round its corner to the next cell of the
shore. Over an open edge the outside is the edge cell with its bed at the
start of the call; what comes in from there is said under Edges.

Bends of the shore are evened out with the diffusivity -(dQ/dtheta) / s as
long as the breaker angle is below 45 degrees, and grow above it: that is the
instability of shores under waves at a high angle (Ashton and Murray 2006),
which belongs to eq. 5.

Bed. Only sand (0.0625 to 2 mm, Wentworth 1922) moves; gravel, mud and
rock that holds either stay (the loose rock rule, as for the shoreface
waves: [sediments] loose_basement does not act here). Cells send
the share of their top mixing_depth that is sand, so thin sand cover limits
what moves, as in core/exchange.py; an inflow is taken up in the same
sub-step, cell after cell along the current.

Edges. Sand leaves over an open edge as the drift takes it. What comes in is
said for each edge by [wave_currents] <edge>_inflow:
- "none" (the default): nothing. No sand is in the run that no source gave;
  where the drift runs away from the edge the shore is worn back from there,
  over a distance that grows with the square root of time (Pelnard-Considere
  1956);
- the volumes of each sediment a second, pores included, as those of a river:
  all of it enters whatever the drift, shared among the cells of the edge in
  proportion to the drift that would come in there from a shore like that of
  the edge cell, or, where the drift runs out all along the edge, to that
  (ASSUMED). What the drift cannot carry on stays in the edge cells. While
  the drift moves nothing at the edge nothing enters, and the run says so;
- "continues": what the shore outside sends, with the share of sand in the
  mixing layer of the edge cell and, where that layer is not full, the sand
  rock under it that this drift wears. This has no limit: it is for a uniform
  shore that runs on beyond the edge.

Sub-steps (numerical). The fluxes of a sub-step are those at its end, linear
in the change of the bed: with F(z) the fluxes and J their derivatives, the
rise v solves v = -dt div(F + J v) / (1 - p), and F + J v moves the sand (the
linearly implicit Euler method; Hairer and Wanner 1996, section IV.7). It is
stable without a limit to dt from diffusion or bed waves. Sand is conserved
whatever the error of v, since each flux leaves one cell and enters the next.
The terms of J by the slope of the bed are the CERC diffusivity -dQ/dtheta
where it is above 0, and in place of the others (dQ/dtheta above 0, which
makes bends grow, and the change of the direction of the drift) terms of the
same size that even the bed out: such methods allow an approximate J (section
IV.7), F is not altered, and a long sub-step makes growth too slow but not
unbounded.

What a cell sends depends on what comes to it where sand is scarce, and sand
may go round in loops of the flow. So the share of sand is part of the
equation: v is the rise that _carry() gives for the fluxes F + J v, found by
Newton steps with the derivatives of what each cell sends by what comes to it
and by what it could send, taken down the flow. What goes round in a loop is
found by passes from none on until it alters by less than ROUND; what is left
is put in the bed, so that no sand is lost. After the first pass only the cells
take a turn to which something else comes than before: the others would do the
same again. Before, a cell in a loop lived on
its store during a sub-step and ran dry in a long one. The linear equations
are solved by BiCGSTAB (van der Vorst 1992) to TOLERANCE. The steps end when v
is met within SHARE of the change allowed. If MOST_TRIES of them do not get
there the best is taken if it is within LEFT, else the sub-step is halved. It is
also halved as soon as v is met but changes the bed more than allowed.

For accuracy no cell changes by more than CHANGE of its depth (ASSUMED), the
depth counting as LEAST_DEPTH if it is less, and a sub-step is not longer than
GROWTH times the time of growth of bends at more than 45 degrees; but that
second limit makes no more than MOST_FOLLOWED sub-steps a call (ASSUMED), so
in calls much longer than the time of growth such bends grow too slowly. The
waves are computed as the wave model computes them: once a step with transport
= "average"; with "shoreface" again after the bed has changed by [wave_fronts]
max_change (1 m).

Each source of waves acts for the time it acts in the wave model: all of the
step with transport = "average", its share with "shoreface". sed_factor of
[[wave]] does not apply here.

References
Ashton and Murray (2006) J. Geophys. Res. 111, F04011.
CERC (1984) Shore Protection Manual, 4th ed. US Army Corps of Engineers.
Godunov (1959) Mat. Sbornik 47, 271-306.
Hairer and Wanner (1996) Solving Ordinary Differential Equations II. Springer.
LeVeque (2002) Finite Volume Methods for Hyperbolic Problems. Cambridge.
Longuet-Higgins (1970) J. Geophys. Res. 75, 6778-6789 and 6790-6801.
Mil-Homens (2016) Longshore sediment transport. Thesis, TU Delft.
Pelnard-Considere (1956) 4emes Journees de l'Hydraulique, Paris, 289-298.
van der Vorst (1992) SIAM J. Sci. Stat. Comput. 13, 631-644.
Wentworth (1922) J. Geol. 30, 377-392.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from .slope_diffusion import (ROUNDING, _balance, _end_mixing, _mixing_layer,
                              _rock_rate)
from .wave_drift import RHO_S, SECONDS_PER_KA
from .wave_fronts import (FILM, G, RHO, _share, celerities, wave_sources)
from .wave_power import POROSITY, median_roughness, spend_power

ALPHA = 0.41  # H = 2 alpha h in the surf zone (Longuet-Higgins 1970)
DRAG = 0.010  # C, bottom friction coefficient (Longuet-Higgins 1970)
MIXING = 0.2  # P of eq. 2, ASSUMED (the paper: profiles insensitive to it)
MOST_MIXING = 0.4  # P = 2/5 has its own form (part 2, eq. 27)
COEFFICIENT = 0.39  # k of eq. 5, significant height (CERC 1984)
BREAKER_INDEX = 0.78  # gamma_b = H_sb / h_b (McCowan 1894; part 1, table 1)
SAND = (0.0625, 2.0)  # mm, sand (Wentworth 1922)
REACH = 4.0  # a cell wholly deeper than REACH h_b moves nothing (ASSUMED)
BROKEN = math.exp(-2.0)  # share of breaking waves where the surf zone starts
SMOOTHING = 200.0  # m, of the sea floor for contours and slope (ASSUMED)
LEAST_COSINE = 0.1  # of the breaker angle, in derivatives (numerical)
LEAST_SLOPE = 1.0e-5  # no contour direction below (ASSUMED, numerical)
CHANGE = 0.05  # largest change of a cell in a sub-step, of its depth (ASSUMED)
LEAST_DEPTH = 1.0  # m, the depth it counts as at least (ASSUMED)
MOST_SUBSTEPS = 2000000  # a guard only
TOLERANCE = 1.0e-7  # m, of the implicit solution (numerical)
MOST_ITERATIONS = 200  # then the sub-step is halved (numerical)
SHARE = 0.001  # of the change allowed, error of a sub-step (numerical)
LEFT = 0.1  # the same, at most, where it does not get smaller (numerical)
MOST_TRIES = 8  # solutions with a new share of sand (numerical)
MOST_FOLLOWED = 1000  # sub-steps a call that follow growth (ASSUMED)
DIFFERENCE = 1.0e-6  # relative, of one-sided derivatives (numerical)
GROWTH = 0.25  # of the time in which bends grow e-fold, a sub-step (numerical)
MOST_ROUNDS = 200  # passes for loops of the flow (numerical)
FOLLOWED = 5  # of them in the derivatives, which may be rough (numerical)
ROUND = 1.0e-9  # m, of what goes round in them (numerical)
_FX = np.array([1, -1, 0, 0], np.int64)
_FY = np.array([0, 0, 1, -1], np.int64)


# ---------------------------------------------------------------------------
# Eqs. 1 to 3 and 5

def breaker_velocity(hb, slope, sine, drag=DRAG, alpha=ALPHA):
    """v0 (m/s) of eq. 1 for the depth hb (m) at the breaker line"""
    return 5.0 * math.pi / 8.0 * alpha / drag * np.sqrt(G * hb) * \
        slope * sine


def profile_constants(mixing):
    """(A, p1, p2, B1, B2, I) of eqs. 2 and 3 for the mixing parameter P; I
    is the integral of V over X from 0 to infinity"""
    P = float(mixing)
    if not 0.0 < P < MOST_MIXING:
        raise ValueError(f'the mixing parameter P must be above 0 and below '
                         f'{MOST_MIXING:g}, not {P:g}')
    a = 1.0 / (1.0 - 2.5 * P)
    root = math.sqrt(9.0 / 16.0 + 1.0 / P)
    p1, p2 = -0.75 + root, -0.75 - root
    b1 = (p2 - 1.0) / (p1 - p2) * a
    b2 = (p1 - 1.0) / (p1 - p2) * a
    total = a / 2.0 + b1 / (p1 + 1.0) - b2 / (p2 + 1.0)
    return a, p1, p2, b1, b2, total


def profile(x, mixing=MIXING):
    """V = v / v0 of eq. 2 at X = x / x_b"""
    a, p1, p2, b1, b2, _ = profile_constants(mixing)
    x = np.maximum(np.asarray(x, np.float64), 0.0)
    # each branch only where it applies (the same values as np.where of both)
    inner = x < 1.0
    out = np.empty(x.shape)
    xi, xo = x[inner], x[~inner]
    with np.errstate(divide='ignore', over='ignore'):
        out[inner] = a * xi + b1 * xi ** p1
        out[~inner] = b2 * xo ** p2
    return out


def profile_share(x, mixing=MIXING):
    """The part of the integral of V (eq. 2) between X = 0 and x"""
    a, p1, p2, b1, b2, total = profile_constants(mixing)
    x = np.maximum(np.asarray(x, np.float64), 0.0)
    inner = np.minimum(x, 1.0)
    outer = np.maximum(x, 1.0)
    # the powers only where the base is not 1 (1 ** y is exactly 1)
    t1 = np.ones(x.shape)
    t3 = np.ones(x.shape)
    m = inner < 1.0
    t1[m] = inner[m] ** (p1 + 1.0)
    m = outer > 1.0
    t3[m] = outer[m] ** (p2 + 1.0)
    out = a * inner ** 2 / 2.0 + b1 * t1 / (p1 + 1.0)
    out += b2 * (t3 - 1.0) / (p2 + 1.0)
    return out / total


def transport_factor(coefficient=COEFFICIENT, breaker_index=BREAKER_INDEX):
    """Q / (H_sb^(5/2) sin 2 theta_b) of eq. 5, solid volume (m3/s)"""
    return coefficient * RHO * math.sqrt(G) / (
        16.0 * math.sqrt(breaker_index) * (RHO_S - RHO))


def breaker_height(power, breaker_index=BREAKER_INDEX):
    """H_sb (m) of the waves that bring the power (W per m of crest) to the
    breaker line"""
    return (16.0 * np.maximum(power, 0.0) * math.sqrt(breaker_index) /
            (RHO * G ** 1.5)) ** 0.4


# ---------------------------------------------------------------------------
# The waves of the run

@njit
def _breaking_waves(order, rank, arrive, sx, sy, c, broke, power, dx, dy,
                    speed):
    """The waves at the start of the surf zone, carried to the breaking
    cells along the rays of the wave model: power (W/m of crest), direction
    (dx, dy) and speed. Cells that do not break read their own"""
    nx, ny = arrive.shape
    for o in order:
        ix, iy = o % nx, o // nx
        if rank[ix, iy] < 0:
            continue
        power[ix, iy] = arrive[ix, iy]
        dx[ix, iy] = sx[ix, iy]
        dy[ix, iy] = sy[ix, iy]
        speed[ix, iy] = c[ix, iy]
        if not broke[ix, iy]:
            continue
        total = f = ux = uy = v = 0.0
        for k in range(4):
            jx, jy = ix - _FX[k], iy - _FY[k]
            if not (0 <= jx < nx and 0 <= jy < ny) or rank[jx, jy] < 0 or \
                    not power[jx, jy] > 0:
                continue
            a = _share(rank, sx, sy, jx, jy, _FX[k], _FY[k])
            if not a > 0:
                continue
            w = 0.0
            for m in range(4):
                w += _share(rank, sx, sy, jx, jy, _FX[m], _FY[m])
            x = arrive[jx, jy] * a / w
            total += x
            f += x * power[jx, jy]
            ux += x * dx[jx, jy]
            uy += x * dy[jx, jy]
            v += x * speed[jx, jy]
        if total > 0:
            n = math.sqrt(ux * ux + uy * uy)
            if n > 0:
                power[ix, iy] = f / total
                dx[ix, iy] = ux / n
                dy[ix, iy] = uy / n
                speed[ix, iy] = v / total


def breaking_waves(wave, c, share):
    """One source of a wave model (spend_power or wave_front_source) as
    (share of the time, power, dx, dy, speed) at the breaking cells; c: its
    wave speed. broke: a flag or a share of breaking waves"""
    t = wave['time']
    shape = t.shape
    order = np.argsort(t.T, axis=None, kind='stable')
    rank = np.full(shape, -1, np.int64)
    n = 0
    flat = t.T.ravel()
    for o in order:
        if flat[o] < 1e299:
            rank[o % shape[0], o // shape[0]] = n
            n += 1
    broke = wave['broke'] if 'broke' in wave else wave['broken'] >= BROKEN
    power, dx, dy, speed = (np.zeros(shape) for _ in range(4))
    _breaking_waves(order, rank, wave['arrive'], wave['sx'], wave['sy'],
                    np.ascontiguousarray(c, np.float64),
                    np.ascontiguousarray(broke, np.bool_), power, dx, dy,
                    speed)
    return float(share), power, dx, dy, speed


def run_waves(top, strata, cellside, sealev, time, cfg, diameters):
    """The waves of all sources of the run over the surface top, as
    breaking_waves() gives them, one per source"""
    out = []
    wf = cfg.wave_fronts
    depth = float(sealev) - np.asarray(top, np.float64)
    depth[depth < FILM] = 0.0
    if wf.transport == 'average':
        n = strata.ncopy
        rough = None if cfg.roughness is None else \
            np.repeat(np.asarray(cfg.roughness, np.float64), n)
        ks = median_roughness(strata, diameters, cfg.mixing_depth, rough)
        for g in cfg.waves:
            src = np.asarray(g.sources, np.float64)
            if not float(g.factor) > 0 or src.ndim != 2:
                continue
            size = float(g.factor) * float(g.time_curve(time, 1.0))
            for azimuth, amplitude, period in src.T:
                hs = 2.0 * amplitude * size
                if not hs > 0:
                    continue
                w = spend_power(top, cellside, sealev, azimuth, hs, period,
                                ks)
                if 'time' in w:
                    c = celerities(depth, period)[1]
                    out.append(breaking_waves(w, c, 1.0))
        return out
    for s in wave_sources(top, cellside, sealev, time, cfg.waves, wf):
        if 'arrive' in s.waves:
            out.append(breaking_waves(s.waves, s.waves['celerity'], s.factor))
    return out


# ---------------------------------------------------------------------------
# Contours and fluxes

@njit
def _binomial(z, passes):
    """passes of (1, 2, 1) / 4 along x, then along y, a neighbour outside the
    grid having the value of the edge cell"""
    nx, ny = z.shape
    a = z.copy()
    b = np.empty((nx, ny))
    for _ in range(passes):
        for i in range(nx):
            lo, hi = max(i - 1, 0), min(i + 1, nx - 1)
            for j in range(ny):
                b[i, j] = 0.5 * a[i, j] + 0.25 * (a[lo, j] + a[hi, j])
        for i in range(nx):
            for j in range(ny):
                lo, hi = max(j - 1, 0), min(j + 1, ny - 1)
                a[i, j] = 0.5 * b[i, j] + 0.25 * (b[i, lo] + b[i, hi])
    return a


@njit
def _slopes(z, passes, d):
    """(sx, sy, gx, gy): the slope along x and y of z smoothed by passes of
    _binomial(): sx[i, j] between the cells i and i + 1 along x, sy likewise
    along y; gx, gy in the cells, as np.gradient gives them"""
    nx, ny = z.shape
    z = _binomial(z, passes)
    sx = np.empty((nx - 1, ny))
    sy = np.empty((nx, ny - 1))
    for i in range(nx - 1):
        for j in range(ny):
            sx[i, j] = (z[i + 1, j] - z[i, j]) / d
    for i in range(nx):
        for j in range(ny - 1):
            sy[i, j] = (z[i, j + 1] - z[i, j]) / d
    gx = np.zeros((nx, ny))
    gy = np.zeros((nx, ny))
    for i in range(nx):
        for j in range(ny):
            if nx > 1:
                gx[i, j] = 0.5 * (sx[max(i - 1, 0), j] +
                                  sx[min(i, nx - 2), j])
            if ny > 1:
                gy[i, j] = 0.5 * (sy[i, max(j - 1, 0)] +
                                  sy[i, min(j, ny - 2)])
    return sx, sy, gx, gy


def smoothing_passes(cellside, length=None):
    """Passes of the binomial stencil (1, 2, 1) / 4 along x and y whose
    standard deviation is length (m)"""
    length = SMOOTHING if length is None else length
    return int(round(2.0 * (length / float(cellside)) ** 2))


def contours(top, cellside, length=None):
    """(slope, mx, my): slope of the smoothed sea floor and the unit vector
    that points up it, towards the shore"""
    gx, gy = _slopes(np.ascontiguousarray(top, np.float64),
                     smoothing_passes(cellside, length), float(cellside))[2:]
    s = np.hypot(gx, gy)
    on = s >= LEAST_SLOPE
    with np.errstate(divide='ignore', invalid='ignore'):
        mx = np.where(on, gx / s, 0.0)
        my = np.where(on, gy / s, 0.0)
    return np.where(on, s, 0.0), mx, my

def _shore(dry):
    """Cells with a dry neighbour along x or y"""
    p = np.pad(dry, 1, mode='constant', constant_values=False)
    return p[:-2, 1:-1] | p[2:, 1:-1] | p[1:-1, :-2] | p[1:-1, 2:]


@njit
def _breakers(idx, power, dx, dy, speed, mx, my, sg, rg, gamma, hs, hb,
              sine, theta):
    """For the cells idx (flat): H_sb, h_b, sin theta_b and theta_b as
    longshore() computes them (the same operations in the same order)"""
    for k in range(idx.size):
        i = idx[k]
        x = (16.0 * max(power[i], 0.0) * sg / rg) ** 0.4
        hs[k] = x
        hb[k] = x / gamma
        y = dx[i] * -my[i] + dy[i] * mx[i]
        y = y * math.sqrt(G * hb[k]) / speed[i]
        y = min(max(y, -1.0), 1.0)
        sine[k] = y
        theta[k] = math.asin(y)


@njit
def _profile1(x, a, p1, p2, b1, b2):
    """profile() of one value"""
    x = max(x, 0.0)
    if x < 1.0:
        return a * x + b1 * x ** p1
    return b2 * x ** p2


@njit
def _share1(x, a, e1, e2, b1, b2, total):
    """profile_share() of one value; e1, e2 = p1 + 1, p2 + 1"""
    x = max(x, 0.0)
    inner = min(x, 1.0)
    outer = max(x, 1.0)
    out = a * (inner * inner) / 2.0 + b1 * inner ** e1 / e1
    out = out + b2 * (outer ** e2 - 1.0) / e2
    return out / total


@njit
def _drift(idx, hs, hb, sine, sin2, depth, s, first, mx, my, share, kq, k_v,
           d, whole, a, p1, p2, b1, b2, total, qx, qy, vx, vy):
    """The rest of the loop of longshore() over the cells idx (flat), adding
    to qx, qy, vx and vy"""
    e1, e2 = p1 + 1.0, p2 + 1.0
    for k in range(idx.size):
        i = idx[k]
        h5 = hs[k] ** 2.5
        big = kq * h5 * sin2[k]
        h, sl, b = depth[i], s[i], hb[k]
        if first[i]:
            top_side = max(h - sl * d, 0.0)
        else:
            top_side = max(h - 0.5 * sl * d, 0.5 * h)
        lo = top_side / b
        hi = (h + 0.5 * sl * d) / b
        part = 0.0
        if lo < REACH:
            part = _share1(min(hi, REACH), a, e1, e2, b1, b2, total) - \
                _share1(lo, a, e1, e2, b1, b2, total)
        part = part / whole
        q = share * big * part / d
        v = share * (k_v * math.sqrt(G * b) * sl * sine[k]) * \
            _profile1(h / b, a, p1, p2, b1, b2)
        tx, ty = -my[i], mx[i]
        qx[i] = qx[i] + q * tx
        qy[i] = qy[i] + q * ty
        vx[i] = vx[i] + v * tx
        vy[i] = vy[i] + v * ty


def longshore(top, cellside, sealev, fields, cfg):
    """(qx, qy, vx, vy): the solid sand flux (m2/s) and the current (m/s),
    means over the time, of the cells for the breaking waves fields. The bed
    moves by the fluxes between the cells, Drift"""
    c = cfg.wave_currents
    d = float(cellside)
    depth = float(sealev) - np.asarray(top, np.float64)
    wet = depth >= FILM
    qx, qy, vx, vy = (np.zeros(depth.shape) for _ in range(4))
    if not fields:
        return qx, qy, vx, vy
    s, mx, my = contours(top, d)
    first = wet & _shore(~wet)
    gamma, P = float(c.breaker_index), float(c.mixing)
    kq = transport_factor(float(c.transport_coefficient), gamma)
    a, p1, p2, b1, b2, area = profile_constants(P)  # area: the integral of V
    whole = float(profile_share(REACH, P))
    # the scalars of breaker_height() and breaker_velocity()
    sg, rg = math.sqrt(gamma), RHO * G ** 1.5
    k_v = 5.0 * math.pi / 8.0 * ALPHA / float(c.drag)
    flat = [np.ascontiguousarray(x, np.float64).ravel() for x in
            (depth, s, mx, my)]
    out = [x.ravel() for x in (qx, qy, vx, vy)]
    first_flat = np.ascontiguousarray(first).ravel()
    for share, power, dx, dy, speed in fields:
        on = wet & (s > 0) & (power > 0) & (speed > 0) & (dx * mx + dy * my > 0)
        if not on.any():
            continue
        idx = np.flatnonzero(on)
        hs, hb, sine, theta = (np.empty(idx.size) for _ in range(4))
        _breakers(idx, *(np.ascontiguousarray(x, np.float64).ravel()
                         for x in (power, dx, dy, speed)),
                  flat[2], flat[3], sg, rg, gamma, hs, hb, sine, theta)
        # sin and cos by numpy, whose sin can differ in the last bit from
        # the one numba calls
        sin2 = np.sin(2.0 * theta)
        _drift(idx, hs, hb, sine, sin2, flat[0], flat[1], first_flat,
               flat[2], flat[3], float(share), kq, k_v, d, whole, a, p1, p2,
               b1, b2, area, *out)
    return qx, qy, vx, vy


@njit
def _part(h, sl, b, d, first, a, e1, e2, p1, p2, b1, b2, area, whole):
    """(P, dP/dh, dP/ds): the part of the drift in a cell of depth h on a
    slope sl, for the breaker depth b, and its derivatives"""
    half = 0.5 * sl * d
    hi = (h + half) / b
    vhi = 0.0
    if hi < REACH:
        vhi = _profile1(hi, a, p1, p2, b1, b2)
    else:
        hi = REACH
    by_h, by_s = 1.0, -0.5 * d
    if first:
        lo, by_s = max(h - 2.0 * half, 0.0) / b, -d
    elif h - half > 0.5 * h:
        lo = (h - half) / b
    else:
        lo, by_h, by_s = 0.5 * h / b, 0.5, 0.0
    vlo = 0.0
    if lo >= REACH:
        return 0.0, 0.0, 0.0
    if lo > 0.0:
        vlo = _profile1(lo, a, p1, p2, b1, b2)
    part = _share1(hi, a, e1, e2, b1, b2, area)
    if lo > 0.0:
        part -= _share1(lo, a, e1, e2, b1, b2, area)
    f = 1.0 / (b * area * whole)
    return (part / whole, f * (vhi - by_h * vlo),
            f * (0.5 * d * vhi - by_s * vlo))


@njit
def _godunov(w, hl, hr, sl, b, d, first, k):
    """(f, df/dhl, df/dhr, df/ds) for the flux w P(h) through a face between
    the depths hl and hr on its two sides, w > 0 from the first to the
    second: the flux of Godunov (1959) for the bed z = -h, the least of w P
    between the two if the bed rises in the direction of the face, the most
    if it falls"""
    pl, dl, sl_l = _part(hl, sl, b, d, first, *k)
    if hl == hr:  # by the direction in which bed waves run
        if w * dl <= 0.0:
            return w * pl, w * dl, 0.0, w * sl_l
        return w * pl, 0.0, w * dl, w * sl_l
    pr, dr, sl_r = _part(hr, sl, b, d, first, *k)
    least = (hl > hr) == (w > 0.0)  # of P
    if not least:
        # P rises with the depth and falls again: the most may lie between
        lo, hi, dlo, dhi = (hl, hr, dl, dr) if hl < hr else (hr, hl, dr, dl)
        if dlo > 0.0 and dhi < 0.0:
            p = s = 0.0
            for _ in range(12):
                mid = 0.5 * (lo + hi)
                p, dm, s = _part(mid, sl, b, d, first, *k)
                if dm > 0.0:
                    lo = mid
                else:
                    hi = mid
            if p >= pl and p >= pr:
                return w * p, 0.0, 0.0, w * s
    if (pl <= pr) == least:
        return w * pl, w * dl, 0.0, w * sl_l
    return w * pr, 0.0, w * dr, w * sl_r


@njit
def _term(out, half, hl, hr, gx, gy, power, dx, dy, speed, share, axis, first,
          turn, d, sg, rg, gamma, kq, k):
    """Adds to out the flux (m2/s, solid) through a face across axis, for the
    waves of one cell, and its derivatives by hl, hr, gx and gy, the slope of
    the smoothed bed at the face. half: the weight of the cell. turn: 0, or
    the direction (+-1) along axis into which the flux along the other axis
    is turned. Returns the rate (m2/s) at which bends of the shore grow for
    want of diffusion, 0 up to a breaker angle of 45 degrees"""
    sl = math.sqrt(gx * gx + gy * gy)
    if not (sl >= LEAST_SLOPE and power > 0.0 and speed > 0.0):
        return 0.0
    mx, my = gx / sl, gy / sl
    ahead = dx * mx + dy * my
    if not ahead > 0.0:
        return 0.0
    hs = (16.0 * power * sg / rg) ** 0.4
    b = hs / gamma
    r = math.sqrt(G * b) / speed
    sine = r * (dy * mx - dx * my)
    if not abs(sine) < 1.0:
        return 0.0
    cosine = math.sqrt(1.0 - sine * sine)
    big = half * share * kq * hs * hs * math.sqrt(hs) / d
    q = big * 2.0 * sine * cosine
    # by the angle of the slope: d sine = -r ahead
    q_a = -big * 2.0 * (1.0 - 2.0 * sine * sine) * r * ahead / \
        max(cosine, LEAST_COSINE)
    tx, ty = -my, mx
    if turn == 0:
        t = tx if axis == 0 else ty
    else:  # the other component, its size now along axis
        t = ty if axis == 0 else tx
        if out[5] < 0.0:
            t = -t
        t = turn * t
    w = q * t
    f, fl, fr, fs = _godunov(w, hl, hr, sl, b, d, first, k)
    out[0] += f
    out[1] += fl
    out[2] += fr
    # by the slope only what evens the bed out: see "Sub-steps"
    if w != 0.0:
        part, part_s = f / w, fs / w
    else:
        part, _, part_s = _part(0.5 * (hl + hr), sl, b, d, first, *k)
    f_a = part * min(q_a, 0.0) * t / sl
    even = 0.5 * abs(q * (part / sl - part_s)) + part * max(q_a, 0.0) / sl
    out[3] += f_a * tx - (even if axis == 0 else 0.0)
    out[4] += f_a * ty - (even if axis == 1 else 0.0)
    return max(q_a, 0.0) * abs(f / w) / sl if w != 0.0 else 0.0


@njit
def _own(out, side, mine, other, ix, iy, part, gx, gy, fields, shares, axis,
         first, turn, d, sg, rg, gamma, kq, k):
    """_term() of all sources for the waves and the slope of one cell, through
    its face side (0: the lower one along axis, 1: the upper), between its
    depth mine and the depth other beyond the face"""
    hl, hr = (mine, other) if side == 1 else (other, mine)
    for s in range(fields.shape[0]):
        _term(out, part, hl, hr, gx[ix, iy], gy[ix, iy], fields[s, 0, ix, iy],
              fields[s, 1, ix, iy], fields[s, 2, ix, iy],
              fields[s, 3, ix, iy], shares[s], axis, first[ix, iy], turn, d,
              sg, rg, gamma, kq, k)


@njit
def _face_fluxes(h, h0, sx, sy, gx, gy, first, fields, shares, closed, d, sg,
                 rg, gamma, kq, k, sends, fx, fy, jx, jy):
    """The solid flux (m2/s) at full cover through the faces of the cells:
    fx[i, j] between the cells i - 1 and i along x, fy likewise along y; jx
    and jy: its derivatives by the depths on the two sides and by the slope
    of the smoothed bed along x and y. h: depth, h0: at the start; sx, sy, gx,
    gy: _slopes() of the bed. fields[s]: power, dx, dy, speed of the source s.
    Returns the largest rate of _term(), times sends of the cells"""
    nx, ny = h.shape
    ns = fields.shape[0]
    out = np.zeros(6)
    grow = 0.0
    fx[:] = 0.0
    fy[:] = 0.0
    jx[:] = 0.0
    jy[:] = 0.0
    for axis in range(2):
        f = fx if axis == 0 else fy
        jac = jx if axis == 0 else jy
        for i in range(f.shape[0]):
            for j in range(f.shape[1]):
                li, lj = (i - 1, j) if axis == 0 else (i, j - 1)
                if li < 0 or lj < 0 or i == nx or j == ny:
                    continue
                if not (h[li, lj] >= FILM and h[i, j] >= FILM):
                    continue
                some = False
                for s in range(ns):
                    some = some or fields[s, 0, li, lj] > 0.0 or \
                        fields[s, 0, i, j] > 0.0
                if not some:
                    continue
                if axis == 0:
                    ga = sx[li, lj]
                    gb = 0.5 * (gy[li, lj] + gy[i, j])
                    hl = h[li, lj] - 0.5 * d * gx[li, lj]
                    hr = h[i, j] + 0.5 * d * gx[i, j]
                else:
                    gb = sy[li, lj]
                    ga = 0.5 * (gx[li, lj] + gx[i, j])
                    hl = h[li, lj] - 0.5 * d * gy[li, lj]
                    hr = h[i, j] + 0.5 * d * gy[i, j]
                hl, hr = max(hl, 0.0), max(hr, 0.0)
                out[:] = 0.0
                r = 0.0
                for s in range(ns):
                    for ci, cj in ((li, lj), (i, j)):
                        w = fields[s, :, ci, cj]
                        r += _term(out, 0.5, hl, hr, ga, gb, w[0], w[1], w[2],
                                   w[3], shares[s], axis, first[ci, cj], 0, d,
                                   sg, rg, gamma, kq, k)
                grow = max(grow, r * max(sends[li, lj], sends[i, j]))
                f[i, j] = out[0]
                jac[i, j, :] = out[1:5]
    # Edges and land. Over an open edge the drift goes on to a shore that is
    # that of the edge cell with its bed at the start (h0), or comes from it;
    # what would go to land or over a closed edge turns the other way along
    # the grid
    shut = np.zeros((2, 2), np.bool_)
    n = (nx, ny)
    for ix in range(nx):
        for iy in range(ny):
            here = h[ix, iy]
            at = (ix, iy)
            if not here >= FILM:
                continue
            at_edge = ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1
            if not (at_edge or first[ix, iy]):
                continue
            for axis in range(2):
                for side in range(2):
                    to = at[axis] + 2 * side - 1
                    if to < 0 or to >= n[axis]:
                        shut[axis, side] = closed[2 * axis + side]
                        if closed[2 * axis + side]:
                            continue
                        e = (ix + side, iy) if axis == 0 else (ix, iy + side)
                        out[:] = 0.0
                        _own(out, side, here, h0[ix, iy], ix, iy, 1.0, gx, gy,
                             fields, shares, axis, first, 0, d, sg, rg,
                             gamma, kq, k)
                        f = fx if axis == 0 else fy
                        jac = jx if axis == 0 else jy
                        f[e] = out[0]
                        for m in range(4):
                            jac[e[0], e[1], m] = out[1 + m]
                    elif axis == 0:
                        shut[axis, side] = not h[to, iy] >= FILM
                    else:
                        shut[axis, side] = not h[ix, to] >= FILM
            for axis in range(2):
                if not (shut[axis, 0] or shut[axis, 1]):
                    continue
                out[:] = 0.0
                _own(out, 0, here, here, ix, iy, 1.0, gx, gy, fields, shares,
                     axis, first, 0, d, sg, rg, gamma, kq, k)
                q = out[0]
                if q == 0.0 or not shut[axis, 1 if q > 0.0 else 0]:
                    continue
                o = 1 - axis
                f = fx if o == 0 else fy
                jac = jx if o == 0 else jy
                a, b = (ix, iy), ((ix + 1, iy) if o == 0 else (ix, iy + 1))
                up = max(f[b], 0.0) if not shut[o, 1] else 0.0
                down = max(-f[a], 0.0) if not shut[o, 0] else 0.0
                if not up + down > 0.0:
                    continue
                for side in range(2):
                    part = (up if side == 1 else down) / (up + down)
                    if not part > 0.0:
                        continue
                    turn = 2 * side - 1
                    # out through one face; if the other is an open edge, a
                    # shore outside like this one turns its drift too
                    for face in range(2):
                        to = at[o] + 2 * face - 1
                        edge = to < 0 or to >= n[o]
                        if face != side and (not edge or shut[o, face]):
                            continue
                        mine, other = here, h0[ix, iy]
                        if not edge:
                            g = gx if o == 0 else gy
                            t = (to, iy) if o == 0 else (ix, to)
                            mine = max(here - 0.5 * d * turn * g[ix, iy], 0.0)
                            other = max(h[t] + 0.5 * d * turn * g[t], 0.0)
                        out[:] = 0.0
                        out[5] = q
                        _own(out, face, mine, other, ix, iy, part, gx, gy,
                             fields, shares, o, first, turn, d, sg, rg, gamma,
                             kq, k)
                        e = b if face == 1 else a
                        f[e] += out[0]
                        for m in range(4):
                            jac[e[0], e[1], m] += out[1 + m]
                        if edge:
                            continue
                        # and from there round the corner of the land
                        ahead = 1 if q > 0.0 else -1
                        t = (to, iy) if o == 0 else (ix, to)
                        c = (t[0] + ahead, t[1]) if axis == 0 else \
                            (t[0], t[1] + ahead)
                        if not (0 <= c[0] < nx and 0 <= c[1] < ny) or \
                                not h[c] >= FILM:
                            continue
                        g = gx if axis == 0 else gy
                        out[:] = 0.0
                        _own(out, 1 if ahead > 0 else 0,
                             max(h[t] - 0.5 * d * ahead * g[t], 0.0),
                             max(h[c] + 0.5 * d * ahead * g[c], 0.0), ix, iy,
                             part, gx, gy, fields, shares, axis, first, 0, d,
                             sg, rg, gamma, kq, k)
                        e = c if ahead > 0 else t
                        f2 = fx if axis == 0 else fy
                        jac2 = jx if axis == 0 else jy
                        f2[e] += out[0]
                        for m in range(4):
                            jac2[e[0], e[1], m] += out[1 + m]
    return grow


@njit
def _more(jx, jy, v, passes, d, fx, fy):
    """Into fx and fy: the change of the fluxes of _face_fluxes() for the
    rise v of the bed"""
    nx, ny = v.shape
    sx, sy, cx, cy = _slopes(v, passes, d)
    for i in range(nx + 1):
        for j in range(ny):
            p, q, r, s = jx[i, j]
            fx[i, j] = 0.0
            if p == 0.0 and q == 0.0 and r == 0.0 and s == 0.0:
                continue
            a, b = max(i - 1, 0), min(i, nx - 1)
            if a == b:  # an edge: the cell itself
                gx, gy = cx[a, j], cy[a, j]
                fx[i, j] = -(p if i > 0 else q) * v[a, j] + r * gx + s * gy
                continue
            fx[i, j] = q * (0.5 * d * cx[b, j] - v[b, j]) - \
                p * (0.5 * d * cx[a, j] + v[a, j]) + \
                r * sx[a, j] + s * 0.5 * (cy[a, j] + cy[b, j])
    for i in range(nx):
        for j in range(ny + 1):
            p, q, r, s = jy[i, j]
            fy[i, j] = 0.0
            if p == 0.0 and q == 0.0 and r == 0.0 and s == 0.0:
                continue
            a, b = max(j - 1, 0), min(j, ny - 1)
            if a == b:
                gx, gy = cx[i, a], cy[i, a]
                fy[i, j] = -(p if j > 0 else q) * v[i, a] + r * gx + s * gy
                continue
            fy[i, j] = q * (0.5 * d * cy[i, b] - v[i, b]) - \
                p * (0.5 * d * cy[i, a] + v[i, a]) + \
                s * sy[i, a] + r * 0.5 * (cx[i, a] + cx[i, b])


@njit
def _net(fx, fy, full, fac, out):
    """Into out: the rise of the cells for the fluxes fx and fy, each times
    full of the cell that sends it (its bulk volume per solid volume at full
    cover, 0 to 1 / (1 - p)), as _senders() gives it; what comes in over an
    edge has that of the cell it comes to"""
    nx, ny = out.shape
    for i in range(nx):
        for j in range(ny):
            out[i, j] = fac * (fx[i, j] * full[0, i, j] -
                               fx[i + 1, j] * full[0, i + 1, j] +
                               fy[i, j] * full[1, i, j] -
                               fy[i, j + 1] * full[1, i, j + 1])


@njit
def _senders(fx, fy, bulk, enters, full):
    """full[0] and full[1]: bulk (one value per cell) of the cell that sends
    through each face along x and y; enters (one value per cell) where the
    sand comes in over an edge"""
    nx, ny = bulk.shape
    for i in range(nx + 1):
        for j in range(ny):
            a = i - 1 if fx[i, j] > 0.0 else i
            full[0, i, j] = bulk[a, j] if 0 <= a < nx else \
                enters[min(max(a, 0), nx - 1), j]
    for i in range(nx):
        for j in range(ny + 1):
            a = j - 1 if fy[i, j] > 0.0 else j
            full[1, i, j] = bulk[i, a] if 0 <= a < ny else \
                enters[i, min(max(a, 0), ny - 1)]


@njit
def _apply(v, jx, jy, full, fac, passes, d, gx, gy, out):
    """Into out: v - dt times the rate of rise that v causes, v a rise of the
    bed"""
    _more(jx, jy, v, passes, d, gx, gy)
    _net(gx, gy, full, fac, out)
    nx, ny = v.shape
    for i in range(nx):
        for j in range(ny):
            out[i, j] = v[i, j] - out[i, j]


@njit
def _dot(a, b):
    s = 0.0
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            s += a[i, j] * b[i, j]
    return s


@njit
def _implicit(rhs, jx, jy, full, fac, passes, d, gx, gy, tol, most, v):
    """Solves _apply(v) = rhs by BiCGSTAB (van der Vorst 1992) to the largest
    residual tol (m), from the v given. Returns the number of iterations, -1
    if it fails"""
    nx, ny = rhs.shape
    # the diagonal, for a bed that is not smoothed
    w = np.ones((nx, ny))
    for i in range(nx):
        for j in range(ny):
            w[i, j] += fac * (
                max(-jx[i + 1, j, 0], 0.0) * full[0, i + 1, j] +
                max(jx[i, j, 1], 0.0) * full[0, i, j] +
                max(-jy[i, j + 1, 0], 0.0) * full[1, i, j + 1] +
                max(jy[i, j, 1], 0.0) * full[1, i, j])
    q = np.zeros((nx, ny))
    r = rhs.copy()
    if v.any():
        _apply(v, jx, jy, full, fac, passes, d, gx, gy, q)
        r -= q
    if np.abs(r).max() <= tol:
        v += r
        return 0
    r0 = r.copy()
    p = r.copy()
    t = np.zeros((nx, ny))
    rho = _dot(r0, r)
    for it in range(1, most + 1):
        y = p / w
        _apply(y, jx, jy, full, fac, passes, d, gx, gy, q)
        den = _dot(r0, q)
        if den == 0.0:
            return -1
        alpha = rho / den
        for i in range(nx):
            for j in range(ny):
                v[i, j] += alpha * y[i, j]
                r[i, j] -= alpha * q[i, j]
        if np.abs(r).max() <= tol:
            return it
        y = r / w
        _apply(y, jx, jy, full, fac, passes, d, gx, gy, t)
        tt = _dot(t, t)
        if tt == 0.0:
            return -1
        omega = _dot(t, r) / tt
        for i in range(nx):
            for j in range(ny):
                v[i, j] += omega * y[i, j]
                r[i, j] -= omega * t[i, j]
        big = np.abs(r).max()
        if big <= tol:
            return it
        if not big < 1e6 * (np.abs(rhs).max() + tol):
            return -1
        new = _dot(r0, r)
        if omega == 0.0 or rho == 0.0:
            return -1
        beta = new / rho * alpha / omega
        rho = new
        for i in range(nx):
            for j in range(ny):
                p[i, j] = r[i, j] + beta * (p[i, j] - omega * q[i, j])
    return -1


class Drift:
    """The drift between the cells for the waves fields over a bed, and the
    solution of an implicit sub-step"""

    def __init__(self, shape, cellside, cfg, closed, comes=(True,) * 4):
        c = cfg.wave_currents
        nx, ny = self.shape = tuple(shape)
        self.d = float(cellside)
        self.closed = np.asarray(closed, np.bool_)
        self.comes = tuple(comes)  # does the drift come in over the edge
        self.edge = [None] * 4  # the drift over the others, in above 0
        gamma = float(c.breaker_index)
        a, p1, p2, b1, b2, area = profile_constants(float(c.mixing))
        whole = float(profile_share(REACH, float(c.mixing)))
        self.k = (a, p1 + 1.0, p2 + 1.0, p1, p2, b1, b2, area, whole)
        self.const = (math.sqrt(gamma), RHO * G ** 1.5, gamma,
                      transport_factor(float(c.transport_coefficient), gamma))
        self.passes = smoothing_passes(self.d)
        self.fx, self.fy = np.zeros((nx + 1, ny)), np.zeros((nx, ny + 1))
        self.jx, self.jy = np.zeros((nx + 1, ny, 4)), np.zeros((nx, ny + 1, 4))
        self.gx, self.gy = np.zeros((nx + 1, ny)), np.zeros((nx, ny + 1))
        self.full = np.zeros((2, nx + 1, ny + 1))

    def set_waves(self, fields):
        self.shares = np.array([float(f[0]) for f in fields])
        self.waves = np.zeros((len(fields), 4) + self.shape)
        for s, f in enumerate(fields):
            for m in range(4):
                self.waves[s, m] = f[1 + m]

    def start(self, top, sealev):
        """The shore beyond the open edges is that of the bed top"""
        self.h0 = float(sealev) - np.asarray(top, np.float64)

    def fluxes(self, top, sealev, sends):
        """fx and fy (m2/s, solid, at full cover) over the bed top. sends:
        bulk volume each cell sends per solid volume at full cover"""
        h = float(sealev) - top
        wet = h >= FILM
        self.grow = _face_fluxes(
            h, self.h0, *_slopes(top, self.passes, self.d),
            wet & _shore(~wet), self.waves, self.shares, self.closed, self.d,
            *self.const, self.k, sends, self.fx, self.fy, self.jx, self.jy)
        for i, comes in enumerate(self.comes):
            if comes:
                continue
            f, sign = _edge_of(self.fx, self.fy, i)
            self.edge[i] = f * sign
            into = f * sign > 0.0
            f[into] = 0.0
            _edge_of(self.jx, self.jy, i)[0][into] = 0.0
        return self.fx, self.fy

    def _sum(self):
        """The fluxes at the end of the sub-step; an edge that lets nothing in
        does not do so either where its outflow ends"""
        fx, fy = self.fx + self.gx, self.fy + self.gy
        for i, comes in enumerate(self.comes):
            if not comes:
                f, sign = _edge_of(fx, fy, i)
                f[f * sign > 0.0] = 0.0
        return fx, fy

    def longest(self):
        """The longest sub-step (s) that follows the growth of bends of the
        shore under waves at more than 45 degrees"""
        n = self.passes
        gain = 4.0 / (n + 1) * (n / (n + 1)) ** n  # of the smoothed slope
        rate = self.grow * gain / self.d ** 2
        return GROWTH / rate if rate > 0 else math.inf

    def better(self, dt, rise, order, come, answer):
        """As step(), after _carry() has given rise for the fluxes that
        step() or better() returned"""
        fac = dt / self.d
        qx, qy = (x * fac for x in self._sum())
        if _correct(self.v, rise, order, qx, qy, come, answer, self.jx,
                    self.jy, fac, self.passes, self.d, TOLERANCE,
                    MOST_ITERATIONS) < 0:
            return None
        _more(self.jx, self.jy, self.v, self.passes, self.d, self.gx, self.gy)
        return self._sum()

    def step(self, dt, bulk, enters, given=None):
        """The fluxes at the end of a sub-step dt, linear in the change of
        the bed; None if the solution fails. bulk: bulk volume sent by each
        cell per solid volume at full cover, enters: that comes to it over
        the edges, given: rise (m) by the supply over the edges"""
        fac = dt / self.d
        _senders(self.fx, self.fy, bulk, enters, self.full)
        rhs = np.zeros(bulk.shape)
        v = np.zeros(bulk.shape)
        _net(self.fx, self.fy, self.full, fac, rhs)
        if given is not None:
            rhs += given
        n = _implicit(rhs, self.jx, self.jy, self.full, fac, self.passes,
                      self.d, self.gx, self.gy, TOLERANCE, MOST_ITERATIONS,
                      v)
        if n < 0:
            return None
        self.v = v
        _more(self.jx, self.jy, v, self.passes, self.d, self.gx, self.gy)
        return self._sum()


# ---------------------------------------------------------------------------
# The bed

@njit
def _sent(fx, fy, ix, iy, k):
    """What a cell sends to its neighbour k (east, west, north, south)"""
    if k == 0:
        return max(fx[ix + 1, iy], 0.0)
    if k == 1:
        return max(-fx[ix, iy], 0.0)
    if k == 2:
        return max(fy[ix, iy + 1], 0.0)
    return max(-fy[ix, iy], 0.0)


def _edge_of(fx, fy, i):
    """The faces of the edge i (west, east, south, north), and the sign of
    what comes in through them"""
    return (fx[0], 1.0) if i == 0 else (fx[-1], -1.0) if i == 1 else \
        (fy[:, 0], 1.0) if i == 2 else (fy[:, -1], -1.0)


def _cells_of(a, i):
    """The cells of a map at the edge i"""
    return a[0] if i == 0 else a[-1] if i == 1 else a[:, 0] if i == 2 else \
        a[:, -1]


def _supply(edge, rates, shape):
    """Volume (m3/s) of each sediment that enters each cell (ix, iy), and is
    every supply entering: rates[i] over the edge i, or None, by the drift
    edge[i] there (Edges, above); None if there is none"""
    out, enters = None, [False] * 4
    for i, rate in enumerate(rates):
        if rate is None or edge[i] is None:
            continue
        part = np.maximum(edge[i], 0.0)
        if not part.any():
            part = np.abs(edge[i])
        total = part.sum()
        if not total > 0.0:
            continue
        if out is None:
            out = np.zeros(shape + (len(rate),))
        _cells_of(out, i)[...] += (part / total)[:, None] * rate
        enters[i] = True
    return out, enters


def _leaves(fx, fy):
    """What each cell sends through its faces"""
    return np.maximum(fx[1:], 0.0) + np.maximum(-fx[:-1], 0.0) + \
        np.maximum(fy[:, 1:], 0.0) + np.maximum(-fy[:, :-1], 0.0)


def _enters(fx, fy):
    """What comes to each cell over the edges of the grid"""
    q = np.zeros((fy.shape[0], fx.shape[1]))
    q[0] += np.maximum(fx[0], 0.0)
    q[-1] += np.maximum(-fx[-1], 0.0)
    q[:, 0] += np.maximum(fy[:, 0], 0.0)
    q[:, -1] += np.maximum(-fy[:, -1], 0.0)
    return q


@njit
def _order(fx, fy):
    """The cells (ix * ny + iy) each after the cells that send to it through
    the faces, as far as the flow has no loops"""
    nx, ny = fy.shape[0], fx.shape[1]
    n = nx * ny
    left = np.zeros(n, np.int64)
    for ix in range(nx):
        for iy in range(ny):
            left[ix * ny + iy] = int(ix > 0 and fx[ix, iy] > 0) + \
                int(ix < nx - 1 and fx[ix + 1, iy] < 0) + \
                int(iy > 0 and fy[ix, iy] > 0) + \
                int(iy < ny - 1 and fy[ix, iy + 1] < 0)
    order = np.zeros(n, np.int64)
    done = np.zeros(n, np.bool_)
    head = tail = 0
    for o in range(n):
        if left[o] == 0:
            order[tail] = o
            done[o] = True
            tail += 1
    start = 0
    while tail < n or head < tail:
        if head == tail:  # a loop: go on from its first cell
            while done[start]:
                start += 1
            order[tail] = start
            done[start] = True
            tail += 1
        o = order[head]
        head += 1
        ix, iy = o // ny, o % ny
        for k in range(4):
            if not _sent(fx, fy, ix, iy, k) > 0:
                continue
            jx, jy = ix + _FX[k], iy + _FY[k]
            if 0 <= jx < nx and 0 <= jy < ny:
                j = jx * ny + jy
                left[j] -= 1
                if left[j] == 0 and not done[j]:
                    order[tail] = j
                    done[j] = True
                    tail += 1
    return order


@njit
def _all_sent(lay, n, rock, depth, amount, g, room, share):
    """The thickness a cell sends in all (_balance)"""
    _, _, _, worn, _ = _balance(lay, n, rock, depth, amount, g, room, share,
                                math.inf)
    x = 0.0
    for i in range(g.shape[0]):
        if g[i] > 0:
            x += share[i] * g[i] + worn * rock[i]
    return x


@njit
def _answer(lay, n, rock, depth, mix, inflow, arrived, g, bulk, tot, room,
            amount, share, more, out):
    """Into out[1] and out[2]: the derivatives of what a cell sends by what
    comes to it (as it is, or sand if nothing does) and by tot, what it could
    send at full cover (one-sided differences)"""
    nsed = g.shape[0]
    for i in range(nsed):
        amount[i] = mix[i] + inflow[i]
    x = _all_sent(lay, n, rock, depth, amount, g, room, share)
    step = DIFFERENCE * (depth + arrived)
    whole = 0.0
    for i in range(nsed):
        whole += bulk[i]
    for i in range(nsed):
        part = inflow[i] / arrived if arrived > 0 else bulk[i] / whole
        amount[i] = mix[i] + inflow[i] + step * part
    out[1] = (_all_sent(lay, n, rock, depth, amount, g, room, share) - x) / \
        step
    for i in range(nsed):
        amount[i] = mix[i] + inflow[i]
        more[i] = g[i] * (1.0 + DIFFERENCE)
    out[2] = (_all_sent(lay, n, rock, depth, amount, more, room, share) -
              x) / (tot * DIFFERENCE)


@njit
def _round_cells(order, place, fx, fy):
    """The cells that anything going round a loop of the flow can reach, and
    of the others those that send to them: (cells, in their order, and which
    of them it can reach)"""
    nx, ny = place.shape
    reach = np.zeros((nx, ny), np.bool_)
    todo = np.zeros(nx * ny, np.int64)
    m = 0
    for turn in range(2):  # what comes after its turn, then all below it
        head = 0
        while head < (nx * ny if turn == 0 else m):
            o = head if turn == 0 else todo[head]
            head += 1
            ix, iy = o // ny, o % ny
            for k in range(4):
                if not _sent(fx, fy, ix, iy, k) > 0:
                    continue
                jx, jy = ix + _FX[k], iy + _FY[k]
                if not (0 <= jx < nx and 0 <= jy < ny) or reach[jx, jy]:
                    continue
                if turn == 1 or not place[jx, jy] > place[ix, iy]:
                    reach[jx, jy] = True
                    todo[m] = jx * ny + jy
                    m += 1
    cells = np.zeros(nx * ny, np.int64)
    n = 0
    if m > 0:
        for o in order:
            ix, iy = o // ny, o % ny
            some = reach[ix, iy]
            for k in range(4):
                jx, jy = ix + _FX[k], iy + _FY[k]
                if not some and _sent(fx, fy, ix, iy, k) > 0 and \
                        0 <= jx < nx and 0 <= jy < ny:
                    some = reach[jx, jy]
            if some:
                cells[n] = o
                n += 1
    return cells[:n], reach


@njit
def _follow(order, place, cells, reach, fx, fy, dx, dy, come, answer, din,
            out):
    """Into out: the change of the rise of the cells (_carry) for the changes
    dx and dy of fx and fy, down the flow and round its loops, FOLLOWED
    times; after the first only for cells and reach of _round_cells(), as
    nothing alters elsewhere"""
    late = np.zeros(out.shape)
    everywhere = np.ones(out.shape, np.bool_)
    out[:] = 0.0
    din[:] = 0.0
    _follow_once(order, place, everywhere, fx, fy, dx, dy, come, answer, late,
                 din, out)
    ny = out.shape[1]
    for _ in range(FOLLOWED - 1):  # as many each time: it must be linear
        if cells.size == 0:
            break
        for o in cells:
            ix, iy = o // ny, o % ny
            if reach[ix, iy]:
                din[ix, iy] = late[ix, iy]
                late[ix, iy] = 0.0
                out[ix, iy] = 0.0
        _follow_once(cells, place, reach, fx, fy, dx, dy, come, answer, late,
                     din, out)


@njit
def _follow_once(order, place, reach, fx, fy, dx, dy, come, answer, late, din,
                 out):
    """_follow() for the cells reach, with din, the change of what comes to
    each cell after its turn; late: what it then is. order: these cells and
    those that send to them"""
    nx, ny = out.shape
    for o in order:
        ix, iy = o // ny, o % ny
        here = reach[ix, iy]
        if here:
            if ix == 0 and fx[0, iy] > 0:
                din[ix, iy] += dx[0, iy] * come[ix, iy]
            if ix == nx - 1 and fx[nx, iy] < 0:
                din[ix, iy] -= dx[nx, iy] * come[ix, iy]
            if iy == 0 and fy[ix, 0] > 0:
                din[ix, iy] += dy[ix, 0] * come[ix, iy]
            if iy == ny - 1 and fy[ix, ny] < 0:
                din[ix, iy] -= dy[ix, ny] * come[ix, iy]
        tot = 0.0
        d_tot = 0.0
        for k in range(4):
            q = _sent(fx, fy, ix, iy, k)
            if q > 0:
                tot += q
                d_tot += _part_of(dx, dy, ix, iy, k)
        if here:
            out[ix, iy] += din[ix, iy]
        if not tot > 0:
            continue
        sent = answer[ix, iy, 0]
        d_sent = answer[ix, iy, 1] * din[ix, iy] + answer[ix, iy, 2] * d_tot
        if here:
            out[ix, iy] -= d_sent
        for k in range(4):
            q = _sent(fx, fy, ix, iy, k)
            if not q > 0:
                continue
            jx, jy = ix + _FX[k], iy + _FY[k]
            if not (0 <= jx < nx and 0 <= jy < ny) or not reach[jx, jy]:
                continue
            x = d_sent * q / tot + sent / tot * (
                _part_of(dx, dy, ix, iy, k) - q / tot * d_tot)
            if place[jx, jy] > place[ix, iy]:
                din[jx, jy] += x
            else:
                late[jx, jy] += x


@njit
def _part_of(fx, fy, ix, iy, k):
    """The flux from a cell to its neighbour k, below 0 if it comes in"""
    if k == 0:
        return fx[ix + 1, iy]
    if k == 1:
        return -fx[ix, iy]
    if k == 2:
        return fy[ix, iy + 1]
    return -fy[ix, iy]


@njit
def _correct(v, rise, order, fx, fy, come, answer, jx, jy, fac, passes, d, tol,
             most):
    """A Newton step for the rise v of the bed for which the drift gives
    rise: v becomes the solution of v = rise + (d rise / d v) dv, by BiCGSTAB
    as _implicit(). Returns the number of iterations, -1 if it fails"""
    nx, ny = v.shape
    place = np.zeros((nx, ny), np.int64)
    for m in range(nx * ny):
        place[order[m] // ny, order[m] % ny] = m
    cells, reach = _round_cells(order, place, fx, fy)
    gx, gy = np.zeros((nx + 1, ny)), np.zeros((nx, ny + 1))
    din = np.zeros((nx, ny))
    w = np.ones((nx, ny))
    for i in range(nx):
        for j in range(ny):
            w[i, j] += fac * answer[i, j, 2] * (
                max(-jx[i + 1, j, 0], 0.0) + max(jx[i, j, 1], 0.0) +
                max(-jy[i, j + 1, 0], 0.0) + max(jy[i, j, 1], 0.0))
    x = np.zeros((nx, ny))
    q = np.zeros((nx, ny))
    t = np.zeros((nx, ny))
    r = rise - v
    first = np.abs(r).max()
    r0 = r.copy()
    p = r.copy()
    rho = _dot(r0, r)
    n = -1
    for it in range(1, most + 1):
        y = p / w
        _more(jx, jy, y, passes, d, gx, gy)
        _follow(order, place, cells, reach, fx, fy, gx * fac, gy * fac, come,
                answer, din, q)
        q = y - q
        den = _dot(r0, q)
        if den == 0.0:
            return -1
        alpha = rho / den
        x += alpha * y
        r -= alpha * q
        if np.abs(r).max() <= tol:
            n = it
            break
        y = r / w
        _more(jx, jy, y, passes, d, gx, gy)
        _follow(order, place, cells, reach, fx, fy, gx * fac, gy * fac, come,
                answer, din, t)
        t = y - t
        tt = _dot(t, t)
        if tt == 0.0:
            return -1
        omega = _dot(t, r) / tt
        x += omega * y
        r -= omega * t
        big = np.abs(r).max()
        if big <= tol:
            n = it
            break
        if not big < 1e6 * (first + tol):
            return -1
        new = _dot(r0, r)
        if omega == 0.0 or rho == 0.0:
            return -1
        beta = new / rho * alpha / omega
        rho = new
        p = r + beta * (p - omega * q)
    if n > 0:
        v += x
    return n


@njit
def _carry(order, fx, fy, bulk, store, n, basement, depth, mix, mixed, share,
           change, got, lost, part_sent, part_in, answer, round_,
           commit, given=None):
    """One sub-step: fx, fy: thickness of solid sand (m) that goes through the
    faces along x and y at full cover; bulk[i]: 1 / (1 - p) of a sand, 0 of
    others. change: the rise of each cell (m); got, lost: thickness of each
    sediment that came in and left over the edges; part_sent: thickness each
    cell sends per thickness of solid sand at full cover, part_in: likewise
    what comes to it over the edges; answer: what a cell sends and its
    derivatives by what comes to it and by what it could send at full cover.
    round_:
    what comes to each cell after its turn, in loops of the flow; without
    commit it is found here, by passes from none on, each with what came so
    in the pass before. given: thickness of each sediment that enters each
    cell (as mix) from the supply over the edges, in got too. Returns the
    thickness moved"""
    if given is None:
        gift = np.zeros((0, 0))
    else:
        gift = given
    if not commit:
        _rounds(order, fx, fy, bulk, store, n, basement, depth, mix, mixed,
                share, change, part_sent, part_in, answer, round_, gift)
        return 0.0
    return _pass(order, fx, fy, bulk, store, n, basement, depth, mix, mixed,
                 share, change, got, lost, part_sent, part_in, round_,
                 np.zeros(round_.shape), gift)


@njit
def _senders_to(place, fx, fy, tot, source, part, before):
    """For each cell c: source[c]: the cells that send to it, by their place
    in the order, -1 where there are no more; part[c]: the fluxes; before[c]:
    how many of them have their turn before it. tot: what each cell sends at
    full cover through all its faces"""
    nx, ny = fy.shape[0], fx.shape[1]
    for iy in range(ny):
        for ix in range(nx):
            c = iy * nx + ix
            for k in range(4):
                tot[c] += _sent(fx, fy, ix, iy, k)
                source[c, k] = -1
            m = 0
            for k in range(4):
                jx, jy = ix + _FX[k], iy + _FY[k]
                if not (0 <= jx < nx and 0 <= jy < ny):
                    continue
                q = _sent(fx, fy, jx, jy, k + 1 - 2 * (k % 2))
                if not q > 0:
                    continue
                r = jy * nx + jx
                before[c] += int(place[r] < place[c])
                a = m
                while a > 0 and place[source[c, a - 1]] > place[r]:
                    source[c, a] = source[c, a - 1]
                    part[c, a] = part[c, a - 1]
                    a -= 1
                source[c, a] = r
                part[c, a] = q
                m += 1


@njit
def _rounds(order, fx, fy, bulk, store, n, basement, depth, mix, mixed, share,
            change, part_sent, part_in, answer, round_, given):
    """_carry() without commit: passes of the cells along the flow until what
    comes to each cell after its turn, round_, alters by less than ROUND.
    After the first pass only the cells take a turn to which something else
    comes than in the pass before; the sums are made in the same order as
    when all do, so the result is the same to the last bit"""
    nx, ny = change.shape
    ncol = nx * ny
    nsed = bulk.shape[0]
    place = np.zeros(ncol, np.int64)
    for m in range(ncol):
        place[(order[m] % ny) * nx + order[m] // ny] = m
    tot = np.zeros(ncol)
    source = np.zeros((ncol, 4), np.int64)
    part = np.zeros((ncol, 4))
    before = np.zeros(ncol, np.int64)
    _senders_to(place, fx, fy, tot, source, part, before)
    over = np.zeros((ncol, nsed))  # comes in over the edges of the grid
    sent = np.zeros((ncol, nsed))
    inflow = np.zeros((ncol, nsed))
    late = np.zeros((ncol, nsed))
    turn = np.ones(ncol, np.bool_)
    alters = np.zeros(ncol, np.bool_)  # what comes after the turn
    which = np.zeros(ncol, np.int64)
    g = np.zeros(nsed)
    amount = np.zeros(nsed)
    room = np.zeros(nsed)
    peek = np.zeros(nsed)
    some = np.zeros(nsed)
    other = np.zeros(nsed)
    part_g = np.zeros(nsed)
    round_[:] = 0.0
    for o in order:
        ix, iy = o // ny, o % ny
        if ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1:
            c = iy * nx + ix
            _over_edges(fx, fy, ix, iy, bulk, store[c], n, basement[c],
                        depth[c], mix[c], mixed[c], peek, g, over[c], part_in)
    for _ in range(MOST_ROUNDS):
        m = 0
        for o in order:
            ix, iy = o // ny, o % ny
            c = iy * nx + ix
            if not turn[c]:
                continue
            turn[c] = False
            arrived = 0.0
            for i in range(nsed):
                x = round_[c, i]
                for a in range(before[c]):
                    r = source[c, a]
                    x += sent[r, i] * part[c, a] / tot[r]
                x += over[c, i]
                if given.shape[0] > 0:
                    x += given[c, i]
                inflow[c, i] = x
                arrived += x
                g[i] = tot[c] * bulk[i]
            if not tot[c] > 0 and not arrived > 0:
                continue
            if not mixed[c]:
                _mixing_layer(store[c], n, depth[c], mix[c], True)
                mixed[c] = True
            if not tot[c] > 0:
                continue
            for i in range(nsed):
                amount[i] = mix[c, i] + inflow[c, i]
            _, _, _, worn, _ = _balance(
                store[c], n, basement[c], depth[c], amount, g, room, share[c],
                math.inf)
            new = False
            for i in range(nsed):
                x = share[c, i] * g[i] + worn * basement[c, i] \
                    if g[i] > 0 else 0.0
                new = new or x != sent[c, i]
                sent[c, i] = x
            if not new:
                continue
            for k in range(4):
                jx, jy = ix + _FX[k], iy + _FY[k]
                if not (_sent(fx, fy, ix, iy, k) > 0 and 0 <= jx < nx and
                        0 <= jy < ny):
                    continue
                r = jy * nx + jx
                if place[r] > place[c]:
                    turn[r] = True
                elif not alters[r]:
                    alters[r] = True
                    which[m] = r
                    m += 1
        off = 0.0
        for a in range(m):
            c = which[a]
            alters[c] = False
            for i in range(nsed):
                x = 0.0
                for b in range(before[c], 4):
                    r = source[c, b]
                    if r >= 0:
                        x += sent[r, i] * part[c, b] / tot[r]
                late[c, i] = x
                off = max(off, abs(x - round_[c, i]))
        if off <= ROUND:
            break
        for a in range(m):
            c = which[a]
            for i in range(nsed):
                if late[c, i] != round_[c, i]:
                    round_[c, i] = late[c, i]
                    turn[c] = True
    answer[:] = 0.0
    for c in range(ncol):
        ix, iy = c % nx, c // nx
        x = 0.0
        for a in range(before[c]):
            r = source[c, a]
            for i in range(nsed):
                x += sent[r, i] * part[c, a] / tot[r]
        for i in range(nsed):
            x += over[c, i]
        if given.shape[0] > 0:
            for i in range(nsed):
                x += given[c, i]
        gone = 0.0
        arrived = 0.0
        for i in range(nsed):
            gone += sent[c, i]
            arrived += inflow[c, i]
            g[i] = tot[c] * bulk[i]
        x += -gone
        for a in range(before[c], 4):
            r = source[c, a]
            if r >= 0:
                for i in range(nsed):
                    x += sent[r, i] * part[c, a] / tot[r]
        change[ix, iy] = x
        if tot[c] > 0:
            _answer(store[c], n, basement[c], depth[c], mix[c], inflow[c],
                    arrived, g, bulk, tot[c], room, some, other, part_g,
                    answer[ix, iy])
            part_sent[ix, iy] = gone / tot[c]
            answer[ix, iy, 0] = gone


@njit
def _over_edges(fx, fy, ix, iy, bulk, lay, n, rock, depth, mix, mixed, peek,
                outg, over, part_in):
    """Into over: thickness of each sediment that comes to a cell over the
    edges of the grid, as from an identical shore outside"""
    nx, ny = part_in.shape
    nsed = bulk.shape[0]
    outside = 0.0
    if ix == 0:
        outside += max(fx[0, iy], 0.0)
    if ix == nx - 1:
        outside += max(-fx[nx, iy], 0.0)
    if iy == 0:
        outside += max(fy[ix, 0], 0.0)
    if iy == ny - 1:
        outside += max(-fy[ix, ny], 0.0)
    if not outside > 0:
        return
    if mixed:
        for i in range(nsed):
            peek[i] = mix[i]
    else:
        _mixing_layer(lay, n, depth, peek, False)
    # where its mixing layer is not full of deposits, the shore outside also
    # wears the rock, as this cell does (_balance)
    cover = 0.0
    for i in range(nsed):
        cover += peek[i] / depth
        outg[i] = outside * bulk[i]
    worn = max(1.0 - cover, 0.0) * _rock_rate(rock, outg)
    came = 0.0
    for i in range(nsed):
        x = peek[i] / depth * outg[i] + worn * rock[i]
        came += x
        over[i] = x
    part_in[ix, iy] = came / outside


@njit
def _pass(order, fx, fy, bulk, store, n, basement, depth, mix, mixed, share,
          change, got, lost, part_sent, part_in, round_, late, given):
    """_carry() with commit; late: what came to each cell after its turn"""
    nx, ny = change.shape
    nsed = bulk.shape[0]
    g = np.zeros(nsed)
    amount = np.zeros(nsed)
    room = np.zeros(nsed)
    peek = np.zeros(nsed)
    outg = np.zeros(nsed)
    inflow = round_.copy()
    over = np.zeros(nsed)
    done = np.zeros(nx * ny, np.bool_)
    change[:, :] = 0.0
    got[:] = 0.0
    lost[:] = 0.0
    moved = 0.0
    for o in order:
        ix, iy = o // ny, o % ny
        c = iy * nx + ix
        lay = store[c]
        done[c] = True
        if ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1:
            over[:] = 0.0
            _over_edges(fx, fy, ix, iy, bulk, lay, n, basement[c], depth[c],
                        mix[c], mixed[c], peek, outg, over, part_in)
            for i in range(nsed):
                inflow[c, i] += over[i]
                got[i] += over[i]
                change[ix, iy] += over[i]
        if given.shape[0] > 0:
            for i in range(nsed):
                inflow[c, i] += given[c, i]
                got[i] += given[c, i]
                change[ix, iy] += given[c, i]
        tot = 0.0
        for k in range(4):
            tot += _sent(fx, fy, ix, iy, k)
        arrived = 0.0
        for i in range(nsed):
            arrived += inflow[c, i]
            g[i] = tot * bulk[i]
        if not tot > 0 and not arrived > 0:
            continue
        if not mixed[c]:
            _mixing_layer(lay, n, depth[c], mix[c], True)
            mixed[c] = True
        for i in range(nsed):
            amount[i] = mix[c, i] + inflow[c, i]
        j, part, deposit, worn, bare = _balance(
            lay, n, basement[c], depth[c], amount, g, room, share[c],
            math.inf)
        gone = 0.0
        for i in range(nsed):
            sent = 0.0
            if g[i] > 0:
                sent = share[c, i] * g[i] + worn * basement[c, i]
                for k in range(4):
                    q = _sent(fx, fy, ix, iy, k)
                    if not q > 0:
                        continue
                    x = sent * q / tot
                    jx, jy = ix + _FX[k], iy + _FY[k]
                    if not (0 <= jx < nx and 0 <= jy < ny):
                        lost[i] += x
                        continue
                    r = jy * nx + jx
                    change[jx, jy] += x
                    moved += x
                    if done[r]:
                        late[r, i] += x
                    else:
                        inflow[r, i] += x
            gone += sent
        change[ix, iy] += -gone
        if tot > 0:
            part_sent[ix, iy] = gone / tot
        for i in range(nsed):
            sent = share[c, i] * g[i] + worn * basement[c, i] if g[i] > 0 \
                else 0.0
            if bare and g[i] > 0:
                mix[c, i] = 0.0
                for m in range(n):
                    lay[m, i] = 0.0
                continue
            x = mix[c, i] + inflow[c, i] - sent
            for m in range(j + 1, n):
                x += np.float64(lay[m, i])
                lay[m, i] = 0.0
            if part > 0:
                old = np.float64(lay[j, i])
                lay[j, i] = old - old * part
                x += old - np.float64(lay[j, i])
            if deposit > 0:
                old = np.float64(lay[n - 1, i])
                lay[n - 1, i] = old + share[c, i] * deposit
                x -= np.float64(lay[n - 1, i]) - old
            mix[c, i] = x if x > ROUNDING * amount[i] else 0.0
    # what is left between late and round_
    for c in range(nx * ny):
        for i in range(nsed):
            x = late[c, i] - round_[c, i]
            if x > 0 or mix[c, i] + x >= 0.0:
                mix[c, i] += x
            elif x < 0:
                x += mix[c, i]
                mix[c, i] = 0.0
                for m in range(n - 1, -1, -1):
                    y = min(np.float64(store[c, m, i]), -x)
                    store[c, m, i] = store[c, m, i] - y
                    x += y
    return moved


def sand_bulk(diameters, porosity=None):
    """1 / (1 - p) of each sediment that drifts (sand), 0 of the others;
    diameters in mm, porosity: those of [compaction] at the surface"""
    d = np.asarray(diameters, np.float64)
    p = np.full(d.shape, POROSITY) if porosity is None or not len(porosity) \
        else np.asarray(porosity, np.float64)
    return np.where((d >= SAND[0]) & (d < SAND[1]), 1.0 / (1.0 - p), 0.0)


def _words(inflow):
    """The rule of each edge: 'none', 'continues' or 'given'"""
    return [x if isinstance(x, str) else 'given' for x in inflow]


def edge_supply(settings, time):
    """What [wave_currents] lets in over each edge at a time (ka): m3/s of
    each sediment, None where it gives no rate"""
    return [None if isinstance(x, str) else
            np.asarray(x, np.float64) * float(c(time, 1.0))
            for x, c in zip(settings.inflow, settings.inflow_curve)]


def check_inflow(settings, diameters, closed):
    """Raises ValueError where the supply over the edges cannot be used"""
    sand = sand_bulk(diameters) > 0
    for i, x in enumerate(settings.inflow):
        key = ('west', 'east', 'south', 'north')[i] + '_inflow'
        if closed[i] and not (isinstance(x, str) and x == 'none'):
            raise ValueError(f'[wave_currents] {key}: [wave_fronts] closes '
                             'this edge')
        if isinstance(x, str):
            continue
        if len(x) != len(sand):
            raise ValueError(f'[wave_currents] {key} needs one value per '
                             'sediment')
        if (np.asarray(x)[~sand] > 0).any():
            raise ValueError(
                f'[wave_currents] {key}: the drift carries sand only '
                f'({SAND[0]:g} to {SAND[1]:g} mm, below {SAND[1]:g}); give 0 '
                'for the other sediments')


def move_by_longshore(top, strata, cellside, begin, end, sealev, waves, cfg,
                      diameters, porosity=None, closed=(False,) * 4,
                      change=None, supply=None):
    """Longshore drift from begin to end (ka); top and the strata are
    changed. waves(surface): the breaking waves of the run (run_waves).
    closed: the edges west, east,
    south, north. supply: what enters over each of them, None or m3/s of each
    sediment; without it as [wave_currents] says at the middle of the time.
    Returns a dict: 'vx', 'vy' (m/s, the current over the bed
    at the start), 'got' and 'lost' (m3 of each sediment in and out over the
    edges), 'supplied' and 'came' (m3 of 'got' over each edge as given and as
    from a shore that continues), 'kept' (m3 of the supply of each edge that
    did not enter: no drift there), 'moved' (m3, between cells), 'steps' and
    'updates' (computations of the waves)"""
    change = CHANGE if change is None else float(change)
    begin, end = float(begin), float(end)
    nsed = strata.nsed
    bulk = sand_bulk(diameters, porosity)
    area = float(cellside) ** 2
    out = {'got': np.zeros(nsed), 'lost': np.zeros(nsed), 'moved': 0.0,
           'steps': 0, 'updates': 0, 'vx': None, 'vy': None,
           'supplied': np.zeros(4), 'came': np.zeros(4), 'kept': np.zeros(4)}
    if supply is None:
        supply = edge_supply(cfg.wave_currents, 0.5 * (begin + end))
    total = np.array([0.0 if x is None else x.sum() for x in supply]) * \
        max(end - begin, 0.0) * SECONDS_PER_KA
    out['kept'] = total.copy()
    fields = waves(top)
    # As the waves of the run: "average" computes them once a step,
    # "shoreface" again when the bed has changed by max_change
    again = cfg.wave_fronts.transport != 'average'
    ref = np.array(top, np.float64)
    out['updates'] = 1
    h = np.array(top, np.float64)
    _, _, out['vx'], out['vy'] = longshore(h, cellside, sealev, fields, cfg)
    if not (end > begin) or top.size < 2 or not (bulk > 0).any() or \
            not float(cfg.wave_currents.transport_coefficient) > 0 or not fields:
        return out
    strata._needs_layer()
    shape = h.shape
    n = strata.count
    S = float(cfg.mixing_depth)
    motion = np.full(strata.ncol, S)
    mix = np.zeros((strata.ncol, nsed))
    share = np.zeros((strata.ncol, nsed))
    mixed = np.zeros(strata.ncol, np.bool_)
    rise = np.zeros(shape)
    sends = np.full(shape, bulk.max())
    enters = sends.copy()
    round_ = np.zeros((strata.ncol, nsed))
    answer = np.zeros(shape + (3,))
    drift = Drift(shape, cellside, cfg, closed,
                  [x == 'continues' for x in
                   _words(cfg.wave_currents.inflow)])
    drift.set_waves(fields)
    drift.start(h, sealev)
    got, lost = np.zeros(nsed), np.zeros(nsed)
    seconds = (end - begin) * SECONDS_PER_KA
    done = 0.0
    dt = seconds
    while done < seconds:
        if again and np.abs(h - ref).max() > float(cfg.wave_fronts.max_change):
            fields = waves(h)
            drift.set_waves(fields)
            ref = h.copy()
            out['updates'] += 1
        qx, qy = drift.fluxes(h, sealev, sends)
        into, enters_now = _supply(drift.edge, supply, shape)
        if into is not None:
            into /= area
        elif not (qx.any() or qy.any()):
            break
        room = change * np.maximum(float(sealev) - h, LEAST_DEPTH)
        dt = min(dt, seconds - done,
                 max(drift.longest(), seconds / MOST_FOLLOWED))
        tries = 0
        best = order = come = None
        halved = False
        given = None
        for _ in range(400):
            if into is not None:  # the cells in the order of the strata
                given = into.transpose(1, 0, 2).reshape(-1, nsed) * dt
            q = drift.step(dt, sends, enters, None if into is None else
                           into.sum(axis=2) * dt) if tries == 0 else \
                drift.better(dt, rise, order, come, answer)
            if q is not None:
                fx, fy = (x * dt / float(cellside) for x in q)
                order = _order(fx, fy)
                now, come = sends.copy(), enters.copy()
                _carry(order, fx, fy, bulk, strata.store, n, strata.basement,
                       motion, mix, mixed, share, rise, got, lost, now, come,
                       answer, round_, False, given)
                r = float((np.abs(rise) / room).max())
                off = float((np.abs(rise - drift.v) / room).max())
                if r <= 1.0 and (best is None or off < best[0]):
                    best = off, fx, fy, order, round_.copy()
                if best is not None and best[0] <= SHARE:
                    break
                tries += 1
                # met, but the bed would change too much: no more solutions
                # can help, only a shorter sub-step
                if best is None and off <= SHARE and r > 1.0 + SHARE:
                    tries = MOST_TRIES + 1
            if q is None or tries > MOST_TRIES:
                if best is not None and best[0] <= LEFT:
                    break
                dt /= 2.0
                halved = True
                tries = 0
                best = None
        else:
            raise ArithmeticError('wave currents: no time step is short '
                                  'enough')
        _, fx, fy, order, round_ = best
        now, come = sends.copy(), enters.copy()
        out['moved'] += _carry(order, fx, fy, bulk, strata.store, n,
                               strata.basement, motion, mix, mixed, share,
                               rise, got, lost, now, come, answer, round_,
                               True, given) * area
        sends, enters = now, come
        for i in range(4):
            if enters_now[i]:
                out['supplied'][i] += total[i] * dt / seconds
            f, sign = _edge_of(fx, fy, i)
            out['came'][i] += float((np.maximum(f * sign, 0.0) *
                                     _cells_of(come, i)).sum()) * area
        r = float((np.abs(rise) / room).max())
        h += rise
        out['got'] += got * area
        out['lost'] += lost * area
        out['steps'] += 1
        done += dt
        # not longer right after one that failed (Hairer and Wanner IV.8)
        dt *= min(1.0 if halved else 2.0, 0.8 / max(r, 1e-9))
        if out['steps'] > MOST_SUBSTEPS:
            raise ArithmeticError(f'wave currents: more than {MOST_SUBSTEPS} '
                                  'sub-steps needed')
    _end_mixing(strata.store, n, mix, mixed)
    # also the cells that only took in what came late, in a loop of the flow
    touched = strata.as_map(mixed) | (h != np.asarray(top, np.float64))
    top[touched] = h[touched]
    kept = total - out['supplied']
    out['kept'] = np.where(kept > 1e-9 * total, kept, 0.0)  # else round-off
    return out
