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
h / 2 (the same as h - s d / 2 on a plane beach) except next to land, and a
cell whose upper depth is at or below REACH h_b moves nothing; Q is spread
over the profile out to X = REACH (all ASSUMED; the tail beyond holds 1.5 %).
Without this a hole in the bed, with its steep sides, takes a full share of
the surf zone and is dug ever deeper.

Bed. Only sand (0.0625 to 2 mm, Wentworth 1922) moves; gravel, mud and
rock that holds either stay (the rock rule of slope dispersion). Cells send
the share of their top mixing_depth that is sand, so thin sand cover limits
what moves, as in core/exchange.py; an inflow is taken up in the same
sub-step, cell after cell along the current. Over an open grid edge as much
comes in as the edge cell would take from an identical shore outside: the
share of sand in its mixing layer times the capacity of that cell.

Sub-steps (numerical). No cell changes by more than CHANGE of its depth
(ASSUMED), the depth counting as LEAST_DEPTH if it is less. The drift also
turns with the contour, which diffuses the shore with D = |dQ/dtheta| / s,
and changes with the depth, which carries bed waves at the speed |dq/dh| /
(1 - p): an explicit step dt is stable if dt (G D / d^2 + |dq/dh| /
(d (1 - p))) <= 1 (d the cell width; G the gain of the smoothed slope,
stable_rate). A sub-step is held to that too, but no shorter than 1 /
MOST_STABLE of the time of the call (ASSUMED): strong waves over long steps
would need millions of sub-steps. Longer sub-steps leave noise of a cell or
two in the bed and let small differences grow; the run log gives their share
of the time. The waves are computed as the wave model computes them: once a
step with transport = "average"; with "shoreface" again after the bed has
changed by [wave_fronts] max_change (1 m).

Each source of waves acts for the time it acts in the wave model: all of the
step with transport = "average", its share with "shoreface". sed_factor of
[[wave]] does not apply here.

References
CERC (1984) Shore Protection Manual, 4th ed. US Army Corps of Engineers.
Longuet-Higgins (1970) J. Geophys. Res. 75, 6778-6789 and 6790-6801.
Mil-Homens (2016) Longshore sediment transport. Thesis, TU Delft.
Wentworth (1922) J. Geol. 30, 377-392.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from .slope_diffusion import ROUNDING, _balance, _end_mixing, _mixing_layer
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
LEAST_SLOPE = 1.0e-5  # no contour direction below (ASSUMED, numerical)
CHANGE = 0.05  # largest change of a cell in a sub-step, of its depth (ASSUMED)
LEAST_DEPTH = 1.0  # m, the depth it counts as at least (ASSUMED)
MOST_STABLE = 20000  # sub-steps a call spends on stability at most (ASSUMED)
MOST_SUBSTEPS = 2000000  # a guard only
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
    with np.errstate(divide='ignore', over='ignore'):
        return np.where(x < 1.0, a * x + b1 * x ** p1,
                        b2 * np.maximum(x, 1.0) ** p2)


def profile_share(x, mixing=MIXING):
    """The part of the integral of V (eq. 2) between X = 0 and x"""
    a, p1, p2, b1, b2, total = profile_constants(mixing)
    x = np.maximum(np.asarray(x, np.float64), 0.0)
    inner = np.minimum(x, 1.0)
    out = a * inner ** 2 / 2.0 + b1 * inner ** (p1 + 1.0) / (p1 + 1.0)
    out += b2 * (np.maximum(x, 1.0) ** (p2 + 1.0) - 1.0) / (p2 + 1.0)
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


def smoothed(top, cellside, length=None):
    """top smoothed by passes of the binomial stencil (1, 2, 1) / 4 along x
    and y whose standard deviation is length (m)"""
    length = SMOOTHING if length is None else length
    passes = int(round(2.0 * (length / float(cellside)) ** 2))
    return _binomial(np.ascontiguousarray(top, np.float64), passes)


def contours(top, cellside, length=None):
    """(slope, mx, my): slope of the smoothed sea floor and the unit vector
    that points up it, towards the shore"""
    z = smoothed(top, cellside, length)
    d = float(cellside)
    gx = np.gradient(z, d, axis=0) if z.shape[0] > 1 else np.zeros(z.shape)
    gy = np.gradient(z, d, axis=1) if z.shape[1] > 1 else np.zeros(z.shape)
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


def stable_rate(cellside, length=None):
    """The gain G of the slope of the bed smoothed with contours(): the
    largest of 4 sin2(x) cos^(2N+1)(x), x = k d / 2, for its N passes"""
    length = SMOOTHING if length is None else length
    n = round(2.0 * (float(length) / float(cellside)) ** 2)
    return 8.0 / (2 * n + 3) * ((2 * n + 1) / (2 * n + 3)) ** (n + 0.5)


def longshore(top, cellside, sealev, fields, cfg, rate=None):
    """(qx, qy, vx, vy): the solid sand flux (m2/s) and the current (m/s),
    means over the time, of the cells for the breaking waves fields.
    rate (array, filled if given): 1 over the longest stable sub-step of each
    cell (1/s), for sand without pores"""
    c = cfg.wave_currents
    d = float(cellside)
    depth = float(sealev) - np.asarray(top, np.float64)
    wet = depth >= FILM
    qx, qy, vx, vy = (np.zeros(depth.shape) for _ in range(4))
    if not fields:
        return qx, qy, vx, vy
    s, mx, my = contours(top, d)
    tx, ty = -my, mx  # along the contour, to the left of shoreward
    first = wet & _shore(~wet)
    gamma, P = float(c.breaker_index), float(c.mixing)
    kq = transport_factor(float(c.transport_coefficient), gamma)
    gain = stable_rate(d)
    area = profile_constants(P)[5]  # the integral of V
    for share, power, dx, dy, speed in fields:
        on = wet & (s > 0) & (power > 0) & (speed > 0) & (dx * mx + dy * my > 0)
        if not on.any():
            continue
        hs = breaker_height(power[on], gamma)
        hb = hs / gamma
        sine = (dx * tx + dy * ty)[on]
        sine = np.clip(sine * np.sqrt(G * hb) / speed[on], -1.0, 1.0)
        theta = np.arcsin(sine)
        big = kq * hs ** 2.5 * np.sin(2.0 * theta)
        h, sl = depth[on], s[on]
        # The depths the cell spans across the shore, h -+ s d / 2; the upper
        # one at least h / 2 except next to land, so that a hole in the bed
        # does not reach into the surf zone through its own steep sides
        top_side = h - 0.5 * sl * d
        top_side = np.where(first[on], top_side, np.maximum(top_side, 0.5 * h))
        lo = np.where(first[on], 0.0, np.maximum(top_side, 0.0) / hb)
        hi = (h + 0.5 * sl * d) / hb
        whole = profile_share(REACH, P)
        part = np.where(top_side < REACH * hb,
                        profile_share(np.minimum(hi, REACH), P) -
                        profile_share(np.minimum(lo, REACH), P), 0.0) / whole
        q = share * big * part / d
        v = share * breaker_velocity(hb, sl, sine, float(c.drag)) * \
            profile(h / hb, P)
        if rate is not None:
            # explicit steps: the drift turns with the contour (diffusion,
            # D = |dq/dtheta| / s) and changes with the depth (bed waves of
            # speed |dq/dh|)
            # part / (hi - lo): the share of Q per unit of h / h_b
            diffusion = share * 2.0 * kq * hs ** 2.5 * \
                np.abs(np.cos(2.0 * theta)) * part / ((hi - lo) * hb)
            speed_h = share * np.abs(big) / d / hb * \
                np.abs(profile(hi, P) - profile(lo, P)) / area
            rate[on] += gain * diffusion / d ** 2 + speed_h / d
        qx[on] += q * tx[on]
        qy[on] += q * ty[on]
        vx[on] += v * tx[on]
        vy[on] += v * ty[on]
    return qx, qy, vx, vy


def turned(qx, qy, wet, closed):
    """The fluxes with what would go to land, or out over a closed edge
    (closed: west, east, south, north), turned the other way along the grid,
    or stopped if both ways are shut. Also no inflow over closed edges"""
    nx, ny = qx.shape
    ix, iy = np.indices(qx.shape)

    def shut(q, i, n, j, low, high, axis):
        to = np.clip(i + np.sign(q).astype(np.int64), 0, n - 1)
        land = ~(wet[to, iy] if axis == 0 else wet[ix, to])
        edge = ((i == 0) & (q < 0) & low) | ((i == n - 1) & (q > 0) & high)
        return (q != 0) & (land | edge)

    sx = shut(qx, ix, nx, iy, closed[0], closed[1], 0)
    sy = shut(qy, iy, ny, ix, closed[2], closed[3], 1)
    ax = np.where(sx & ~sy & (qy != 0), np.abs(qx), 0.0)
    ay = np.where(sy & ~sx & (qx != 0), np.abs(qy), 0.0)
    qx = np.where(sx, 0.0, qx + np.sign(qx) * ay)
    qy = np.where(sy, 0.0, qy + np.sign(qy) * ax)
    return qx, qy


# ---------------------------------------------------------------------------
# The bed

@njit
def _order(qx, qy):
    """The cells (ix * ny + iy) each after the cells that send to it, as far
    as the flow has no loops"""
    nx, ny = qx.shape
    n = nx * ny
    left = np.zeros(n, np.int64)
    for ix in range(nx):
        for iy in range(ny):
            if qx[ix, iy] != 0:
                jx = ix + (1 if qx[ix, iy] > 0 else -1)
                if 0 <= jx < nx:
                    left[jx * ny + iy] += 1
            if qy[ix, iy] != 0:
                jy = iy + (1 if qy[ix, iy] > 0 else -1)
                if 0 <= jy < ny:
                    left[ix * ny + jy] += 1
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
        for axis in range(2):
            q = qx[ix, iy] if axis == 0 else qy[ix, iy]
            if q == 0:
                continue
            step = 1 if q > 0 else -1
            jx = ix + step if axis == 0 else ix
            jy = iy + step if axis == 1 else iy
            if 0 <= jx < nx and 0 <= jy < ny:
                j = jx * ny + jy
                left[j] -= 1
                if left[j] == 0 and not done[j]:
                    order[tail] = j
                    done[j] = True
                    tail += 1
    return order


@njit
def _carry(order, fx, fy, bulk, store, n, basement, depth, mix, mixed, share,
           change, got, lost, closed, commit):
    """One sub-step: fx, fy: thickness of solid sand (m) each cell sends along
    x and y at full cover; bulk[i]: 1 / (1 - p) of a sand, 0 of others.
    change: the rise of each cell (m); got, lost: thickness of each sediment
    that came in and left over the edges; closed: west, east, south, north
    edges over which nothing comes in. Returns the thickness moved"""
    nx, ny = fx.shape
    nsed = bulk.shape[0]
    g = np.zeros(nsed)
    amount = np.zeros(nsed)
    room = np.zeros(nsed)
    peek = np.zeros(nsed)
    inflow = np.zeros((nx * ny, nsed))
    late = np.zeros((nx * ny, nsed))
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
        # In over the edge: as from an identical shore outside
        outside = 0.0
        if (ix == 0 and fx[ix, iy] > 0 and not closed[0]) or \
                (ix == nx - 1 and fx[ix, iy] < 0 and not closed[1]):
            outside += abs(fx[ix, iy])
        if (iy == 0 and fy[ix, iy] > 0 and not closed[2]) or \
                (iy == ny - 1 and fy[ix, iy] < 0 and not closed[3]):
            outside += abs(fy[ix, iy])
        if outside > 0:
            if mixed[c]:
                for i in range(nsed):
                    peek[i] = mix[c, i]
            else:
                _mixing_layer(lay, n, depth[c], peek, False)
            for i in range(nsed):
                x = peek[i] / depth[c] * bulk[i] * outside
                inflow[c, i] += x
                got[i] += x
                change[ix, iy] += x
        tot = abs(fx[ix, iy]) + abs(fy[ix, iy])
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
            lay, n, basement[c], depth[c], amount, g, room, share[c])
        gone = 0.0
        for i in range(nsed):
            sent = 0.0
            if g[i] > 0:
                sent = share[c, i] * g[i] + worn * basement[c, i]
                for axis in range(2):
                    q = fx[ix, iy] if axis == 0 else fy[ix, iy]
                    if q == 0:
                        continue
                    x = sent * abs(q) / tot
                    step = 1 if q > 0 else -1
                    jx = ix + step if axis == 0 else ix
                    jy = iy + step if axis == 1 else iy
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
        if not commit:
            continue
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
    if commit:  # what came to a cell after it was done, in loops of the flow
        for c in range(nx * ny):
            for i in range(nsed):
                if late[c, i] > 0:
                    store[c, n - 1, i] = store[c, n - 1, i] + late[c, i]
    return moved


def sand_bulk(diameters, porosity=None):
    """1 / (1 - p) of each sediment that drifts (sand), 0 of the others;
    diameters in mm, porosity: those of [compaction] at the surface"""
    d = np.asarray(diameters, np.float64)
    p = np.full(d.shape, POROSITY) if porosity is None or not len(porosity) \
        else np.asarray(porosity, np.float64)
    return np.where((d >= SAND[0]) & (d < SAND[1]), 1.0 / (1.0 - p), 0.0)


def move_by_longshore(top, strata, cellside, begin, end, sealev, waves, cfg,
                      diameters, porosity=None, closed=(False,) * 4,
                      change=None):
    """Longshore drift from begin to end (ka); top and the strata are
    changed. waves(surface): the breaking waves of the run (run_waves).
    closed: the edges west, east,
    south, north. Returns a dict: 'vx', 'vy' (m/s, the current over the bed
    at the start), 'got' and 'lost' (m3 of each sediment in and out over the
    edges), 'moved' (m3, between cells), 'steps' and 'updates' (computations
    of the waves). 'longer': the share of the time taken in sub-steps longer
    than the stable one"""
    change = CHANGE if change is None else float(change)
    begin, end = float(begin), float(end)
    nsed = strata.nsed
    bulk = sand_bulk(diameters, porosity)
    area = float(cellside) ** 2
    out = {'got': np.zeros(nsed), 'lost': np.zeros(nsed), 'moved': 0.0,
           'steps': 0, 'updates': 0, 'longer': 0.0, 'vx': None, 'vy': None}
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
    closed = np.asarray(closed, np.bool_)
    shape = h.shape
    n = strata.count
    S = float(cfg.mixing_depth)
    motion = np.full(strata.ncol, S)
    mix = np.zeros((strata.ncol, nsed))
    share = np.zeros((strata.ncol, nsed))
    mixed = np.zeros(strata.ncol, np.bool_)
    rise = np.zeros(shape)
    rate = np.zeros(shape)
    got, lost = np.zeros(nsed), np.zeros(nsed)
    seconds = (end - begin) * SECONDS_PER_KA
    done = 0.0
    dt = seconds
    while done < seconds:
        if again and np.abs(h - ref).max() > float(cfg.wave_fronts.max_change):
            fields = waves(h)
            ref = h.copy()
            out['updates'] += 1
        rate[:] = 0.0
        qx, qy = longshore(h, cellside, sealev, fields, cfg, rate)[:2]
        wet = float(sealev) - h >= FILM
        qx, qy = turned(qx, qy, wet, closed)
        if not (np.abs(qx).any() or np.abs(qy).any()):
            break
        order = _order(qx, qy)
        room = change * np.maximum(float(sealev) - h, LEAST_DEPTH)
        dt = min(dt, seconds - done)
        fastest = float(rate.max()) * float(bulk.max())
        stable = 1.0 / fastest if fastest > 0 else seconds
        dt = min(dt, max(stable, seconds / MOST_STABLE))
        for _ in range(200):
            fx, fy = qx * dt / float(cellside), qy * dt / float(cellside)
            _carry(order, fx, fy, bulk, strata.store, n, strata.basement,
                   motion, mix, mixed, share, rise, got, lost, closed,
                   False)
            r = float((np.abs(rise) / room).max())
            if r <= 1.0:
                break
            dt /= max(r, 1.5)
        else:
            raise ArithmeticError('wave currents: no time step is short '
                                  'enough')
        out['moved'] += _carry(order, fx, fy, bulk, strata.store, n,
                               strata.basement, motion, mix, mixed, share,
                               rise, got, lost, closed, True) * area
        h += rise
        out['got'] += got * area
        out['lost'] += lost * area
        out['steps'] += 1
        done += dt
        if dt > stable:
            out['longer'] += dt / seconds
        dt *= min(2.0, 0.8 / max(r, 1e-9))
        if out['steps'] > MOST_SUBSTEPS:
            raise ArithmeticError(f'wave currents: more than {MOST_SUBSTEPS} '
                                  'sub-steps needed')
    _end_mixing(strata.store, n, mix, mixed)
    # also the cells that only took in what came late, in a loop of the flow
    touched = strata.as_map(mixed) | (h != np.asarray(top, np.float64))
    top[touched] = h[touched]
    return out
