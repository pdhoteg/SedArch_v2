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
"""Slope dispersion ([[dispersion]]): diffusion of several grain sizes that
keeps the mass of each.

Creep, wash, storms and small gravity flows move sediment down the slope.
Their sum over a long time is described as diffusion (Flemings and Jordan
1989, eq. 1; Paola et al. 1992). For several grain sizes (Rivenaes 1992, eqs
11 and 14) the flux of size i (m2/ka) is

    q_i = -K_i F_i grad h                                               (1)

h is the surface (m), F_i the share of size i in the mixing layer of the bed
and K_i its diffusivity (m2/ka), summed over the groups g:

    K_i = sum_g K_g M_g,i                                               (6)

K_g is the diffusivity of the group times its curves (elevation above sea
level, time) and its map; M_g,i is the mobility of size i in it. Without
mobilities of its own a group takes those of the run: [sediments] mobility, or

    M_i = (1 mm / D_i)^p                                                (3)

with p = [sediments] mobility_exponent, so K_g is the diffusivity of 1 mm
sand. The default p = 0.3 is ASSUMED.

A step is split into sub-steps dt that keep the diffusion number
K_i dt / dx^2 at [stability] diffusion_number or below. The method is stable
for any sub-step; the number sets its accuracy. A sub-step has two parts:

A. The surface. Grid cells of finite volume, closed edges, and the surface at
the end of the sub-step, h*, in the flux (Eymard et al. 2004):

    h*_c + dt/dx^2 sum_n k_cn (h*_c - h*_n) = h_c,  k_cn = sum_i K_i,cn F_i
                                                                        (4)
over the four neighbours n. The shares, map and mobility are those of the
higher cell, where the sediment comes from. The level curve is averaged over
the heights between the two cells (Eymard et al. 2004, the flux after eq. 9).
Solved by conjugate gradients.

B. The grain sizes. The cells are taken in the order of falling h*, so that
each has all its inflow I_i before it sends sediment on (the order Eymard et
al. 2004 use in their proof). With G_i the sum over the lower neighbours of
(dt/dx^2) K_i,cn (h*_c - h*_n), the mixing layer of thickness La holding m_i,
and either a thickness E taken up from the bed below it (shares f_i) or a
thickness B left behind as deposit:

    F_i = (m_i + I_i + f_i E) / (La + G_i + B),  sum F_i = 1            (5)

This is the mass balance of Rivenaes (1992, eqs 6 to 8 and 15): what is eroded
has the composition of the bed, what is deposited that of the mixing layer.
The surface then changes by the sediment that really moved.

When the sediment of a cell is used up, the rock below it lies bare. Slope
dispersion moves loose sediment (Rivenaes 1992): it does not wear the rock,
which stays where it is ([sediments] loose_basement = false, the default of a
run; ASSUMED: none of the sources gives a rate of weathering or wear of rock
under slope dispersion). With loose_basement = true (the rule before the wear rate, and the default of this function), E is taken from the rock as it lies,
so its shares f_i cannot be sorted: what leaves has the shares f_i, and the
cell gives 1 / sum_i(f_i / G_i). A size of the rock with G_i = 0 protects
it. Only rock that is really removed becomes sediment, with the fractions of
the basement. A cover of any thickness protects the rock until it is gone;
only in the first estimate of h* does a cover thinner than La count in
proportion to its thickness, with rock for the rest. The waves of
wave_power.py wear bare rock at most at the rate of a rock law.

Both parts are done twice. The second time they use the surface and the shares
the first one found. Sea level is that of the middle of the sub-step, the time
curve its mean over the sub-step.

The mixing layer ([sediments] mixing_depth) is taken from the layers of a cell
when sediment first enters or leaves it, stays apart from them during the
step, and is laid back in the top layer at the end: it is reworked sediment of
this step. A cell where nothing moves is not mixed.

All is computed and stored in double precision.

References
Eymard, Gallouet, Granjeon, Masson and Tran (2004) Int. J. Numer. Methods
Eng. 60, 527-548.
Flemings and Jordan (1989) J. Geophys. Res. 94(B4), 3851-3866.
Paola, Heller and Angevine (1992) Basin Res. 4, 73-90.
Rivenaes (1992) Basin Res. 4, 133-146.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..core.strata import DUST, layer_thickness
from ..errors import InputError
from ..numerics import REAL

REFERENCE_DIAMETER = 1.0  # mm: the size that has mobility 1
MOBILITY_EXPONENT = 0.3  # ASSUMED
DIFFUSION_NUMBER = 1.0  # Largest of a sub-step, for accuracy
PASSES = 2  # Times parts A and B are done in a sub-step
SOLVER_ERROR = 1e-12  # Largest error of h* (m)
# What is left of a size when at most this part of the amount that a cell
# handled stays behind: a rounding error, not sediment. Double precision,
# as part B is
ROUNDING = 64.0 * float(np.finfo(np.float64).eps)
_DX = np.array([1, -1, 0, 0], np.int64)
_DY = np.array([0, 0, 1, -1], np.int64)


# ---------------------------------------------------------------------------
# Mobility

def mobility_of_sizes(diameters, exponent=MOBILITY_EXPONENT, given=None,
                      ncopy=1):
    """Mobility of each sediment for slope dispersion: eq. 3 with the
    diameters (mm), one per sediment, or the values given, one per grain
    class; each of the ncopy copies of a class has the mobility of the
    class"""
    d = np.asarray(diameters, np.float64)
    if given is None:
        if not (d > 0).all():
            raise InputError('the grain diameters must be above 0 (mm)')
        return (REFERENCE_DIAMETER / d) ** float(exponent)
    m = np.asarray(given, np.float64)
    return np.repeat(m[:len(d) // ncopy], ncopy)


# ---------------------------------------------------------------------------
# Curves of straight pieces: points x[a:b], y[a:b]; no points: 1

@njit
def _curve_at(x, y, a, b, z):
    """Value at z; where points share an x, that of the last of them"""
    if b <= a:
        return 1.0
    if z < x[a]:
        return y[a]
    k = a
    while k + 1 < b and x[k + 1] <= z:
        k += 1
    if k + 1 == b:
        return y[k]
    return y[k] + (z - x[k]) * (y[k + 1] - y[k]) / (x[k + 1] - x[k])


@njit
def _curve_mean(x, y, a, b, lo, hi):
    """Mean over lo to hi, exact; the value at lo if hi is not above it"""
    if not hi > lo or b <= a:
        return _curve_at(x, y, a, b, lo)
    run = hi - lo
    mean = 0.0
    if lo < x[a]:
        mean += y[a] * ((min(hi, x[a]) - lo) / run)
    for k in range(a, b - 1):
        s = max(lo, x[k])
        e = min(hi, x[k + 1])
        if e > s:
            slope = (y[k + 1] - y[k]) / (x[k + 1] - x[k])
            ys = y[k] + (s - x[k]) * slope
            ye = y[k] + (e - x[k]) * slope
            mean += 0.5 * (ys + ye) * ((e - s) / run)
    if hi > x[b - 1]:
        mean += y[b - 1] * ((hi - max(lo, x[b - 1])) / run)
    return mean


@njit
def _curve_most(x, y, a, b, lo, hi):
    """Largest value from lo to hi"""
    most = max(_curve_at(x, y, a, b, lo), _curve_at(x, y, a, b, hi))
    for k in range(a, b):
        if x[k] >= lo and x[k] <= hi and y[k] > most:
            most = y[k]
    return most


# ---------------------------------------------------------------------------
# Diffusivity of the faces. Groups with the same mobilities are one kind: kx
# and ky, (kinds, cells), hold the diffusivity of 1 mm sand (m2/ka) of the
# faces between (ix, iy) and (ix + 1, iy), and (ix, iy + 1)

@njit
def _fastest_size(top, lows, highs, rate, kind, maps, x, y, first, mob):
    """Largest diffusivity (m2/ka) of any size on any face while the sea
    level is between lows and highs; rate: diffusivity of each group times the
    largest value of its time curve"""
    nx, ny = top.shape
    ngroup = rate.shape[0]
    nkind, nsed = mob.shape
    most = 0.0
    k = np.zeros(nkind)
    for ix in range(nx):
        for iy in range(ny):
            for d in (0, 2):
                jx, jy = ix + _DX[d], iy + _DY[d]
                if jx >= nx or jy >= ny:
                    continue
                a, b = top[ix, iy], top[jx, jy]
                up = maps[:, ix, iy] if a >= b else maps[:, jx, jy]
                k[:] = 0.0
                for g in range(ngroup):
                    k[kind[g]] += rate[g] * up[g] * _curve_most(
                        x, y, first[g], first[g + 1], min(a, b) - highs,
                        max(a, b) - lows)
                for i in range(nsed):
                    t = 0.0
                    for q in range(nkind):
                        t += k[q] * mob[q, i]
                    most = max(most, t)
    return most


@njit
def _face_diffusivity(h, sea, rate, kind, maps, x, y, first, kx, ky):
    """Fill kx and ky: the level curve averaged over the heights between the
    two cells, the map of the higher one; rate: diffusivity of each group
    times its time curve"""
    nx, ny = h.shape
    kx[:] = 0.0
    ky[:] = 0.0
    for ix in range(nx):
        for iy in range(ny):
            for d in (0, 2):
                jx, jy = ix + _DX[d], iy + _DY[d]
                if jx >= nx or jy >= ny:
                    continue
                a, b = h[ix, iy], h[jx, jy]
                for g in range(rate.shape[0]):
                    m = maps[g, ix, iy] if a >= b else maps[g, jx, jy]
                    v = rate[g] * m * _curve_mean(
                        x, y, first[g], first[g + 1], min(a, b) - sea,
                        max(a, b) - sea)
                    if d == 0:
                        kx[kind[g], ix, iy] += v
                    else:
                        ky[kind[g], ix, iy] += v


@njit
def _rock_rate(rock, g):
    """Rate at which bare rock of the fractions rock is worn as it lies, when
    size i moves at the rate g[i]: 1 / sum(f_i / g_i); 0 if a size of it
    cannot move"""
    t = 0.0
    for i in range(rock.shape[0]):
        if rock[i] > 0:
            if not g[i] > 0:
                return 0.0
            t += rock[i] / g[i]
    return 1.0 / t if t > 0 else 0.0


@njit
def _face_mixture(h, lam, kx, ky, mob, share, basement, cx, cy, loose):
    """cx, cy: dt/dx^2 times the diffusivity k_cn of the mixture (eq. 4);
    loose: bare basement moves as grains of its fractions (else not at all)"""
    nx, ny = h.shape
    nkind, nsed = mob.shape
    ki = np.zeros(nsed)
    for ix in range(nx):
        for iy in range(ny):
            for d in (0, 2):
                jx, jy = ix + _DX[d], iy + _DY[d]
                if jx >= nx or jy >= ny:
                    continue
                c = iy * nx + ix if h[ix, iy] >= h[jx, jy] else jy * nx + jx
                t = 0.0
                cover = 0.0
                for i in range(nsed):
                    ki[i] = 0.0
                    for q in range(nkind):
                        ki[i] += mob[q, i] * (kx[q, ix, iy] if d == 0 else
                                              ky[q, ix, iy])
                    t += ki[i] * share[c, i]
                    cover += share[c, i]
                if cover < 1.0 and loose:
                    t += (1.0 - cover) * _rock_rate(basement[c], ki)
                if d == 0:
                    cx[ix, iy] = lam * t
                else:
                    cy[ix, iy] = lam * t


def solve_surface(h, cx, cy):
    """The surface h* of eq. 4 for the face conductances cx (nx - 1, ny) and
    cy (nx, ny - 1), by conjugate gradients with the diagonal as
    preconditioner. The rows of the matrix add to 1 and all but its diagonal
    is 0 or less, so that the error of h* is nowhere larger than the largest
    residual."""
    diagonal = np.ones(h.shape)
    diagonal[:-1] += cx
    diagonal[1:] += cx
    diagonal[:, :-1] += cy
    diagonal[:, 1:] += cy

    def spread(v):  # sum_n c_cn (v_c - v_n)
        fx = cx * (v[:-1] - v[1:])
        fy = cy * (v[:, :-1] - v[:, 1:])
        out = np.zeros(v.shape)
        out[:-1] += fx
        out[1:] -= fx
        out[:, :-1] += fy
        out[:, 1:] -= fy
        return out

    change = np.zeros(h.shape)  # h* - h
    r = -spread(h)
    most = float(np.abs(r).max())
    goal = max(SOLVER_ERROR, 1e-16 * most)
    z = r / diagonal
    p = z.copy()
    rz = float((r * z).sum())
    for _ in range(10 * h.size + 100):
        if not most > goal:
            return h + change
        ap = p + spread(p)
        a = rz / float((p * ap).sum())
        change += a * p
        r -= a * ap
        most = float(np.abs(r).max())
        z = r / diagonal
        new = float((r * z).sum())
        p = z + (new / rz) * p
        rz = new
    raise ArithmeticError('slope dispersion: the surface was not solved '
                          f'(error {most:.1e} m)')


# ---------------------------------------------------------------------------
# Part B, one cell

@njit
def _mixing_layer(lay, n, depth, out, take):
    """out: thickness of each sediment in the top depth (m) of the layers,
    the basement not included; take: it is taken from them"""
    nsed = lay.shape[1]
    for i in range(nsed):
        out[i] = 0.0
    left = np.float64(depth)
    for j in range(n - 1, -1, -1):
        t = layer_thickness(lay, j)
        if t <= 0:
            continue
        if t <= left + DUST * depth:
            for i in range(nsed):
                out[i] += np.float64(lay[j, i])
                if take:
                    lay[j, i] = REAL(0.0)
            left -= t
            if left <= DUST * depth:
                return
        else:
            for i in range(nsed):
                x = np.float64(lay[j, i])
                rest = REAL(x - x * (left / t))
                out[i] += x - np.float64(rest)  # What was really taken
                if take:
                    lay[j, i] = rest
            return


@njit
def _thickness_for(amount, room):
    """B above 0 with sum(a_i / (room_i + B)) = 1 (the sum is above 1 at
    B = 0). The sum falls and is convex: Newton steps from a B that is too
    small never go past the solution"""
    n = amount.shape[0]
    total = 0.0
    wide = 0.0
    b = 0.0
    for i in range(n):
        if amount[i] > 0:
            total += amount[i]
            wide = max(wide, room[i])
            b = max(b, amount[i] - room[i])
    b = max(b, total - wide)
    for _ in range(200):
        s = 0.0
        slope = 0.0
        for i in range(n):
            if amount[i] > 0:
                f = amount[i] / (room[i] + b)
                s += f
                slope += f / (room[i] + b)
        new = b + (s - 1.0) / slope
        if not new > b:
            break
        done = new - b <= 1e-15 * (new + wide)
        b = new
        if done:
            break
    return b


@njit
def _balance(lay, n, rock, depth, amount, g, room, share, cap):
    """Eq. 5 for a cell that holds amount = m_i + I_i in its mixing layer and
    sends out g[i] times its share of size i. share: F_i; amount gets the
    sediment taken up added. cap: the most rock (m) the cell can lose (inf:
    the basement is loose, worn as fast as grains of its fractions move).
    Returns (j, part, deposit, worn, bare): all layers above j and the part
    of layer j are taken up, or deposit (m) is left behind; worn (m) is
    taken from the rock; bare: all the sediment of the cell leaves."""
    nsed = amount.shape[0]
    s = 0.0
    for i in range(nsed):
        room[i] = depth + g[i]
        s += amount[i] / room[i]
    if s > 1.0:
        b = _thickness_for(amount, room)
        for i in range(nsed):
            share[i] = amount[i] / (room[i] + b)
        return n, 0.0, b, 0.0, False
    j = n
    part = 0.0
    while 1.0 - s > 1e-15:
        j -= 1
        if j < 0:
            break
        w = 0.0
        for i in range(nsed):
            w += np.float64(lay[j, i]) / room[i]
        if not w > 0:
            continue
        part = (1.0 - s) / w
        if part >= 1.0 - DUST:
            part = 1.0
        for i in range(nsed):
            amount[i] += np.float64(lay[j, i]) * part
        s += w * part
        if part < 1.0:
            break
    if part == 1.0:  # Layer j is gone too
        j -= 1
        part = 0.0
    if j >= 0 or 1.0 - s <= 1e-15:
        for i in range(nsed):
            share[i] = amount[i] / room[i]
        return j, part, 0.0, 0.0, False
    # All the sediment is in the mixing layer, which is thinner than depth
    s = 0.0
    for i in range(nsed):
        if amount[i] > 0:
            s += amount[i] / g[i] if g[i] > 0 else math.inf
    if s > 1.0 + ROUNDING:
        thin = _thickness_for(amount, g)
        for i in range(nsed):
            share[i] = amount[i] / (g[i] + thin) if amount[i] > 0 else 0.0
        return j, 0.0, 0.0, 0.0, False
    for i in range(nsed):  # It is used up and the rock lies bare
        share[i] = amount[i] / g[i] if amount[i] > 0 else 0.0
    worn = max(1.0 - s, 0.0) * _rock_rate(rock, g)
    return j, 0.0, 0.0, min(worn, cap), True


@njit
def _move_sediment(order, hs, h, lam, kx, ky, mob, store, n, basement,
                   depth, mix, mixed, share, inflow, hnew, commit, cap):
    """Part B for all cells, in the order of falling hs (h*). share: F_i of
    every cell; hnew: the surface by the sediment moved. commit: mix and the
    layers are changed. mixed: cells whose mixing layer is taken from the
    layers. Returns the thickness moved, summed over the cells."""
    nx, ny = h.shape
    nkind, nsed = mob.shape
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
        for i in range(nsed):
            arrived += inflow[c, i]
            g[i] = 0.0
        leaves = False
        for d in range(4):
            jx, jy = ix + _DX[d], iy + _DY[d]
            for i in range(nsed):
                face[d, i] = 0.0
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                continue
            drop = hs[ix, iy] - hs[jx, jy]
            if not drop > 0:
                continue
            fx, fy = min(ix, jx), min(iy, jy)
            for i in range(nsed):
                k = 0.0
                for q in range(nkind):
                    k += mob[q, i] * (kx[q, fx, fy] if d < 2 else
                                      ky[q, fx, fy])
                face[d, i] = lam * k * drop
                g[i] += face[d, i]
                leaves = leaves or face[d, i] > 0
        hnew[ix, iy] = h[ix, iy]
        if not leaves and not arrived > 0:
            continue
        lay = store[c]
        if not mixed[c]:
            _mixing_layer(lay, n, depth, mix[c], True)
            mixed[c] = True
        for i in range(nsed):
            amount[i] = mix[c, i] + inflow[c, i]
        j, part, deposit, worn, bare = _balance(
            lay, n, basement[c], depth, amount, g, room, share[c], cap)
        gone = 0.0
        for i in range(nsed):
            sent = 0.0  # Of the mixing layer
            if g[i] > 0:
                rock = worn * basement[c, i]
                for d in range(4):
                    if face[d, i] > 0:
                        x = share[c, i] * face[d, i]
                        sent += x
                        x += rock * (face[d, i] / g[i])
                        inflow[(iy + _DY[d]) * nx + ix + _DX[d], i] += x
                gone += sent + rock
            if not commit:
                continue
            if bare:  # Exactly nothing is left
                mix[c, i] = 0.0
                for m in range(n):
                    lay[m, i] = REAL(0.0)
                continue
            x = mix[c, i] + inflow[c, i] - sent
            for m in range(j + 1, n):
                x += np.float64(lay[m, i])
                lay[m, i] = REAL(0.0)
            if part > 0:
                old = np.float64(lay[j, i])
                lay[j, i] = REAL(old - old * part)
                x += old - np.float64(lay[j, i])
            if deposit > 0:
                old = np.float64(lay[n - 1, i])
                lay[n - 1, i] = REAL(old + share[c, i] * deposit)
                x -= np.float64(lay[n - 1, i]) - old
            mix[c, i] = x if x > ROUNDING * amount[i] else 0.0
        moved += gone
        hnew[ix, iy] = h[ix, iy] + arrived - gone
    return moved


@njit
def _start_mixing(store, n, depth, mix, share):
    """The mixing layer of every cell, not yet taken from the layers, and the
    shares in it. Where the cover is thinner than depth they add to less than
    1: the rest is rock"""
    for c in range(store.shape[0]):
        _mixing_layer(store[c], n, depth, mix[c], False)
        for i in range(mix.shape[1]):
            share[c, i] = mix[c, i] / depth


@njit
def _end_mixing(store, n, mix, mixed):
    """The mixing layers back in the top layer"""
    for c in range(store.shape[0]):
        if mixed[c]:
            for i in range(mix.shape[1]):
                store[c, n - 1, i] = REAL(np.float64(store[c, n - 1, i]) +
                                          mix[c, i])


# ---------------------------------------------------------------------------
# A step

class _Groups:
    """The dispersion groups as arrays, for the compiled functions"""

    def __init__(self, groups, mobility, shape):
        self.rate = np.array([float(g.diffusivity) for g in groups])
        self.time = [(np.asarray(g.time_curve.x), np.asarray(g.time_curve.y))
                     for g in groups]
        self.first = np.zeros(len(groups) + 1, np.int64)
        for k, g in enumerate(groups):
            self.first[k + 1] = self.first[k] + len(g.level_curve)
        self.x = np.concatenate([g.level_curve.x for g in groups])
        self.y = np.concatenate([g.level_curve.y for g in groups])
        self.maps = np.ones((len(groups),) + shape)
        for k, g in enumerate(groups):
            if g.map is not None and g.map.size:
                self.maps[k] = g.map
        # Groups with the same mobilities are solved as one
        kinds = []
        self.kind = np.zeros(len(groups), np.int64)
        for k, m in enumerate(mobility):
            m = tuple(float(v) for v in m)
            if m not in kinds:
                kinds.append(m)
            self.kind[k] = kinds.index(m)
        self.mob = np.array(kinds)
        for what, v in (('diffusivities', self.rate), ('mobilities', self.mob),
                        ('maps', self.maps), ('level curves', self.y)):
            if not (np.isfinite(v).all() and (v >= 0).all()):
                raise ValueError(f'the {what} of dispersion must be finite '
                                 'and 0 or more')

    def timed(self, fn, begin, end):
        """rate times fn (_curve_mean or _curve_most) of the time curve"""
        return np.array([r * fn(x, y, 0, len(x), begin, end)
                         for r, (x, y) in zip(self.rate, self.time)])


def diffuse_slopes(top, strata, cellside, begin, end, sealevel_curve, groups,
                   mobility, mixing_depth, diffusion_number=DIFFUSION_NUMBER,
                   st=None, loose_basement=True):
    """Slope dispersion from time begin to end (ka); top and the strata are
    changed. groups: config.DispersionGroup; mobility: one row per group, one
    value per sediment; mixing_depth in m; st: the record of the schemes
    (model/stability.py; None: not recorded); loose_basement: bare basement
    is worn as fast as grains of its fractions would move (the rule before the wear rate), else slope dispersion does not wear it ([sediments]
    loose_basement, by default false in a run). Returns (thickness moved
    between cells, summed (m), sub-steps)."""
    begin, end = float(begin), float(end)
    if not end > begin or not len(groups) or top.size < 2:
        return 0.0, 0
    strata._needs_layer()
    if not diffusion_number > 0 or not mixing_depth > 0:
        raise ValueError('the diffusion number and the mixing depth must be '
                         'above 0')
    shape = (strata.nx, strata.ny)
    gr = _Groups(groups, mobility, shape)
    if gr.mob.shape[1] != strata.nsed:
        raise ValueError(f'{gr.mob.shape[1]} mobilities for {strata.nsed} '
                         'sediments')
    h = np.array(top, np.float64)
    if not np.isfinite(h).all():
        raise ValueError('the surface has values that are not numbers')
    area = float(cellside) ** 2
    depth = float(mixing_depth)
    n, nsed, ncol = strata.count, strata.nsed, strata.ncol
    kx = np.zeros((len(gr.mob),) + shape)
    ky = np.zeros((len(gr.mob),) + shape)
    cx, cy = np.zeros(shape), np.zeros(shape)
    mix = np.zeros((ncol, nsed))
    share = np.zeros((ncol, nsed))
    inflow = np.zeros((ncol, nsed))
    mixed = np.zeros(ncol, np.bool_)
    _start_mixing(strata.store, n, depth, mix, share)
    seax = np.asarray(sealevel_curve.x)
    seay = np.asarray(sealevel_curve.y)
    if not len(seax):
        seax, seay = np.zeros(1), np.zeros(1)
    now = begin
    moved = 0.0
    substeps = 0
    number = 0.0
    while now < end:
        # The sub-steps that the rest of the step needs
        k = _fastest_size(
            h, -_curve_most(seax, -seay, 0, len(seax), now, end),
            _curve_most(seax, seay, 0, len(seax), now, end),
            gr.timed(_curve_most, now, end), gr.kind, gr.maps, gr.x, gr.y,
            gr.first, gr.mob)
        if not k > 0:
            break
        need = k * (end - now) / area / diffusion_number
        left = max(math.ceil(need * (1 - 1e-9)), 1)
        dt = (end - now) / left
        until = end if left == 1 else now + dt
        if not until > now:
            raise InputError('slope dispersion needs sub-steps too short for '
                             'the time of the run: the diffusivity is too '
                             'high or [stability] diffusion_number too low')
        substeps += 1
        number = max(number, k * dt / area)
        lam = dt / area
        sea = float(sealevel_curve.evaluate(0.5 * (now + until)))
        rate = gr.timed(_curve_mean, now, until)
        at = h  # Surface that sets the diffusivities
        for p in range(PASSES):
            _face_diffusivity(at, sea, rate, gr.kind, gr.maps, gr.x, gr.y,
                              gr.first, kx, ky)
            _face_mixture(at, lam, kx, ky, gr.mob, share, strata.basement,
                          cx, cy, bool(loose_basement))
            hs = solve_surface(h, cx[:-1], cy[:, :-1])
            order = np.argsort(-hs, axis=None, kind='stable')
            new = np.empty(shape)
            m = _move_sediment(order, hs, h, lam, kx, ky, gr.mob,
                               strata.store, n, strata.basement, depth,
                               mix, mixed, share, inflow, new,
                               p == PASSES - 1,
                               math.inf if loose_basement else 0.0)
            at = new
        h = at
        moved += m
        now = until
    _end_mixing(strata.store, n, mix, mixed)
    touched = strata.as_map(mixed)
    top[touched] = h[touched]
    if st is not None:
        from ..model.stability import DISPERSION
        st.record(DISPERSION, substeps, number, diffusion_number, 0)
    return moved, substeps
