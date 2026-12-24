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
"""Wind-blown sediment: the aeolian process (runs after paleoEnvironment).

Each [[paleoEnvironment.wind]] blows for its share of the step. On dry
ground (above sea level) the wind lifts the loose sand and carries it
downwind; the sand is laid where the wind can carry less (coarser or
rougher ground) and in water (up to the water surface; the rest blows
on). Ground is lifted down to water_table_height above sea level; of a
loose basement the classes the wind does not take stay on top as a lag.
The finer classes go up as dust and settle downwind as loess where no
sand saltates (dust falling on ground swept by saltating sand is lifted
again).

Physics (with the sources of the forms):
- friction velocity from the law of the wall, u* = kappa U / ln(z/z0),
  z0 = k_s/30 and k_s = roughness_factor x the mean grain diameter (Kok et
  al. 2012, eqs. 2.18, 2.21; k_s = D for a bed of one size, Bagnold 1938;
  2 to 5 D for mixed sand);
- fluid threshold of Shao and Lu (2000), u*ft = A_N sqrt(rho_p g D/rho_a +
  gamma/(rho_a D)), A_N = 0.111 (Kok et al. 2012, eq. 2.8); impact threshold
  impact_ratio x u*ft (0.8 on Earth, Bagnold 1941);
- raised by soil moisture (Fecan et al. 1999): x sqrt(1 + 1.21 (w -
  w')^0.68) above w' = 0.0014 clay^2 + 0.17 clay (w gravimetric %, clay %);
  and by roughness elements (Raupach et al. 1993, Kok et al. 2012, eq.
  4.6): x sqrt((1 - m sigma lambda)(1 + m beta lambda));
- saturated flux once u* passes the fluid threshold (Kok et al. 2012,
  Table 2.1): Duran et al. (2011) Q = C rho_a/g u*it (u*^2 - u*it^2),
  C = 5; or Kawamura (1951) Q = C rho_a/g u*^3 (1 - u*it^2/u*^2)(1 +
  u*it/u*), C = 2.78. The flux saturates over 1-20 m (Kok et al. 2012),
  less than a cell, so every cell carries the flux its wind and ground
  allow, as far as the supply lets it (transport-capacity routing of the
  Exner equation, upwind); on beaches moisture stretches the saturation
  over tens to over a hundred metres (Delgado-Fernandez 2010): with a
  critical_fetch Fc the capacity at a fetch F from the water edge
  (measured along the wind to the cell's downwind side) is x sin(pi/2
  F/Fc) below Fc (Bauer and Davidson-Arnott 2003, eq. 2a); with slabs
  this factor is the probability a picked slab is lifted;
- dust (grains finer than dust_diameter, 62.5 microns, Kok et al. 2012):
  vertical flux F = alpha Q (Marticorena and Bergametti 1995, through Kok
  et al. 2012, eq. 4.14), carried downwind and laid as exp(-x/L) with L =
  U 2 epsilon/w^2 (Tsoar and Pye 1987, eqs. 7-8) and w the Stokes settling
  velocity (Salles et al. 2011, eq. 5 with C_D = 24/Re);
- dunes = "slabs": the slab model of Werner (1995) on grids of metres:
  slabs of slab_aspect x the cell side are picked at random, moved
  slab_jump cells downwind and laid with probability deposit_on_sand or
  deposit_on_bare; slabs that enter the shadow zone (shadow_angle in the
  lee) are laid there; slopes above angle_of_repose avalanche (on the
  lattice the step allowed between neighbours is tan(angle_of_repose) cs
  rounded to whole slabs: 2 slabs for 30 degrees and slab_aspect 1/3, as
  in Werner 1995). The number of moves of a step follows from the flux: each move carries h cs^2 over
  slab_jump cs, so a flux q (m3/m/s) over a time T makes q T/(h slab_jump
  cs) moves per cell of sand.

Maps of the step: AEOLIAN_FLUX (m3 per m width per year of sand, over the
step, bulk), AEOLIAN_EROSION (m lifted, sand and dust), AEOLIAN_DEPOSITION
(m of sand laid), and with dust AEOLIAN_DUST (m of dust laid).
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

from ..io.records import Record
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes.base import Process
from .._jit import HAVE_NUMBA, njit

KAPPA = 0.40          # von Karman (Kok et al. 2012)
GRAVITY = 9.81
A_N = 0.111           # Shao and Lu (2000), Kok et al. 2012 eq. 2.8
SECONDS_PER_KA = 1000.0 * 365.25 * 86400.0
SECONDS_PER_YEAR = 365.25 * 86400.0
KNOT = 0.514444       # m/s
LAWS = ('duran', 'kawamura')
COEFFICIENT = {'duran': 5.0, 'kawamura': 2.78}
MAPS = ('AEOLIAN_FLUX', 'AEOLIAN_EROSION', 'AEOLIAN_DEPOSITION')


def aeolian_on(s) -> bool:
    return bool(s.winds)


def map_names(s):
    if not s.winds:
        return []
    return list(MAPS) + (['AEOLIAN_DUST'] if s.aeolian.dust_efficiency > 0
                         else [])


# ------------------------------------------------------------- physics

def fluid_threshold(d, grain_density, air_density, cohesion):
    """u*ft (m/s) of a dry bare bed of grains of diameter d (m), Shao and
    Lu (2000)"""
    return A_N * math.sqrt(grain_density * GRAVITY * d / air_density +
                           cohesion / (air_density * d))


def moisture_factor(moisture, clay):
    """Rise of the threshold with the gravimetric soil moisture (%) for a
    clay content (%) (Fecan et al. 1999)"""
    w0 = 0.0014 * clay * clay + 0.17 * clay
    if moisture <= w0:
        return 1.0
    return math.sqrt(1.0 + 1.21 * (moisture - w0) ** 0.68)


def roughness_factor(density, basal_frontal, drag_ratio, peak):
    """Rise of the threshold with the roughness density lambda of
    non-erodible elements (Raupach et al. 1993; Kok et al. 2012, eq. 4.6)"""
    a = 1.0 - peak * basal_frontal * density
    return math.sqrt(a * (1.0 + peak * drag_ratio * density))


def friction_velocity(speed, height, z0):
    return KAPPA * speed / math.log(height / z0)


def saturated_flux(law, coef, air_density, ustar, uft, uit):
    """Q (kg/m/s) of one grain size: 0 below the fluid threshold"""
    if ustar <= uft:
        return 0.0
    a = coef * air_density / GRAVITY
    if law == 0:   # Duran et al. (2011)
        return a * uit * (ustar * ustar - uit * uit)
    r = uit / ustar  # Kawamura (1951)
    return a * ustar ** 3 * (1.0 - r * r) * (1.0 + r)


def stokes_velocity(d, grain_density, air_density, viscosity):
    """Settling velocity (m/s) of a dust grain of diameter d (m)"""
    return (grain_density - air_density) * GRAVITY * d * d / (18.0 *
                                                              viscosity)


def dust_travel(speed, exchange, w):
    """Mean travel L (m) of dust settling at w in a wind of speed (m/s)
    with turbulent exchange epsilon (m2/s): L = U 2 eps / w^2 (Tsoar and
    Pye 1987)"""
    return speed * 2.0 * exchange / (w * w)


def drift_potential(speed, share):
    """Drift potential (vector units) of a wind of speed (m/s at 10 m)
    blowing share of the time: U^2 (U - Ut) f, U in knots, Ut = 12 knots
    (Fryberger and Dean 1979, through Kok et al. 2012, eq. 3.2)"""
    u = speed / KNOT
    return u * u * (u - 12.0) * share if u > 12.0 else 0.0


def repose_step(angle, cs, h):
    """Largest height step between neighbour cells on the slab lattice:
    tan(angle) cs rounded to whole slabs of thickness h (at least one)"""
    n = max(1, int(round(math.tan(math.radians(angle)) * cs / h)))
    return n * h * (1.0 + 1e-9)


def direction(blows_from):
    """Unit vector the wind blows toward (x east, y north)"""
    a = math.radians(blows_from)
    return -math.sin(a), -math.cos(a)


# ---------------------------------------------------- column kernels

@njit
def _available(store, count, rock, c, mobile, above, depth, loose_base, out):
    """Thickness (m) of each mobile class within depth m below the surface
    and within the top `above` m (above the water table); out[i] receives
    it"""
    nsed = store.shape[2]
    for i in range(nsed):
        out[i] = 0.0
    room = depth
    if above < room:
        room = above
    if room <= 0:
        return
    layer = count
    while layer > 0 and room > 0:
        layer -= 1
        t = 0.0
        for i in range(nsed):
            t += store[c, layer, i]
        if t <= 0:
            continue
        f = 1.0 if t <= room else room / t
        for i in range(nsed):
            if mobile[i]:
                out[i] += store[c, layer, i] * f
        room -= t * f
    if room > 0 and loose_base:
        for i in range(nsed):
            if mobile[i]:
                out[i] += rock[c, i] * room


@njit
def _take(store, count, rock, c, want, loose_base):
    """Take want[i] (m) of each class from the top layers of column c down
    (the basement as a loose substrate when loose_base: the basement
    stripped is the least that holds what is still wanted, and what it
    holds of the other classes, those the wind cannot lift among them, is
    left on top as a lag). Returns the thickness taken."""
    nsed = store.shape[2]
    taken = 0.0
    left = 0.0
    for i in range(nsed):
        left += want[i]
    layer = count
    while layer > 0 and left > 0:
        layer -= 1
        for i in range(nsed):
            w = want[i]
            if w <= 0:
                continue
            a = np.float64(store[c, layer, i])
            g = w if w < a else a
            store[c, layer, i] = a - g
            want[i] = w - g
            left -= g
            taken += g
    if left > 1e-12 and loose_base:
        tb = 0.0
        for i in range(nsed):
            if want[i] > 0 and rock[c, i] > 0:
                x = want[i] / rock[c, i]
                if x > tb:
                    tb = x
        for i in range(nsed):
            lag = rock[c, i] * tb - want[i]
            if lag > 0:
                store[c, count - 1, i] += lag
            taken += want[i]
            want[i] = 0.0
    return taken


@njit
def _lay_top(store, count, c, load):
    nsed = store.shape[2]
    t = 0.0
    for i in range(nsed):
        store[c, count - 1, i] += load[i]
        t += load[i]
    return t


# -------------------------------------------------------- the routing

@njit
def _order(nx, ny, sx, sy):
    """Cells in downwind order (c = j nx + i)"""
    key = np.empty(nx * ny)
    for j in range(ny):
        for i in range(nx):
            key[j * nx + i] = sx * i + sy * j
    return np.argsort(key, kind='mergesort')


@njit
def _route_sand(store, count, rock, nx, ny, order, sx, sy, wx, wy, dry, room,
                floor, depth, loose_base, mobile, diam, uft, uit, law, coef,
                air_density, speed, height, rough, conv, fetch, flux_out,
                eroded, laid):
    """One wind over the step: transport-capacity routing of the sand
    downwind (all volumes as thickness over a cell, m). conv: kg/m/s of
    flux -> m carried out of a cell over the wind's time. A wet cell
    (not dry) keeps the sand blown in up to room (m, its water depth) and
    passes the rest on. flux_out (n) receives what is carried out of each
    cell, eroded and laid (n) the thickness taken and laid. Returns what
    is blown off the grid."""
    nsed = store.shape[2]
    n = nx * ny
    inc = np.zeros((n, nsed))
    av = np.zeros(nsed)
    out = np.zeros(nsed)
    want = np.zeros(nsed)
    gone = 0.0
    a = coef * air_density / GRAVITY
    for o in range(n):
        c = order[o]
        i = c % nx
        j = c // nx
        tin = 0.0
        for k in range(nsed):
            tin += inc[c, k]
        if not dry[c]:
            if tin <= 0:
                continue
            f = room[c] / tin if room[c] < tin else 1.0
            sent = 0.0
            for k in range(nsed):
                out[k] = inc[c, k] * (1.0 - f)
                inc[c, k] *= f
                sent += out[k]
            laid[c] += _lay_top(store, count, c, inc[c])
            for k in range(nsed):
                inc[c, k] = 0.0
        else:
            sent = _cell(store, count, rock, c, inc, av, out, want, mobile,
                         diam, uft, uit, law, a, floor[c], depth, loose_base,
                         speed, height, rough, conv * fetch[c], eroded,
                         laid)
        flux_out[c] += sent
        if sent <= 0:
            continue
        ii = i + sx
        jj = j + sy
        for k in range(nsed):
            if out[k] <= 0:
                continue
            if wx > 0:
                if 0 <= ii < nx:
                    inc[j * nx + ii, k] += out[k] * wx
                else:
                    gone += out[k] * wx
            if wy > 0:
                if 0 <= jj < ny:
                    inc[jj * nx + i, k] += out[k] * wy
                else:
                    gone += out[k] * wy
    return gone


@njit
def _cell(store, count, rock, c, inc, av, out, want, mobile, diam, uft, uit,
          law, a, floor, depth, loose_base, speed, height, rough, conv,
          eroded, laid):
    """A dry cell: carry out the capacity of each class (out), take the
    shortfall from the bed or lay the excess. Returns the thickness sent
    on."""
    nsed = store.shape[2]
    for k in range(nsed):
        out[k] = 0.0
    tin = 0.0
    for k in range(nsed):
        tin += inc[c, k]
    _available(store, count, rock, c, mobile, floor, depth, loose_base, av)
    tot = tin
    dm = 0.0
    for k in range(nsed):
        tot += av[k]
        dm += (av[k] + inc[c, k]) * diam[k]
    if tot <= 0:
        return 0.0
    dm /= tot
    ustar = KAPPA * speed / math.log(height / (rough * dm / 30.0))
    sent = 0.0
    for k in range(nsed):
        m = av[k] + inc[c, k]
        if m <= 0 or ustar <= uft[k]:
            continue
        u = uit[k]
        if law == 0:
            q = a * u * (ustar * ustar - u * u)
        else:
            r = u / ustar
            q = a * ustar ** 3 * (1.0 - r * r) * (1.0 + r)
        cap = q * conv * m / tot
        out[k] = cap if cap < m else m
        sent += out[k]
    dep = 0.0
    tk = 0.0
    for k in range(nsed):
        d = inc[c, k] - out[k]
        if d > 0:
            inc[c, k] = d
            dep += d
            want[k] = 0.0
        else:
            inc[c, k] = 0.0
            want[k] = -d
            tk += -d
    if dep > 0:
        laid[c] += _lay_top(store, count, c, inc[c])
    if tk > 0:
        eroded[c] += _take(store, count, rock, c, want, loose_base)
    return sent


@njit
def _fetch_factor(dry, order, nx, ny, sx, sy, cs, ax, ay, wx, wy, fc):
    """sin(pi/2 F/Fc) below Fc (Bauer and Davidson-Arnott 2003, eq. 2a),
    F the distance along the wind from the water edge to the downwind side
    of a dry cell: 0 in water, + cs ax (cs ay) per cell crossed along x
    (y), weighted as the routing splits the flux (along a straight water
    edge this gives the distance along the wind, cs / ax per column). An
    upwind neighbour off the grid is taken as continuing the other one
    (+ cs / ax or cs / ay from it); with neither, the ground is saturated."""
    n = nx * ny
    big = 1e30
    F = np.full(n, big)
    out = np.ones(n)
    for o in range(n):
        c = order[o]
        if not dry[c]:
            F[c] = 0.0
            continue
        i = c % nx
        j = c // nx
        ii = i - sx
        jj = j - sy
        hx = wx > 0 and 0 <= ii < nx
        hy = wy > 0 and 0 <= jj < ny
        if hx and (hy or wy <= 0):
            f = wx * (F[j * nx + ii] + cs * ax)
            if hy:
                f += wy * (F[jj * nx + i] + cs * ay)
        elif hy and wx <= 0:
            f = F[jj * nx + i] + cs * ay
        elif hx:
            f = F[j * nx + ii] + cs / ax
        elif hy:
            f = F[jj * nx + i] + cs / ay
        else:
            f = big
        F[c] = f
        if f < fc:
            out[c] = math.sin(0.5 * math.pi * f / fc)
    return out


@njit
def _route_dust(store, count, nx, ny, order, sx, sy, wx, wy, emit, keep,
                trap, laid):
    """Carry the dust emitted in each cell (emit (n, nsed), m) downwind;
    a cell where trap is set keeps the share keep[i] of the load of class
    i that crosses it (where sand saltates the dust that falls is lifted
    again). laid (n) receives the thickness laid. Returns the thickness
    carried off the grid (m over a cell)."""
    nsed = store.shape[2]
    n = nx * ny
    load = np.zeros((n, nsed))
    dep = np.zeros(nsed)
    gone = 0.0
    for o in range(n):
        c = order[o]
        i = c % nx
        j = c // nx
        any_ = False
        for k in range(nsed):
            d = load[c, k] * keep[k] if trap[c] else 0.0
            dep[k] = d
            load[c, k] = load[c, k] - d + emit[c, k]
            if d > 0:
                any_ = True
        if any_:
            laid[c] += _lay_top(store, count, c, dep)
        ii = i + sx
        jj = j + sy
        for k in range(nsed):
            x = load[c, k]
            if x <= 0:
                continue
            if wx > 0:
                if 0 <= ii < nx:
                    load[j * nx + ii, k] += x * wx
                else:
                    gone += x * wx
            if wy > 0:
                if 0 <= jj < ny:
                    load[jj * nx + i, k] += x * wy
                else:
                    gone += x * wy
    return gone


# ------------------------------------------------------- slab model

@njit
def _seed(s):
    np.random.seed(s)


# The slab hops draw from the generator of the compiled code (numba keeps its
# own; plain Python that of numpy). Its state stays with the process, so that
# a restart goes on with the same numbers.
_COMPILED = HAVE_NUMBA and os.environ.get('NUMBA_DISABLE_JIT', '0') in ('',
                                                                       '0')


def _rng_state():
    if _COMPILED:
        from numba import _helperlib
        return _helperlib.rnd_get_state(_helperlib.rnd_get_np_state_ptr())
    return np.random.get_state()


def _set_rng_state(state):
    if _COMPILED:
        from numba import _helperlib
        _helperlib.rnd_set_state(_helperlib.rnd_get_np_state_ptr(), state)
    else:
        np.random.set_state(state)


@njit
def _shadowed(z, nx, ny, i, j, di, dj, tan_shadow, cs, periodic, zmax):
    """Is cell (i, j) in the lee shadow of a cell upwind of it?"""
    zc = z[j * nx + i]
    m = nx if di != 0 else ny
    for d in range(1, m):
        if zmax - zc - d * cs * tan_shadow < 0:
            return False
        ii = i - di * d
        jj = j - dj * d
        if periodic:
            ii %= nx
            jj %= ny
        elif ii < 0 or ii >= nx or jj < 0 or jj >= ny:
            return False
        if z[jj * nx + ii] - zc - d * cs * tan_shadow >= 0:
            return True
    return False


@njit
def _has_slab(res, c, h):
    t = 0.0
    for k in range(res.shape[1]):
        t += res[c, k]
    return t >= h * (1.0 - 1e-9), t


@njit
def _move(res, z, a, b, h):
    """Move a slab (thickness h) of loose sand from cell a to cell b in
    proportion to the loose sand of a (only whole slabs move)"""
    ok, t = _has_slab(res, a, h)
    if not ok:
        return False
    f = h / t
    if f > 1.0:
        f = 1.0
    for k in range(res.shape[1]):
        x = res[a, k] * f
        res[a, k] -= x
        res[b, k] += x
    z[a] -= h
    z[b] += h
    return True


@njit
def _lowest(z, nx, ny, c, periodic):
    i = c % nx
    j = c // nx
    best = -1
    zb = z[c]
    for e in range(4):
        ii = i + (1 if e == 0 else (-1 if e == 1 else 0))
        jj = j + (1 if e == 2 else (-1 if e == 3 else 0))
        if periodic:
            ii %= nx
            jj %= ny
        elif ii < 0 or ii >= nx or jj < 0 or jj >= ny:
            continue
        k = jj * nx + ii
        if z[k] < zb:
            zb = z[k]
            best = k
    return best, zb


@njit
def _highest(z, nx, ny, c, periodic):
    i = c % nx
    j = c // nx
    best = -1
    zb = z[c]
    for e in range(4):
        ii = i + (1 if e == 0 else (-1 if e == 1 else 0))
        jj = j + (1 if e == 2 else (-1 if e == 3 else 0))
        if periodic:
            ii %= nx
            jj %= ny
        elif ii < 0 or ii >= nx or jj < 0 or jj >= ny:
            continue
        k = jj * nx + ii
        if z[k] > zb:
            zb = z[k]
            best = k
    return best, zb


@njit
def _settle_down(res, z, nx, ny, c, h, limit, periodic):
    """After a slab is laid at c: move slabs down the steepest descent
    while a slope is above the angle of repose"""
    for _ in range(nx + ny):
        b, zb = _lowest(z, nx, ny, c, periodic)
        if b < 0 or z[c] - zb <= limit:
            return
        if not _move(res, z, c, b, h):
            return
        c = b


@njit
def _settle_up(res, z, nx, ny, c, h, limit, periodic):
    """After a slab is taken from c: move slabs from the higher
    neighbours, up the steepest gradient, while a slope is above the angle
    of repose"""
    for _ in range(nx + ny):
        b, zb = _highest(z, nx, ny, c, periodic)
        if b < 0 or zb - z[c] <= limit:
            return
        if not _move(res, z, b, c, h):
            return
        c = b


@njit
def _slabs(res, z, dry, nx, ny, di, dj, jump, p_sand, p_bare, h,
           tan_shadow, limit, cs, periodic, shelter, hops, lift):
    """Werner (1995) slabs: make hops slab hops of jump cells along (di,
    dj); res (n, nsed) the loose sand, z (n) the surface; lift (n) the
    probability a picked slab is lifted (the fetch factor; no draw where
    it is 1). Returns the m3 blown off the grid (open edges)."""
    n = nx * ny
    nsed = res.shape[1]
    tmp = np.zeros(nsed)
    gone = 0.0
    done = 0
    tries = 0
    zmax = z.max()
    while done < hops and tries < 50 * hops + 1000:
        tries += 1
        if tries % 4096 == 0:
            zmax = z.max()
        c = np.random.randint(0, n)
        if not dry[c]:
            continue
        ok, t = _has_slab(res, c, h)
        if not ok:
            continue
        if lift[c] < 1.0 and np.random.random() >= lift[c]:
            continue
        i = c % nx
        j = c // nx
        if shelter and _shadowed(z, nx, ny, i, j, di, dj, tan_shadow, cs,
                                 periodic, zmax):
            continue
        # lift the slab
        f = h / t if h < t else 1.0
        for k in range(nsed):
            tmp[k] = res[c, k] * f
            res[c, k] -= tmp[k]
        z[c] -= h
        _settle_up(res, z, nx, ny, c, h, limit, periodic)
        vol = h
        while True:
            done += 1
            i += di * jump
            j += dj * jump
            if periodic:
                i %= nx
                j %= ny
            elif i < 0 or i >= nx or j < 0 or j >= ny:
                gone += vol
                break
            b = j * nx + i
            if not dry[b]:
                p = 1.0
            elif _shadowed(z, nx, ny, i, j, di, dj, tan_shadow, cs,
                           periodic, zmax):
                p = 1.0
            else:
                p = p_sand if _has_slab(res, b, h)[0] else p_bare
            if np.random.random() < p:
                for k in range(nsed):
                    res[b, k] += tmp[k]
                z[b] += vol
                if z[b] > zmax:
                    zmax = z[b]
                if dry[b]:
                    _settle_down(res, z, nx, ny, b, h, limit, periodic)
                break
            if done >= 50 * hops:
                return gone
    return gone


# -------------------------------------------------------- the process

class Aeolian(Process):
    rng = None  # state of the slab model's random generator
    name = 'aeolian'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        es = cfg.environment
        a = es.aeolian
        self.a = a
        ng = len(cfg.provenance.sources) if cfg.provenance.on else 1
        diam = np.asarray(cfg.diameters, np.float64) * 1e-3  # m
        self.ng = ng
        self.diam_class = diam
        nsed = len(diam) * ng
        self.diam = np.repeat(diam, ng)
        self.dust = self.diam < a.dust_diameter * 1e-3
        self.sand = ~self.dust
        f = moisture_factor(a.soil_moisture, a.clay_content)
        if a.roughness_density > 0:
            f *= roughness_factor(a.roughness_density, a.basal_frontal_ratio,
                                  a.drag_ratio, a.peak_shear_factor)
        self.factor = f
        self.uft = np.array([fluid_threshold(d, a.grain_density,
                                             a.air_density, a.cohesion) * f
                             for d in self.diam])
        self.uit = self.uft * a.impact_ratio
        self.law = LAWS.index(a.flux_law)
        self.coef = (a.flux_coefficient if a.flux_coefficient is not None
                     else COEFFICIENT[a.flux_law])
        self.w = np.array([stokes_velocity(d, a.grain_density, a.air_density,
                                           a.air_viscosity)
                           for d in self.diam])
        self.nsed = nsed
        self.eroded = 0.0             # m3 lifted, sand and dust
        self.laid = 0.0               # m3
        self.gone = 0.0               # m3 of sand off the grid
        self.dust_out = 0.0           # m3 of dust lifted
        self.dust_laid = 0.0          # m3
        self.dust_gone = 0.0          # m3
        self.seeded = False
        self.hops = 0                 # slab hops over the run

    def describe(self):
        es = self.cfg.environment
        a = self.a
        g = format_g
        self.say(f'  aeolian: {len(es.winds)} wind(s) at {g(a.wind_height)} '
                 f'm; flux of {a.flux_law} (C = {g(self.coef)}), impact '
                 f'threshold {g(a.impact_ratio)} x fluid; air '
                 f'{g(a.air_density)} kg/m3, grains {g(a.grain_density)} '
                 f'kg/m3, cohesion {g(a.cohesion)} N/m, roughness '
                 f'{g(a.roughness_factor)} x diameter; threshold x '
                 f'{g(self.factor)} (moisture and roughness); deposit '
                 f'{g(a.dry_density)} kg/m3' +
                 (f'; dunes as slabs (jump {a.slab_jump}, laid '
                  f'{g(a.deposit_on_sand)} on sand, {g(a.deposit_on_bare)} '
                  f'on bare ground, shadow {g(a.shadow_angle)} deg, repose '
                  f'{g(a.angle_of_repose)} deg, {a.slab_edges} edges)'
                  if a.dunes == 'slabs' else ''))
        dc = self.diam_class
        th = ', '.join(f'{g(d * 1e3)} mm {g(self.uft[k * self.ng])}'
                       for k, d in enumerate(dc)
                       if not self.dust[k * self.ng])
        self.say(f'    fluid thresholds (m/s): {th}')
        if a.critical_fetch > 0:
            self.say(f'    critical fetch {g(a.critical_fetch)} m from the '
                     'water edge: capacity x sin(pi/2 F/Fc) below it')
        if a.dust_efficiency > 0:
            self.say(f'    dust finer than {g(a.dust_diameter)} mm: '
                     f'{g(a.dust_efficiency)} 1/m x the sand flux, '
                     f'turbulent exchange {g(a.turbulent_exchange)} m2/s')
        dp = []
        rx = ry = 0.0
        for w in es.winds:
            ex, ey = direction(w.blows_from)
            ust = friction_velocity(w.speed, a.wind_height,
                                    a.roughness_factor * self._d_ref() / 30)
            line = (f'    wind from {g(w.blows_from)} deg: {g(w.speed)} m/s '
                    f'for {g(w.time_share * 100)} % of the time, u* '
                    f'{g(ust)} m/s')
            if a.dust_efficiency > 0:
                ls = [dust_travel(w.speed, a.turbulent_exchange, self.w[k])
                      for k in range(self.nsed) if self.dust[k]]
                line += ', dust travel ' + ' '.join(
                    f'{g(x * 1e-3)}' for x in ls[::self.ng]) + ' km'
            if a.wind_height == 10:
                d = drift_potential(w.speed, w.time_share)
                dp.append(d)
                rx += d * ex
                ry += d * ey
                line += f', drift potential {g(d)}'
            self.say(line)
        if dp and sum(dp) > 0:
            self.say(f'    resultant / total drift potential: '
                     f'{g(math.hypot(rx, ry))} / {g(sum(dp))}')

    def _fetch(self, dry, order, nx, sx, sy, ax, ay, wx, wy, cs):
        """Capacity factor of each cell for the fetch from the water edge
        (1 everywhere without critical_fetch)"""
        n = dry.size
        fc = self.a.critical_fetch
        if fc <= 0:
            return np.ones(n)
        return _fetch_factor(dry, order, nx, n // nx, sx, sy, cs, ax, ay,
                             wx, wy, fc)

    def _d_ref(self):
        """Mean diameter of the sand classes (m), for the log"""
        d = self.diam[self.sand]
        return float(d.mean()) if d.size else 1e-3

    def run(self, t, s) -> bool:
        cfg = self.cfg
        es = cfg.environment
        a = self.a
        nx, ny = s.top.shape
        n = nx * ny
        if 'AEOLIAN_FLUX' not in s.env_maps:
            write_initial_maps(s, es)
        dur = float(t.duration)
        if dur <= 0:
            return True
        curve = cfg.time.sealevel_curve
        sea = float(curve(t.begin))
        cs = float(s.cellside)
        area = cs * cs
        p = s.strata
        z = np.asarray(s.top, np.float64).ravel(order='F').copy()
        flux = np.zeros(n)      # m3 per m width over the step
        eroded = np.zeros(n)
        laid = np.zeros(n)
        dust_laid = np.zeros(n)
        depth = a.erodible_depth if a.erodible_depth > 0 else 1e30
        tmid = 0.5 * (float(t.begin) + float(t.end))
        for w in es.winds:
            factor = (float(w.speed_curve(tmid, 1.0))
                      if w.speed_curve is not None else 1.0)
            speed = w.speed * factor
            T = w.time_share * dur * SECONDS_PER_KA
            if T <= 0 or speed <= 0:
                continue
            ex, ey = direction(w.blows_from)
            dry = z > sea
            above = np.maximum(z - (sea + a.water_table_height), 0.0)
            ero = np.zeros(n)
            lay = np.zeros(n)
            if a.dunes == 'slabs':
                self._slabs(p, nx, ny, z, dry, above, depth, speed, T, ex,
                            ey, cs, ero, lay, flux)
            else:
                sx = 1 if ex > 1e-12 else (-1 if ex < -1e-12 else 0)
                sy = 1 if ey > 1e-12 else (-1 if ey < -1e-12 else 0)
                ax = abs(ex) if sx else 0.0
                ay = abs(ey) if sy else 0.0
                wx, wy = ax / (ax + ay), ay / (ax + ay)
                order = _order(nx, ny, sx, sy)
                width = cs * (ax + ay)
                # kg/m/s of flux -> m of thickness carried out of a cell
                conv = width * T / (a.dry_density * area)
                fo = np.zeros(n)
                room = np.maximum(sea - z, 0.0)
                self.gone += _route_sand(
                    p.store, p.count, p.basement, nx, ny, order, sx, sy,
                    wx, wy, dry, room, above, depth, a.loose_basement,
                    self.sand, self.diam, self.uft,
                    self.uit, self.law, self.coef, a.air_density, speed,
                    a.wind_height, a.roughness_factor, conv,
                    self._fetch(dry, order, nx, sx, sy, ax, ay, wx, wy, cs),
                    fo, ero, lay) * area
                flux += fo * area / width
                if a.dust_efficiency > 0:
                    # dust lifted (m) = alpha Q T / density, Q = fo / conv
                    em = (fo / conv) * a.dust_efficiency * T / a.dry_density
                    dl = np.zeros(n)
                    self._dust(p, nx, ny, order, sx, sy, wx, wy, ax + ay,
                               dry, np.maximum(above - ero, 0.0),
                               np.maximum(depth - ero, 0.0), em, speed, cs,
                               fo <= 0, dl, ero)
                    dust_laid += dl
                    z += dl
            z += lay - ero
            eroded += ero
            laid += lay
        s.top[...] = z.reshape((nx, ny), order='F').astype(REAL)
        self.eroded += float(eroded.sum()) * area
        self.laid += float(laid.sum()) * area
        self.dust_laid += float(dust_laid.sum()) * area
        g = lambda x: np.asarray(x, np.float64).reshape(
            (nx, ny), order='F').astype(REAL)
        m = s.env_maps
        m['AEOLIAN_FLUX'] = self.step_map(  # m3/m/a
            t, 'AEOLIAN_FLUX', g(flux / (dur * 1000.0)), mean=True)
        m['AEOLIAN_EROSION'] = self.step_map(t, 'AEOLIAN_EROSION', g(eroded))
        m['AEOLIAN_DEPOSITION'] = self.step_map(t, 'AEOLIAN_DEPOSITION',
                                                g(laid))
        if a.dust_efficiency > 0:
            m['AEOLIAN_DUST'] = self.step_map(t, 'AEOLIAN_DUST', g(dust_laid))
        if not np.all(np.isfinite(s.top)):
            i = int(np.argmax(~np.isfinite(s.top.ravel(order='F'))))
            return self.not_number(t, 'surface', i % nx, i // nx)
        return True

    def _dust(self, p, nx, ny, order, sx, sy, wx, wy, span, dry, above,
              depth, em, speed, cs, trap, dust_laid, eroded):
        """Lift the dust of each cell (em: m the sand flux can lift), carry
        it downwind and lay it (dust_laid, m); eroded (m) gains what is
        lifted"""
        a = self.a
        n = nx * ny
        nsed = self.nsed
        emit = np.zeros((n, nsed))
        av = np.zeros(nsed)
        want = np.zeros(nsed)
        for c in np.nonzero(em > 0)[0]:
            if not dry[c]:
                continue
            _available(p.store, p.count, p.basement, c, self.dust,
                       above[c], depth[c],
                       a.loose_basement, av)
            tot = av.sum()
            if tot <= 0:
                continue
            m = min(em[c], tot)
            want[:] = av * (m / tot)
            emit[c] = want
            eroded[c] += _take(p.store, p.count, p.basement, c, want,
                                  a.loose_basement)
        area = cs * cs
        self.dust_out += float(emit.sum()) * area
        ds = cs / span
        keep = np.zeros(nsed)
        for k in range(nsed):
            if self.dust[k]:
                L = dust_travel(speed, a.turbulent_exchange, self.w[k])
                keep[k] = -math.expm1(-ds / L)
        self.dust_gone += _route_dust(p.store, p.count, nx, ny, order, sx, sy,
                                      wx, wy, emit, keep, trap,
                                      dust_laid) * area

    def _slabs(self, p, nx, ny, top, dry, above, depth, speed, T, ex, ey,
               cs, eroded, laid, flux):
        a = self.a
        if not self.seeded:
            _seed(a.random_seed)
            self.seeded = True
        elif self.rng is not None:
            _set_rng_state(self.rng)
        n = nx * ny
        nsed = self.nsed
        # along the grid axis nearest the wind
        if abs(ex) >= abs(ey):
            di, dj = (1 if ex > 0 else -1), 0
        else:
            di, dj = 0, (1 if ey > 0 else -1)
        res = np.zeros((n, nsed))
        av = np.zeros(nsed)
        for c in range(n):
            if dry[c]:
                _available(p.store, p.count, p.basement, c, self.sand,
                           above[c], depth,
                           a.loose_basement, av)
                res[c] = av
        start = res.copy()
        h = a.slab_aspect * cs
        tot = res.sum(axis=1)
        sandy = int((tot >= h * (1 - 1e-9)).sum())
        if sandy == 0:
            return
        comp = res.sum(axis=0)
        comp = comp / comp.sum()
        dm = float((comp * self.diam).sum())
        ust = friction_velocity(speed, a.wind_height,
                                a.roughness_factor * dm / 30.0)
        q = sum(comp[k] * saturated_flux(self.law, self.coef, a.air_density,
                                         ust, self.uft[k], self.uit[k])
                for k in range(nsed) if comp[k] > 0)
        qv = q / a.dry_density           # m3/m/s
        hops = int(round(sandy * qv * T / (h * a.slab_jump * cs)))
        self.hops += hops
        if hops <= 0:
            return
        z = top.copy()
        gone = _slabs(res, z, dry, nx, ny, di, dj, a.slab_jump,
                      a.deposit_on_sand, a.deposit_on_bare, h,
                      math.tan(math.radians(a.shadow_angle)),
                      repose_step(a.angle_of_repose, cs, h), cs,
                      a.slab_edges == 'periodic', a.shadow_shelter, hops,
                      self._fetch(dry, _order(nx, ny, di, dj), nx, di, dj,
                                  abs(di), abs(dj), abs(di), abs(dj), cs))
        self.rng = _rng_state()
        self.gone += gone * cs * cs
        d = res - start
        want = np.zeros(nsed)
        for c in np.nonzero(np.abs(d).sum(axis=1) > 0)[0]:
            loss = np.maximum(-d[c], 0.0)
            gain = np.maximum(d[c], 0.0)
            if loss.sum() > 0:
                want[:] = loss
                eroded[c] += _take(p.store, p.count, p.basement, c, want,
                                  a.loose_basement)
            if gain.sum() > 0:
                laid[c] += _lay_top(p.store, p.count, c, gain)
        flux += np.where(tot >= h * (1 - 1e-9), qv * T, 0.0)

    def report_totals(self):
        g = format_g
        sand = self.eroded - self.dust_out
        self.say(f'  aeolian: sand {g(sand * 1e-9)} km3 lifted, '
                 f'{g(self.laid * 1e-9)} km3 laid, '
                 f'{g(self.gone * 1e-9)} km3 blown off the grid' +
                 (f'; dust {g(self.dust_out * 1e-9)} km3 lifted, '
                  f'{g(self.dust_laid * 1e-9)} km3 laid as loess, '
                  f'{g(self.dust_gone * 1e-9)} km3 carried off the grid'
                  if self.a.dust_efficiency > 0 else ''))


def write_initial_maps(s, es):
    shape = s.top.shape
    for name in map_names(es):
        if name not in s.carried:
            s.writer.write(Record(name, np.zeros(shape, REAL)))
