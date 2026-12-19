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
"""The active layer of the carbonate platform (after Hidding et al. 2026,
Sect. 2.4 and 3, who follow Paola et al. 1992).

Loose sediment of each factory f, Cf (m), lies in a layer on the sea
floor. It is fed by what the factory makes and by the breakdown of older
deposit, moves with the flux

    qf = Cf (-slope_transport_f grad(eta) + vf(w) n)

(eta the sea floor, w the water depth, vf(w) = drift_speed_f e^(-k w)
tanh(k w) the wave drift of their eq. 14 and n its direction: a fixed
azimuth, as in their atoll runs, or the unit vector up the slope, towards
the shallows, our option), and
settles with half-life t: dCf/dt = -div qf + Sf - (ln 2 / t) Cf. Without
production and with enough deposit to break down at rate r, Cf tends to
r t / ln 2 (eq. 9 of Hidding et al. 2026), and the sea floor diffuses
with D = slope_transport Cf.

Numerics (our own; transport_solver = "exact"): the flux is written in conservation form on the
faces of the grid with first-order upwinding (nothing is lost or made),
in sub-steps that keep the Courant number of the flux and of the
diffusion of the floor below 1/2 and are no longer than the half-life; within each sub-step the source and the
settling are integrated exactly, and what settles raises the floor at
once, so the slope the next sub-step sees is the new one. Beyond the grid
the layer is periodic along an axis whose edges are "wrap", and nothing
crosses the other edges. With transport_solver "euler" or "rk4" the
whole rate (flux, source and settling) is stepped by forward Euler or
fourth-order Runge-Kutta, as CarboKitten does, and with transport_substeps
n the step is cut into n sub-steps whatever the Courant number. A factory
may have further wave fields (drift_fields: azimuth, speed, decay), whose
drifts add as vectors (CarboKitten's several wave fields).

Also here: the onshore transport of Burgess et al. (2001) and Xi and
Burgess (2022) (onshore) and the steepest-slope transport of
CarboCATLite (steepest).
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit


@njit
def _onshore(w, a, k):
    if w <= 0.0 or a <= 0.0:
        return 0.0
    return a * math.exp(-k * w) * math.tanh(k * w)


@njit
def _face(eta, sea, i0, j0, i1, j1, sx_other, dx, d, a, k, e, xa, xk, xe):
    """Speed (m/ka) from node 0 to node 1 across their face; e the drift
    direction along the face normal (NaN: up the slope); xa, xk, xe the
    speeds, decays and normal components of further wave fields"""
    s = (eta[i1, j1] - eta[i0, j0]) / dx       # slope along the face normal
    u = -d * s
    # the drift needs water on both sides: none onto or off dry land
    w = sea - max(eta[i0, j0], eta[i1, j1])
    if a > 0.0:
        if math.isnan(e):
            g = math.sqrt(s * s + sx_other * sx_other)
            if g > 0.0:
                u += _onshore(w, a, k) * s / g
        else:
            u += _onshore(w, a, k) * e
    for m in range(xa.shape[0]):
        u += _onshore(w, xa[m], xk[m]) * xe[m]
    return u


def _fields(nf, extra):
    """(xa, xk, xex, xey), each (nf, nw), of the further wave fields"""
    if extra is None:
        z = np.zeros((nf, 0))
        return z, z, z, z
    return extra


@njit
def _cross_slope(eta, i, j, axis, nx, ny, dx, wrap):
    """Central slope across the other axis at node (i, j)"""
    if axis == 0:   # slope along y
        if ny == 1:
            return 0.0
        jm, jp = j - 1, j + 1
        if wrap:
            jm, jp = jm % ny, jp % ny
        else:
            jm, jp = max(jm, 0), min(jp, ny - 1)
        span = (jp - jm) if not wrap else 2
        if span == 0:
            return 0.0
        return (eta[i, jp] - eta[i, jm]) / (span * dx)
    if nx == 1:
        return 0.0
    im, ip = i - 1, i + 1
    if wrap:
        im, ip = im % nx, ip % nx
    else:
        im, ip = max(im, 0), min(ip, nx - 1)
    span = (ip - im) if not wrap else 2
    if span == 0:
        return 0.0
    return (eta[ip, j] - eta[im, j]) / (span * dx)


def max_speed(eta, sea, d, a, k, ex, ey, dx, wrap, extra=None):
    """Largest |u_x| + |u_y| (m/ka) over the faces and the factories"""
    xa, xk, xex, xey = _fields(d.shape[0], extra)
    return _max_speed(eta, sea, d, a, k, ex, ey, dx, wrap, xa, xk, xex, xey)


@njit
def _max_speed(eta, sea, d, a, k, ex, ey, dx, wrap, xa, xk, xex, xey):
    wx, wy = wrap
    nx, ny = eta.shape
    best = 0.0
    for f in range(d.shape[0]):
        ux = 0.0
        uy = 0.0
        for i in range(nx):
            for j in range(ny):
                if nx > 1 and (wx or i < nx - 1):
                    i1 = (i + 1) % nx
                    o = 0.5 * (_cross_slope(eta, i, j, 0, nx, ny, dx, wy)
                               + _cross_slope(eta, i1, j, 0, nx, ny, dx,
                                              wy))
                    u = abs(_face(eta, sea, i, j, i1, j, o, dx, d[f], a[f],
                                  k[f], ex[f], xa[f], xk[f], xex[f]))
                    if u > ux:
                        ux = u
                if ny > 1 and (wy or j < ny - 1):
                    j1 = (j + 1) % ny
                    o = 0.5 * (_cross_slope(eta, i, j, 1, nx, ny, dx, wx)
                               + _cross_slope(eta, i, j1, 1, nx, ny, dx,
                                              wx))
                    u = abs(_face(eta, sea, i, j, i, j1, o, dx, d[f], a[f],
                                  k[f], ey[f], xa[f], xk[f], xey[f]))
                    if u > uy:
                        uy = u
        if ux + uy > best:
            best = ux + uy
    return best


def advect(c, eta, sea, d, a, k, ex, ey, dx, h, wrap, out, extra=None):
    """One upwind sub-step of h ka: out = c - h div(q) (c, out: (nf, nx,
    ny) m); wrap (x, y): the edges of each axis wrapped; extra the further
    wave fields (xa, xk, xex, xey), each (nf, nw)"""
    xa, xk, xex, xey = _fields(d.shape[0], extra)
    _advect(c, eta, sea, d, a, k, ex, ey, dx, h, wrap, out, xa, xk, xex,
            xey)


@njit
def _advect(c, eta, sea, d, a, k, ex, ey, dx, h, wrap, out, xa, xk, xex,
            xey):
    wx, wy = wrap
    nf, nx, ny = c.shape
    for f in range(nf):
        for i in range(nx):
            for j in range(ny):
                out[f, i, j] = c[f, i, j]
    r = h / dx
    for f in range(nf):
        if d[f] <= 0.0 and a[f] <= 0.0 and xa.shape[1] == 0:
            continue
        for i in range(nx):
            for j in range(ny):
                if nx > 1 and (wx or i < nx - 1):
                    i1 = (i + 1) % nx
                    o = 0.5 * (_cross_slope(eta, i, j, 0, nx, ny, dx, wy)
                               + _cross_slope(eta, i1, j, 0, nx, ny, dx,
                                              wy))
                    u = _face(eta, sea, i, j, i1, j, o, dx, d[f], a[f], k[f],
                              ex[f], xa[f], xk[f], xex[f])
                    q = u * (c[f, i, j] if u > 0.0 else c[f, i1, j])
                    out[f, i, j] -= r * q
                    out[f, i1, j] += r * q
                if ny > 1 and (wy or j < ny - 1):
                    j1 = (j + 1) % ny
                    o = 0.5 * (_cross_slope(eta, i, j, 1, nx, ny, dx, wx)
                               + _cross_slope(eta, i, j1, 1, nx, ny, dx,
                                              wx))
                    u = _face(eta, sea, i, j, i, j1, o, dx, d[f], a[f], k[f],
                              ey[f], xa[f], xk[f], xey[f])
                    q = u * (c[f, i, j] if u > 0.0 else c[f, i, j1])
                    out[f, i, j] -= r * q
                    out[f, i, j1] += r * q


@njit
def settle(c, source, lam, h, eta, settled):
    """Feed source (m/ka) and settle at rate lam (1/ka) over h ka, exactly:
    c' = c e^(-lam h) + source / lam (1 - e^(-lam h)); what settles is
    added to eta and settled"""
    nf, nx, ny = c.shape
    e = math.exp(-lam * h)
    for f in range(nf):
        for i in range(nx):
            for j in range(ny):
                c0 = c[f, i, j]
                s = source[f, i, j]
                c1 = c0 * e + s / lam * (1.0 - e)
                got = c0 + s * h - c1
                c[f, i, j] = c1
                eta[i, j] += got
                settled[f, i, j] += got


@njit
def take(sed, nlay, nsed, need, carb, out):
    """Take up to need[i] (m) of the classes where carb is true from the
    top of the deposit of node i (above the basement layer), layer by
    layer from the top; out[i, c] what was taken of class c. A top layer
    left empty is removed and a fresh empty top layer opened."""
    for i in range(need.shape[0]):
        want = need[i]
        if want <= 0.0:
            continue
        top = nlay[i] - 1
        layer = top
        while layer >= 1 and want > 0.0:
            have = 0.0
            for c in range(nsed):
                if carb[c]:
                    have += sed[i, layer, c]
            if have > 0.0:
                part = min(want, have)
                frac = part / have
                for c in range(nsed):
                    if carb[c]:
                        amt = sed[i, layer, c] * frac
                        sed[i, layer, c] -= amt
                        out[i, c] += amt
                want -= part
            layer -= 1
        # drop empty layers at the top, keep one open top layer
        nl = nlay[i]
        while nl > 1:
            s = 0.0
            for c in range(nsed):
                s += sed[i, nl - 1, c]
            if s > 0.0:
                break
            nl -= 1
        if nl < nlay[i]:
            for c in range(nsed):
                sed[i, nl, c] = 0.0
            nlay[i] = nl + 1


def _rate(c, eta, sea, d, a, k, ex, ey, dx, wrap, src, lam, tmp, extra):
    """dC/dt = -div q + S - lam C (m/ka), eta held"""
    advect(c, eta, sea, d, a, k, ex, ey, dx, 1.0, wrap, tmp, extra)
    return tmp - c + src - lam * c


def explicit_step(kind, c, eta, sea, d, a, k, ex, ey, dx, h, wrap, src, lam,
                  settled, extra=None):
    """One sub-step of h ka of the whole rate by forward Euler or
    fourth-order Runge-Kutta (CarboKitten's solvers), the floor held over
    the stages. What settles is h lam times the stage mean of C that the
    method uses, so the mass closes exactly; negative values are kept.
    Returns the new C; eta and settled are updated in place."""
    tmp = np.empty_like(c)
    k1 = _rate(c, eta, sea, d, a, k, ex, ey, dx, wrap, src, lam, tmp,
                    extra)
    if kind == 'euler':
        mean = c
        new = c + h * k1
    else:
        c2 = c + 0.5 * h * k1
        k2 = _rate(c2, eta, sea, d, a, k, ex, ey, dx, wrap, src, lam, tmp,
                    extra)
        c3 = c + 0.5 * h * k2
        k3 = _rate(c3, eta, sea, d, a, k, ex, ey, dx, wrap, src, lam, tmp,
                    extra)
        c4 = c + h * k3
        k4 = _rate(c4, eta, sea, d, a, k, ex, ey, dx, wrap, src, lam, tmp,
                    extra)
        mean = (c + 2.0 * c2 + 2.0 * c3 + c4) / 6.0
        new = c + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    got = h * lam * mean
    settled += got
    eta += got.sum(axis=0)
    return new


def extra_fields(factories):
    """(xa, xk, xex, xey), each (nf, nw), of the factories' further wave
    fields (padded with zero speed); None if no factory has any"""
    nw = max((0 if f.drift_fields is None else len(f.drift_fields))
             for f in factories) if factories else 0
    if nw == 0:
        return None
    nf = len(factories)
    xa, xk = np.zeros((nf, nw)), np.ones((nf, nw))
    xex, xey = np.zeros((nf, nw)), np.zeros((nf, nw))
    for i, f in enumerate(factories):
        if f.drift_fields is None:
            continue
        for m, (az, a, k) in enumerate(f.drift_fields):
            r = math.radians(az)
            xa[i, m], xk[i, m] = a, k
            xex[i, m], xey[i, m] = math.sin(r), math.cos(r)
    return xa, xk, xex, xey


def directions(factories):
    """(ex, ey) of the drift of each factory: NaN for up the slope, else
    the components of the azimuth (degrees from +y towards +x)"""
    ex = np.full(len(factories), np.nan)
    ey = np.full(len(factories), np.nan)
    for i, f in enumerate(factories):
        if f.drift_direction != 'up_slope':
            r = math.radians(float(f.drift_direction))
            ex[i], ey[i] = math.sin(r), math.cos(r)
    return ex, ey


def courant(eta, sea, c_max, d, a, k, ex, ey, dx, dur, wrap, extra=None):
    """Largest Courant number of the flux and of the floor diffusion
    d C dt / dx^2 over a step of dur ka taken whole"""
    u = max_speed(eta, sea, d, a, k, ex, ey, dx, wrap, extra)
    dif = float(np.max(d * c_max)) if d.size else 0.0
    return max(u * dur / dx, dif * dur / dx ** 2)


def substeps(eta, sea, c_max, d, a, k, ex, ey, dx, dur, wrap,
             courant=0.5, extra=None):
    """Sub-steps for a step of dur ka: Courant number of the flux and of
    the floor diffusion d C dt / dx^2 at most `courant`"""
    m = globals()['courant'](eta, sea, c_max, d, a, k, ex, ey, dx, dur,
                             wrap, extra) / courant
    return max(1, int(math.ceil(m)))


# ---- onshore transport (Burgess et al. 2001; Xi and Burgess 2022) ----

@njit
def onshore(moved, z, sea, vel, dstar, refracted, inv_f, wrap_x, wrap_y,
            out):
    """Carries moved (nx, ny, nf) landward (+y) from each node and lays it
    in out (nx, ny, nf), raising z (nx, ny) as it goes. A load goes over
    water deeper than its drawn depth d = dstar[i, j] (over all water
    when d < 0); where shallower it fills up to sea level (up to -d above
    it when d < 0, storms) and the rest goes on; what finds no room
    before the landward edge (or along a path as long as the grid,
    where y wraps) stays at its source. The
    path goes one row a move, across by tan(theta) of the lateral wave
    speeds vel (Xi and Burgess 2022, eqs 2-4) when refracted"""
    nx, ny, nf = moved.shape
    load = np.empty(nf)
    for j in range(ny):
        for i in range(nx):
            tot = 0.0
            for f in range(nf):
                load[f] = moved[i, j, f]
                tot += load[f]
            if tot <= 0.0:
                continue
            d = dstar[i, j]
            ceil = sea - min(d, 0.0)
            trig = max(d, 0.0)
            xf = float(i)
            ii = i
            jj = j
            moves = 0
            while True:
                if sea - z[ii, jj] < trig:
                    room = ceil - z[ii, jj]
                    if room > 0.0:
                        put = min(tot, room)
                        q = put / tot
                        for f in range(nf):
                            a = load[f] * q
                            out[ii, jj, f] += a
                            load[f] -= a
                        z[ii, jj] += put
                        tot -= put
                        if tot <= 1e-15:
                            break
                # next row landward
                nxt = jj + 1
                if nxt >= ny:
                    if wrap_y:
                        nxt = 0
                    else:
                        break
                moves += 1
                if moves >= ny:
                    break
                if refracted and nx > 1:
                    il = ii - 1
                    ir = ii + 1
                    if il < 0:
                        il = nx - 1 if wrap_x else 0
                    if ir >= nx:
                        ir = 0 if wrap_x else nx - 1
                    th = (np.arctan(vel[il, jj] - vel[ii, jj]) +
                          np.arctan(vel[ii, jj] - vel[ir, jj])) * 0.5 * inv_f
                    if th > 1.4:
                        th = 1.4
                    elif th < -1.4:
                        th = -1.4
                    xf += np.tan(th)
                    if wrap_x:
                        xf = xf % nx
                        ii = int(np.floor(xf + 0.5)) % nx
                    else:
                        if xf < 0.0:
                            xf = 0.0
                        elif xf > nx - 1:
                            xf = float(nx - 1)
                        ii = int(np.floor(xf + 0.5))
                jj = nxt
            if tot > 1e-15:  # no room on the path: it stays at its source
                for f in range(nf):
                    out[i, j, f] += load[f]
                z[i, j] += tot


def wave_speed(w, length, g=9.81):
    """Speed (m/s) of waves of the length (m) in water w deep (m) (Xi and
    Burgess 2022, eq. 1); no water: 0"""
    w = np.maximum(np.asarray(w, np.float64), 0.0)
    return np.sqrt(g * length / (2.0 * np.pi)) * np.tanh(
        2.0 * np.pi * w / length)


def to_landward(a, direction):
    """View of a (nx, ny, ...) with landward along +axis 1"""
    if direction == 'north':
        return a
    if direction == 'south':
        return a[:, ::-1]
    b = np.swapaxes(a, 0, 1)
    return b if direction == 'east' else b[:, ::-1]


# neighbour order of the steepest-slope flow: the four edge neighbours,
# then the corners (ties go to the nearer)
_DI = (0, 0, 1, -1, -1, 1, -1, 1)
_DJ = (-1, 1, 0, 0, 1, -1, -1, 1)


@njit
def _neighbour(i, j, k, nx, ny, wrap_x, wrap_y):
    a = i + _DI[k]
    b = j + _DJ[k]
    if a < 0 or a >= nx:
        if not wrap_x:
            return -1, -1
        a %= nx
    if b < 0 or b >= ny:
        if not wrap_y:
            return -1, -1
        b %= ny
    return a, b


@njit
def _lowest(z, i, j, wrap_x, wrap_y):
    """Lowest of the 8 neighbours of (i, j), as CarboCATLite finds it: a
    lower one is taken, one as high as the best so far only if it is as
    near or nearer, so that one as high as (i, j) itself never draws the
    flow away. Returns found (a neighbour not higher than (i, j)) and
    the node (i, j itself when none is lower)"""
    nx, ny = z.shape
    found = False
    bi = i
    bj = j
    bz = z[i, j]
    bd = 0.0
    for k in range(8):
        a, b = _neighbour(i, j, k, nx, ny, wrap_x, wrap_y)
        if a < 0:
            continue
        d = 1.0 if k < 4 else 1.4142135623730951
        if z[a, b] < bz:
            found = True
            bi = a
            bj = b
            bz = z[a, b]
            bd = d
        elif z[a, b] == bz:
            found = True
            if d <= bd:
                bi = a
                bj = b
                bd = d
    return found, bi, bj


@njit
def _lay_capped(z, sea, i, j, f, h, wrap_x, wrap_y, out):
    """Lays h at (i, j) up to sea level, what is left in the 8
    neighbours up to sea level, and any rest at (i, j)"""
    nx, ny = z.shape
    put = min(h, max(sea - z[i, j], 0.0))
    out[i, j, f] += put
    z[i, j] += put
    h -= put
    for k in range(8):
        if h <= 0.0:
            return
        a, b = _neighbour(i, j, k, nx, ny, wrap_x, wrap_y)
        if a < 0:
            continue
        put = min(h, max(sea - z[a, b], 0.0))
        out[a, b, f] += put
        z[a, b] += put
        h -= put
    if h > 0.0:
        out[i, j, f] += h
        z[i, j] += h


@njit
def steepest(moved, z, sea, gradient, start_drop, carry_on, keep, stop, dx,
             wrap_x, wrap_y, seed, out, stuck):
    """Steepest-slope transport of CarboCATLite (the Burgess group's
    reduced CarboCAT; our own code). z is the floor with all of the
    step's production on it, as the flows of CarboCATLite see it (a
    load that leaves does not lower it). The nodes are taken in a
    random order; the load h of factory f at a node starts a flow if
    the node is under water, h is over 1 mm and the drop to its lowest
    neighbour (see _lowest) is above start_drop[f] (m). At each try a
    flow draws a random p: it moves to the lowest neighbour if the
    slope to it (drop / dx, diagonals too, as CarboCATLite) is above
    gradient[f] or p < carry_on[f]; else it lays keep of itself where it
    is (all if under stop, m), raising the floor. Where no neighbour is
    as high it lays all, up to sea level and the rest in the neighbours
    up to sea level (any rest where it is). Laid into out (nx, ny, nf);
    a load that does not start is put in stuck"""
    nx, ny, nf = moved.shape
    n = nx * ny
    np.random.seed(seed)
    order = np.random.permutation(n)
    cap = 100 * n
    for q in range(n):
        i = order[q] % nx
        j = order[q] // nx
        for f in range(nf):
            h = moved[i, j, f]
            if h <= 0.0:
                continue
            found, a, b = _lowest(z, i, j, wrap_x, wrap_y)
            if (sea - z[i, j] < 0.0 or h <= 0.001 or not found or
                    z[i, j] - z[a, b] <= start_drop[f]):
                stuck[i, j, f] += h
                continue
            x = i
            y = j
            moves = 0
            while True:
                found, a, b = _lowest(z, x, y, wrap_x, wrap_y)
                if not found:
                    _lay_capped(z, sea, x, y, f, h, wrap_x, wrap_y, out)
                    break
                moves += 1
                if moves > cap:      # guard (ours): lay what is left
                    _lay_capped(z, sea, x, y, f, h, wrap_x, wrap_y, out)
                    break
                p = np.random.random()
                if (z[x, y] - z[a, b]) / dx > gradient[f] or \
                        p < carry_on[f]:
                    x = a
                    y = b
                    continue
                if h < stop:
                    out[x, y, f] += h
                    z[x, y] += h
                    break
                put = keep * h
                out[x, y, f] += put
                z[x, y] += put
                h -= put
