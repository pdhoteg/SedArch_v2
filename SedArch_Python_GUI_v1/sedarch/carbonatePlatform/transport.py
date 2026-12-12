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

Numerics (our own): the flux is written in conservation form on the
faces of the grid with first-order upwinding (nothing is lost or made),
in sub-steps that keep the Courant number of the flux and of the
diffusion of the floor below 1/2 and are no longer than the half-life; within each sub-step the source and the
settling are integrated exactly, and what settles raises the floor at
once, so the slope the next sub-step sees is the new one. Beyond the grid
the layer is periodic along an axis whose edges are "wrap", and nothing
crosses the other edges.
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
def _face(eta, sea, i0, j0, i1, j1, sx_other, dx, d, a, k, e):
    """Speed (m/ka) from node 0 to node 1 across their face; e the drift
    direction along the face normal (NaN: up the slope)"""
    s = (eta[i1, j1] - eta[i0, j0]) / dx       # slope along the face normal
    u = -d * s
    if a > 0.0:
        # the drift needs water on both sides: none onto or off dry land
        w = sea - max(eta[i0, j0], eta[i1, j1])
        if math.isnan(e):
            g = math.sqrt(s * s + sx_other * sx_other)
            if g > 0.0:
                u += _onshore(w, a, k) * s / g
        else:
            u += _onshore(w, a, k) * e
    return u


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


@njit
def max_speed(eta, sea, d, a, k, ex, ey, dx, wrap):
    """Largest |u_x| + |u_y| (m/ka) over the faces and the factories"""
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
                                  k[f], ex[f]))
                    if u > ux:
                        ux = u
                if ny > 1 and (wy or j < ny - 1):
                    j1 = (j + 1) % ny
                    o = 0.5 * (_cross_slope(eta, i, j, 1, nx, ny, dx, wx)
                               + _cross_slope(eta, i, j1, 1, nx, ny, dx,
                                              wx))
                    u = abs(_face(eta, sea, i, j, i, j1, o, dx, d[f], a[f],
                                  k[f], ey[f]))
                    if u > uy:
                        uy = u
        if ux + uy > best:
            best = ux + uy
    return best


@njit
def advect(c, eta, sea, d, a, k, ex, ey, dx, h, wrap, out):
    """One upwind sub-step of h ka: out = c - h div(q) (c, out: (nf, nx,
    ny) m); wrap (x, y): the edges of each axis wrapped"""
    wx, wy = wrap
    nf, nx, ny = c.shape
    for f in range(nf):
        for i in range(nx):
            for j in range(ny):
                out[f, i, j] = c[f, i, j]
    r = h / dx
    for f in range(nf):
        if d[f] <= 0.0 and a[f] <= 0.0:
            continue
        for i in range(nx):
            for j in range(ny):
                if nx > 1 and (wx or i < nx - 1):
                    i1 = (i + 1) % nx
                    o = 0.5 * (_cross_slope(eta, i, j, 0, nx, ny, dx, wy)
                               + _cross_slope(eta, i1, j, 0, nx, ny, dx,
                                              wy))
                    u = _face(eta, sea, i, j, i1, j, o, dx, d[f], a[f], k[f],
                              ex[f])
                    q = u * (c[f, i, j] if u > 0.0 else c[f, i1, j])
                    out[f, i, j] -= r * q
                    out[f, i1, j] += r * q
                if ny > 1 and (wy or j < ny - 1):
                    j1 = (j + 1) % ny
                    o = 0.5 * (_cross_slope(eta, i, j, 1, nx, ny, dx, wx)
                               + _cross_slope(eta, i, j1, 1, nx, ny, dx,
                                              wx))
                    u = _face(eta, sea, i, j, i, j1, o, dx, d[f], a[f], k[f],
                              ey[f])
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


def substeps(eta, sea, c_max, d, a, k, ex, ey, dx, dur, wrap,
             courant=0.5):
    """Sub-steps for a step of dur ka: Courant number of the flux and of
    the floor diffusion d C dt / dx^2 at most `courant`"""
    u = max_speed(eta, sea, d, a, k, ex, ey, dx, wrap)
    dif = float(np.max(d * c_max)) if d.size else 0.0
    m = max(u * dur / dx, dif * dur / dx ** 2) / courant
    return max(1, int(math.ceil(m)))
