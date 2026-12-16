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
"""Wave fronts by the Huygens principle, and the energy the waves lose.

Tetzlaff (2005, J. Coastal Res. 21, 610-617) tracks the first arrival of
the wave fronts over a fixed grid: every node a front reaches becomes a
source, and the time to reach each neighbour within a radius (the
"order") is the distance over the wave celerity of the linear dispersion
relation. Lines of equal arrival time are the wave crests; the energy
moves across them along their normals, and the waves lose energy to
bottom friction and, where they get too steep, to breaking.

Here:
- celerity c and group velocity cg from omega^2 = g k tanh(k d) (Airy);
- first arrival times by default by fast marching (Sethian 1996, Proc.
  Natl. Acad. Sci. USA 93, 1591-1595; second order), which solves
  |grad T| = 1 / c with smooth, round fronts; or, as in Tetzlaff, by a
  shortest-path search over 4, 8 or 16 neighbours (order 1, sqrt 2,
  sqrt 5), whose fronts are polygons, so that their normals take a few
  directions only. Only nodes under water pass a front on, so a barrier
  stops it and the fronts bend around its ends; a shortest-path step is
  open only when the nodes it passes are under water;
- a plane wave from a direction enters over the edges it faces, with
  the arrival time of a straight crest (Tetzlaff's Fig. 2);
- the energy flux F = E cg, E = rho g H^2 / 8, is carried along the
  normals of the crests (the gradient of the arrival time, from the
  earlier neighbour on each axis) node by node in the order of arrival,
  by first-order upwinding: every node reached passes its flux on to its
  later neighbours in proportion to the mean of its own and their crest
  normals across the face between them, so that energy spreads behind a
  gap or around the end of a barrier (diffraction as Huygens wavelets);
  no flux crosses to a node whose normal points back across the face,
  so fronts that meet behind a shoal stay apart (a caustic line);
- bottom friction takes D_f = 2 / (3 pi) rho f_w u_b^3 (the mean of
  tau u for tau = rho f_w u |u| / 2 and u = u_b cos(omega t)), with the
  bottom orbital velocity u_b = (H / 2) omega / sinh(k d) (Tetzlaff's
  eq. 4) and the friction factor f_w of Swart (1974) from the bed
  roughness;
- breaking keeps H at most 0.142 L tanh(k d) (Miche 1944); the energy
  above that is lost where the wave breaks;
- the energy that reaches land is lost at the shore.

The dissipated power (W/m2) and its direction of travel are the wave
energy and its vectors that the wave dispersion, the wave currents and
the growth curves read.
"""

from __future__ import annotations

import heapq
import math

import numpy as np

from .._jit import njit
from ..core.grid_ops import interpolate_value
from ..numerics import REAL

G = 9.81  # m/s2
RHO = 1025.0  # kg/m3, sea water
PI = math.pi

# Neighbour steps (dx, dy) of the orders 1, sqrt 2 and sqrt 5, and the
# nodes each step passes (all must be under water)
_STEPS = np.array([
    (1, 0), (0, 1), (-1, 0), (0, -1),
    (1, 1), (1, -1), (-1, 1), (-1, -1),
    (2, 1), (1, 2), (-1, 2), (-2, 1), (-2, -1), (-1, -2), (1, -2), (2, -1),
], np.int64)


def _passes(dx, dy):
    if abs(dx) + abs(dy) == 1:
        return []
    if abs(dx) == 1 and abs(dy) == 1:
        return [(dx, 0), (0, dy)]
    sx = 1 if dx > 0 else -1
    sy = 1 if dy > 0 else -1
    if abs(dx) == 2:
        return [(sx, 0), (sx, sy)]
    return [(0, sy), (sx, sy)]


_PASS = np.zeros((16, 2, 2), np.int64)
_NPASS = np.zeros(16, np.int64)
for _i, (_dx, _dy) in enumerate(_STEPS):
    _p = _passes(int(_dx), int(_dy))
    _NPASS[_i] = len(_p)
    for _j, _q in enumerate(_p):
        _PASS[_i, _j] = _q


@njit
def wavenumber(depth, omega):
    """k (1/m) of omega^2 = g k tanh(k d), by Newton from the deep-water
    value; depth > 0"""
    k = omega * omega / G
    if depth * k > 20.0:
        return k
    # shallow start
    k = max(k, omega / math.sqrt(G * depth))
    for _ in range(50):
        t = math.tanh(k * depth)
        f = G * k * t - omega * omega
        df = G * t + G * k * depth * (1.0 - t * t)
        dk = f / df
        k -= dk
        if abs(dk) < 1e-12 * k:
            break
    return k


@njit
def _celerities(depth, omega, k, c, cg):
    nx, ny = depth.shape
    for iy in range(ny):
        for ix in range(nx):
            d = depth[ix, iy]
            if d <= 0:
                k[ix, iy] = 0.0
                c[ix, iy] = 0.0
                cg[ix, iy] = 0.0
                continue
            kk = wavenumber(d, omega)
            k[ix, iy] = kk
            c[ix, iy] = omega / kk
            kd2 = 2.0 * kk * d
            n = 0.5 if kd2 > 40.0 else 0.5 * (1.0 + kd2 / math.sinh(kd2))
            cg[ix, iy] = n * omega / kk


def celerities(depth, period):
    """(k, c, cg) of the nodes (0 where depth <= 0)"""
    depth = np.asarray(depth, np.float64)
    k = np.zeros(depth.shape)
    c = np.zeros(depth.shape)
    cg = np.zeros(depth.shape)
    _celerities(depth, 2.0 * PI / float(period), k, c, cg)
    return k, c, cg


@njit
def _travel_times(c, wet, cellside, nstep, steps, npass, passes, t0, seeds):
    nx, ny = c.shape
    big = 1e300
    t = np.full((nx, ny), big)
    done = np.zeros((nx, ny), np.bool_)
    heap = [(0.0, 0, 0)]
    heap.pop()
    for i in range(seeds.shape[0]):
        ix = seeds[i, 0]
        iy = seeds[i, 1]
        if t0[i] < t[ix, iy]:
            t[ix, iy] = t0[i]
            heapq.heappush(heap, (t0[i], ix, iy))
    while len(heap):
        tt, ix, iy = heapq.heappop(heap)
        if done[ix, iy] or tt > t[ix, iy]:
            continue
        done[ix, iy] = True
        if not wet[ix, iy]:  # the shore: reached, but no source
            continue
        sa = 1.0 / c[ix, iy]
        for s in range(nstep):
            dx = steps[s, 0]
            dy = steps[s, 1]
            jx = ix + dx
            jy = iy + dy
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny or done[jx, jy]:
                continue
            ok = True
            for q in range(npass[s]):
                px = ix + passes[s, q, 0]
                py = iy + passes[s, q, 1]
                if px < 0 or px >= nx or py < 0 or py >= ny or \
                        not wet[px, py]:
                    ok = False
            if not ok:
                continue
            dist = cellside * math.sqrt(dx * dx + dy * dy)
            if wet[jx, jy]:
                tj = tt + dist * 0.5 * (sa + 1.0 / c[jx, jy])
            else:  # to the shore: at the speed of the last wet node
                tj = tt + dist * sa
            if tj < t[jx, jy]:
                t[jx, jy] = tj
                heapq.heappush(heap, (tj, jx, jy))
    return t


@njit
def _upwind(t, known, wet, ix, iy, dx, dy):
    """Upwind value of the axis (dx, dy) at (ix, iy): (weight, value),
    second order where two known wet nodes in a row allow (Sethian 1996);
    weight 0: none"""
    nx, ny = t.shape
    best = 1e300
    w = 0.0
    v = 0.0
    for sgn in (-1, 1):
        jx = ix + sgn * dx
        jy = iy + sgn * dy
        if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
            continue
        if not known[jx, jy] or not wet[jx, jy] or t[jx, jy] >= best:
            continue
        best = t[jx, jy]
        w = 1.0
        v = best
        kx = jx + sgn * dx
        ky = jy + sgn * dy
        if 0 <= kx < nx and 0 <= ky < ny and known[kx, ky] and \
                wet[kx, ky] and t[kx, ky] <= best:
            w = 2.25
            v = (4.0 * best - t[kx, ky]) / 3.0
    return w, v


@njit
def _quad(wx, vx, wy, vy, f):
    """Root of wx (T - vx)^2 + wy (T - vy)^2 = f^2 not below the upwind
    values; one axis alone where the two do not meet; 1e300: none"""
    if wx > 0 and wy > 0:
        a = wx + wy
        b = -2.0 * (wx * vx + wy * vy)
        cc = wx * vx * vx + wy * vy * vy - f * f
        disc = b * b - 4.0 * a * cc
        if disc >= 0:
            tt = (-b + math.sqrt(disc)) / (2.0 * a)
            if tt >= vx and tt >= vy:
                return tt
    best = 1e300
    if wx > 0:
        best = min(best, vx + f / math.sqrt(wx))
    if wy > 0:
        best = min(best, vy + f / math.sqrt(wy))
    return best


@njit
def _solve(t, known, wet, ix, iy, f):
    """Arrival time at (ix, iy) from its known wet neighbours: the upwind
    solution of |grad T| = 1 / c, f = cellside / c; second order, first
    order where that fails"""
    wx, vx = _upwind(t, known, wet, ix, iy, 1, 0)
    wy, vy = _upwind(t, known, wet, ix, iy, 0, 1)
    if wx == 2.25 or wy == 2.25:
        tt = _quad(wx, vx, wy, vy, f)
        if tt < 1e300:
            return tt
    vx = _first(t, known, wet, ix, iy, 1, 0)
    vy = _first(t, known, wet, ix, iy, 0, 1)
    return _quad(1.0 if vx < 1e300 else 0.0, vx,
                 1.0 if vy < 1e300 else 0.0, vy, f)


@njit
def _first(t, known, wet, ix, iy, dx, dy):
    nx, ny = t.shape
    best = 1e300
    for sgn in (-1, 1):
        jx = ix + sgn * dx
        jy = iy + sgn * dy
        if 0 <= jx < nx and 0 <= jy < ny and known[jx, jy] and \
                wet[jx, jy] and t[jx, jy] < best:
            best = t[jx, jy]
    return best


@njit
def _fast_marching(c, wet, cellside, t0, seeds):
    """First arrival times by fast marching (Sethian 1996), second order;
    nodes on land get a time from the water but pass nothing on"""
    nx, ny = c.shape
    big = 1e300
    t = np.full((nx, ny), big)
    known = np.zeros((nx, ny), np.bool_)
    heap = [(0.0, 0, 0)]
    heap.pop()
    for i in range(seeds.shape[0]):
        ix = seeds[i, 0]
        iy = seeds[i, 1]
        if t0[i] < t[ix, iy]:
            t[ix, iy] = t0[i]
            heapq.heappush(heap, (t0[i], ix, iy))
    fixed = t < big
    while len(heap):
        tt, ix, iy = heapq.heappop(heap)
        if known[ix, iy] or tt > t[ix, iy]:
            continue
        known[ix, iy] = True
        if not wet[ix, iy]:
            continue
        for q in range(4):
            jx = ix + (1, -1, 0, 0)[q]
            jy = iy + (0, 0, 1, -1)[q]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny or known[jx, jy] \
                    or fixed[jx, jy]:
                continue
            if wet[jx, jy]:
                tj = _solve(t, known, wet, jx, jy, cellside / c[jx, jy])
            else:  # the shore: at the speed of the last wet node
                tj = tt + cellside / c[ix, iy]
            if tj < t[jx, jy]:
                t[jx, jy] = tj
                heapq.heappush(heap, (tj, jx, jy))
    return t


def _seeds(wet, cellside, px, py, c):
    """Edge nodes a plane wave travelling along (px, py) enters by, with
    the inward normal of their edge, the arrival time and the share of
    the energy flux that crosses the edge.

    Outside the grid the sea floor is taken to continue unchanged along
    the normal of each edge, so along an edge the slowness across it,
    q = cos(incidence) / c_ref, is kept (Snell's law; c_ref is the
    celerity of the deepest node of the edge, where the wave has the
    given direction). The arrival time grows along the edge by
    sqrt(1/c^2 - q^2) per metre, and the flux crossing the edge is c q
    times the flux of the wave."""
    nx, ny = wet.shape
    edges = (([(0, j) for j in range(ny)], (1, 0), (0, 1)),
             ([(nx - 1, j) for j in range(ny)], (-1, 0), (0, 1)),
             ([(i, 0) for i in range(nx)], (0, 1), (1, 0)),
             ([(i, ny - 1) for i in range(nx)], (0, -1), (1, 0)))
    rows = []
    for nodes, (nxn, nyn), (tx, ty) in edges:
        cos_in = px * nxn + py * nyn
        if cos_in <= 1e-9:
            continue
        idx = [n for n, (ix, iy) in enumerate(nodes) if wet[ix, iy]]
        if not idx:
            continue
        cs_ = np.array([c[nodes[n]] for n in range(len(nodes))])
        ref = max(idx, key=lambda n: cs_[n])
        cref = cs_[ref]
        q = cos_in / cref
        pt = px * tx + py * ty
        with np.errstate(divide='ignore'):
            sig = np.sqrt(np.maximum(np.where(cs_ > 0, 1.0 / cs_ ** 2,
                                              np.nan) - q * q, 0.0))
        # dry nodes: carry the slowness of the last wet one
        last = sig[ref]
        for n in range(len(nodes)):
            if np.isnan(sig[n]):
                sig[n] = last
            else:
                last = sig[n]
        ix0, iy0 = nodes[ref]
        tref = (ix0 * px + iy0 * py) * cellside / cref
        t = np.zeros(len(nodes))
        t[ref] = tref
        sgn = 1.0 if pt > 1e-9 else (-1.0 if pt < -1e-9 else 0.0)
        for n in range(ref + 1, len(nodes)):
            step = 0.5 * (sig[n - 1] + sig[n]) * cellside
            t[n] = t[n - 1] + (step * sgn if sgn else step)
        for n in range(ref - 1, -1, -1):
            step = 0.5 * (sig[n + 1] + sig[n]) * cellside
            t[n] = t[n + 1] - (step * sgn if sgn else -step)
        for n in idx:
            ix, iy = nodes[n]
            rows.append((ix, iy, nxn, nyn, min(c[ix, iy] * q, 1.0), t[n]))
    if not rows:
        return (np.zeros((0, 2), np.int64), np.zeros(0), [])
    seeds = np.array([(r[0], r[1]) for r in rows], np.int64)
    t0 = np.array([r[5] for r in rows])
    t0 -= t0.min()
    return seeds, t0, [r[:5] for r in rows]


@njit
def _swart(ab, ks):
    """Wave friction factor of Swart (1974), at most 0.3"""
    if ks <= 0:  # no roughness given: no friction
        return 0.0
    if ab <= 1.57 * ks:
        return 0.3
    return min(math.exp(5.213 * (ks / ab) ** 0.194 - 5.977), 0.3)


@njit
def _axis_slope(t, ix, iy, dx, dy, big):
    """Arrival-time difference per cell along an axis: from the earlier
    neighbour (upwind), or, with none (an edge where the waves come in),
    the mean of the differences to the neighbours"""
    nx, ny = t.shape
    best = t[ix, iy]
    g = 0.0
    up = False
    for q in (-1, 1):
        jx = ix + q * dx
        jy = iy + q * dy
        if 0 <= jx < nx and 0 <= jy < ny and t[jx, jy] < best:
            best = t[jx, jy]
            g = (t[ix, iy] - t[jx, jy]) * (-q)
            up = True
    if up:
        return g
    n = 0
    for q in (-1, 1):
        jx = ix + q * dx
        jy = iy + q * dy
        if 0 <= jx < nx and 0 <= jy < ny and t[jx, jy] < big:
            g += (t[jx, jy] - t[ix, iy]) * q
            n += 1
    return g / n if n else 0.0


@njit
def _share(t, sx, sy, ix, iy, ex, ey, big):
    """Weight of the face (ex, ey) of node (ix, iy) in sending its flux"""
    nx, ny = t.shape
    jx = ix + ex
    jy = iy + ey
    if 0 <= jx < nx and 0 <= jy < ny and t[jx, jy] < big:
        if t[jx, jy] < t[ix, iy]:
            return 0.0
        # where fronts meet (the rays of a shoal or of two sources) they
        # do not merge: no flux to a node whose ray points back across
        # the face
        if sx[jx, jy] * ex + sy[jx, jy] * ey < 0:
            return 0.0
        a = 0.5 * (sx[jx, jy] * ex + sy[jx, jy] * ey +
                   sx[ix, iy] * ex + sy[ix, iy] * ey)
    else:
        a = sx[ix, iy] * ex + sy[ix, iy] * ey
    return a if a > 0 else 0.0


@njit
def _march(t, wet, depth, k, cg, cellside, omega, f0, inx, iny, incos,
           ks, fixed_fw, miche, px, py, order, dis, sx, sy, height, ubot):
    """Carry the energy flux along the crest normals in the order of
    arrival; fill dis (W/m2), the unit direction (sx, sy), the wave height
    and the bottom orbital velocity"""
    nx, ny = t.shape
    big = 1e299
    out = np.zeros((nx, ny))  # energy flux sent on (W/m per cell)
    wsum = np.zeros((nx, ny))
    seen = np.zeros((nx, ny), np.bool_)
    fx = (1, -1, 0, 0)
    fy = (0, 0, 1, -1)
    # direction everywhere: the gradient of the arrival time, by upwind
    # differences (from the earlier neighbour of each axis), so that a
    # node where fronts meet takes the ray of one side only
    for iy in range(ny):
        for ix in range(nx):
            if t[ix, iy] >= big:
                continue
            gx = _axis_slope(t, ix, iy, 1, 0, big)
            gy = _axis_slope(t, ix, iy, 0, 1, big)
            g = math.sqrt(gx * gx + gy * gy)
            if g > 0:
                ux = gx / g
                uy = gy / g
            else:
                ux = px
                uy = py
            sx[ix, iy] = ux
            sy[ix, iy] = uy
    # Huygens: a node sends its flux to the later neighbours in proportion
    # to how far their own rays point away from it (beyond the grid or to
    # an unreached node: its own ray)
    for iy in range(ny):
        for ix in range(nx):
            if t[ix, iy] >= big:
                continue
            w = 0.0
            for f in range(4):
                w += _share(t, sx, sy, ix, iy, fx[f], fy[f], big)
            wsum[ix, iy] = w
    for o in range(order.shape[0]):
        ix = order[o] % nx
        iy = order[o] // nx
        if t[ix, iy] >= big:
            continue
        ux = sx[ix, iy]
        uy = sy[ix, iy]
        # inflow over the four faces
        inflow = 0.0
        for f in range(4):
            jx = ix - fx[f]
            jy = iy - fy[f]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                if inx[ix, iy] == fx[f] and iny[ix, iy] == fy[f]:
                    inflow += f0 * incos[ix, iy]
                continue
            if not seen[jx, jy] or not wet[jx, jy] or wsum[jx, jy] <= 0:
                continue
            a = _share(t, sx, sy, jx, jy, fx[f], fy[f], big)
            if a > 0:
                inflow += out[jx, jy] * a / wsum[jx, jy]
        seen[ix, iy] = True
        if inflow <= 0:
            continue
        if not wet[ix, iy]:  # lost at the shore
            dis[ix, iy] = inflow / cellside
            continue
        aout = abs(ux) + abs(uy)
        d = depth[ix, iy]
        kd = k[ix, iy] * d
        sh = math.sinh(kd) if kd < 700 else 1e300
        cgi = cg[ix, iy]
        # F aout + cellside D_f(F) = inflow; D_f ~ F^1.5: fixed point
        ff = inflow / aout
        fric = 0.0
        for _ in range(30):
            hh = math.sqrt(8.0 * ff / (RHO * G * cgi))
            ub = 0.5 * hh * omega / sh
            fw = fixed_fw if fixed_fw > 0 else _swart(ub / omega, ks)
            fric = 2.0 / (3.0 * PI) * RHO * fw * ub * ub * ub
            fnew = inflow / (aout + cellside * fric / max(ff, 1e-300))
            if abs(fnew - ff) <= 1e-10 * ff:
                ff = fnew
                break
            ff = 0.5 * (ff + fnew)
        hh = math.sqrt(8.0 * ff / (RHO * G * cgi))
        brk = 0.0
        if miche > 0:
            hmax = miche * 2.0 * PI / k[ix, iy] * math.tanh(kd)
            if hh > hmax:
                fb = RHO * G * hmax * hmax * cgi / 8.0
                brk = (ff - fb) * aout / cellside
                ff = fb
                hh = hmax
        if wsum[ix, iy] > 0:
            out[ix, iy] = ff * aout
            dis[ix, iy] = (inflow - ff * aout) / cellside
        else:  # nowhere to go
            dis[ix, iy] = inflow / cellside
        height[ix, iy] = hh
        ubot[ix, iy] = 0.5 * hh * omega / sh


def wave_front_source(top, cellside, sealev, azimuth, height0, period,
                      neighbours=0, roughness=0.0, friction=0.0, miche=0.142):
    """One plane-wave source: azimuth (degrees from north the waves come
    from), deep-water height (m), period (s). Returns a dict of grids:
    'dissipation' (W/m2), 'sx', 'sy' (unit direction of travel), 'height'
    (m), 'ubot' (m/s), 'celerity' (m/s), 'time' (s)"""
    top = np.asarray(top, np.float64)
    nx, ny = top.shape
    cellside = float(cellside)
    depth = float(sealev) - top
    wet = depth > 0
    omega = 2.0 * PI / float(period)
    k, c, cg = celerities(depth, period)
    a = math.radians(float(azimuth))
    px, py = -math.sin(a), -math.cos(a)  # travel: away from the azimuth
    seeds, t0, rows = _seeds(wet, cellside, px, py, c)
    out = {n: np.zeros((nx, ny)) for n in
           ('dissipation', 'sx', 'sy', 'height', 'ubot')}
    out['celerity'] = c
    if not rows:
        out['time'] = np.full((nx, ny), np.inf)
        return out
    if int(neighbours) == 0:
        t = _fast_marching(c, wet, cellside, t0, seeds)
    else:
        nstep = {4: 4, 8: 8, 16: 16}[int(neighbours)]
        t = _travel_times(c, wet, cellside, nstep, _STEPS, _NPASS, _PASS,
                          t0, seeds)
    inx = np.zeros((nx, ny), np.int64)
    iny = np.zeros((nx, ny), np.int64)
    incos = np.zeros((nx, ny))
    for ix, iy, a1, a2, cs in rows:  # a corner keeps its larger share
        if cs > incos[ix, iy]:
            inx[ix, iy], iny[ix, iy], incos[ix, iy] = a1, a2, cs
    h0 = float(height0)
    cg0 = G / (2.0 * omega)  # deep water
    f0 = RHO * G * h0 * h0 / 8.0 * cg0
    # in the order of arrival; index iy * nx + ix
    order = np.argsort(t.T, axis=None, kind='stable')
    _march(t, wet, depth, k, cg, cellside, omega, f0, inx, iny, incos,
           float(roughness), float(friction), float(miche), px, py, order,
           out['dissipation'], out['sx'], out['sy'], out['height'],
           out['ubot'])
    t[t >= 1e299] = np.inf
    out['time'] = t
    return out


def simulate_wave_fronts(top, cellside, timebeg, timeend, sealevel_curve,
                         groups, settings, erg, ergvx, ergvy, height=None):
    """Add the dissipated power (W/m2) of all the sources of the wave
    groups and its vectors to erg, ergvx, ergvy; height (if given) gets
    the largest wave height (m). Returns (ok, fields) with the summed
    fields the onshore drift needs ('ubot' largest, 'cratio' power-weighted
    c / c deep, 'sx', 'sy' power-weighted direction)"""
    tb, te = float(timebeg), float(timeend)
    time = 0.5 * (tb + te)
    sealev = 0.5 * (float(interpolate_value(sealevel_curve, REAL(tb), 0.0)) +
                    float(interpolate_value(sealevel_curve, REAL(te), 0.0)))
    shape = top.shape
    dis = np.zeros(shape)
    vx = np.zeros(shape)
    vy = np.zeros(shape)
    hmax = np.zeros(shape)
    ubmax = np.zeros(shape)
    cw = np.zeros(shape)
    tw = 0.0
    dsum = 0.0
    for g in groups:
        wft = float(interpolate_value(g.time_curve, REAL(time), 1.0)) * \
            float(g.factor)
        src = np.asarray(g.sources)
        if src.ndim != 2 or src.shape[1] == 0:
            return False, None
        for j in range(src.shape[1]):
            az, amp, per = (float(v) for v in src[:, j])
            r = wave_front_source(top, cellside, sealev, az, 2.0 * amp * wft,
                                  per, settings.neighbours,
                                  settings.roughness, settings.friction,
                                  settings.breaking)
            d = r['dissipation']
            dis += d
            vx += d * r['sx']
            vy += d * r['sy']
            hmax = np.maximum(hmax, r['height'])
            ubmax = np.maximum(ubmax, r['ubot'])
            c0 = G * per / (2.0 * PI)
            cw += d * r['celerity'] / c0
            tw += float(d.sum()) * per
            dsum += float(d.sum())
    erg += dis.astype(REAL)
    ergvx += vx.astype(REAL)
    ergvy += vy.astype(REAL)
    if height is not None:
        height[:] = hmax.astype(REAL)
    with np.errstate(invalid='ignore', divide='ignore'):
        cratio = np.where(dis > 0, cw / dis, 0.0)
        norm = np.sqrt(vx * vx + vy * vy)
        sx = np.where(norm > 0, vx / norm, 0.0)
        sy = np.where(norm > 0, vy / norm, 0.0)
    return True, {'dissipation': dis, 'ubot': ubmax, 'cratio': cratio,
                  'sx': sx, 'sy': sy,
                  'period': tw / dsum if dsum > 0 else 8.0}
