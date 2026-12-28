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
  Natl. Acad. Sci. USA 93, 1591-1595), which solves
  |grad T| = 1 / c with smooth, round fronts; or, as in Tetzlaff, by a
  shortest-path search over 4, 8 or 16 neighbours (order 1, sqrt 2,
  sqrt 5), whose fronts are polygons, so that their normals take a few
  directions only. Only nodes under water pass a front on, so a barrier
  stops it and the fronts bend around its ends; a shortest-path step is
  open only when the nodes it passes are under water. In fast marching the
  slope along an axis is the larger of those from its two sides, each of
  first order plus half the change of slope from the step before, limited
  (MOST_BEND) where the slope breaks, as at the end of a barrier. So the times
  do not depend on the order in which nodes of equal time are taken, and
  change little when the sea floor does (_solve);
- a plane wave from a direction enters over the edges it faces, with
  the arrival time of a straight crest (Tetzlaff's Fig. 2). Outside the
  grid the sea floor continues along the normal of each edge. Over the
  offshore edge the waves face most, the deep-water flux comes in; over
  another edge they come in by, as much as the node passes on across its
  opposite face (no change across that edge), since outside it the waves are
  those of the first edge, the same along its normal. An edge that the coast
  crosses is such a side edge even if the waves face it more: they have
  broken outside it as they do inside (entry_edges; ASSUMED);
- the energy flux F = E cg, E = rho g H^2 / 8 for the root-mean-square
  wave height H, is carried along the normals of the crests (the gradient
  of the arrival time, from the earlier wet neighbour on each axis, or the
  sum of both where both are earlier) node by node in the order of
  arrival, by first-order upwinding: every node reached passes its flux on
  to its later neighbours in proportion to the mean of its own and their
  slopes of the arrival time across the face between them, at most the slope
  between the two, so that energy spreads behind a gap or around the end of
  a barrier (diffraction as Huygens wavelets). Where fronts meet behind a
  shoal the slopes on the two sides point against each other: little or no
  flux crosses, and what reaches the line goes on along it (a caustic
  line);
- on its way the flux loses energy to breaking and friction,

      div(F s) = -D_b - D_f                                             (3)

  taken in at least PARTS equal parts of each half of the path through a
  cell, and in more where one of them would lose much more than SMALL_LOSS
  (at most MOST_PARTS, ASSUMED). The depth along
  the path is linear from the face the waves come in by to the node and on
  to the face they leave by; where they leave to land it falls to 0 there.
- breaking of irregular waves (Battjes and Janssen 1978, eqs. 8, 12 and
  19). The largest height the depth allows, the share Q of the waves that
  are breaking and the energy they lose are

      H_m = (0.88 / k) tanh(gamma k d / 0.88)                           (4)
      (1 - Q) / (-ln Q) = (H / H_m)^2,  D_b = (rho g / (4 T)) Q H_m^2   (5)

  with T the peak period. Where H would pass H_m it is set to H_m and Q to
  1, and the energy taken away counts as breaking loss. Q is 1 only where H
  is at H_m: where the water deepens again on the way to the shore (behind a
  bar) and H falls below H_m, Q follows eq. 5 again, which both papers use
  as a relation of the place alone (ASSUMED: the waves form again in the
  trough). The breaker index
  gamma is that of Battjes and Stive (1985),

      gamma = 0.5 + 0.4 tanh(33 s0),  s0 = H0 / L0                      (5a)

  with the height and wave length in deep water, or a value that is given;
- or a sharp limit instead ([wave_fronts] breaking = "limit" or a number):
  H at most 0.142 L tanh(k d) (Miche 1944), and only the energy above that
  is lost. The share Q of breaking waves is then 1 where H is at the limit
  and 0 below it (ASSUMED);
- bottom friction, the mean of tau u for tau = rho f_w u |u| / 2 and
  u = u_b cos(omega t),

      D_f = 2 / (3 pi) rho f_w u_b^3,  u_b = pi H / (T sinh(k d))       (6)

  with the friction factor f_w of Swart (1974) from the bed roughness;
- the energy that reaches land is lost in the last cell under water.

The dissipated power (W/m2) and its direction of travel are the wave
energy and its vectors that the wave currents and the growth curves read;
the heights, near-bed speeds and shares of breaking waves are what the
movement of sand by waves needs (processes/wave_shoreface.py).

References
Battjes and Janssen (1978) Proc. 16th Conf. Coastal Eng., 569-587.
Battjes and Stive (1985) J. Geophys. Res. 90(C5), 9159-9167.
"""

from __future__ import annotations

import heapq
import math
from dataclasses import dataclass

import numpy as np

from .._jit import njit
from ..numerics import REAL

G = 9.81  # m/s2
RHO = 1025.0  # kg/m3, sea water
PI = math.pi
SMALL_LOSS = 0.005  # Part of the flux that one part of a path may lose
PARTS = 10  # Least equal parts of half the path through a cell, eqs. 3 to 6
MOST_BEND = 4.0  # A change of slope of the arrival time counts up to this
# many times that of the step before (ASSUMED: with 1 the change of a bulging
# coast on cells of 100 m is further from that on cells of 50 m, and without
# a limit a 1 mm change of the bed next to a wall changes the waves more)
MOST_PARTS = 1000  # ASSUMED
FILM = 1e-6  # m: shallower water has no waves (heights squared are below the
# smallest numbers where the bed ends at sea level but for rounding)
MICHE = 0.142  # Constant of the sharp limit (Miche 1944)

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
def _axis_terms(t, known, wet, ix, iy, dx, dy, big):
    """The upwind neighbours of (ix, iy) on the axis (dx, dy), both sides: for
    each (its time b, the change of slope m the two steps behind it allow, and
    the time from which a change of slope counts), as _rise reads them; b =
    big: none"""
    nx, ny = t.shape
    b1 = m1 = s1 = b2 = m2 = s2 = big
    for sgn in (-1, 1):
        jx = ix + sgn * dx
        jy = iy + sgn * dy
        if not (0 <= jx < nx and 0 <= jy < ny) or not known[jx, jy] or \
                not wet[jx, jy]:
            continue
        b = t[jx, jy]
        # A node behind that is dry, not reached yet or outside the grid
        # says no more than the one before it
        u = b
        kx = jx + sgn * dx
        ky = jy + sgn * dy
        if 0 <= kx < nx and 0 <= ky < ny and known[kx, ky] and wet[kx, ky]:
            u = min(b, t[kx, ky])
        v = u
        if u < b:
            kx += sgn * dx
            ky += sgn * dy
            if 0 <= kx < nx and 0 <= ky < ny and known[kx, ky] and \
                    wet[kx, ky]:
                v = min(u, t[kx, ky])
        m = b - 2.0 * u + v
        if sgn < 0:
            b1, m1, s1 = b, m, 2.0 * b - u
        else:
            b2, m2, s2 = b, m, 2.0 * b - u
    return b1, m1, s1, b2, m2, s2


@njit
def _rise(tt, b, m, s):
    """(cellside times the slope of the arrival time from a neighbour with
    time b to a node with time tt, its derivative to tt): tt - b and half the
    smaller of the change of slope from the step before to this one, tt - s,
    and MOST_BEND times that of the step before, m, or 0 where the two have
    not one sign (a minmod limiter)"""
    d = tt - s
    m = MOST_BEND * m
    if m > 0:
        if d <= 0:
            return tt - b, 1.0
        if d < m:
            return tt - b + 0.5 * d, 1.5
        return tt - b + 0.5 * m, 1.0
    if d >= 0:
        return tt - b, 1.0
    if d > m:
        return tt - b + 0.5 * d, 1.5
    return tt - b + 0.5 * m, 1.0


@njit
def _advance(b, m, s, f):
    """The time tt at which _rise(tt, b, m, s) is f: the node after b with one
    neighbour alone"""
    tt = b + f
    for _ in range(4):  # exact on each linear piece
        g, h = _rise(tt, b, m, s)
        if abs(g - f) <= 1e-15 * (abs(b) + f):
            break
        tt += (f - g) / h
    return tt


@njit
def _axis_rise(tt, b1, m1, s1, b2, m2, s2, big):
    """The larger _rise of the two sides of an axis, at least 0"""
    g = h = 0.0
    if b1 < big:
        a, e = _rise(tt, b1, m1, s1)
        if a > g:
            g, h = a, e
    if b2 < big:
        a, e = _rise(tt, b2, m2, s2)
        if a > g:
            g, h = a, e
    return g, h


@njit
def _solve(t, known, wet, ix, iy, f):
    """Arrival time at (ix, iy) from its known wet neighbours: the root of
    |grad T| = 1 / c, f = cellside / c, with the slope of each axis from
    _axis_rise. The slopes grow with T, so there is one root; it is not below
    any neighbour that adds to it, and one that is reached at the same time or
    later adds nothing. So it does not depend on the order in which nodes
    of equal time are taken, nor does it jump where one of two neighbours
    becomes the earlier"""
    big = 1e300
    x = _axis_terms(t, known, wet, ix, iy, 1, 0, big)
    y = _axis_terms(t, known, wet, ix, iy, 0, 1, big)
    lo = min(min(x[0], x[3]), min(y[0], y[3]))
    if lo >= big:
        return big
    hi = big
    tt = lo + f
    # Newton steps, exact on each linear piece, kept between the bounds
    for _ in range(100):
        gx, hx = _axis_rise(tt, x[0], x[1], x[2], x[3], x[4], x[5], big)
        gy, hy = _axis_rise(tt, y[0], y[1], y[2], y[3], y[4], y[5], big)
        r = math.sqrt(gx * gx + gy * gy)
        if r > f:
            hi = min(hi, tt)
        else:
            lo = max(lo, tt)
        e = (gx * hx + gy * hy) / r if r > 0 else 1.0
        new = tt + (f - r) / e
        if not lo <= new <= hi:
            new = 0.5 * (lo + hi) if hi < big else lo + f
        if abs(new - tt) <= 1e-14 * (abs(tt) + f):
            return new
        tt = new
    return tt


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


def entry_edges(azimuth, depth):
    """The edges, west, east, south, north, with the open sea outside and
    those that plane waves from azimuth (degrees) come in over from it, by the
    water depth (m) of the grid: (offshore, main), four values each.
    offshore: the edge lies under water and the coast does not cross it, that
    is, its two ends are not one on land and one under water. Where the coast
    crosses an edge it is a side edge: the waves outside it have come over
    the same sea floor as those inside. main: of the offshore edges the waves
    come in over those they face most; there the flux of deep water comes in.
    Where the coast crosses all they come in over, it is the edge they face
    most, and of two the one in deeper water (ASSUMED)"""
    a = math.radians(float(azimuth))
    px, py = -math.sin(a), -math.cos(a)
    cos_in = (px, -px, py, -py)  # Inward normals of the four edges
    wet = depth >= FILM
    rows = [(0, slice(None)), (-1, slice(None)), (slice(None), 0),
            (slice(None), -1)]
    sea = [e for e in range(4) if wet[rows[e]].any() and
           wet[rows[e]][0] == wet[rows[e]][-1]]
    there = [e for e in range(4) if cos_in[e] > 1e-9 and wet[rows[e]].any()]
    far = [e for e in there if e in sea]
    most = max((cos_in[e] for e in far or there), default=0.0)
    main = [e for e in far or there if cos_in[e] >= most - 1e-9]
    if there and not far:
        main = [max(main, key=lambda e: float(
            np.maximum(depth[rows[e]], 0.0).mean()))]
    return tuple(e in sea for e in range(4)), tuple(
        e in main for e in range(4))


def _edge_times(nodes, wet, c, q, along, start, way, t, cellside):
    """Arrival times t along an edge from the node start (its time is set),
    away from it in the direction way (1 or -1). The slowness along the edge
    is sqrt(1/c^2 - q^2); over dry nodes that of the last wet one, and along
    before any (ASSUMED). By the update of fast marching with the slowness q
    across the edge (_solve), so that along a coast that does not change
    along the normal of the edge the times are those inside"""
    slow = along
    if wet[nodes[start]]:
        slow = math.sqrt(max(1.0 / c[nodes[start]] ** 2 - q * q, 0.0))
    n = start + way
    while 0 <= n < len(nodes):
        if wet[nodes[n]]:
            slow = math.sqrt(max(1.0 / c[nodes[n]] ** 2 - q * q, 0.0))
        # The wet nodes before, as in _axis_terms
        b = u = t[n - way]
        if wet[nodes[n - way]]:
            m = n - 2 * way
            if (m - start) * way >= 0 and wet[nodes[m]]:
                u = min(b, t[m])
        v = u
        if u < b:
            m = n - 3 * way
            if (m - start) * way >= 0 and wet[nodes[m]]:
                v = min(u, t[m])
        new = _advance(b, b - 2.0 * u + v, 2.0 * b - u, slow * cellside)
        t[n] = min(t[n], new)
        n += way


def _seeds(wet, cellside, px, py, c, main):
    """Edge nodes a plane wave travelling along (px, py) enters by, with
    the inward normal of their edge, the arrival time and the share of
    the energy flux that crosses the edge.

    Outside the grid the sea floor is taken to continue unchanged along
    the normal of each edge, so along an edge the slowness across it,
    q = cos(incidence) / c_ref, is kept (Snell's law; c_ref is the
    celerity of the deepest node of all edges the waves enter by, where the
    wave has the given direction). The arrival time grows along the edge by
    sqrt(1/c^2 - q^2) per metre, and the flux crossing the edge is c q
    times the flux of the wave.

    Oblique waves enter over two edges and reach first the corner that both
    share: the times of both start there, at 0, and grow away from it, so
    they fit together and do not depend on the origin of the grid. Where the
    corner is dry, or a stretch of an edge, the time goes on over the dry
    nodes with the slowness of the last wet node, before any with that of
    the wave at c_ref (ASSUMED). Waves square to an edge enter over it alone:
    the times start at its deepest node (at each, where several are the
    deepest) and grow both ways.

    Each row: (ix, iy, inward normal, that share, does the flux of deep water
    come in over the edge: main, of entry_edges)"""
    nx, ny = wet.shape
    edges = (([(0, j) for j in range(ny)], (1, 0), (0, 1)),
             ([(nx - 1, j) for j in range(ny)], (-1, 0), (0, 1)),
             ([(i, 0) for i in range(nx)], (0, 1), (1, 0)),
             ([(i, ny - 1) for i in range(nx)], (0, -1), (1, 0)))
    edges = [(nodes, a, px * a[0] + py * a[1], px * b[0] + py * b[1], m)
             for (nodes, a, b), m in zip(edges, main)]
    edges = [e for e in edges if e[2] > 1e-9]
    cref = max(c[n] if wet[n] else 0.0 for e in edges for n in e[0])
    rows = []
    for nodes, (nxn, nyn), cos_in, pt, first in edges:
        if not any(wet[n] for n in nodes):
            continue
        q = cos_in / cref
        t = np.full(len(nodes), np.inf)
        if abs(pt) > 1e-9:
            start = 0 if pt > 0 else len(nodes) - 1
            t[start] = 0.0
            _edge_times(nodes, wet, c, q, abs(pt) / cref, start,
                        1 if pt > 0 else -1, t, cellside)
        else:
            for start, n in enumerate(nodes):
                if not wet[n] or c[n] < cref:
                    continue
                for way in (1, -1):
                    s = np.full(len(nodes), np.inf)
                    s[start] = 0.0
                    _edge_times(nodes, wet, c, q, 0.0, start, way, s,
                                cellside)
                    t = np.minimum(t, s)
        for n, (ix, iy) in enumerate(nodes):
            if wet[ix, iy]:
                rows.append((ix, iy, nxn, nyn, min(c[ix, iy] * q, 1.0),
                             first, t[n]))
    if not rows:
        return (np.zeros((0, 2), np.int64), np.zeros(0), [])
    seeds = np.array([(r[0], r[1]) for r in rows], np.int64)
    t0 = np.array([r[6] for r in rows])
    t0 -= t0.min()
    return seeds, t0, [r[:6] for r in rows]


@njit
def _swart(ab, ks):
    """Wave friction factor of Swart (1974), at most 0.3"""
    if ks <= 0:  # no roughness given: no friction
        return 0.0
    if ab <= 1.57 * ks:
        return 0.3
    return min(math.exp(5.213 * (ks / ab) ** 0.194 - 5.977), 0.3)


@njit
def _axis_slope(t, wet, ix, iy, dx, dy, big):
    """Arrival-time difference per cell along an axis: from the earlier wet
    neighbour (upwind), and the sum of both where both are earlier: 0 on the
    line where two fronts meet head on. Across a grid edge that the waves come
    in over, the difference to the node inside. Land passes no waves on"""
    nx, ny = t.shape
    here = t[ix, iy]
    g = 0.0
    for q in (-1, 1):
        jx = ix + q * dx
        jy = iy + q * dy
        if not (0 <= jx < nx and 0 <= jy < ny) or not wet[jx, jy] or \
                not t[jx, jy] < big:
            continue
        kx = ix - q * dx
        ky = iy - q * dy
        if t[jx, jy] < here or not (0 <= kx < nx and 0 <= ky < ny):
            g += (t[jx, jy] - here) * q
    return g


@njit
def crest_slopes(t, wet, c, cellside, big):
    """The slopes the energy follows, two arrays of nx x ny x 3. slope: that
    of the arrival time along x and y, times the celerity (a unit
    vector but where fronts meet and for the error of the differences), and
    the time (s) the front takes for one cell. For land it is that from
    the wet neighbour the waves reach it from"""
    nx, ny = t.shape
    slope = np.zeros((nx, ny, 3))
    for iy in range(ny):
        for ix in range(nx):
            if t[ix, iy] >= big:
                continue
            if wet[ix, iy]:
                pace = cellside / c[ix, iy]
            else:
                pace = 0.0
                for q in range(4):
                    jx = ix + (1, -1, 0, 0)[q]
                    jy = iy + (0, 0, 1, -1)[q]
                    if 0 <= jx < nx and 0 <= jy < ny and wet[jx, jy] and \
                            t[jx, jy] < t[ix, iy]:
                        pace = max(pace, t[ix, iy] - t[jx, jy])
                if not pace > 0:
                    continue
            slope[ix, iy, 0] = _axis_slope(t, wet, ix, iy, 1, 0, big) / pace
            slope[ix, iy, 1] = _axis_slope(t, wet, ix, iy, 0, 1, big) / pace
            slope[ix, iy, 2] = pace
    return slope


@njit
def crest_normal(slope, ix, iy, px, py):
    """The unit direction of travel at a node; (px, py) where there is no
    slope"""
    gx = slope[ix, iy, 0]
    gy = slope[ix, iy, 1]
    g = math.sqrt(gx * gx + gy * gy)
    if g > 0:
        return gx / g, gy / g
    return px, py


@njit
def _share(t, slope, ix, iy, ex, ey):
    """Weight of the face (ex, ey) of node (ix, iy) in sending its flux: the
    mean of the slopes of the arrival time across it at the two nodes, but at
    most that between them, so that a node takes nothing from one that is
    reached at the same time or later, and little from one that is reached
    just before it. Where fronts meet, the slopes on the two sides are
    opposite and little or no flux crosses; over the grid edge, the slope of
    the node itself"""
    nx, ny = t.shape
    a = slope[ix, iy, 0] * ex + slope[ix, iy, 1] * ey
    jx = ix + ex
    jy = iy + ey
    if 0 <= jx < nx and 0 <= jy < ny and slope[jx, jy, 2] > 0:
        b = slope[jx, jy, 0] * ex + slope[jx, jy, 1] * ey
        a = min(0.5 * (a + b),
                (t[jx, jy] - t[ix, iy]) / slope[jx, jy, 2])
    return a if a > 0 else 0.0


@njit
def breaking_share(b):
    """Q of eq. 5 for b = (H / H_m)^2: 1 - Q + b ln Q = 0. In y = ln Q the
    left side is concave and Newton steps from y = -1 / b, where it is below
    0, never go past the root"""
    if b >= 1.0:
        return 1.0
    if b < 1.4e-3:  # exp(-1 / b) is 0
        return 0.0
    y = -1.0 / b
    for _ in range(200):
        q = math.exp(y)
        dy = -(1.0 - q + b * y) / (b - q) if b > q else 0.0
        y += dy
        if not dy > 1e-13 * -y:
            break
    return math.exp(min(y, 0.0))


@njit
def _height_limit(k, d, gamma, miche):
    """Largest height: eq. 4, or the sharp limit; 1e300: none"""
    if gamma > 0:
        return 0.88 / k * math.tanh(gamma * k * d / 0.88)
    if miche > 0:
        return miche * 2.0 * PI / k * math.tanh(k * d)
    return 1e300


@njit
def _loss_rate(f, d, k, omega, gamma, ks, fixed_fw):
    """(D_b + D_f) / F (1/m) of eqs. 5 and 6 for the flux f (W/m)"""
    kd = k * d
    if not f > 0:
        return 0.0
    n = 0.5 if kd > 20.0 else 0.5 * (1.0 + 2.0 * kd / math.sinh(2.0 * kd))
    h2 = 8.0 * f / (RHO * G * n * omega / k)
    loss = 0.0
    if gamma > 0:
        hm = _height_limit(k, d, gamma, 0.0)
        loss += 0.25 * RHO * G * omega / (2.0 * PI) * hm * hm * \
            breaking_share(h2 / (hm * hm))
    if kd < 30.0 and (fixed_fw > 0 or ks > 0):
        ub = 0.5 * math.sqrt(h2) * omega / math.sinh(kd)
        fw = fixed_fw if fixed_fw > 0 else _swart(ub / omega, ks)
        loss += 2.0 / (3.0 * PI) * RHO * fw * ub * ub * ub
    return loss / f


@njit
def _flux_limit(d, k, omega, gamma, miche):
    """The flux (W/m) of the largest height"""
    h = _height_limit(k, d, gamma, miche)
    if h >= 1e299:
        return 1e300
    kd = k * d
    n = 0.5 if kd > 20.0 else 0.5 * (1.0 + 2.0 * kd / math.sinh(2.0 * kd))
    return RHO * G * h * h / 8.0 * n * omega / k


@njit
def _along(f, d0, d1, length, nparts, omega, gamma, miche, ks, fixed_fw):
    """The flux f (W/m) after a path of the given length (m) over the depths
    d0 to d1 in at least nparts equal parts, and in so many that none loses
    more than about SMALL_LOSS of the flux (at most MOST_PARTS). Each part
    takes the loss at its middle for a flux that falls by a constant part per
    metre, then the limit of the height at its end"""
    low = min(d0, d1)
    if f > 0 and low > 0:
        # The loss per metre is largest where the water is shallowest
        r = _loss_rate(f, low, wavenumber(low, omega), omega, gamma, ks,
                       fixed_fw)
        if r * length > nparts * SMALL_LOSS:
            nparts = min(1 + int(r * length / SMALL_LOSS), MOST_PARTS)
    ds = length / nparts
    for p in range(nparts):
        if not f > 0:
            return 0.0
        d = d0 + (d1 - d0) * (p + 0.25) / nparts
        mid = d0 + (d1 - d0) * (p + 0.5) / nparts
        # The last part ends at d1 without a rounding error
        end = d1 if p == nparts - 1 else d0 + (d1 - d0) * (p + 1.0) / nparts
        if d > 0:
            r = _loss_rate(f, d, wavenumber(d, omega), omega, gamma, ks,
                           fixed_fw)
            half = f * math.exp(-0.5 * ds * r)
            r = _loss_rate(half, mid, wavenumber(mid, omega), omega, gamma,
                           ks, fixed_fw) if mid > 0 else 0.0
            f = f * math.exp(-ds * r)
        if gamma > 0 or miche > 0:
            if not end > 0:
                return 0.0
            f = min(f, _flux_limit(end, wavenumber(end, omega), omega, gamma,
                                   miche))
    return f


@njit
def _outgoing(t, slope, ix, iy, wet, depth):
    """(share of the flux that leaves the node, the mean depth of the faces
    it leaves by) as _march"""
    nx, ny = t.shape
    fx = (1, -1, 0, 0)
    fy = (0, 0, 1, -1)
    d = depth[ix, iy]
    on = edge = dout = 0.0
    for f in range(4):
        a = _share(t, slope, ix, iy, fx[f], fy[f])
        jx = ix + fx[f]
        jy = iy + fy[f]
        if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
            edge += a
            dout += a * d
        elif wet[jx, jy] and slope[jx, jy, 2] > 0:
            on += a
            dout += a * 0.5 * (depth[jx, jy] + d)
    return on + edge, (dout / (on + edge) if on + edge > 0 else 0.0)


@njit
def _ghost(inflow, din, d, t, slope, sx, sy, ix, iy, a, w, wet, depth,
           cellside, omega, gamma, miche, ks, fixed_fw):
    """Flux (W/m) that comes in over the edges of a node, when it is as much
    as the node passes on across the faces opposite to them, whose weights add
    up to a. inflow, din: what comes in from the other nodes and that times
    the depth of the faces"""
    leave, dout = _outgoing(t, slope, ix, iy, wet, depth)
    if not a > 0 or not w > 0:
        return 0.0
    aout = abs(sx[ix, iy]) + abs(sy[ix, iy])
    length = 0.5 * cellside / aout
    x = 0.0
    for it in range(1000):
        total = inflow + x
        ff = _along(total / aout, (din + x * d) / total, d, length, PARTS,
                    omega, gamma, miche, ks, fixed_fw)
        if leave > 0:
            ff = _along(ff, d, dout, length, PARTS, omega, gamma, miche, ks,
                        fixed_fw)
        y = ff * aout * a / w
        if abs(y - x) <= 1e-13 * total:
            return y
        x = y
    return x


@njit
def _march(t, slope, wet, depth, k, cg, cellside, omega, f0, incos, side, ks,
           fixed_fw, gamma, miche, px, py, order, dis, sx, sy, height, ubot,
           broken, arrive):
    """Carry the energy flux along the crest normals in the order of
    arrival; fill dis (W/m2), the unit direction (sx, sy), the wave height,
    the bottom orbital velocity, the share of breaking waves and the flux
    that comes in per metre of crest (W/m, arrive). Over the
    grid edge whose inward normal is face f of a node comes in incos[ix, iy,
    f] times the flux of the wave, or, where side[ix, iy, f], what the node
    passes on across the opposite face. Returns the power (W) that came in and
    that left over the grid edges"""
    nx, ny = t.shape
    big = 1e299
    out = np.zeros((nx, ny))  # energy flux sent on (W/m per cell)
    wsum = np.zeros((nx, ny))
    came = 0.0
    left = 0.0
    fx = (1, -1, 0, 0)
    fy = (0, 0, 1, -1)
    for iy in range(ny):
        for ix in range(nx):
            if t[ix, iy] < big:
                sx[ix, iy], sy[ix, iy] = crest_normal(slope, ix, iy, px, py)
    # Huygens: a node sends its flux to the later neighbours in proportion
    # to how far their own rays point away from it (beyond the grid: its own
    # ray)
    for iy in range(ny):
        for ix in range(nx):
            if t[ix, iy] >= big:
                continue
            w = 0.0
            for f in range(4):
                w += _share(t, slope, ix, iy, fx[f], fy[f])
            wsum[ix, iy] = w
    for o in range(order.shape[0]):
        ix = order[o] % nx
        iy = order[o] // nx
        if t[ix, iy] >= big or not wet[ix, iy]:
            continue
        d = depth[ix, iy]
        # inflow over the four faces, and the mean depth of those faces
        inflow = 0.0
        din = 0.0
        ghost = 0.0  # Share of the flux sent on that comes in again
        for f in range(4):
            jx = ix - fx[f]
            jy = iy - fy[f]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                if side[ix, iy, f]:
                    ghost += _share(t, slope, ix, iy, fx[f], fy[f])
                elif incos[ix, iy, f] > 0:
                    x = f0 * incos[ix, iy, f]
                    came += x * cellside
                    inflow += x
                    din += x * d
                continue
            if not wet[jx, jy] or not out[jx, jy] > 0:
                continue
            a = _share(t, slope, jx, jy, fx[f], fy[f])
            if a > 0:
                x = out[jx, jy] * a / wsum[jx, jy]
                inflow += x
                din += x * 0.5 * (depth[jx, jy] + d)
        if ghost > 0 and inflow > 0:
            x = _ghost(inflow, din, d, t, slope, sx, sy, ix, iy, ghost,
                       wsum[ix, iy], wet, depth, cellside, omega, gamma,
                       miche, ks, fixed_fw)
            came += x * cellside
            inflow += x
            din += x * d
        if not inflow > 0:
            continue
        din /= inflow
        arrive[ix, iy] = inflow / (abs(sx[ix, iy]) + abs(sy[ix, iy]))
        # where the flux goes: to wet nodes, over the grid edge, to land
        w = wsum[ix, iy]
        on = 0.0
        edge = 0.0
        dout = 0.0
        for f in range(4):
            a = _share(t, slope, ix, iy, fx[f], fy[f])
            jx = ix + fx[f]
            jy = iy + fy[f]
            if jx < 0 or jx >= nx or jy < 0 or jy >= ny:
                edge += a
                dout += a * d
            elif wet[jx, jy] and slope[jx, jy, 2] > 0:
                on += a
                dout += a * 0.5 * (depth[jx, jy] + d)
        dout = dout / (on + edge) if on + edge > 0 else 0.0
        aout = abs(sx[ix, iy]) + abs(sy[ix, iy])
        half = PARTS
        length = 0.5 * cellside / aout
        ff = _along(inflow / aout, din, d, length, half, omega, gamma, miche,
                    ks, fixed_fw)
        kk = k[ix, iy]
        kd = kk * d
        sh = math.sinh(kd) if kd < 700 else 1e300
        hh = math.sqrt(8.0 * ff / (RHO * G * cg[ix, iy]))
        height[ix, iy] = hh
        ubot[ix, iy] = 0.5 * hh * omega / sh
        if (gamma > 0 or miche > 0) and hh > 0:
            hm = _height_limit(kk, d, gamma, miche)
            # the limit itself, but for rounding; under the sharp limit all
            # waves break there and none below it (ASSUMED)
            if hh >= hm * (1.0 - 1e-12):
                broken[ix, iy] = 1.0
            elif gamma > 0:
                broken[ix, iy] = breaking_share(hh * hh / (hm * hm))
        sent = 0.0
        if on + edge > 0:
            ff = _along(ff, d, dout, length, half, omega, gamma, miche, ks,
                        fixed_fw)
            out[ix, iy] = ff * aout
            sent = out[ix, iy] * (on + edge) / w
            left += out[ix, iy] * edge / w * cellside
        dis[ix, iy] = (inflow - sent) / cellside
    return came, left


def breaker_index(height0, period):
    """gamma of eq. 5a from the deep-water root-mean-square height (m) and
    the peak period (s)"""
    length = G * float(period) ** 2 / (2.0 * PI)
    return 0.5 + 0.4 * math.tanh(33.0 * float(height0) / length)


def wave_front_source(top, cellside, sealev, azimuth, height0, period,
                      neighbours=0, roughness=0.0, friction=0.0, miche=None,
                      gamma=None):
    """One plane-wave source: azimuth (degrees from north the waves come
    from), deep-water root-mean-square height (m), peak period (s). Breaking
    of irregular waves with the breaker index gamma (None: eq. 5a), or, where
    miche is given, the sharp limit with that constant (0: no breaking).
    Returns a dict of grids: 'dissipation' (W/m2), 'sx', 'sy' (unit direction
    of travel), 'height' (m), 'ubot' (m/s), 'broken' (share of breaking
    waves), 'celerity' (m/s), 'wavenumber' (1/m), 'time' (s), 'arrive' (power
    that comes in per metre of crest, W/m); and the power
    (W) that came in, 'came', and left over the grid edges, 'left'"""
    top = np.asarray(top, np.float64)
    nx, ny = top.shape
    cellside = float(cellside)
    depth = float(sealev) - top
    depth[(depth > 0) & (depth < FILM)] = 0.0
    wet = depth > 0
    omega = 2.0 * PI / float(period)
    k, c, cg = celerities(depth, period)
    a = math.radians(float(azimuth))
    px, py = -math.sin(a), -math.cos(a)  # travel: away from the azimuth
    offshore, main = entry_edges(azimuth, depth)
    seeds, t0, rows = _seeds(wet, cellside, px, py, c, main)
    out = {n: np.zeros((nx, ny)) for n in
           ('dissipation', 'sx', 'sy', 'height', 'ubot', 'broken', 'arrive')}
    out['celerity'] = c
    out['wavenumber'] = k
    out['came'] = out['left'] = 0.0
    out['offshore'] = offshore
    if not rows:
        out['time'] = np.full((nx, ny), np.inf)
        return out
    if int(neighbours) == 0:
        t = _fast_marching(c, wet, cellside, t0, seeds)
    else:
        nstep = {4: 4, 8: 8, 16: 16}[int(neighbours)]
        t = _travel_times(c, wet, cellside, nstep, _STEPS, _NPASS, _PASS,
                          t0, seeds)
    # By the face whose outward normal is the inward one of the edge
    incos = np.zeros((nx, ny, 4))
    side = np.zeros((nx, ny, 4), np.bool_)
    for ix, iy, a1, a2, cs, main in rows:
        f = ((1, 0), (-1, 0), (0, 1), (0, -1)).index((a1, a2))
        incos[ix, iy, f] = cs
        side[ix, iy, f] = not main
    h0 = float(height0)
    if miche is not None:
        gamma = 0.0
    elif gamma is None:
        gamma = breaker_index(h0, period)
    cg0 = G / (2.0 * omega)  # deep water
    f0 = RHO * G * h0 * h0 / 8.0 * cg0
    slope = crest_slopes(t, wet, c, cellside, 1e299)
    out['slope'] = slope
    # in the order of arrival; index iy * nx + ix
    order = np.argsort(t.T, axis=None, kind='stable')
    out['came'], out['left'] = _march(
        t, slope, wet, depth, k, cg, cellside, omega, f0, incos, side,
        float(roughness), float(friction), float(gamma), float(miche or 0.0),
        px, py, order, out['dissipation'], out['sx'], out['sy'],
        out['height'], out['ubot'], out['broken'], out['arrive'])
    t[t >= 1e299] = np.inf
    out['time'] = t
    return out


def bed_roughness(diameters_mm):
    """Nikuradse roughness (m): 2.5 x the mean diameter of the grain classes
    (Soulsby 1997). Classes above 1 m are left out (ASSUMED): such a diameter
    stands for rock that does not move, not for grains"""
    d = np.asarray(diameters_mm, np.float64)
    d = d[d <= 1000.0]
    return 2.5e-3 * float(d.mean()) if d.size else 1e-3


@dataclass
class WaveSource:
    """One source of a wave group: the share of the time it acts, its
    multiplier of sand movement, its period (s) and its waves
    (wave_front_source, with the water 'depth')"""
    factor: float
    sed_factor: float
    period: float
    waves: dict


def wave_sources(top, cellside, sealev, time, groups, settings):
    """The waves of all sources of the wave groups (config.WaveGroup) over the
    surface top at sea level sealev (m) and time (ka), a list of WaveSource.
    The time curve of a group multiplies its wave height. Groups with factor 0
    and waves of no height are left out. Each source acts for the share of the
    time of its group; raises ValueError for a group without sources and
    where the sources that act take together more than all of the time"""
    check_time_share(groups, time)
    depth = float(sealev) - np.asarray(top, np.float64)
    out = []
    for g in groups:
        if not float(g.factor) > 0:
            continue
        src = np.asarray(g.sources, np.float64)
        if src.ndim != 2 or src.shape[1] == 0:
            raise ValueError('a wave group has no sources')
        size = float(g.time_curve(REAL(time), 1.0))
        if not size > 0:
            continue
        for azimuth, amplitude, period in src.T:
            if not amplitude > 0:
                continue
            w = wave_front_source(
                top, cellside, sealev, azimuth, 2.0 * amplitude * size,
                period, settings.neighbours, settings.roughness,
                settings.friction, settings.limit, settings.breaker_index)
            w['depth'] = depth
            out.append(WaveSource(float(g.factor), float(g.sed_factor),
                                  float(period), w))
    return out


def check_time_share(groups, time):
    """Raise ValueError where the wave sources that act at time (ka) take
    together more than all of the time (each acts for the factor of its group,
    as in wave_sources)"""
    share = 0.0
    for g in groups:
        src = np.asarray(g.sources, np.float64)
        if float(g.factor) > 0 and src.ndim == 2 and \
                float(g.time_curve(REAL(time), 1.0)) > 0:
            share += float(g.factor) * int((src[1] > 0).sum())
    if share > 1.0 + 1e-9:
        raise ValueError(
            f'the wave sources that act at {float(time):g} ka take '
            f'{share:g} of the time together, more than all of it: each '
            'source acts for the factor of its group, so the factors of '
            'the groups times their numbers of sources must add up to 1 at '
            'most')


def wave_energy(sources, shape):
    """Sums over the sources (wave_sources), each times the share of the time
    it acts: 'dissipation' (W/m2) and its vector 'ex', 'ey'; the mean of the
    celerity over its deep-water value 'cratio', of the direction 'sx', 'sy'
    and of the 'period' (s), weighted with the dissipated power; and the
    largest 'height' (m) and near-bed speed 'ubot' (m/s) of any source"""
    out = {n: np.zeros(shape) for n in ('dissipation', 'ex', 'ey', 'height',
                                        'ubot')}
    cw = np.zeros(shape)
    tw = 0.0
    total = 0.0
    for s in sources:
        w = s.waves
        d = s.factor * w['dissipation']
        out['dissipation'] += d
        out['ex'] += d * w['sx']
        out['ey'] += d * w['sy']
        for n in ('height', 'ubot'):
            out[n] = np.maximum(out[n], w[n])
        cw += d * w['celerity'] / (G * s.period / (2.0 * PI))
        tw += float(d.sum()) * s.period
        total += float(d.sum())
    dis = out['dissipation']
    norm = np.sqrt(out['ex'] ** 2 + out['ey'] ** 2)
    with np.errstate(invalid='ignore', divide='ignore'):
        out['cratio'] = np.where(dis > 0, cw / dis, 0.0)
        out['sx'] = np.where(norm > 0, out['ex'] / norm, 0.0)
        out['sy'] = np.where(norm > 0, out['ey'] / norm, 0.0)
    out['period'] = tw / total if total > 0 else 8.0
    return out
