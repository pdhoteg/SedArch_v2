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
"""A coastal event computed as a wave: 1D shallow-water flow and suspended
sand along the distance from the sea (flow_surface = "wave").

Profile. The cells are put in bins of one cell side by their distance from
the shoreline, over the land (shortest path through land cells, 8
neighbours) and over the sea (shortest path through sea cells, down to
source_depth), the sea side negative. Each bin has the mean ground of its
cells and the mean make-up of their top layer. So the coast is taken as
straight: the flow is 1D and each cell gets what its bin gets.

Flow. The shallow-water equations per unit width
    dh/dt + dq/dx = 0
    dq/dt + d(q^2/h + g h^2/2)/dx = -g h dz/dx - g n^2 q|q| / h^(7/3)
(h depth, q discharge per metre, z ground, n Manning roughness of the
ground, land_roughness on land and on the sea floor) are solved by finite
volumes: HLL fluxes with the hydrostatic reconstruction of Audusse et al.
(2004, SIAM J. Sci. Comput. 25, 2050-2065), which keeps the sea at rest and
handles the wet-dry front; friction implicit. At the seaward end one sine
wave of height wave_height and period wave_period, crest then trough,
comes in as the incoming characteristic u + 2 sqrt(g h) of a simple wave
on still water source_depth deep; what goes out passes freely. The
landward end is a wall beyond the last land cell.

Sand. Each class is carried as a load m (m of deposit per m2 of bed) at
the speed of the water (upwind fluxes). Over each step it relaxes towards
the load the flow can hold, m_eq = capacity(h, |u|) h (Smith and McLean
1977 reference concentration and the Rouse-type column of the sand-sheet
inversion, sandsheet.suspension, with the bed make-up of the bin):
    m <- m_eq + (m - m_eq) exp(-w dt / h)
(w settling velocity), so the flow takes sand from the bed where it holds
less than m_eq and lays it down where it holds more; it takes no more than
the bed has. Where the water leaves a bin dry, its load is laid there; at
the end what is still carried settles where it is; what goes out at the
seaward end is lost to the deeper sea. The ground does not change during
the event (the sand moved is small against the flow depth); the net
change of each bin is applied to its cells after it (erosion first, with
the make-up of the cell's top layers, then the classes laid).
"""

from __future__ import annotations

import heapq
import math

import numpy as np

from .._jit import njit
from ..core.strata import lay_column, take_column
from ..numerics import REAL
from .physics import G

H_DRY = 1.0e-3        # m, a bin is dry below this depth
N_DEFAULT = 0.03      # Manning n of the ground when land_roughness is 0
CFL = 0.45
_NB = [(-1, 0, 1.0), (1, 0, 1.0), (0, -1, 1.0), (0, 1, 1.0),
       (-1, -1, math.sqrt(2)), (1, -1, math.sqrt(2)),
       (-1, 1, math.sqrt(2)), (1, 1, math.sqrt(2))]


# ---------------------------------------------------------------------------
# The profile

def _distance(inside, seeds, cs):
    """Shortest path (m, 8 neighbours) inside the mask from the seed cells,
    which are at half a cell"""
    nx, ny = inside.shape
    dist = np.full((nx, ny), np.inf)
    heap = []
    for ix, iy in seeds:
        dist[ix, iy] = 0.5 * cs
        heap.append((0.5 * cs, ix, iy))
    heapq.heapify(heap)
    while heap:
        d, ix, iy = heapq.heappop(heap)
        if d > dist[ix, iy]:
            continue
        for dx, dy, f in _NB:
            jx, jy = ix + dx, iy + dy
            if 0 <= jx < nx and 0 <= jy < ny and inside[jx, jy]:
                dn = d + f * cs
                if dn < dist[jx, jy]:
                    dist[jx, jy] = dn
                    heapq.heappush(heap, (dn, jx, jy))
    return dist


def signed_distance(top, sea, source_depth, cs):
    """Distance from the shoreline (m): positive on land, negative on the
    sea down to source_depth, nan elsewhere"""
    z = np.asarray(top, float)
    nx, ny = z.shape
    wet = z < sea
    land_seed, sea_seed = [], []
    for ix in range(nx):
        for iy in range(ny):
            for dx, dy, _ in _NB[:4]:
                jx, jy = ix + dx, iy + dy
                if 0 <= jx < nx and 0 <= jy < ny and wet[jx, jy] != wet[ix,
                                                                       iy]:
                    (sea_seed if wet[ix, iy] else land_seed).append((ix, iy))
                    break
    dl = _distance(~wet, land_seed, cs)
    shelf = wet & (sea - z <= source_depth)
    dsea = _distance(shelf, [c for c in sea_seed if shelf[c]], cs)
    out = np.full((nx, ny), np.nan)
    out[np.isfinite(dl)] = dl[np.isfinite(dl)]
    out[np.isfinite(dsea)] = -dsea[np.isfinite(dsea)]
    return out


class Profile:
    """The bins of the 1D profile and the cells in each"""

    def __init__(self, top, sea, source_depth, cs, strata):
        nx, ny = top.shape
        xi = signed_distance(top, sea, source_depth, cs)
        ok = np.isfinite(xi)
        if not ok.any():
            self.n = 0
            return
        lo = float(np.nanmin(xi))
        k = np.full((nx, ny), -1, np.int64)
        k[ok] = np.floor((xi[ok] - lo) / cs).astype(np.int64)
        n = int(k.max()) + 1
        z = np.zeros(n)
        cnt = np.zeros(n)
        nsed = strata.nsed
        bed = strata.top_fractions()
        shares = np.zeros((n, nsed))
        avail = np.zeros((n, nsed))
        for ix, iy in zip(*np.nonzero(ok)):
            b = k[ix, iy]
            z[b] += top[ix, iy]
            cnt[b] += 1
            c = iy * nx + ix
            soft = strata.hard is None or not strata.hard[c]
            avail[b] += np.where(soft & (strata.basement[c] > 0), np.inf,
                                 strata.store[c, :strata.count].sum(
                                     axis=0, dtype=np.float64))
            shares[b] += bed[ix, iy]
        # bins with no cell (gaps in the distance) take their neighbours'
        empty = cnt == 0
        cnt1 = np.where(empty, 1, cnt)
        z /= cnt1
        shares /= cnt1[:, None]
        avail /= cnt1[:, None]
        idx = np.arange(n)
        full = idx[~empty]
        for b in idx[empty]:
            j = full[np.argmin(np.abs(full - b))]
            z[b], shares[b], avail[b] = z[j], shares[j], avail[j]
        self.n = n
        self.x = lo + (idx + 0.5) * cs   # m from the shoreline
        self.dx = np.full(n, float(cs))  # width of each bin
        self.n_model = n                 # bins with cells (the rest: shelf)
        self.z = z
        self.shares = shares
        self.avail = avail
        self.bin = k                     # bin of each cell (-1: none)
        self.cs = cs
        self.still = max(sea - z[0], H_DRY)   # depth at the seaward end

    def extend(self, dist, depth, growth=1.05, dx_max=10.0):
        """Join a measured shelf (dist m seaward from the shoreline, depth
        m below sea level) seaward of the model's sea floor, so that the
        wave comes in from the shelf and steepens over it. The shelf is
        joined where it is as deep as the model's seaward edge; its bins
        widen seaward by growth per bin up to dx_max. They hold no cells
        and give no sand."""
        dist = np.asarray(dist, float)
        depth = np.asarray(depth, float)
        o = np.argsort(dist)
        dist, depth = dist[o], depth[o]
        sea = self.z[0] + self.still
        d0 = self.still
        if self.n == 0 or depth.max() <= d0:
            return
        k = int(np.argmax(depth > d0))
        if k == 0:
            xs = dist[0]
        else:
            xs = dist[k - 1] + (d0 - depth[k - 1]) * \
                (dist[k] - dist[k - 1]) / (depth[k] - depth[k - 1])
        span = dist[-1] - xs
        w, faces = [], [0.0]
        wi = self.cs
        while faces[-1] < span:
            wi = min(wi * growth, dx_max)
            w.append(wi)
            faces.append(faces[-1] + wi)
        w = np.array(w)
        mid = np.array(faces[:-1]) + 0.5 * w          # m seaward of the edge
        dep = np.maximum(np.interp(xs + mid, dist, depth), H_DRY)
        m = w.size
        edge = self.x[0] - 0.5 * self.cs
        self.x = np.r_[(edge - mid)[::-1], self.x]
        self.dx = np.r_[w[::-1], self.dx]
        self.z = np.r_[(sea - dep)[::-1], self.z]
        self.shares = np.r_[np.repeat(self.shares[:1], m, axis=0),
                            self.shares]
        self.avail = np.r_[np.zeros((m, self.avail.shape[1])), self.avail]
        self.bin = np.where(self.bin >= 0, self.bin + m, -1)
        self.n += m
        self.still = max(sea - self.z[0], H_DRY)


# ---------------------------------------------------------------------------
# Sand capacity table

class Capacity:
    """Load the flow can hold per m of depth (m of deposit per m of water,
    per class), tabulated over depth and speed for one bed make-up and
    scaled per bin by its share of each class"""
    H = np.logspace(-2.5, math.log10(60.0), 44)
    U = np.logspace(math.log10(0.05), math.log10(25.0), 44)

    def __init__(self, diameters, shares):
        from .coastal import _capacity
        self.shares = np.asarray(shares, float)
        self.table = np.zeros((len(self.H), len(self.U), len(diameters)))
        for i, h in enumerate(self.H):
            for j, u in enumerate(self.U):
                self.table[i, j] = _capacity(h, u, diameters, self.shares,
                                             0.65)


# ---------------------------------------------------------------------------
# The solver

@njit
def _flux(hl, ul, hr, ur):
    """HLL flux (mass, momentum) between two reconstructed states"""
    if hl <= H_DRY and hr <= H_DRY:
        return 0.0, 0.0
    cl = math.sqrt(G * hl) if hl > 0 else 0.0
    cr = math.sqrt(G * hr) if hr > 0 else 0.0
    if hl <= H_DRY:
        sl = ur - 2.0 * cr
        sr = ur + cr
    elif hr <= H_DRY:
        sl = ul - cl
        sr = ul + 2.0 * cl
    else:
        sl = min(ul - cl, ur - cr)
        sr = max(ul + cl, ur + cr)
    fl0 = hl * ul
    fl1 = hl * ul * ul + 0.5 * G * hl * hl
    fr0 = hr * ur
    fr1 = hr * ur * ur + 0.5 * G * hr * hr
    if sl >= 0:
        return fl0, fl1
    if sr <= 0:
        return fr0, fr1
    d = sr - sl
    return ((sr * fl0 - sl * fr0 + sl * sr * (hr - hl)) / d,
            (sr * fl1 - sl * fr1 + sl * sr * (hr * ur - hl * ul)) / d)


@njit
def _cap_at(table, lh, lu, h, u, out):
    """Bilinear interpolation of the table in log depth and log speed"""
    nh, nu = lh.size, lu.size
    if u < math.exp(lu[0]) or h <= 0:
        for s in range(out.size):
            out[s] = 0.0
        return
    a = math.log(h)
    b = math.log(u)
    if a <= lh[0]:
        i, fa = 0, 0.0
    elif a >= lh[nh - 1]:
        i, fa = nh - 2, 1.0
    else:
        i = int((a - lh[0]) / (lh[1] - lh[0]))
        if i > nh - 2:
            i = nh - 2
        fa = (a - lh[i]) / (lh[i + 1] - lh[i])
    if b >= lu[nu - 1]:
        j, fb = nu - 2, 1.0
    else:
        j = int((b - lu[0]) / (lu[1] - lu[0]))
        if j > nu - 2:
            j = nu - 2
        fb = (b - lu[j]) / (lu[j + 1] - lu[j])
    for s in range(out.size):
        out[s] = ((1 - fa) * (1 - fb) * table[i, j, s] +
                  fa * (1 - fb) * table[i + 1, j, s] +
                  (1 - fa) * fb * table[i, j + 1, s] +
                  fa * fb * table[i + 1, j + 1, s])


@njit
def _eh_cap(h, u, n, diam, rel, shares, out):
    """Engelund and Hansen (1967) total load of each class (its share of
    the bed) as m of deposit per m of water: q_s / (U h) / 0.65, with the
    bed shear from Manning, u*^2 = g n^2 U^2 / h^(1/3)"""
    us2 = G * n * n * u * u / h ** (1.0 / 3.0)
    for s in range(out.size):
        if shares[s] <= 0 or diam[s] <= 0:
            out[s] = 0.0
            continue
        th = us2 / (rel * G * diam[s])
        qs = 0.05 * u * u * math.sqrt(diam[s] / (G * rel)) * th ** 1.5
        out[s] = shares[s] * qs / (u * h) / 0.65


# Pickup scheme of Takahashi et al. (2000) for tsunami sand transport:
# bed load q_B = a (theta - theta_c)^1.5 sqrt(R g d^3) and the exchange
# with the suspended load w_ex = b (theta - theta_c)^2 sqrt(R g d) - w0 C,
# the suspended load capped at a saturation concentration. a, b and the
# critical friction velocity u_c are those of Takahashi et al. (2011) for
# three grain sizes, as listed by Sugawara et al. (2014, table 1); they
# are interpolated in log grain size and held at the end values outside
# 0.166-0.394 mm (an assumption).
PICKUP_D = np.array([0.166e-3, 0.267e-3, 0.394e-3])     # m
PICKUP_A = np.array([5.6, 4.0, 2.6])
PICKUP_B = np.array([7.0e-5, 4.4e-5, 1.6e-5])
PICKUP_UC = np.array([1.43e-2, 1.56e-2, 1.66e-2])      # m/s
SATURATION = 0.02        # Sugawara et al. (2014) reference value
SLOPE_EFFECT = 5.0       # their slope effect on bed load (2.5-10 tested)
PACKING = 0.65           # solid share of the laid sand


def pickup_coefficients(diam, rel):
    """a, b and the critical Shields number of each class"""
    d = np.log(np.maximum(np.asarray(diam, float), 1e-9))
    ld = np.log(PICKUP_D)
    a = np.exp(np.interp(d, ld, np.log(PICKUP_A)))
    b = np.exp(np.interp(d, ld, np.log(PICKUP_B)))
    uc = np.exp(np.interp(d, ld, np.log(PICKUP_UC)))
    tc = uc * uc / (rel * G * np.maximum(np.asarray(diam, float), 1e-9))
    return a, b, tc


@njit
def _pickup_cap(h, u, n, diam, rel, shares, ws, out, qb, pa, pb, ptc,
                csat):
    """Takahashi et al.: the load in balance between pickup and settling
    (m of deposit per m of water) and the bed load (m2/s of deposit) of
    each class; bed shear from Manning"""
    us2 = G * n * n * u * u / h ** (1.0 / 3.0)
    tot = 0.0
    for s in range(out.size):
        out[s] = 0.0
        qb[s] = 0.0
        if shares[s] <= 0 or diam[s] <= 0:
            continue
        rgd = rel * G * diam[s]
        ex = us2 / rgd - ptc[s]
        if ex <= 0:
            continue
        wex = pb[s] * ex * ex * math.sqrt(rgd)
        out[s] = shares[s] * wex / (ws[s] * PACKING)
        qb[s] = shares[s] * pa[s] * ex ** 1.5 * math.sqrt(rgd) * \
            diam[s] / PACKING
        tot += out[s]
    top = csat / PACKING
    if tot > top:
        for s in range(out.size):
            out[s] *= top / tot


@njit
def _run(z, nman, dx, still, amp, period, t_end, sand, table, lh, lu,
         ratio, ws, avail, net, hmax, umax, eh, diam, rel, shares,
         waves=1, pa=np.ones(1), pb=np.ones(1), ptc=np.ones(1),
         csat=SATURATION, eps=0.0, feedback=False, nbed=np.zeros(1)):
    """Run the wave; returns (load lost at the seaward end, m3 per m of
    coast width, time steps). dx is the width of each bin (m). With sand
    False only the flow (hmax, umax) is computed. net (n, nsed) gets the
    sand taken from (+) or laid on (-) each bin (m)."""
    n = z.size
    nsed = ws.size
    h = np.zeros(n)
    q = np.zeros(n)
    sea = z[0] + still
    z0 = z.copy()              # the bed before the event (z changes with
    for i in range(n):         # feedback)
        if z[i] < sea:
            h[i] = sea - z[i]
    m = np.zeros((n, nsed))
    fh = np.zeros(n + 1)       # mass flux at the faces
    fql = np.zeros(n + 1)      # momentum flux into the left cell's face
    fqr = np.zeros(n + 1)      # into the right cell's face
    cap = np.zeros(nsed)
    qb = np.zeros(nsed)
    bl = np.zeros((n, nsed))
    c0 = math.sqrt(G * still)
    lost = 0.0
    t = 0.0
    steps = 0
    two_pi = 2.0 * math.pi
    while t < t_end:
        # time step from the fastest wave
        dtm = dx[0] / (c0 + 1e-6)
        for i in range(n):
            if h[i] > H_DRY:
                s = abs(q[i] / h[i]) + math.sqrt(G * h[i])
                if dx[i] / s < dtm:
                    dtm = dx[i] / s
        dt = CFL * dtm
        if t + dt > t_end:
            dt = t_end - t
        # the incoming wave: ghost cell at the seaward end
        eta = amp * math.sin(two_pi * t / period) \
            if t < waves * period else 0.0
        ci = math.sqrt(G * max(still + eta, 0.0))
        rp = 2.0 * (ci - c0) + 2.0 * ci          # u + 2c of the incoming
        if h[0] > H_DRY:
            rm = q[0] / h[0] - 2.0 * math.sqrt(G * h[0])
        else:
            rm = -2.0 * c0
        cg = max(0.25 * (rp - rm), 0.0)
        hg = cg * cg / G
        ug = 0.5 * (rp + rm)
        # faces: 0 is the seaward boundary, n the landward wall
        f0, f1 = _flux(hg, ug, h[0], q[0] / h[0] if h[0] > H_DRY else 0.0)
        fh[0] = f0
        fql[0] = f1
        fqr[0] = f1
        for i in range(n - 1):
            zs = max(z[i], z[i + 1])
            hl = max(0.0, h[i] + z[i] - zs)
            hr = max(0.0, h[i + 1] + z[i + 1] - zs)
            ul = q[i] / h[i] if h[i] > H_DRY else 0.0
            ur = q[i + 1] / h[i + 1] if h[i + 1] > H_DRY else 0.0
            f0, f1 = _flux(hl, ul, hr, ur)
            fh[i + 1] = f0
            fql[i + 1] = f1 + 0.5 * G * (h[i] * h[i] - hl * hl)
            fqr[i + 1] = f1 + 0.5 * G * (h[i + 1] * h[i + 1] - hr * hr)
        fh[n] = 0.0
        fql[n] = 0.5 * G * h[n - 1] * h[n - 1]
        fqr[n] = fql[n]
        # sand fluxes (upwind) before the water moves
        if sand:
            for i in range(n + 1):
                f = fh[i]
                if f == 0.0:
                    continue
                if f > 0:
                    if i == 0:
                        continue          # clean water from the sea
                    j = i - 1
                else:
                    if i == n:
                        continue
                    j = i
                if h[j] <= H_DRY:
                    continue
                for s in range(nsed):
                    g = f * m[j, s] / h[j] * dt / dx[j]
                    if g > 0:
                        if g > m[j, s]:
                            g = m[j, s]
                        m[j, s] -= g
                        if i < n:
                            m[i, s] += g * (dx[j] / dx[i])
                    else:
                        g = -g
                        if g > m[j, s]:
                            g = m[j, s]
                        m[j, s] -= g
                        if i == 0:
                            lost += g * dx[j]
                        else:
                            m[i - 1, s] += g * (dx[j] / dx[i - 1])
        # water
        for i in range(n):
            h[i] -= dt / dx[i] * (fh[i + 1] - fh[i])
            q[i] -= dt / dx[i] * (fql[i + 1] - fqr[i])
            if h[i] <= H_DRY:
                if h[i] < 0:
                    h[i] = 0.0
                q[i] = 0.0
            else:
                k = G * nman[i] * nman[i] * abs(q[i]) / h[i] ** (7.0 / 3.0)
                q[i] /= 1.0 + dt * k
        # exchange with the bed
        if eh == 2:
            bl[:, :] = 0.0
        for i in range(n):
            u = abs(q[i]) / h[i] if h[i] > H_DRY else 0.0
            if h[i] > hmax[i] and z0[i] >= sea:
                hmax[i] = h[i]
            elif z0[i] < sea and h[i] + z0[i] - sea > hmax[i]:
                hmax[i] = h[i] + z0[i] - sea
            if u > umax[i]:
                umax[i] = u
            if not sand:
                continue
            if h[i] <= H_DRY:
                for s in range(nsed):
                    if m[i, s] > 0:
                        net[i, s] -= m[i, s]
                        avail[i, s] += m[i, s]
                        m[i, s] = 0.0
                continue
            if eh == 2:
                if u > 0:
                    # bed shear from the sand bed only (skin friction):
                    # the drag of plants and buildings moves no sand
                    nb = nbed[i] if nbed.size == n else nman[i]
                    _pickup_cap(h[i], u, nb, diam, rel, shares[i], ws,
                                cap, qb, pa, pb, ptc, csat)
                    j = i + 1 if q[i] > 0 else i - 1
                    # slope effect (Sugawara et al. 2014, eqs. 3-4):
                    # Q_B = q_B - eps |q_B| dZ_B/dx along the flow, on the
                    # bed as it stands (its change so far included)
                    fac = 1.0
                    if eps > 0 and 0 <= j < n:
                        zi = z0[i]
                        zj = z0[j]
                        for s in range(nsed):
                            zi -= net[i, s]
                            zj -= net[j, s]
                        fac = max(0.0, 1.0 - eps * (zj - zi) /
                                  (0.5 * (dx[i] + dx[j])))
                    for s in range(nsed):
                        g = min(qb[s] * fac * dt / dx[i], avail[i, s])
                        if g <= 0:
                            continue
                        avail[i, s] -= g
                        net[i, s] += g
                        if 0 <= j < n:
                            bl[j, s] += g * (dx[i] / dx[j])
                        else:
                            lost += g * dx[i]
                else:
                    cap[:] = 0.0
                for s in range(nsed):
                    ratio[i, s] = 1.0
            elif eh == 1:
                if u > 0:
                    nb = nbed[i] if nbed.size == n else nman[i]
                    _eh_cap(h[i], u, nb, diam, rel, shares[i], cap)
                else:
                    cap[:] = 0.0
                for s in range(nsed):
                    ratio[i, s] = 1.0
            else:
                _cap_at(table, lh, lu, h[i], u, cap)
            for s in range(nsed):
                eq = cap[s] * ratio[i, s] * h[i]
                new = eq + (m[i, s] - eq) * math.exp(-ws[s] * dt / h[i])
                take = new - m[i, s]
                if take > avail[i, s]:
                    take = avail[i, s]
                m[i, s] += take
                avail[i, s] -= take
                net[i, s] += take
        if eh == 2:
            top = csat / PACKING
            for i in range(n):
                held = 0.0
                for s in range(nsed):
                    net[i, s] -= bl[i, s]
                    avail[i, s] += bl[i, s]
                    held += m[i, s]
                if h[i] > H_DRY and held > top * h[i]:
                    f = 1.0 - top * h[i] / held
                    for s in range(nsed):
                        d = m[i, s] * f
                        m[i, s] -= d
                        net[i, s] -= d
                        avail[i, s] += d
        if feedback and sand:
            # the bed as it stands drives the flow (water depth kept)
            for i in range(n):
                d = 0.0
                for s in range(nsed):
                    d += net[i, s]
                z[i] = z0[i] - d
        t += dt
        steps += 1
    if sand:
        for i in range(n):
            for s in range(nsed):
                net[i, s] -= m[i, s]
    return lost, steps


def run_wave(prof, s, amp, ws, cap=None, roughness=None, diam=None):
    """Run one wave on the profile; returns (net (n, nsed) m taken (+) or
    laid (-), lost load (m3 per m of coast width), max depth, max speed,
    reach m, run-up m above sea level)"""
    n = prof.n
    nman = np.full(n, roughness or s.land_roughness or N_DEFAULT)
    nb = getattr(s, 'beach_roughness', 0.0)
    if nb:
        # the sand bed: sea floor and beach band
        nman[prof.x <= getattr(s, 'beach_width', 0.0)] = nb
    waves = max(1, int(round(getattr(s, 'wave_count', 1))))
    t_end = (waves + 2.0) * s.wave_period
    if prof.n > prof.n_model:
        # and the time the wave takes to cross the shelf
        sea = prof.z[0] + prof.still
        d = np.maximum(sea - prof.z, 0.0)
        t_end += float((prof.dx[d > 0] / np.sqrt(G * d[d > 0])).sum())
    nsed = len(ws)
    hmax = np.zeros(n)
    umax = np.zeros(n)
    net = np.zeros((n, nsed))
    sand = cap is not None
    eh = {'engelund_hansen': 1, 'pickup': 2}.get(
        getattr(s, 'wave_capacity', 'suspension'), 0) if sand else 0
    rel = s.grain_density / 1000.0 - 1.0 if eh else 1.65
    dd = np.asarray(diam if diam is not None else np.zeros(nsed), float)
    if sand and not eh:
        base = np.where(cap.shares > 0, cap.shares, 1.0)
        ratio = np.where(cap.shares > 0, prof.shares / base, 0.0)
        table, lh, lu = cap.table, np.log(cap.H), np.log(cap.U)
    else:
        ratio = np.zeros((n, nsed))
        table = np.zeros((2, 2, nsed))
        lh = lu = np.zeros(2)
    if eh == 2:
        pa, pb, ptc = pickup_coefficients(dd, rel)
    else:
        pa = pb = ptc = np.ones(nsed)
    avail = prof.avail.copy()
    if sand and not getattr(s, 'land_erosion', False):
        land = prof.z >= prof.z[0] + prof.still
        # land only receives, apart from the beach band next to the shore
        avail[land & (prof.x > getattr(s, 'beach_width', 0.0))] = 0.0
    lost, _ = _run(prof.z.astype(np.float64), nman, prof.dx.astype(np.float64),
                   float(prof.still), float(amp), float(s.wave_period),
                   float(t_end), sand, table, lh, lu, ratio,
                   np.asarray(ws, np.float64), avail, net, hmax,
                   umax, int(eh), dd, float(rel), prof.shares.astype(np.float64), waves,
                   pa, pb, ptc, float(getattr(s, 'saturation', SATURATION)),
                   float(getattr(s, 'slope_effect', SLOPE_EFFECT)),
                   bool(getattr(s, 'bed_feedback', False)),
                   np.minimum(nman, s.bed_roughness)
                   if getattr(s, 'bed_roughness', 0.0) > 0 else np.zeros(1))
    sea = prof.z[0] + prof.still
    wet = (hmax > 1e-2) & (prof.z >= sea)
    if wet.any():
        last = int(np.nonzero(wet)[0].max())
        reach, runup = float(prof.x[last]), float(prof.z[last] - sea)
    else:
        reach, runup = 0.0, 0.0
    shelf = prof.n - prof.n_model
    if sand and shelf:
        # what settles on the shelf beyond the model is lost to it
        lost += float(-(net[:shelf] * prof.dx[:shelf, None]).sum())
        net[:shelf] = 0.0
    return net, lost, hmax, umax, reach, runup


def fit_height(prof, s, ws, roughness=None):
    """Wave height for which the flow reaches inundation_distance"""
    def reach(a):
        return run_wave(prof, s, a, ws, None, roughness)[4]
    lo, hi = 0.0, 1.0
    while reach(hi) < s.inundation_distance:
        lo, hi = hi, 2.0 * hi
        if hi > 200:
            return hi
    for _ in range(25):
        mid = 0.5 * (lo + hi)
        if reach(mid) < s.inundation_distance:
            lo = mid
        else:
            hi = mid
    return hi


def _by_cell(prof, net, strata, shape):
    """Thickness (m) each cell is to give: that of its bin. A cell on rock of
    erodibility 0 gives its deposits at most; what it lacks comes evenly from
    the other cells of the bin that have it"""
    nx, ny = shape
    e = np.maximum(net, 0.0).sum(axis=1)
    out = np.where(prof.bin >= 0, e[prof.bin], 0.0)
    if strata.hard is None:
        return out
    most = np.full(shape, np.inf)
    for ix, iy in zip(*np.nonzero(prof.bin >= 0)):
        c = iy * nx + ix
        if strata.hard[c]:
            most[ix, iy] = strata.store[c, :strata.count].sum(dtype=np.float64)
    for b in np.unique(prof.bin[(prof.bin >= 0) & (most < out)]):
        cells = prof.bin == b
        have = np.sort(most[cells])
        left, n = e[b] * have.size, have.size
        level = np.inf  # each cell gives min(most, level)
        for m in have:
            if m * n >= left:
                level = left / n
                break
            left, n = left - m, n - 1
        out[cells] = np.minimum(most[cells], level)
    return out


def apply(prof, net, top, strata, erosion, deposit):
    """Put the bins' net change on their cells; returns (taken, laid) m3"""
    nx, ny = top.shape
    nsed = strata.nsed
    area = prof.cs * prof.cs
    taken = laid = 0.0
    give = _by_cell(prof, net, strata, (nx, ny))
    for ix, iy in zip(*np.nonzero(prof.bin >= 0)):
        b = prof.bin[ix, iy]
        c = iy * nx + ix
        e = float(give[ix, iy])
        if e > 0:
            got = np.zeros(nsed, REAL)
            take_column(strata.store[c], strata.count, strata.basement[c], e,
                        got, strata.hard is None or not strata.hard[c])
            g = float(got.sum())
            top[ix, iy] -= g
            erosion[ix, iy] += g
            taken += g * area
        d = np.maximum(-net[b], 0.0)
        if d.sum() > 0:
            g = lay_column(strata.store[c], strata.count, d.astype(REAL))
            top[ix, iy] += g
            deposit[ix, iy] += g
            laid += g * area
    return taken, laid


def to_cells(prof, v, shape):
    out = np.zeros(shape)
    ok = prof.bin >= 0
    out[ok] = v[prof.bin[ok]]
    return out
