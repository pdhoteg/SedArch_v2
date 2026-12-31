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
"""Bends of a river (stage 5, specification of 20 and 22 December 2026,
section 2 'Bends', section 4 point 7 and section 6a).

Centre line x(s), y(s) with curvature C (positive where the river turns to
the left). Nominal rate R0 = k B (B C): k is the share of the width per year
(key bank_migration), B C the curvature made dimensionless with the width,
as R0 = k1 W/R of Sylvester, Durkin and Covault (2019) with k1 = k B. Rate
of the bank (Howard and Knutson 1984, eqs. 1, 3 and 6; Ikeda, Parker and
Sawai 1981):
    R = -R0 + Gamma int R0(s - xi) e^(-alpha xi) dxi / int e^(-alpha xi) dxi
    alpha = 2 C_f / H, Gamma = 2.5                                   (eq. 7)
With the sinuosity mu (length of the line over the distance between its
ends) the rate is multiplied by mu^-2/3 and the depth by mu^1/3 (eq. 7a,
Howard and Knutson eq. 11). A point moves by R to its right (the outer bank
of a bend to the left). Where the line comes back to within one width of
itself the loop is cut off (neck cutoff).

Slow banks. The outer bank lies half a width from the line on the side it
moves to. From there on the ground is looked at over the distance the river
can move in the time step (test vector, Limaye and Lamb 2013, eqs. 5 and 6):
each piece takes its length over its speed. The speed is R times
- old_bank_speed in ground the river has not yet worked over (Bank);
- h / (z - z_ch) where that is below 1 (their eq. 12, after Lancaster 1998 and
  Parker et al. 2011): z the ground at the bank, h the depth, z_ch the bed of
  the river. The model's bed is the level of the banks (rivers.py, Belt), so
  z_ch lies one depth below it and a bank level with it is not slowed;
- 1 - fb (their eq. 4b with kb = 0), fb the share of the bank between z_ch and
  z_ch + h that is rock rivers do not cut. For other rock no bank speed is
  known, and it slows nothing;
- mud_bank_speed by the mud in the bank. The erosion coefficient of the banks
  of the lower Mississippi falls with their share of cohesive material as a
  straight line in its logarithm (Wu et al. 2025, Fig. 7A). Theirs is clay
  alone, a soil class of the layers in borings; silt counts with the sand.
  Here f is all that is finer than sand, and r holds how much of it is clay.
  k is measured on rivers in their own belts, so the speed is 1 at the mud
  share fr of the belt a river lays and mud_bank_speed, r, in mud alone:
      r^((f - fr) / (1 - fr))
  f the share of mud in the height of the bank, from the bottom of the river
  to the top of the bank, out of the layers (pores included, as theirs); fr
  that of the belt (mud_with_sand). In ground with less mud than the belt the
  speed is 1 (ASSUMED).
Eq. 12 slows, it never stops a river.

Numerical choices (spec section 10 point 6): points at most B/2 apart, time
step at most 0.25 ds^2/(k B^2), the first 20 widths held straight and 20
more over which the rate grows from 0 to its full value.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit


GAMMA = 2.5  # Ikeda, Parker and Sawai (1981); Howard and Knutson (1984);
# Sylvester et al. (2019)
ALPHA = 2.0  # alpha = ALPHA C_f / H (Ikeda et al. 1981, scaling factor 1)
MU_RATE = -2.0 / 3.0  # Howard and Knutson (1984), eq. 11
MU_DEPTH = 1.0 / 3.0  # Howard and Knutson (1984), text after eq. 11
CUT_WIDTHS = 1.0  # neck cutoff within one width (Howard and Knutson)

SPACING = 0.5  # points at most this x B apart (numerical, spec 4.7)
STEP = 0.25  # time step at most STEP ds^2 / (k B^2) (numerical, spec 4.7)
STRAIGHT = 20.0  # widths held straight at the source (numerical, spec 6a)
GROWTH = 20.0  # widths over which the rate grows to its value (numerical)
NODES = 0.25  # nodes of the worked over ground at most this x B apart
# (numerical)
PIECES = 8  # pieces of the test vector (numerical)
UNEVEN = 0.1  # with slow banks the line is drawn anew only when its points lie
# this share off equal spacing (numerical, see Line._even)
PLUG_CLEAR = 3.0  # widths: a loop cut off does not fill with mud where it is
# nearer than this to the bank of the river (Howard 1996, as given by Limaye
# and Lamb 2013, section 5.1)
PLUG_NODES = 0.125  # nodes to see which part of a cell a loop covers, at most
# this x B apart, and at least PLUG_SUB to a side of a cell (numerical)
PLUG_SUB = 8
CUT_ALONG = 3.0  # ASSUMED, numerical: points closer than one width count
# as a neck only if they are more than this x B apart along the line, so
# that neighbours on the line are never taken for a neck. A loop that comes
# back to one width of itself is at least pi B long, more than 3 B.


def resample(x, y, ds):
    """Points at equal spacing, at most ds, along the polyline x, y"""
    seg = np.hypot(np.diff(x), np.diff(y))
    s = np.concatenate(([0.0], np.cumsum(seg)))
    length = s[-1]
    if not length > 0:
        return x.copy(), y.copy()
    n = max(int(math.ceil(length / ds)), 1)
    t = np.linspace(0.0, length, n + 1)
    return np.interp(t, s, x), np.interp(t, s, y)


@njit
def rates(x, y, n, kb2, alpha, mu_factor, b, straight, growth, out):
    """Rate (m/a) of each point to its right, eq. 7; x, y at equal spacing"""
    ds = 0.0
    for i in range(1, n):
        ds += math.hypot(x[i] - x[i - 1], y[i] - y[i - 1])
    ds /= max(n - 1, 1)
    r0 = np.zeros(n)
    for i in range(1, n - 1):
        x1 = (x[i + 1] - x[i - 1]) / (2.0 * ds)
        y1 = (y[i + 1] - y[i - 1]) / (2.0 * ds)
        x2 = (x[i + 1] - 2.0 * x[i] + x[i - 1]) / (ds * ds)
        y2 = (y[i + 1] - 2.0 * y[i] + y[i - 1]) / (ds * ds)
        v = (x1 * x1 + y1 * y1) ** 1.5
        c = (x1 * y2 - y1 * x2) / v if v > 0 else 0.0
        r0[i] = kb2 * c
    e = math.exp(-alpha * ds)
    num = 0.0
    den = 0.0
    for i in range(n):
        if i == 0:
            w = r0[0]
        else:
            num = num * e + 0.5 * ds * (r0[i] + e * r0[i - 1])
            den = den * e + 0.5 * ds * (1.0 + e)
            w = num / den
        s = i * ds
        ramp = 0.0
        if s > straight * b:
            ramp = min((s - straight * b) / (growth * b), 1.0) \
                if growth > 0 else 1.0
        out[i] = (-r0[i] + GAMMA * w) * mu_factor * ramp
    return ds


@njit
def _neck(x, y, n, reach, along):
    """First pair i < j closer than reach and more than along points apart;
    (-1, -1) without one. Points in bins of size reach."""
    if n < 3:
        return -1, -1
    xmin = x[:n].min()
    ymin = y[:n].min()
    nbx = int((x[:n].max() - xmin) / reach) + 1
    nby = int((y[:n].max() - ymin) / reach) + 1
    key = np.empty(n, np.int64)
    for i in range(n):
        key[i] = int((y[i] - ymin) / reach) * nbx + int((x[i] - xmin) / reach)
    order = np.argsort(key, kind='mergesort')
    skey = key[order]
    best_i = -1
    best_j = -1
    r2 = reach * reach
    for i in range(n):
        bx = int((x[i] - xmin) / reach)
        by = int((y[i] - ymin) / reach)
        for oy in range(-1, 2):
            yy = by + oy
            if yy < 0 or yy >= nby:
                continue
            for ox in range(-1, 2):
                xx = bx + ox
                if xx < 0 or xx >= nbx:
                    continue
                k = yy * nbx + xx
                lo = np.searchsorted(skey, k)
                while lo < n and skey[lo] == k:
                    j = order[lo]
                    lo += 1
                    if j <= i + along:
                        continue
                    dx = x[j] - x[i]
                    dy = y[j] - y[i]
                    if dx * dx + dy * dy < r2:
                        if best_i < 0 or i < best_i or (i == best_i and
                                                        j > best_j):
                            best_i = i
                            best_j = j
        if best_i >= 0 and best_i <= i:
            return best_i, best_j
    return best_i, best_j


@njit
def _allot(x, y, n, reach, x0, y0, size, nx, ny, slot, used):
    """Give the cells within reach of the points a number in slot; returns
    how many have one"""
    for i in range(n):
        ax = max(int(math.floor((x[i] - reach - x0) / size)), 0)
        bx = min(int(math.floor((x[i] + reach - x0) / size)), nx - 1)
        ay = max(int(math.floor((y[i] - reach - y0) / size)), 0)
        by = min(int(math.floor((y[i] + reach - y0) / size)), ny - 1)
        for cy in range(ay, by + 1):
            for cx in range(ax, bx + 1):
                if slot[cy, cx] < 0:
                    slot[cy, cx] = used
                    used += 1
    return used


@njit
def _nearer(x, y, n, half, reach, x0, y0, fine, sub, nx, ny, slot, dist):
    """Lower dist to the distance to the line x, y less half, at the nodes
    within reach of it"""
    for i in range(n - 1):
        lx, ly = x[i + 1] - x[i], y[i + 1] - y[i]
        l2 = lx * lx + ly * ly
        ax = int(math.ceil((min(x[i], x[i + 1]) - reach - x0) / fine - 0.5))
        bx = int(math.floor((max(x[i], x[i + 1]) + reach - x0) / fine - 0.5))
        ay = int(math.ceil((min(y[i], y[i + 1]) - reach - y0) / fine - 0.5))
        by = int(math.floor((max(y[i], y[i + 1]) + reach - y0) / fine - 0.5))
        for iy in range(max(ay, 0), min(by, ny * sub - 1) + 1):
            for ix in range(max(ax, 0), min(bx, nx * sub - 1) + 1):
                px = x0 + (ix + 0.5) * fine - x[i]
                py = y0 + (iy + 0.5) * fine - y[i]
                t = (px * lx + py * ly) / l2 if l2 > 0 else 0.0
                t = min(max(t, 0.0), 1.0)
                d = math.hypot(px - t * lx, py - t * ly)
                k = slot[iy // sub, ix // sub]
                if d > reach or k < 0:
                    continue
                if d - half < dist[k, iy % sub, ix % sub]:
                    dist[k, iy % sub, ix % sub] = d - half


@njit
def _outside(px, py, x0, y0, fine, sub, nx, ny, slot, dist):
    """How far (m) a point lies outside the ground the river has worked over
    (0 or less: inside; inf: far), linear between the nodes"""
    u = min(max((px - x0) / fine - 0.5, 0.0), nx * sub - 1.0)
    v = min(max((py - y0) / fine - 0.5, 0.0), ny * sub - 1.0)
    ix, iy = int(u), int(v)
    u -= ix
    v -= iy
    tot = 0.0
    for oy in range(2):
        for ox in range(2):
            w = (u if ox else 1.0 - u) * (v if oy else 1.0 - v)
            if w <= 0:
                continue
            k = slot[(iy + oy) // sub, (ix + ox) // sub]
            if k < 0:
                return np.inf
            tot += w * dist[k, (iy + oy) % sub, (ix + ox) % sub]
    return tot


class Bank:
    """Ground the river has worked over, over its full width (for
    old_bank_speed), on a grid of cells of side size with the corner x0, y0.
    Kept is not a yes or no for each cell but how far each node lies outside
    the nearest place the edge of the river has been (below 0: inside). It is
    linear between the nodes, so the edge is known to far less than a cell
    and the speed of a bank does not hang on the cells. Nodes are at most
    NODES widths apart; only cells near the river have any."""

    def __init__(self, x0, y0, size, nx, ny):
        self.x0, self.y0, self.size = float(x0), float(y0), float(size)
        self.slot = np.full((ny, nx), -1, np.int64)
        self.used = 0
        self.sub = 0
        self.dist = np.zeros((0, 1, 1))

    def _refine(self, width):
        sub = max(int(math.ceil(self.size / (NODES * width) - 1e-9)), 1)
        if self.sub == 0:
            self.sub = sub
            self.dist = np.zeros((0, sub, sub))
        elif self.sub < sub:  # the river has become narrower
            old = self.parts()
            fine = self.size / sub
            dist = np.full((self.dist.shape[0], sub, sub), np.inf)
            for cy, cx in zip(*np.nonzero(self.slot >= 0)):
                for iy in range(sub):
                    for ix in range(sub):
                        dist[self.slot[cy, cx], iy, ix] = _outside(
                            self.x0 + cx * self.size + (ix + 0.5) * fine,
                            self.y0 + cy * self.size + (iy + 0.5) * fine,
                            *old)
            self.sub, self.dist = sub, dist

    def parts(self):
        ny, nx = self.slot.shape
        return (self.x0, self.y0, self.size / self.sub, self.sub, nx, ny,
                self.slot, self.dist)

    def mark(self, x, y, width):
        """The river of this width lies along the line x, y"""
        self._refine(width)
        fine = self.size / self.sub
        ny, nx = self.slot.shape
        reach = 0.5 * width + 3.0 * fine
        gap = float(np.hypot(np.diff(x), np.diff(y)).max()) if x.size > 1 \
            else 0.0
        self.used = _allot(x, y, x.size, reach + 0.5 * gap, self.x0, self.y0,
                           self.size, nx, ny, self.slot, self.used)
        if self.used > self.dist.shape[0]:
            more = np.full((max(self.used, 2 * self.dist.shape[0]),
                            self.sub, self.sub), np.inf)
            more[:self.dist.shape[0]] = self.dist
            self.dist = more
        _nearer(x, y, x.size, 0.5 * width, reach, *self.parts())

    def outside(self, x, y):
        """How far (m) each point lies outside the worked over ground"""
        p = self.parts()
        return np.array([_outside(a, b, *p) for a, b in zip(x, y)])


class Ground:
    """The ground beside a river, for the height of its banks: z of each cell
    (flat, ny rows of nx, cell 0 with its middle at 0, 0, side dx), level the
    height of the bed in the cells under the river (nan elsewhere), rock the
    top of rock that rivers do not cut (empty: none). high: high banks slow
    the river. layers (Layers): what the ground is made of; None: all alike"""

    def __init__(self, z, level, dx, nx, ny, rock=None, high=True,
                 layers=None):
        self.z, self.level = z, level
        self.dx, self.nx, self.ny = float(dx), int(nx), int(ny)
        self.rock = np.zeros(0) if rock is None else rock
        self.swept = np.zeros(z.size, np.bool_)
        self.high = bool(high)
        self.layers = NO_LAYERS if layers is None else layers

    def parts(self):
        return (self.z, self.level, self.dx, self.nx, self.ny, self.rock,
                self.swept)


class Layers:
    """The layers beside a river, for the speed of its banks by their mud.
    store: m of each sediment (cell, layer, sediment), the first count layers
    from below; under: shares of each sediment in the ground below them (cell,
    sediment), cut: False in cells where that is rock rivers do not cut (empty:
    none); mud: which are mud; belt: share of mud in the height of the river's
    own belt; speed: that of a bank of mud alone, as a share of that of the
    belt"""

    def __init__(self, store, count, under, cut, mud, belt, speed):
        self.store, self.count, self.under = store, int(count), under
        self.cut, self.mud = cut, mud
        self.belt, self.speed = float(belt), float(speed)

    def parts(self):
        return (self.store, self.count, self.under, self.cut, self.mud,
                self.belt, self.speed)


NO_LAYERS = Layers(np.zeros((1, 1, 1)), 0, np.zeros((1, 1)),
                   np.zeros(0, np.bool_), np.zeros(1, np.bool_), 0.0, 1.0)


@njit
def mud_share(lay, count, under, use_under, thick, mud):
    """Share of mud in the upper thick (m) of a column; -1 without any
    ground"""
    left = thick
    fine = 0.0
    tot = 0.0
    for j in range(count - 1, -1, -1):
        if not left > 0:
            break
        t = 0.0
        for s in range(mud.size):
            t += lay[j, s]
        if not t > 0:
            continue
        f = min(left / t, 1.0)
        for s in range(mud.size):
            g = f * lay[j, s]
            tot += g
            if mud[s]:
                fine += g
        left -= t
    if use_under and left > 0:
        for s in range(mud.size):
            g = left * under[s]
            tot += g
            if mud[s]:
                fine += g
    return fine / tot if tot > 0 else -1.0


@njit
def _cell(px, py, dx, nx, ny):
    ix = min(max(int(math.floor(px / dx + 0.5)), 0), nx - 1)
    iy = min(max(int(math.floor(py / dx + 0.5)), 0), ny - 1)
    return iy * nx + ix


@njit
def cover(x, y, n, half, z, level, dx, nx, ny, rock, swept):
    """The cells with their middle under the river (half its width from the
    line) get the height of its bed there"""
    r = int(math.ceil(half / dx)) + 1
    for i in range(n - 1):
        lx, ly = x[i + 1] - x[i], y[i + 1] - y[i]
        l2 = lx * lx + ly * ly
        bed = level[_cell(x[i], y[i], dx, nx, ny)]
        if bed != bed:  # a cell the line has just come to
            for j in range(max(i - 1, 0), -1, -1):
                bed = level[_cell(x[j], y[j], dx, nx, ny)]
                if bed == bed:
                    break
            if bed != bed:
                continue
            level[_cell(x[i], y[i], dx, nx, ny)] = bed
        cx = int(math.floor(0.5 * (x[i] + x[i + 1]) / dx + 0.5))
        cy = int(math.floor(0.5 * (y[i] + y[i + 1]) / dx + 0.5))
        s = r + int(0.5 * math.sqrt(l2) / dx) + 1
        for iy in range(max(cy - s, 0), min(cy + s, ny - 1) + 1):
            for ix in range(max(cx - s, 0), min(cx + s, nx - 1) + 1):
                px, py = ix * dx - x[i], iy * dx - y[i]
                t = (px * lx + py * ly) / l2 if l2 > 0 else 0.0
                t = min(max(t, 0.0), 1.0)
                if math.hypot(px - t * lx, py - t * ly) <= half:
                    q = iy * nx + ix
                    swept[q] = True
                    if level[q] != level[q]:
                        level[q] = bed


@njit
def bank_way(x, y, ux, uy, most, n, half, depth, old_speed, use_bank, x0, y0,
             fine, sub, gx, gy, slot, dist, use_ground, z, level, dx, nx, ny,
             rock, swept, high, store, count, under, cut, mud, belt, mud_speed,
             way):
    """How far (m) each point of the line moves along ux, uy. most: at full
    speed. The ground is looked at from the outer bank (half away) on, over
    the distance the river can move (test vector of Limaye and Lamb 2013,
    eq. 5), and each piece costs its length over its speed (their eq. 6)"""
    # Between the nodes the distance to a curved line is wrong by up to about
    # fine^2 / (8 r), r half a width or more: the bank as it lies now must not
    # count as ground worked over before, or it would move that far for
    # nothing in every step
    edge = -fine * fine / (8.0 * half) if half > 0 else 0.0
    for i in range(n):
        way[i] = 0.0
        if not most[i] > 0:
            continue
        px, py = x[i] + half * ux[i], y[i] + half * uy[i]
        skip = 0.0
        bed = np.nan
        if use_ground:
            bed = level[_cell(x[i], y[i], dx, nx, ny)]
            # The cells under the river have been cut to its bed: the height
            # of the bank is that of the first cell beyond them
            while skip <= 2.0 * dx and level[_cell(
                    px + skip * ux[i], py + skip * uy[i], dx, nx, ny)] == \
                    level[_cell(px + skip * ux[i], py + skip * uy[i], dx, nx,
                                ny)]:
                skip += 0.25 * dx
            if skip > 2.0 * dx:
                bed = np.nan  # water on both sides
        left = 1.0
        last = -1  # the cell of the piece before, and its speed by its mud
        by_mud = 1.0
        for k in range(PIECES):
            d = (k + 0.5) / PIECES * most[i]
            speed = 1.0
            if use_bank and _outside(px + d * ux[i], py + d * uy[i], x0, y0,
                                     fine, sub, gx, gy, slot, dist) > edge:
                speed = old_speed
            if bed == bed:
                q = _cell(px + (d + skip) * ux[i], py + (d + skip) * uy[i],
                          dx, nx, ny)
                if high and z[q] > bed:  # eq. 12
                    speed *= depth / (z[q] - bed + depth)
                if rock.size:  # eq. 4b with kb = 0
                    share = (rock[q] - bed + depth) / depth
                    speed *= 1.0 - min(max(share, 0.0), 1.0)
                if mud_speed < 1.0:  # Wu et al. (2025)
                    if q != last:
                        last = q
                        f = mud_share(store[q], count, under[q],
                                      cut.size == 0 or cut[q],
                                      z[q] - bed + depth, mud)
                        by_mud = mud_speed ** (max(f - belt, 0.0) /
                                               (1.0 - belt))
                    speed *= by_mud
            if speed * left * PIECES <= 1.0:
                way[i] += speed * left * most[i]
                left = 0.0
                break
            way[i] += most[i] / PIECES
            left -= 1.0 / (PIECES * speed)


@njit
def _off_line(px, py, x, y, n):
    """Distance (m) of a point from the line x, y"""
    best = np.inf
    for i in range(n - 1):
        lx, ly = x[i + 1] - x[i], y[i + 1] - y[i]
        l2 = lx * lx + ly * ly
        qx, qy = px - x[i], py - y[i]
        t = (qx * lx + qy * ly) / l2 if l2 > 0 else 0.0
        t = min(max(t, 0.0), 1.0)
        best = min(best, math.hypot(qx - t * lx, qy - t * ly))
    return best


@njit
def _loop_cover(lx, ly, x, y, half, clear, dx, nx, ny, sub):
    """See loop_cover()"""
    n = lx.size
    fine = dx / sub
    reach = half + fine
    ax = max(int(math.floor((lx.min() - reach) / dx + 0.5)), 0)
    bx = min(int(math.floor((lx.max() + reach) / dx + 0.5)), nx - 1)
    ay = max(int(math.floor((ly.min() - reach) / dx + 0.5)), 0)
    by = min(int(math.floor((ly.max() + reach) / dx + 0.5)), ny - 1)
    if bx < ax or by < ay:
        return np.zeros(0, np.int64), np.zeros(0), np.zeros(0)
    mx, my = (bx - ax + 1) * sub, (by - ay + 1) * sub
    x0, y0 = (ax - 0.5) * dx, (ay - 0.5) * dx
    dist = np.full((my, mx), np.inf)
    at = np.zeros((my, mx))
    s = 0.0
    for i in range(n - 1):
        ux, uy = lx[i + 1] - lx[i], ly[i + 1] - ly[i]
        l2 = ux * ux + uy * uy
        lo_x = int((min(lx[i], lx[i + 1]) - reach - x0) / fine) - 1
        hi_x = int((max(lx[i], lx[i + 1]) + reach - x0) / fine) + 1
        lo_y = int((min(ly[i], ly[i + 1]) - reach - y0) / fine) - 1
        hi_y = int((max(ly[i], ly[i + 1]) + reach - y0) / fine) + 1
        for iy in range(max(lo_y, 0), min(hi_y, my - 1) + 1):
            for ix in range(max(lo_x, 0), min(hi_x, mx - 1) + 1):
                px = x0 + (ix + 0.5) * fine - lx[i]
                py = y0 + (iy + 0.5) * fine - ly[i]
                t = (px * ux + py * uy) / l2 if l2 > 0 else 0.0
                t = min(max(t, 0.0), 1.0)
                d = math.hypot(px - t * ux, py - t * uy)
                if d < dist[iy, ix]:
                    dist[iy, ix] = d
                    at[iy, ix] = s + t * math.sqrt(l2)
        s += math.sqrt(l2)
    cells = np.empty((bx - ax + 1) * (by - ay + 1), np.int64)
    share = np.empty(cells.size)
    along = np.empty(cells.size)
    k = 0
    for cy in range(by - ay + 1):
        for cx in range(bx - ax + 1):
            tot = 0.0
            way = 0.0
            for iy in range(cy * sub, (cy + 1) * sub):
                for ix in range(cx * sub, (cx + 1) * sub):
                    a = 0.5 - (dist[iy, ix] - half) / fine
                    if not a > 0:
                        continue
                    e = _off_line(x0 + (ix + 0.5) * fine,
                                  y0 + (iy + 0.5) * fine, x, y, x.size)
                    a = min(a, 1.0) * min(max(
                        0.5 + (e - half - clear) / fine, 0.0), 1.0)
                    tot += a
                    way += a * at[iy, ix]
            if tot > 0:
                cells[k] = (cy + ay) * nx + cx + ax
                share[k] = tot / (sub * sub)
                along[k] = way / tot
                k += 1
    return cells[:k], share[:k], along[:k]


def loop_cover(loop, line, width, dx, nx, ny):
    """The old bed of a loop cut off (its line, x and y) that fills with mud:
    half a width each side of the loop, less what lies within PLUG_CLEAR
    widths of the bank of the river (line, just after the cutoff). Returns
    (cells, part of each that is covered, m along the loop), down the loop"""
    sub = max(int(math.ceil(dx / (PLUG_NODES * width) - 1e-9)), PLUG_SUB)
    cells, share, along = _loop_cover(
        *loop, *line, 0.5 * width, PLUG_CLEAR * width, float(dx), nx, ny, sub)
    order = np.argsort(along, kind='mergesort')
    return cells[order], share[order], along[order]


NO_BANK = Bank(0.0, 0.0, 1.0, 1, 1)
NO_BANK.sub = 1
NO_GROUND = Ground(np.zeros(1), np.zeros(1), 1.0, 1, 1)


class Line:
    """Centre line of a river with bends"""

    def __init__(self, x, y, width, depth, friction, k, old_speed=1.0,
                 spacing=SPACING, step=STEP, straight=STRAIGHT,
                 growth=GROWTH, bank=None):
        self.b = float(width)
        self.h = float(depth)
        self.cf = float(friction)
        self.k = float(k)  # per year
        self.old_speed = float(old_speed)
        self.spacing = float(spacing)
        self.step = float(step)
        self.straight = float(straight)
        self.growth = float(growth)
        self.x, self.y = resample(np.asarray(x, float), np.asarray(y, float),
                                  self.spacing * self.b)
        self.bank = bank
        self.ground = None
        if bank is not None:
            bank.mark(self.x, self.y, self.b)
        self.cutoffs = []  # (time a, points cut, length of the loop m)
        self.keep_loops = False
        self.loops = []  # with keep_loops, of each cutoff: (line of the loop,
        # line of the river just after it, width, time a)
        self.time = 0.0  # a

    def length(self):
        return float(np.hypot(np.diff(self.x), np.diff(self.y)).sum())

    def sinuosity(self):
        d = math.hypot(self.x[-1] - self.x[0], self.y[-1] - self.y[0])
        return self.length() / d if d > 0 else 1.0

    def largest_step(self):
        """Longest time step (a) of the line"""
        ds = self.spacing * self.b
        return self.step * ds * ds / (self.k * self.b * self.b)

    def advance(self, years, ground=None):
        """Move the line for years (a), in steps of at most largest_step.
        ground (Ground): high banks, rock and mud slow it"""
        if not (self.k > 0 and years > 0):
            return
        self.ground = ground
        self._mark()
        left = float(years)
        while left > 0:
            dt = min(left, self.largest_step())
            self._move(dt)
            left -= dt
            self.time += dt
        self.ground = None

    def _mark(self):
        if self.bank is not None:
            self.bank.mark(self.x, self.y, self.b)
        if self.ground is not None:
            cover(self.x, self.y, self.x.size, 0.5 * self.b,
                  *self.ground.parts())

    def _even(self, x, y):
        """Points at equal spacing. To draw the line anew cuts its corners a
        little. Done every step, that stops a bend that moves slowly (Limaye
        and Lamb 2013, section 3.2.1); so with slow banks it is done only when
        the points have moved apart or together, which goes with the way the
        line has moved and not with the time."""
        ds = self.spacing * self.b
        if self.bank is not None or self.ground is not None:
            seg = np.hypot(np.diff(x), np.diff(y))
            mean = seg.mean()
            if (1.0 - 2.0 * UNEVEN) * ds <= mean <= ds * (1.0 + UNEVEN) and \
                    np.abs(seg - mean).max() <= UNEVEN * mean:
                return x, y
        return resample(x, y, ds)

    def rates(self):
        """(rate of each point to its right, m/a; spacing, m)"""
        mu = self.sinuosity()
        alpha = ALPHA * self.cf / (self.h * mu ** MU_DEPTH)
        n = self.x.size
        r = np.empty(n)
        ds = rates(self.x, self.y, n, self.k * self.b * self.b, alpha,
                   mu ** MU_RATE, self.b, self.straight, self.growth, r)
        return r, ds

    def curvature(self):
        """Curvature (1/m, positive to the left) of each point"""
        x1, y1 = np.gradient(self.x), np.gradient(self.y)
        x2, y2 = np.gradient(x1), np.gradient(y1)
        v = (x1 * x1 + y1 * y1) ** 1.5
        return np.where(v > 0, (x1 * y2 - y1 * x2) / np.where(v > 0, v, 1),
                        0.0)

    def _move(self, dt):
        r, ds = self.rates()
        dxs = np.gradient(self.x, ds)
        dys = np.gradient(self.y, ds)
        norm = np.hypot(dxs, dys)
        norm[norm == 0] = 1.0
        mx = r * dys / norm * dt
        my = -r * dxs / norm * dt
        if self.bank is not None or self.ground is not None:
            side = np.sign(r)
            ux, uy = side * dys / norm, -side * dxs / norm
            way = np.empty(r.size)
            bank, ground = self.bank or NO_BANK, self.ground or NO_GROUND
            bank_way(self.x, self.y, ux, uy, np.abs(r) * dt, r.size,
                     0.5 * self.b, self.h, self.old_speed,
                     self.bank is not None, *bank.parts(),
                     self.ground is not None, *ground.parts(), ground.high,
                     *ground.layers.parts(), way)
            mx, my = way * ux, way * uy
        x, y = self._even(self.x + mx, self.y + my)
        self.x, self.y = self._cut(x, y)
        self._mark()

    def _cut(self, x, y):
        ds = self.spacing * self.b
        along = int(math.ceil(CUT_ALONG * self.b / ds))
        off = []
        while True:
            i, j = _neck(x, y, x.size, CUT_WIDTHS * self.b, along)
            if i < 0:
                for a in off:
                    self.loops.append((a, (x.copy(), y.copy()), self.b,
                                       self.time))
                return x, y
            if self.keep_loops:
                off.append((x[i:j + 1].copy(), y[i:j + 1].copy()))
            loop = float(np.hypot(np.diff(x[i:j + 1]),
                                  np.diff(y[i:j + 1])).sum())
            self.cutoffs.append((self.time, j - i, loop, i * ds))
            x = np.concatenate((x[:i + 1], x[j:]))
            y = np.concatenate((y[:i + 1], y[j:]))
            x, y = resample(x, y, ds)


def growth_rate(wavelength, width, depth, friction, k):
    """Growth (per year) of a small bend of the given length by the linear
    theory of eq. 7 on a straight line (mu = 1)"""
    kap = 2.0 * math.pi / wavelength
    a = ALPHA * friction / depth
    return k * width * width * kap * kap * (
        (GAMMA - 1.0) * a * a - kap * kap) / (a * a + kap * kap)


def fastest_length(depth, friction):
    """Length of the fastest growing bends by the linear theory of eq. 7"""
    a = ALPHA * friction / depth
    # d/du [u ((G-1) a^2 - u) / (a^2 + u)] = 0, u = kappa^2
    g1 = (GAMMA - 1.0) * a * a
    u = -a * a + math.sqrt(a ** 4 + a * a * g1)
    return 2.0 * math.pi / math.sqrt(u)
