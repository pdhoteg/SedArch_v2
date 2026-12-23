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
itself the loop is cut off (neck cutoff). Into ground the river has not yet
reworked the bank moves at old_bank_speed times the rate.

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


class Bank:
    """Ground reworked by the river, on a raster of cells of side size with
    the corner x0, y0 (for old_bank_speed)"""

    def __init__(self, x0, y0, size, nx, ny):
        self.x0, self.y0, self.size = float(x0), float(y0), float(size)
        self.done = np.zeros((ny, nx), bool)

    def index(self, x, y):
        ix = np.floor((x - self.x0) / self.size).astype(np.int64)
        iy = np.floor((y - self.y0) / self.size).astype(np.int64)
        ny, nx = self.done.shape
        inside = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
        return ix, iy, inside

    def mark(self, x, y):
        ix, iy, inside = self.index(x, y)
        self.done[iy[inside], ix[inside]] = True

    def old(self, x, y):
        ix, iy, inside = self.index(x, y)
        out = np.zeros(x.shape, bool)
        out[inside] = ~self.done[iy[inside], ix[inside]]
        return out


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
        if bank is not None:
            bank.mark(self.x, self.y)
        self.cutoffs = []  # (time a, points cut, length of the loop m)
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

    def advance(self, years):
        """Move the line for years (a), in steps of at most largest_step"""
        if not (self.k > 0 and years > 0):
            return
        left = float(years)
        while left > 0:
            dt = min(left, self.largest_step())
            self._move(dt)
            left -= dt
            self.time += dt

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
        if self.bank is not None and self.old_speed != 1.0:
            old = self.bank.old(self.x + mx, self.y + my)
            mx[old] *= self.old_speed
            my[old] *= self.old_speed
        x = self.x + mx
        y = self.y + my
        x, y = resample(x, y, self.spacing * self.b)
        x, y = self._cut(x, y)
        self.x, self.y = x, y
        if self.bank is not None:
            self.bank.mark(x, y)

    def _cut(self, x, y):
        ds = self.spacing * self.b
        along = int(math.ceil(CUT_ALONG * self.b / ds))
        while True:
            i, j = _neck(x, y, x.size, CUT_WIDTHS * self.b, along)
            if i < 0:
                return x, y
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
