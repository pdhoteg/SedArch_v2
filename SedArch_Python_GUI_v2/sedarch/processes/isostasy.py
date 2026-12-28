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
"""Flexural isostasy and thermal subsidence.

Flexure: an elastic plate of thickness Te over a fluid mantle carries the
change of load since the start of the run,
q = g (rho_s dh + rho_w dD + rho_t dT), with dh the net deposit, dD the
change of the water depth and dT the structural uplift (rho_t = 0 by
default: the uplift is no load). Its deflection w (positive down) solves
    D lap(lap(w)) + rho_m g w = q,   D = E Te^3 / (12 (1 - nu^2)).
The plate is solved on its own grid: the model grid and a margin of four
flexural parameters alpha = (4 D / (rho_m g))^(1/4) on each side, with
cells of at least alpha / 16 (13-point finite differences, w = 0 beyond
the margin, banded Cholesky factor computed once). Te = 0 gives local
(Airy) isostasy, w = q / (rho_m g).

Thermal subsidence (uniform stretching): after rifting with stretching
factor beta ended at t0,
    S(t) = E0 r(beta) (1 - exp(-(t - t0) / tau)),
    r(beta) = (beta / pi) sin(pi / beta).
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..errors import InputError
from ..io.numbers import format_g
from ..numerics import REAL

GRAVITY = 9.81  # m/s2
MAX_PLATE_NODES = 160  # plate nodes along each side, at most
CELLS_PER_ALPHA = 16.0  # plate cells per flexural parameter
MARGIN = 4.0  # plate margin, in flexural parameters

_STENCIL = np.array([[0, 0], [-1, 0], [1, 0], [0, -1], [0, 1], [-1, -1],
                     [1, -1], [-1, 1], [1, 1], [-2, 0], [2, 0], [0, -2],
                     [0, 2]], np.int64)
_COEF = np.array([20, -8, -8, -8, -8, 2, 2, 2, 2, 1, 1, 1, 1], np.float64)


def flexure_on(f) -> bool:
    return f.te >= 0


def thermal_on(t) -> bool:
    return t.beta is not None and t.beta.size > 0


@njit
def _index(i, j, xfirst, pnx, pny):
    return i + j * pnx if xfirst else j + i * pny


@njit
def _factor(pnx, pny, band, c, k, stencil, coef):
    """Banded Cholesky factor (row by row, band + 1 values per row) of the
    plate matrix; empty if it is not positive definite"""
    xfirst = pnx <= pny
    n = pnx * pny
    w = band + 1
    chol = np.zeros(n * w)
    for j in range(pny):
        for i in range(pnx):
            p = _index(i, j, xfirst, pnx, pny)
            for s in range(13):
                i2 = i + stencil[s, 0]
                j2 = j + stencil[s, 1]
                if i2 < 0 or i2 >= pnx or j2 < 0 or j2 >= pny:
                    continue
                q = _index(i2, j2, xfirst, pnx, pny)
                if q > p:
                    continue
                chol[p * w + (q - p + band)] = coef[s] * c + \
                    (k if s == 0 else 0.0)
    for i in range(n):
        oi = i * w
        j0 = max(0, i - band)
        for j in range(j0, i + 1):
            oj = j * w
            s = chol[oi + j - i + band]
            for m in range(j0, j):
                s -= chol[oi + m - i + band] * chol[oj + m - j + band]
            if j == i:
                if not s > 0:
                    return np.zeros(0)
                chol[oi + band] = math.sqrt(s)
            else:
                chol[oi + j - i + band] = s / chol[oj + band]
    return chol


@njit
def _locate(ix, cs, h, pad):
    u = ix * cs / h + pad
    i0 = int(math.floor(u))
    return i0, u - i0


@njit
def _solve(q, chol, pnx, pny, band, cs, h, pad, wout):
    nx, ny = q.shape
    xfirst = pnx <= pny
    n = pnx * pny
    w = band + 1
    b = np.zeros(n)
    area = cs * cs / (h * h)
    for iy in range(ny):
        j0, fy = _locate(np.float64(iy), cs, h, pad)
        for ix in range(nx):
            i0, fx = _locate(np.float64(ix), cs, h, pad)
            f = np.float64(q[ix, iy]) * area
            b[_index(i0, j0, xfirst, pnx, pny)] += f * (1 - fx) * (1 - fy)
            b[_index(i0 + 1, j0, xfirst, pnx, pny)] += f * fx * (1 - fy)
            b[_index(i0, j0 + 1, xfirst, pnx, pny)] += f * (1 - fx) * fy
            b[_index(i0 + 1, j0 + 1, xfirst, pnx, pny)] += f * fx * fy
    for i in range(n):
        oi = i * w
        s = b[i]
        for m in range(max(0, i - band), i):
            s -= chol[oi + m - i + band] * b[m]
        b[i] = s / chol[oi + band]
    for i in range(n - 1, -1, -1):
        s = b[i]
        m1 = min(n - 1, i + band)
        for m in range(i + 1, m1 + 1):
            s -= chol[m * w + (i - m + band)] * b[m]
        b[i] = s / chol[i * w + band]
    for iy in range(ny):
        j0, fy = _locate(np.float64(iy), cs, h, pad)
        for ix in range(nx):
            i0, fx = _locate(np.float64(ix), cs, h, pad)
            wout[ix, iy] = REAL(
                b[_index(i0, j0, xfirst, pnx, pny)] * (1 - fx) * (1 - fy) +
                b[_index(i0 + 1, j0, xfirst, pnx, pny)] * fx * (1 - fy) +
                b[_index(i0, j0 + 1, xfirst, pnx, pny)] * (1 - fx) * fy +
                b[_index(i0 + 1, j0 + 1, xfirst, pnx, pny)] * fx * fy)


class Flexure:
    def __init__(self, f, cellside, nx, ny, log):
        """f: FlexureSettings. Raises InputError."""
        self.f = f
        self.cellside = float(REAL(cellside))
        self.nx, self.ny = nx, ny
        self.log = log
        if not (f.mantle_density > f.water_density and f.water_density > 0
                and f.sed_density > 0 and f.young > 0 and f.poisson >= 0
                and f.poisson < REAL(0.5) and f.tect_density >= 0):
            raise InputError(
                '[flexure] needs densities above 0 with the mantle density '
                'above the water density (the structural uplift density 0 '
                "or more), Young's modulus above 0 and Poisson's ratio from "
                '0 to below 0.5')
        self.rigidity = self.alpha = self.h = 0.0
        self.pad = self.pnx = self.pny = self.band = 0
        if f.te == 0:  # local (Airy) isostasy
            self.print()
            return
        te = float(f.te)
        nu = float(f.poisson)
        self.rigidity = float(f.young) * te * te * te / (12.0 *
                                                         (1.0 - nu * nu))
        self.alpha = math.sqrt(math.sqrt(4.0 * self.rigidity /
                                         (float(f.mantle_density) * GRAVITY)))
        cs = self.cellside
        lx = (nx - 1) * cs
        ly = (ny - 1) * cs
        h = max(cs, self.alpha / CELLS_PER_ALPHA)
        while True:
            pad = int(math.ceil(MARGIN * self.alpha / h))
            pnx = 2 * pad + int(math.ceil(lx / h - 1e-9)) + 1
            pny = 2 * pad + int(math.ceil(ly / h - 1e-9)) + 1
            if max(pnx, pny) <= MAX_PLATE_NODES:
                break
            h *= 1.1
        self.h, self.pad, self.pnx, self.pny = h, pad, pnx, pny
        self.band = 2 * (pnx if pnx <= pny else pny)
        c = self.rigidity / (h * h * h * h)
        k = float(f.mantle_density) * GRAVITY
        self.chol = _factor(pnx, pny, self.band, c, k, _STENCIL, _COEF)
        if self.chol.size == 0:
            raise InputError('[flexure]: the plate matrix is not positive '
                             'definite')
        self.print()

    def print(self):
        f, g = self.f, format_g
        text = (f'Flexure: densities (kg/m3) mantle {g(f.mantle_density)}, '
                f'deposits {g(f.sed_density)}, water {g(f.water_density)}')
        if f.tect_density > 0:
            text += f', structural uplift {g(f.tect_density)}'
        if f.te == 0:
            print(text + '; local (Airy) isostasy', file=self.log)
            return
        print(text + f'; Te = {g(f.te)} m, E = {g(f.young)} Pa, nu = '
              f'{g(f.poisson)}\n    rigidity D = {self.rigidity:g} N m, '
              f'flexural parameter = {self.alpha / 1000:g} km; plate of '
              f'{self.pnx} x {self.pny} nodes {self.h:g} m apart, margin '
              f'{self.pad * self.h / 1000:g} km', file=self.log)

    def load(self, dh, dd, dt=None):
        """Load change g (rho_s dh + rho_w dd (+ rho_t dt)) of each node"""
        f = self.f
        rs = float(f.sed_density)
        rw = float(f.water_density)
        rt = float(f.tect_density)
        dh = dh.astype(np.float64)
        dd = dd.astype(np.float64)
        if dt is not None and rt > 0:
            q = GRAVITY * (rs * dh + rw * dd + rt * dt.astype(np.float64))
        else:
            q = GRAVITY * (rs * dh + rw * dd)
        return q.astype(REAL)

    def solve(self, q):
        """Deflection (m, down) under the load q"""
        k = float(self.f.mantle_density) * GRAVITY
        if self.f.te == 0:
            return (q.astype(np.float64) / k).astype(REAL)
        w = np.zeros(q.shape, REAL)
        _solve(q, self.chol, self.pnx, self.pny, self.band, self.cellside,
               self.h, float(self.pad), w)
        return w


class ThermalSubsidence:
    def __init__(self, t, flexure, mantle_density, water_density, nx, ny,
                 log):
        """t: ThermalSettings. Raises InputError."""
        self.t = t
        beta = t.beta
        if beta.shape != (nx, ny):
            raise InputError(f'[thermal] beta is {beta.shape[0]} x '
                             f'{beta.shape[1]} nodes; the model grid is '
                             f'{nx} x {ny}')
        if not t.tau > 0:
            raise InputError('[thermal] time_constant must be above 0')
        bad = beta[~(beta >= 1)]
        if bad.size:
            raise InputError('[thermal] beta: stretching factors must be 1 '
                             f'or more (found {format_g(bad[0])})')
        if t.e0 >= 0:
            self.e0 = float(t.e0)
        elif flexure:
            md = float(mantle_density)
            self.e0 = 3200.0 * (md - float(water_density)) / md
        else:
            self.e0 = 3200.0
        r = np.zeros(nx * ny, REAL)
        flat = beta.ravel(order='F')
        for i in range(flat.size):
            b = float(flat[i])
            r[i] = REAL(self.e0 * b / math.pi * math.sin(math.pi / b))
        self.r = r.reshape((nx, ny), order='F')
        note = ''
        if t.e0 < 0:
            note = (' (default, without water load)' if flexure else
                    ' (default, water-loaded)')
        g = format_g
        print(f'Thermal subsidence: E0 = {self.e0:g} m{note}, time constant '
              f'= {g(t.tau)} ka, stretching ended at {g(t.rift_end)} ka, '
              f'beta {g(beta.min())} to {g(beta.max())}', file=log)

    def curve(self, time):
        dt = float(time) - float(self.t.rift_end)
        return 1.0 - math.exp(-dt / float(self.t.tau)) if dt > 0 else 0.0

    def step(self, timebeg, timeend):
        """Subsidence (m) of each node over the step"""
        f = self.curve(timeend) - self.curve(timebeg)
        return (self.r.astype(np.float64) * f).astype(REAL)


# General plate: an elastic thickness that varies in space (a map) or in
# time (from the plate age), edges that are open, broken or fixed, its own
# node spacing. The matrix is that of the bending energy (van Wees and
# Cloetingh 1994: the variational form for a varying rigidity),
#   E = sum_nodes D/2 (wxx^2 + wyy^2 + 2 nu wxx wyy)
#       + sum_cells D (1 - nu) wxy^2 + rho_m g w^2 / 2 - q w,
# with wxx, wyy centred at the nodes and wxy at the cell centres; for a
# constant D it is the 13-point plate stencil. An open side continues the
# plate over a margin (w = 0 beyond it); a broken side ends the plate at
# the grid edge with no moment and no shear (a free end, Turcotte and
# Schubert 2014, eqs 3.139-3.140); a fixed side holds w = 0 at the grid
# edge with no moment.
# Where the plate ends it ends on the outer nodes, so only half of the
# cell of an outer node lies on it (a quarter at a corner). The node sums
# are integrals over the plate by the trapezoid rule: a node on such a
# side counts half in the bending, the mantle support and the load
# (_side_weights), so that plate and load are equally wide whatever the
# two node spacings. The wxy sum runs over whole cells and needs none.

OPEN, BROKEN, FIXED = 0, 1, 2
EDGE_CODES = {'open': OPEN, 'broken': BROKEN, 'fixed': FIXED}


def _side_weights(n, first, last):
    """Part of the cell of each of n nodes along an axis that lies on the
    plate; first, last: the edge codes of the two sides"""
    c = np.ones(n)
    if first != OPEN:
        c[0] *= 0.5
    if last != OPEN and n > 1:  # a single node sits on the first side
        c[-1] *= 0.5
    return c


@njit
def _band_add(chol, w, band, p, q, v):
    if q > p:
        p, q = q, p
    chol[p * w + (q - p + band)] += v


@njit
def _assemble(pnx, pny, band, d, nu, k, area, hx, hy, edges, fixed, cx, cy):
    """Lower band of the plate matrix (energy form), times 1 / area;
    cx, cy: part of the cell of each plate node that lies on the plate"""
    xfirst = pnx <= pny
    n = pnx * pny
    w = band + 1
    chol = np.zeros(n * w)
    ax = 1.0 / (hx * hx)
    ay = 1.0 / (hy * hy)
    axy = 1.0 / (hx * hy)
    i0 = -1 if edges[0] == OPEN else 0
    i1 = pnx if edges[1] == OPEN else pnx - 1
    j0 = -1 if edges[2] == OPEN else 0
    j1 = pny if edges[3] == OPEN else pny - 1
    idx = np.zeros(4, np.int64)
    cf = np.zeros(4)
    ida = np.zeros(3, np.int64)
    ca = np.zeros(3)
    idb = np.zeros(3, np.int64)
    cb = np.zeros(3)
    for j in range(j0, j1 + 1):
        jc = min(max(j, 0), pny - 1)
        for i in range(i0, i1 + 1):
            ic = min(max(i, 0), pnx - 1)
            dn = d[ic + jc * pnx] * (cx[ic] * cy[jc])
            # wxx at the node: needs both x neighbours (or open ghosts)
            hasa = (i - 1 >= 0 or edges[0] == OPEN) and \
                (i + 1 <= pnx - 1 or edges[1] == OPEN) and \
                (0 <= j <= pny - 1 or True)
            hasb = (j - 1 >= 0 or edges[2] == OPEN) and \
                (j + 1 <= pny - 1 or edges[3] == OPEN)
            ghost_row = j < 0 or j > pny - 1
            ghost_col = i < 0 or i > pnx - 1
            if ghost_row:  # a ghost row: only its own y bending
                hasa = False
            if ghost_col:
                hasb = False
            na = 0
            if hasa:
                for s in range(3):
                    ii = i - 1 + s
                    if 0 <= ii < pnx and 0 <= j < pny and \
                            not fixed[ii + j * pnx]:
                        ida[na] = _index(ii, j, xfirst, pnx, pny)
                        ca[na] = (1.0 if s != 1 else -2.0) * ax
                        na += 1
            nb = 0
            if hasb:
                for s in range(3):
                    jj = j - 1 + s
                    if 0 <= jj < pny and 0 <= i < pnx and \
                            not fixed[i + jj * pnx]:
                        idb[nb] = _index(i, jj, xfirst, pnx, pny)
                        cb[nb] = (1.0 if s != 1 else -2.0) * ay
                        nb += 1
            fa = 1.0 if hasb else 1.0 - nu * nu  # free edge: M = 0
            fb = 1.0 if hasa else 1.0 - nu * nu
            for p in range(na):
                for q in range(na):
                    if ida[q] <= ida[p]:
                        _band_add(chol, w, band, ida[p], ida[q],
                                  fa * dn * ca[p] * ca[q])
            for p in range(nb):
                for q in range(nb):
                    if idb[q] <= idb[p]:
                        _band_add(chol, w, band, idb[p], idb[q],
                                  fb * dn * cb[p] * cb[q])
            if hasa and hasb:
                for p in range(na):
                    for q in range(nb):
                        v = nu * dn * ca[p] * cb[q]
                        if ida[p] == idb[q]:
                            v *= 2.0
                            _band_add(chol, w, band, ida[p], idb[q], v)
                        else:
                            _band_add(chol, w, band, ida[p], idb[q], v)
            # wxy at the centre of the cell (i, j)-(i+1, j+1)
            if i < i1 and j < j1:
                dc = 0.0
                m = 0
                for s in range(4):
                    ii = i + (s & 1)
                    jj = j + (s >> 1)
                    dc += d[min(max(ii, 0), pnx - 1) +
                            min(max(jj, 0), pny - 1) * pnx]
                    if 0 <= ii < pnx and 0 <= jj < pny and \
                            not fixed[ii + jj * pnx]:
                        idx[m] = _index(ii, jj, xfirst, pnx, pny)
                        cf[m] = (1.0 if s == 0 or s == 3 else -1.0) * axy
                        m += 1
                dc *= 0.25 * 2.0 * (1.0 - nu)
                for p in range(m):
                    for q in range(m):
                        if idx[q] <= idx[p]:
                            _band_add(chol, w, band, idx[p], idx[q],
                                      dc * cf[p] * cf[q])
    for j in range(pny):
        for i in range(pnx):
            p = _index(i, j, xfirst, pnx, pny)
            if fixed[i + j * pnx]:
                chol[p * w + band] = 1.0
            else:
                chol[p * w + band] += k * (cx[i] * cy[j])
    return chol


@njit
def _cholesky(chol, n, band):
    """In place banded Cholesky factor; False if not positive definite"""
    w = band + 1
    for i in range(n):
        oi = i * w
        j0 = max(0, i - band)
        for j in range(j0, i + 1):
            oj = j * w
            s = chol[oi + j - i + band]
            for m in range(j0, j):
                s -= chol[oi + m - i + band] * chol[oj + m - j + band]
            if j == i:
                if not s > 0:
                    return False
                chol[oi + band] = math.sqrt(s)
            else:
                chol[oi + j - i + band] = s / chol[oj + band]
    return True


@njit
def _solve_plate(q, chol, pnx, pny, band, cs, hx, hy, padx, pady, fixed,
                 cx, cy, wout):
    """Deflection under the load q (N/m2 on the model nodes); cx, cy: part
    of the cell of each model node that lies on the plate"""
    nx, ny = q.shape
    xfirst = pnx <= pny
    n = pnx * pny
    w = band + 1
    b = np.zeros(n)
    area = cs * cs / (hx * hy)
    for iy in range(ny):
        j0, fy = _locate(np.float64(iy), cs, hy, pady)
        j0 = min(j0, pny - 2)
        fy = iy * cs / hy + pady - j0
        for ix in range(nx):
            i0, fx = _locate(np.float64(ix), cs, hx, padx)
            i0 = min(i0, pnx - 2)
            fx = ix * cs / hx + padx - i0
            f = np.float64(q[ix, iy]) * area * (cx[ix] * cy[iy])
            b[_index(i0, j0, xfirst, pnx, pny)] += f * (1 - fx) * (1 - fy)
            b[_index(i0 + 1, j0, xfirst, pnx, pny)] += f * fx * (1 - fy)
            b[_index(i0, j0 + 1, xfirst, pnx, pny)] += f * (1 - fx) * fy
            b[_index(i0 + 1, j0 + 1, xfirst, pnx, pny)] += f * fx * fy
    for j in range(pny):
        for i in range(pnx):
            if fixed[i + j * pnx]:
                b[_index(i, j, xfirst, pnx, pny)] = 0.0
    for i in range(n):
        oi = i * w
        s = b[i]
        for m in range(max(0, i - band), i):
            s -= chol[oi + m - i + band] * b[m]
        b[i] = s / chol[oi + band]
    for i in range(n - 1, -1, -1):
        s = b[i]
        m1 = min(n - 1, i + band)
        for m in range(i + 1, m1 + 1):
            s -= chol[m * w + (i - m + band)] * b[m]
        b[i] = s / chol[i * w + band]
    for iy in range(ny):
        j0, fy = _locate(np.float64(iy), cs, hy, pady)
        j0 = min(j0, pny - 2)
        fy = iy * cs / hy + pady - j0
        for ix in range(nx):
            i0, fx = _locate(np.float64(ix), cs, hx, padx)
            i0 = min(i0, pnx - 2)
            fx = ix * cs / hx + padx - i0
            wout[ix, iy] = REAL(
                b[_index(i0, j0, xfirst, pnx, pny)] * (1 - fx) * (1 - fy) +
                b[_index(i0 + 1, j0, xfirst, pnx, pny)] * fx * (1 - fy) +
                b[_index(i0, j0 + 1, xfirst, pnx, pny)] * (1 - fx) * fy +
                b[_index(i0 + 1, j0 + 1, xfirst, pnx, pny)] * fx * fy)


def erfinv(y):
    """Inverse error function, 0 <= y < 1 (bisection on math.erf)"""
    lo, hi = 0.0, 6.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.erf(mid) < y:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


SECONDS_PER_MA = 1e6 * 365.25 * 86400.0


def general_plate(f) -> bool:
    """The flexure needs the general plate"""
    return (f.te_map is not None or f.plate_age >= 0 or
            any(e != "open" for e in f.edges) or f.plate_spacing > 0 or
            f.update_interval > 0)


class Plate:
    """General elastic plate (see above). Te from a number, a map, or the
    plate age: the depth of the isotherm in a cooling half-space,
    2 erfinv(T / Tm) sqrt(kappa age) (Turcotte and Schubert 2014,
    eq. 4.125); oceanic Te follows the depth of the 300-600 deg C
    isotherm at the time of loading (Watts and Zhong 2000)."""

    def __init__(self, f, cellside, nx, ny, start_time, end_time, log):
        self.f = f
        self.cs = float(REAL(cellside))
        self.nx, self.ny = nx, ny
        self.log = log
        self.t0 = float(start_time)
        self.edges = np.array([EDGE_CODES[e] for e in f.edges], np.int64)
        self.k = float(f.mantle_density) * GRAVITY
        self.aging = f.plate_age >= 0
        for name, m in (('elastic_thickness', f.te_map),
                        ('plate_age', f.plate_age_map)):
            if m is not None and m.shape != (nx, ny):
                raise InputError(f'[flexure] {name} is {m.shape[0]} x '
                                 f'{m.shape[1]} nodes; the model grid is '
                                 f'{nx} x {ny}')
        if self.aging:
            self.factor = 2.0 * erfinv(float(f.isotherm) /
                                       float(f.mantle_temperature))
            te_hi = self.te_model(end_time)
            te_lo = self.te_model(start_time)
        else:
            te_hi = te_lo = self.te_model(start_time)
        hi = float(te_hi.max())
        pos = te_lo[te_lo > 0]
        lo = float(pos.min()) if pos.size else hi
        a_hi, a_lo = self.alpha(hi), self.alpha(lo)
        lx = (nx - 1) * self.cs
        ly = (ny - 1) * self.cs
        h = float(f.plate_spacing) if f.plate_spacing > 0 else \
            max(self.cs, a_lo / CELLS_PER_ALPHA)
        while True:
            pads = [int(math.ceil(MARGIN * a_hi / h))
                    if self.edges[s] == OPEN else 0 for s in range(4)]
            cx = max(1, int(math.ceil(lx / h - 1e-9)))
            cy = max(1, int(math.ceil(ly / h - 1e-9)))
            pnx = pads[0] + pads[1] + cx + 1
            pny = pads[2] + pads[3] + cy + 1
            if max(pnx, pny) <= MAX_PLATE_NODES or f.plate_spacing > 0:
                break
            h *= 1.1
        self.hx = lx / cx if lx > 0 else h
        self.hy = ly / cy if ly > 0 else h
        self.padx, self.pady = pads[0], pads[2]
        self.pnx, self.pny = pnx, pny
        self.band = 2 * min(pnx, pny)
        fixed = np.zeros(pnx * pny, np.bool_)
        if self.edges[0] == FIXED:
            fixed[0::pnx] = True
        if self.edges[1] == FIXED:
            fixed[pnx - 1::pnx] = True
        if self.edges[2] == FIXED:
            fixed[:pnx] = True
        if self.edges[3] == FIXED:
            fixed[(pny - 1) * pnx:] = True
        self.fixed = fixed
        # plate node -> model coordinates (clamped), for Te
        u = (np.arange(pnx) - self.padx) * self.hx / self.cs
        v = (np.arange(pny) - self.pady) * self.hy / self.cs
        self.u = np.clip(u, 0, nx - 1)
        self.v = np.clip(v, 0, ny - 1)
        self.chol = None
        self.te_now = None
        self.factorise(start_time)
        g = format_g
        names = ', '.join(f'{s} {e}' for s, e in
                          zip(('west', 'east', 'south', 'north'), f.edges))
        src = ('plate age' if self.aging else
               'map' if f.te_map is not None else 'number')
        print(f'Flexure (general plate): Te from the {src}, '
              f'{g(REAL(te_lo.min()))} to {g(REAL(hi))} m; flexural '
              f'parameter {a_lo / 1000:g} to {a_hi / 1000:g} km; edges '
              f'{names}\n    plate of {pnx} x {pny} nodes {self.hx:g} x '
              f'{self.hy:g} m apart'
              + (f'; isotherm {g(f.isotherm)} of {g(f.mantle_temperature)}'
                 f' deg C, kappa {g(f.thermal_diffusivity)} m2/s, loads '
                 'keep the plate of their time' if self.aging else ''),
              file=log)

    def alpha(self, te):
        f = self.f
        nu = float(f.poisson)
        d = float(f.young) * te ** 3 / (12.0 * (1.0 - nu * nu))
        return math.sqrt(math.sqrt(4.0 * d / self.k)) if d > 0 else 0.0

    def te_model(self, time):
        """Te (m) of the model nodes at a time (ka)"""
        f = self.f
        if not self.aging:
            if f.te_map is not None:
                return f.te_map.astype(np.float64)
            return np.full((self.nx, self.ny), float(f.te))
        age = (f.plate_age_map.astype(np.float64)
               if f.plate_age_map is not None else
               np.full((self.nx, self.ny), float(f.plate_age)))
        age = age + (float(time) - self.t0) / 1000.0
        return self.factor * np.sqrt(float(f.thermal_diffusivity) *
                                     np.maximum(age, 0.0) * SECONDS_PER_MA)

    def _te_plate(self, te):
        """Bilinear Te on the plate nodes"""
        u, v = self.u, self.v
        i0 = np.minimum(np.floor(u).astype(np.int64), self.nx - 2) \
            if self.nx > 1 else np.zeros(u.size, np.int64)
        j0 = np.minimum(np.floor(v).astype(np.int64), self.ny - 2) \
            if self.ny > 1 else np.zeros(v.size, np.int64)
        fx = u - i0 if self.nx > 1 else np.zeros(u.size)
        fy = v - j0 if self.ny > 1 else np.zeros(v.size)
        i1 = np.minimum(i0 + 1, self.nx - 1)
        j1 = np.minimum(j0 + 1, self.ny - 1)
        t = (te[np.ix_(i0, j0)] * np.outer(1 - fx, 1 - fy) +
             te[np.ix_(i1, j0)] * np.outer(fx, 1 - fy) +
             te[np.ix_(i0, j1)] * np.outer(1 - fx, fy) +
             te[np.ix_(i1, j1)] * np.outer(fx, fy))
        return t  # (pnx, pny)

    def factorise(self, time):
        f = self.f
        te = self.te_model(time)
        self.te_now = te
        tp = self._te_plate(te)
        nu = float(f.poisson)
        d = float(f.young) * tp ** 3 / (12.0 * (1.0 - nu * nu))
        dflat = d.ravel(order='F')  # index i + j pnx
        chol = _assemble(self.pnx, self.pny, self.band, dflat, nu, self.k,
                         1.0, self.hx, self.hy, self.edges, self.fixed,
                         _side_weights(self.pnx, *self.edges[:2]),
                         _side_weights(self.pny, *self.edges[2:]))
        if not _cholesky(chol, self.pnx * self.pny, self.band):
            raise InputError('[flexure]: the plate matrix is not positive '
                             'definite')
        self.chol = chol

    def solve(self, q):
        w = np.zeros(q.shape, REAL)
        _solve_plate(q, self.chol, self.pnx, self.pny, self.band, self.cs,
                     self.hx, self.hy, float(self.padx), float(self.pady),
                     self.fixed, _side_weights(self.nx, *self.edges[:2]),
                     _side_weights(self.ny, *self.edges[2:]), w)
        return w
