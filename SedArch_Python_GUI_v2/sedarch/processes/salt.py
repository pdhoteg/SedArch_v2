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
"""Salt ([salt]): a layer of salt under the model that flows as a viscous
fluid, a subsidence field for salt-withdrawal minibasins and passive
diapirs.

The salt, thickness m thick (a number or a map), lies under roof m of
overburden (a number or a map; 0: the salt is at the surface). The
overburden is the roof plus the net deposit since the start of the run (b,
SALT_ROOF; never below 0). The salt flows along the gradient of its head (m
of salt)
    phi = z - b + (rho_o b + rho_w w) / rho_s,
z the surface, w the water depth, rho_o, rho_s, rho_w the densities of the
overburden, the salt and the water: where sediment loads the overburden the
head rises and the salt flows away; under a thin roof it is low and the salt
flows in. The overburden resists bending over short distances: the head at
the start of each call is smoothed over load_spread m (a Gaussian of that
standard deviation, repeated 1-2-1 passes, mirrored at the grid edges), so
the salt does not gather in bumps narrower than that; the change of the head
by the salt moving within the call is added unsmoothed. The flux is that of
a thin viscous layer between fixed walls (Poiseuille flow),
    q = -(rho_s g h^3 / (12 mu)) grad(phi),
h the salt thickness and mu its viscosity, so the salt thins under the
depocentres (they subside as minibasins) and thickens under the thin roofs
(they rise: diapirs, salt walls). Salt does not cross the grid edges: its
volume is kept. The change of h moves the surface and the layers above it
(TECTONICS). Explicit time stepping: each (sub-)step is cut into sub-steps
short enough for the thickest salt (at most MAX_SUBSTEPS); a node gives at
most the salt it holds (welds). SALT_THICKNESS holds h.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit
from ..errors import InputError
from ..io.numbers import format_g
from ..numerics import REAL

MAX_SUBSTEPS = 20000  # Sub-steps of one call, at most
GRAVITY = 9.81  # m/s2
SECONDS_PER_KA = 3.15576e10
STABILITY = 0.2  # Of the explicit limit cs^2 / (4 D)
_SALT = 3  # model/stability.py


def salt_on(a) -> bool:
    return a.thickness > 0 or a.thickness_map is not None


@njit
def _smooth(a, nx, ny, passes):
    """Smooth a (flat, ix fastest) by passes of the 1-2-1 filter along x and
    y, mirrored at the edges"""
    b = np.empty_like(a)
    for _ in range(passes):
        for iy in range(ny):
            for ix in range(nx):
                i = iy * nx + ix
                left = a[i - 1 if ix > 0 else i]
                right = a[i + 1 if ix + 1 < nx else i]
                b[i] = 0.25 * left + 0.5 * a[i] + 0.25 * right
        for iy in range(ny):
            for ix in range(nx):
                i = iy * nx + ix
                d = b[i - nx if iy > 0 else i]
                u = b[i + nx if iy + 1 < ny else i]
                a[i] = 0.25 * d + 0.5 * b[i] + 0.25 * u


@njit
def _flow(h, phi0, surface, w0, sealevel, rw, c, nsub, nx, ny, rise):
    n = nx * ny
    phi = np.zeros(n)
    out = np.zeros(n)
    fx = np.zeros(n)
    fy = np.zeros(n)
    for _ in range(nsub):
        for i in range(n):
            w = np.float64(sealevel) - (np.float64(surface[i]) + rise[i])
            if w < 0:
                w = 0.0
            phi[i] = phi0[i] + rise[i] + rw * (w - w0[i])
        # Fluxes (m of salt over a cell) across the faces to +x and +y,
        # positive toward +x / +y, and the salt each node gives
        for i in range(n):
            out[i] = 0.0
        for iy in range(ny):
            for ix in range(nx):
                i = iy * nx + ix
                fx[i] = 0.0
                fy[i] = 0.0
                if ix + 1 < nx:
                    j = i + 1
                    hf = 0.5 * (h[i] + h[j])
                    f = c * hf * hf * hf * (phi[i] - phi[j])
                    fx[i] = f
                    k = i if f > 0 else j
                    out[k] += abs(f)
                if iy + 1 < ny:
                    j = i + nx
                    hf = 0.5 * (h[i] + h[j])
                    f = c * hf * hf * hf * (phi[i] - phi[j])
                    fy[i] = f
                    k = i if f > 0 else j
                    out[k] += abs(f)
        # A node gives at most the salt it holds
        for i in range(n):
            out[i] = h[i] / out[i] if out[i] > h[i] and out[i] > 0 else 1.0
        for iy in range(ny):
            for ix in range(nx):
                i = iy * nx + ix
                if ix + 1 < nx:
                    j = i + 1
                    f = fx[i] * (out[i] if fx[i] > 0 else out[j])
                    h[i] -= f
                    h[j] += f
                    rise[i] -= f
                    rise[j] += f
                if iy + 1 < ny:
                    j = i + nx
                    f = fy[i] * (out[i] if fy[i] > 0 else out[j])
                    h[i] -= f
                    h[j] += f
                    rise[i] -= f
                    rise[j] += f
        for i in range(n):
            if h[i] < 0:  # Rounding
                h[i] = 0.0


class SaltFlow:
    def __init__(self):
        self.a = None
        self.cs = 0.0
        self.h = None  # salt thickness (m), (nx, ny)
        self.roof = None  # overburden at the start of the run (m)

    def setup(self, a, cellside, nx, ny, h, roof, log):
        """Check the input and set up for a model grid of nx x ny nodes; h
        and roof: the salt thickness and overburden of the result continued
        from (None: from the input). Raises InputError."""
        self.a = a
        self.cs = float(REAL(cellside))

        def field(what, value, m, carried):
            if carried is not None and carried.shape == (nx, ny):
                return np.array(carried, REAL)
            if m is None:
                return np.full((nx, ny), REAL(value), REAL)
            if m.shape != (nx, ny):
                raise InputError(f'[salt] {what} is {m.shape[0]} x '
                                 f'{m.shape[1]} nodes; the model grid is '
                                 f'{nx} x {ny}')
            return np.array(m, REAL)

        self.h = field('thickness', a.thickness, a.thickness_map, h)
        self.roof = field('roof', a.roof, a.roof_map, roof)
        if self.h.min() < 0 or self.roof.min() < 0:
            raise InputError('[salt] thickness and roof must be 0 or more')
        if not a.load_spread >= 0:
            raise InputError('[salt] load_spread must be 0 or more')
        if not a.viscosity > 0 or not a.salt_density > 0 or \
                not a.overburden_density > 0 or not a.water_density >= 0:
            raise InputError('[salt] viscosity and the densities must be '
                             'above 0')
        g = format_g
        print(f'Salt: up to {g(self.h.max())} m thick under '
              f'{g(self.roof.min())} to {g(self.roof.max())} m of '
              f'overburden, viscosity {g(REAL(a.viscosity))} Pa s', file=log)

    def thickness(self):
        return self.h

    def overburden(self, deposit):
        """Overburden on the salt (m) for a net deposit since the start"""
        b = (self.roof + deposit).astype(REAL)
        return np.clip(b, REAL(0.0), np.finfo(REAL).max).astype(REAL)

    def step(self, deposit, surface, sealevel, duration, log, st=None):
        """Flow over duration (ka). deposit: net deposit since the start of
        the run (m); surface: the surface (m); sealevel (m). Returns dz, the
        change of the salt thickness (m, + up), or None after writing the
        error to log. st: the record of the explicit schemes
        (model/stability.py; None: not recorded)."""
        a = self.a
        nx, ny = self.h.shape
        n = nx * ny
        dz = np.zeros((nx, ny), REAL)
        duration = REAL(duration)
        if not duration > 0 or n == 0:
            return dz
        cs = self.cs
        # K = rho_s g / (12 mu), in 1 / (m ka)
        k = float(REAL(a.salt_density)) * GRAVITY / \
            (12.0 * float(REAL(a.viscosity))) * SECONDS_PER_KA
        hmax = float(self.h.max())
        dmax = k * hmax * hmax * hmax  # Largest diffusivity (m2/ka)
        nsub = 1
        if dmax > 0:
            need = float(duration) * 4.0 * dmax / (STABILITY * cs * cs)
            most = st.cap(MAX_SUBSTEPS) if st is not None else MAX_SUBSTEPS
            if need > most:
                if st is not None:
                    st.record(_SALT, most, dmax * float(duration) / most /
                              (cs * cs), STABILITY / 4.0, need)
                print(f'\nERROR: [salt] the salt flows too fast for the step '
                      f'({int(math.ceil(need))} sub-steps needed, at most '
                      f'{most}); raise the viscosity, use [structure] '
                      'substeps or [stability] cap_factor', file=log)
                return None
            nsub = int(math.ceil(need)) if need > 1 else 1
        if st is not None:
            st.record(_SALT, nsub, dmax * float(duration) / nsub / (cs * cs),
                      STABILITY / 4.0, 0)
        dt = float(duration) / nsub
        b = self.overburden(deposit).ravel(order='F')
        sea = REAL(sealevel)
        ro = float(REAL(a.overburden_density)) / float(REAL(a.salt_density))
        rw = float(REAL(a.water_density)) / float(REAL(a.salt_density))
        sf = np.ascontiguousarray(surface.ravel(order='F'), REAL)
        h = self.h.ravel(order='F').astype(np.float64)
        # Head at the start, smoothed by the strength of the overburden; its
        # change as the salt moves within the call is added unsmoothed
        w0 = np.float64(sea) - sf.astype(np.float64)
        w0 = np.where(w0 > 0, w0, 0.0)
        phi0 = (sf - b).astype(REAL).astype(np.float64) + \
            ro * b.astype(np.float64) + rw * w0
        sigma = float(REAL(a.load_spread)) / cs  # Cells
        passes = int(math.ceil(2.0 * sigma * sigma))  # Variance 1/2 a pass
        if passes > 0:
            _smooth(phi0, nx, ny, passes)
        c = k * dt / (cs * cs)  # Flux factor per sub-step
        rise = np.zeros(n)
        _flow(h, phi0, sf, w0, sea, rw, c, nsub, nx, ny, rise)
        dz[...] = rise.astype(REAL).reshape((nx, ny), order='F')
        self.h = h.astype(REAL).reshape((nx, ny), order='F')
        return dz
