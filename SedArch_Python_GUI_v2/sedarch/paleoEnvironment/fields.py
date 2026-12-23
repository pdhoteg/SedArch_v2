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
"""Fields of the environment: water flow, suspended sediment, salinity and
nutrients (steady within a step).

Water flow. The depth-averaged flow is a potential flow (irrotational,
inviscid, uniform over the depth; Bitzer and Salas 2002, eq. 11;
Gratacós et al. 2009, eq. 1):

    div(W grad phi) = -q,   v = -grad phi

W the water depth (m), phi the potential (m2/s), v the depth-averaged
velocity (m/s) and q the water added per unit area (m/s): the inflows at
their nodes, less the evaporation. Nodes of the open edges are held at
phi = 0, or, with a far-field current of speed U to azimuth a, at the
potential of that uniform current, -U (x sin a + y cos a) (the flow round
an obstacle then tends to it away from the obstacle); land and the closed
edges carry no flow. Wet nodes not joined to
an open edge have no flow.

Transport. A tracer of concentration C (kg/m3, uniform over the water
column) is carried by advection, diffusion and dispersion and leaves by
settling or uptake (Bitzer and Salas 2002, eqs. 12-16; Gratacós et al.
2009, eqs. 2-3), held steady over the step:

    div(W (D + a |v|) grad C) - div(W v C) - k C + s = 0

    D  = D0 exp(-D1 W)        mixing (Kaufman et al. 1991; Gratacós
                              thesis, eq. 3.11)
    a  dispersivity (m), applied to each face with its own speed
    k  = f v_s                settling (per unit area): f = (v_c - |v|)/v_c,
                              0 above the critical speed v_c (Bitzer and
                              Salas 2002, eqs. 14-15); or W u for an
                              uptake rate u
    s  the input of the inflows (kg/s)

Nodes of the open edges hold the open-sea value. The finite volumes are
the cells of the grid (faces between neighbours, upwind advection), so
the matrix is an M-matrix and the solution keeps its sign.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import njit

YEAR = 365.25 * 86400.0      # s
DAY = 86400.0                # s
EDGES = ('west', 'east', 'south', 'north')  # x = 0, x max, y = 0, y max
TOL = 1e-10                  # relative residual of the solvers
MAX_ITER = 20000


@njit
def _components(wet, nx, ny, comp):
    """Label the 4-connected wet components (comp -1 on land); returns
    their number"""
    for i in range(nx):
        for j in range(ny):
            comp[i, j] = -1
    stack = np.empty(nx * ny, np.int64)
    n = 0
    for i0 in range(nx):
        for j0 in range(ny):
            if not wet[i0, j0] or comp[i0, j0] >= 0:
                continue
            comp[i0, j0] = n
            top = 0
            stack[top] = i0 * ny + j0
            top += 1
            while top > 0:
                top -= 1
                k = stack[top]
                i = k // ny
                j = k % ny
                for d in range(4):
                    a, b = i, j
                    if d == 0:
                        a = i - 1
                    elif d == 1:
                        a = i + 1
                    elif d == 2:
                        b = j - 1
                    else:
                        b = j + 1
                    if 0 <= a < nx and 0 <= b < ny and wet[a, b] and \
                            comp[a, b] < 0:
                        comp[a, b] = n
                        stack[top] = a * ny + b
                        top += 1
            n += 1
    return n


def open_nodes(wet, edges):
    """Wet nodes on the open edges"""
    nx, ny = wet.shape
    m = np.zeros((nx, ny), np.bool_)
    if 'west' in edges:
        m[0, :] = True
    if 'east' in edges:
        m[nx - 1, :] = True
    if 'south' in edges:
        m[:, 0] = True
    if 'north' in edges:
        m[:, ny - 1] = True
    return m & wet


def connected_to_open(wet, fixed):
    """Wet nodes joined to an open-edge node"""
    nx, ny = wet.shape
    comp = np.empty((nx, ny), np.int64)
    n = _components(wet, nx, ny, comp)
    good = np.zeros(n + 1, np.bool_)
    good[comp[fixed]] = True
    return wet & good[np.where(comp < 0, n, comp)], comp


# ------------------------------------------------------------- solvers

@njit
def _matvec(c, xm, xp, ym, yp, v, out):
    nx, ny = c.shape
    for i in range(nx):
        for j in range(ny):
            s = c[i, j] * v[i, j]
            if i > 0:
                s += xm[i, j] * v[i - 1, j]
            if i < nx - 1:
                s += xp[i, j] * v[i + 1, j]
            if j > 0:
                s += ym[i, j] * v[i, j - 1]
            if j < ny - 1:
                s += yp[i, j] * v[i, j + 1]
            out[i, j] = s


@njit
def _dot(a, b):
    s = 0.0
    nx, ny = a.shape
    for i in range(nx):
        for j in range(ny):
            s += a[i, j] * b[i, j]
    return s


@njit
def _sweep(c, xm, xp, ym, yp, order, pos, r, z):
    """z = M^-1 r for M the lower part (diagonal and the couplings to the
    nodes earlier in order) of the matrix: one Gauss-Seidel sweep, exact
    for pure advection when order runs downstream"""
    nx, ny = c.shape
    for k in range(order.shape[0]):
        n = order[k]
        i = n // ny
        j = n % ny
        s = r[i, j]
        if i > 0 and pos[n - ny] < k:
            s -= xm[i, j] * z[i - 1, j]
        if i < nx - 1 and pos[n + ny] < k:
            s -= xp[i, j] * z[i + 1, j]
        if j > 0 and pos[n - 1] < k:
            s -= ym[i, j] * z[i, j - 1]
        if j < ny - 1 and pos[n + 1] < k:
            s -= yp[i, j] * z[i, j + 1]
        z[i, j] = s / c[i, j] if c[i, j] != 0.0 else s


@njit
def bicgstab(c, xm, xp, ym, yp, rhs, x, order, pos, tol, max_iter):
    """Solve the 5-point system (diagonal c, neighbours xm, xp, ym, yp)
    by BiCGSTAB preconditioned by a Gauss-Seidel sweep in order, from x;
    returns the iterations (-1: not converged)"""
    nx, ny = c.shape
    r = np.empty((nx, ny))
    _matvec(c, xm, xp, ym, yp, x, r)
    for i in range(nx):
        for j in range(ny):
            r[i, j] = rhs[i, j] - r[i, j]
    bn = math.sqrt(_dot(rhs, rhs))
    if bn == 0.0:
        bn = 1.0
    if math.sqrt(_dot(r, r)) <= tol * bn:
        return 0
    r0 = r.copy()
    p = np.zeros((nx, ny))
    v = np.zeros((nx, ny))
    y = np.empty((nx, ny))
    z = np.empty((nx, ny))
    s = np.empty((nx, ny))
    t = np.empty((nx, ny))
    rho = alpha = omega = 1.0
    for it in range(1, max_iter + 1):
        rho1 = _dot(r0, r)
        if rho1 == 0.0:
            return -1
        beta = (rho1 / rho) * (alpha / omega)
        for i in range(nx):
            for j in range(ny):
                p[i, j] = r[i, j] + beta * (p[i, j] - omega * v[i, j])
        _sweep(c, xm, xp, ym, yp, order, pos, p, y)
        _matvec(c, xm, xp, ym, yp, y, v)
        rv = _dot(r0, v)
        if rv == 0.0:
            return -1
        alpha = rho1 / rv
        for i in range(nx):
            for j in range(ny):
                s[i, j] = r[i, j] - alpha * v[i, j]
        if math.sqrt(_dot(s, s)) <= tol * bn:
            for i in range(nx):
                for j in range(ny):
                    x[i, j] += alpha * y[i, j]
            return it
        _sweep(c, xm, xp, ym, yp, order, pos, s, z)
        _matvec(c, xm, xp, ym, yp, z, t)
        tt = _dot(t, t)
        omega = _dot(t, s) / tt if tt > 0.0 else 0.0
        for i in range(nx):
            for j in range(ny):
                x[i, j] += alpha * y[i, j] + omega * z[i, j]
                r[i, j] = s[i, j] - omega * t[i, j]
        if math.sqrt(_dot(r, r)) <= tol * bn:
            return it
        if omega == 0.0:
            return -1
        rho = rho1
    return -1


@njit
def _sgs(c, xm, xp, ym, yp, r, z):
    """z = M^-1 r for the symmetric Gauss-Seidel M = (D + L) D^-1 (D + U):
    a forward and a backward sweep in natural order"""
    nx, ny = c.shape
    for i in range(nx):
        for j in range(ny):
            s = r[i, j]
            if i > 0:
                s -= xm[i, j] * z[i - 1, j]
            if j > 0:
                s -= ym[i, j] * z[i, j - 1]
            z[i, j] = s / c[i, j] if c[i, j] != 0.0 else s
    for i in range(nx - 1, -1, -1):
        for j in range(ny - 1, -1, -1):
            s = 0.0
            if i < nx - 1:
                s += xp[i, j] * z[i + 1, j]
            if j < ny - 1:
                s += yp[i, j] * z[i, j + 1]
            if c[i, j] != 0.0:
                z[i, j] -= s / c[i, j]


@njit
def pcg(c, xm, xp, ym, yp, rhs, x, tol, max_iter):
    """Solve the symmetric 5-point system by conjugate gradients with the
    symmetric Gauss-Seidel preconditioner, from x; returns the iterations
    (-1: not converged)"""
    nx, ny = c.shape
    r = np.empty((nx, ny))
    _matvec(c, xm, xp, ym, yp, x, r)
    for i in range(nx):
        for j in range(ny):
            r[i, j] = rhs[i, j] - r[i, j]
    bn = math.sqrt(_dot(rhs, rhs))
    if bn == 0.0:
        bn = 1.0
    if math.sqrt(_dot(r, r)) <= tol * bn:
        return 0
    z = np.zeros((nx, ny))
    _sgs(c, xm, xp, ym, yp, r, z)
    p = z.copy()
    q = np.empty((nx, ny))
    rz = _dot(r, z)
    for it in range(1, max_iter + 1):
        _matvec(c, xm, xp, ym, yp, p, q)
        pq = _dot(p, q)
        if pq <= 0.0:
            return -1
        a = rz / pq
        for i in range(nx):
            for j in range(ny):
                x[i, j] += a * p[i, j]
                r[i, j] -= a * q[i, j]
        if math.sqrt(_dot(r, r)) <= tol * bn:
            return it
        _sgs(c, xm, xp, ym, yp, r, z)
        rz1 = _dot(r, z)
        b = rz1 / rz
        rz = rz1
        for i in range(nx):
            for j in range(ny):
                p[i, j] = z[i, j] + b * p[i, j]
    return -1


@njit
def spread(value, known, wet):
    """value at the known nodes carried to the other wet nodes that join
    them, each taking the value of the nearest known node by steps across
    faces (breadth first); returns (value, reached)"""
    nx, ny = value.shape
    out = value.copy()
    reached = known.copy()
    queue = np.empty(nx * ny, np.int64)
    head = tail = 0
    for i in range(nx):
        for j in range(ny):
            if known[i, j]:
                queue[tail] = i * ny + j
                tail += 1
    while head < tail:
        n = queue[head]
        head += 1
        i = n // ny
        j = n % ny
        for k in range(4):
            a, b = i, j
            if k == 0:
                a = i - 1
            elif k == 1:
                a = i + 1
            elif k == 2:
                b = j - 1
            else:
                b = j + 1
            if a < 0 or a >= nx or b < 0 or b >= ny:
                continue
            if reached[a, b] or not wet[a, b]:
                continue
            reached[a, b] = True
            out[a, b] = out[i, j]
            queue[tail] = a * ny + b
            tail += 1
    return out, reached


# ------------------------------------------------------------ assembly

@njit
def _flow_system(wf_x, wf_y, active, fixed, q, phi0, c, xm, xp, ym, yp,
                 rhs):
    """Rows of div(W grad phi) = -q at the active, not fixed nodes;
    identity rows elsewhere (phi = phi0 at the fixed nodes, else 0)"""
    nx, ny = active.shape
    for i in range(nx):
        for j in range(ny):
            xm[i, j] = xp[i, j] = ym[i, j] = yp[i, j] = 0.0
            if not active[i, j] or fixed[i, j]:
                c[i, j] = 1.0
                rhs[i, j] = phi0[i, j] if active[i, j] else 0.0
                continue
            d = 0.0
            b = q[i, j]
            if i > 0 and active[i - 1, j]:
                d += wf_x[i - 1, j]
                if not fixed[i - 1, j]:
                    xm[i, j] = -wf_x[i - 1, j]
                else:
                    b += wf_x[i - 1, j] * phi0[i - 1, j]
            if i < nx - 1 and active[i + 1, j]:
                d += wf_x[i, j]
                if not fixed[i + 1, j]:
                    xp[i, j] = -wf_x[i, j]
                else:
                    b += wf_x[i, j] * phi0[i + 1, j]
            if j > 0 and active[i, j - 1]:
                d += wf_y[i, j - 1]
                if not fixed[i, j - 1]:
                    ym[i, j] = -wf_y[i, j - 1]
                else:
                    b += wf_y[i, j - 1] * phi0[i, j - 1]
            if j < ny - 1 and active[i, j + 1]:
                d += wf_y[i, j]
                if not fixed[i, j + 1]:
                    yp[i, j] = -wf_y[i, j]
                else:
                    b += wf_y[i, j] * phi0[i, j + 1]
            if d <= 0.0:  # a single wet node: no flow
                c[i, j] = 1.0
                rhs[i, j] = 0.0
                continue
            c[i, j] = d
            rhs[i, j] = b


@njit
def _tracer_system(kx, ky, fx, fy, active, fixed, value, sink, src,
                   c, xm, xp, ym, yp, rhs):
    """Rows of the steady transport at the active, not fixed nodes (kx,
    ky face conductances W D (m3/s per m of C gradient x m), fx, fy face
    discharges, + towards larger index (m3/s)); fixed nodes hold value,
    inactive nodes 0"""
    nx, ny = active.shape
    for i in range(nx):
        for j in range(ny):
            xm[i, j] = xp[i, j] = ym[i, j] = yp[i, j] = 0.0
            if not active[i, j]:
                c[i, j] = 1.0
                rhs[i, j] = 0.0
                continue
            if fixed[i, j]:
                c[i, j] = 1.0
                rhs[i, j] = value
                continue
            d = sink[i, j]
            b = src[i, j]
            for k in range(4):
                if k == 0:
                    if i == 0 or not active[i - 1, j]:
                        continue
                    a, bb, kk, f = i - 1, j, kx[i - 1, j], -fx[i - 1, j]
                elif k == 1:
                    if i == nx - 1 or not active[i + 1, j]:
                        continue
                    a, bb, kk, f = i + 1, j, kx[i, j], fx[i, j]
                elif k == 2:
                    if j == 0 or not active[i, j - 1]:
                        continue
                    a, bb, kk, f = i, j - 1, ky[i, j - 1], -fy[i, j - 1]
                else:
                    if j == ny - 1 or not active[i, j + 1]:
                        continue
                    a, bb, kk, f = i, j + 1, ky[i, j], fy[i, j]
                # f: discharge out of (i, j) through this face
                out = f if f > 0.0 else 0.0
                inn = -f if f < 0.0 else 0.0
                d += kk + out
                coef = -(kk + inn)
                if fixed[a, bb]:
                    b -= coef * value
                elif k == 0:
                    xm[i, j] = coef
                elif k == 1:
                    xp[i, j] = coef
                elif k == 2:
                    ym[i, j] = coef
                else:
                    yp[i, j] = coef
            if d <= 0.0:
                c[i, j] = 1.0
                rhs[i, j] = 0.0
                continue
            c[i, j] = d
            rhs[i, j] = b


class Flow:
    """Steady flow of one step and the transport over it"""

    def __init__(self, depth, cellside, edges, inflow_nodes, discharge,
                 evaporation, mixing, mixing_decay, dispersivity,
                 min_depth=0.0, far_speed=0.0, far_azimuth=0.0):
        """depth (nx, ny) water depth (m, <= 0 on land); inflow_nodes list
        of (i, j), discharge (m3/s) each; evaporation (m/a); mixing (m2/a
        at the surface), mixing_decay (1/m), dispersivity (m); water no
        deeper than min_depth (m) takes no part; a far-field current of
        far_speed (m/s) to far_azimuth (degrees, 0 = +y, 90 = +x) sets
        the potential of the open-edge nodes, -U (x sin a + y cos a)"""
        self.depth = W = np.asarray(depth, np.float64)
        nx, ny = W.shape
        self.shape = (nx, ny)
        self.cs = cs = float(cellside)
        self.area = cs * cs
        self.wet = wet = W > max(min_depth, 0.0)
        self.fixed = open_nodes(wet, edges)
        self.flowing, self.comp = connected_to_open(wet, self.fixed)
        w = np.where(wet, W, 0.0)
        self.wf_x = 0.5 * (w[:-1, :] + w[1:, :]) * (wet[:-1, :] & wet[1:, :])
        self.wf_y = 0.5 * (w[:, :-1] + w[:, 1:]) * (wet[:, :-1] & wet[:, 1:])
        q = np.zeros((nx, ny))
        self.lost = 0.0  # m3/s of inflow with no way out
        for (i, j), Q in zip(inflow_nodes, discharge):
            if self.flowing[i, j]:
                q[i, j] += Q
            else:
                self.lost += Q
        q -= evaporation / YEAR * self.area * self.flowing
        self.iterations = 0
        self.failed = False
        phi = np.zeros((nx, ny))
        phi0 = np.zeros((nx, ny))
        if far_speed > 0.0:
            a = math.radians(far_azimuth)
            x = np.arange(nx)[:, None] * cs
            y = np.arange(ny)[None, :] * cs
            phi0 = np.where(self.fixed, -far_speed * (x * math.sin(a) +
                                                      y * math.cos(a)), 0.0)
            phi = phi0.copy()
        if self.flowing.any():
            m = [np.zeros((nx, ny)) for _ in range(6)]
            _flow_system(self.wf_x, self.wf_y, self.flowing, self.fixed, q,
                         phi0, *m)
            it = pcg(*m[:5], m[5], phi, TOL, MAX_ITER)
            self.iterations = it
            self.failed = it < 0
        self.phi = phi
        # downstream order (falling potential) for the transport solves
        self.order = np.argsort(-phi.ravel(), kind='stable')
        self.pos = np.empty(nx * ny, np.int64)
        self.pos[self.order] = np.arange(nx * ny)
        # face velocities (+ towards larger index, m/s) and discharges
        on_x = self.flowing[:-1, :] & self.flowing[1:, :]
        on_y = self.flowing[:, :-1] & self.flowing[:, 1:]
        self.ux = np.where(on_x, (phi[:-1, :] - phi[1:, :]) / cs, 0.0)
        self.uy = np.where(on_y, (phi[:, :-1] - phi[:, 1:]) / cs, 0.0)
        self.fx = self.wf_x * self.ux * cs  # W u x face length (m3/s)
        self.fy = self.wf_y * self.uy * cs
        vx = np.zeros((nx, ny))
        vy = np.zeros((nx, ny))
        nxf = np.zeros((nx, ny))
        nyf = np.zeros((nx, ny))
        vx[:-1, :] += self.ux
        vx[1:, :] += self.ux
        nxf[:-1, :] += on_x
        nxf[1:, :] += on_x
        vy[:, :-1] += self.uy
        vy[:, 1:] += self.uy
        nyf[:, :-1] += on_y
        nyf[:, 1:] += on_y
        self.vx = np.where(nxf > 0, vx / np.maximum(nxf, 1), 0.0)
        self.vy = np.where(nyf > 0, vy / np.maximum(nyf, 1), 0.0)
        # mixing and dispersion on the faces (m2/s)
        d0 = mixing / YEAR
        self.dx_face = (d0 * np.exp(-mixing_decay * self.wf_x) +
                        dispersivity * np.abs(self.ux))
        self.dy_face = (d0 * np.exp(-mixing_decay * self.wf_y) +
                        dispersivity * np.abs(self.uy))

    def speed(self):
        return np.hypot(self.vx, self.vy)

    def solve(self, active, value, sink, src, start=None):
        """Steady concentration (kg/m3 or the tracer's unit) on active
        nodes: sink (m3/s per node) the settling or uptake, src (per s)
        the input, value the open-sea value. Returns (C, iterations)"""
        nx, ny = self.shape
        kx = self.wf_x * self.dx_face  # face length / distance = 1
        ky = self.wf_y * self.dy_face
        m = [np.zeros((nx, ny)) for _ in range(6)]
        _tracer_system(kx, ky, self.fx, self.fy, active, self.fixed & active,
                       float(value), sink, src, *m)
        x = np.zeros((nx, ny)) if start is None else start.copy()
        it = bicgstab(*m[:5], m[5], x, self.order, self.pos, TOL, MAX_ITER)
        return np.where(active, x, 0.0), it
