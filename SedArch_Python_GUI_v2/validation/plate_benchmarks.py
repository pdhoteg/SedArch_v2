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
"""Benchmarks of the general flexure plate and of the horizontal motion.

  python3 validation/plate_benchmarks.py

1. A constant Te through the general plate gives the deflection of the
   standard plate under a point load (to 1 %).
2. A line load on a continuous plate (Turcotte and Schubert 2014,
   eqs 3.130-3.136): w0 = V0 alpha^3 / (8 D), the deflection is 0 at
   3 pi alpha / 4 and the forebulge is at pi alpha, -0.0432 w0 high.
3. A line load V0 / 2 at the end of a broken plate (eqs 3.139-3.145):
   w0 = V0 alpha^3 / (4 D), twice the continuous plate; 0 at
   pi alpha / 2, forebulge at 3 pi alpha / 4, -0.0670 w0 high. The plate
   ends on the outer nodes, so the pressure on them acts over half a cell
   and is set to V0 / cell to carry V0 / 2.
4. A fixed edge holds w = 0 at the grid edge.
5. Te as a map: a uniform map equals the number; Te = 0 everywhere is
   local isostasy, w = q / (rho_m g); a step from 2 to 8 km under a line
   load matches the one-dimensional plate equation
   (D w'')'' + rho_m g w = q solved as a boundary value problem.
   Four broken sides: an even load q gives w = q / (rho_m g) everywhere
   (the plate floats), to rounding where the plate nodes are the model
   nodes and to 0.5 % where they are not (the load is then shared
   linearly between plate nodes). A line load on a strip with broken long
   sides gives eq. 3.130 to 3 % for any two node spacings, and the
   results lie within 1 % of each other.
6. Te from the plate age: the depth of the 450 deg C isotherm in a
   cooling half-space (T1 - T0 = 1300 K, kappa = 1 mm2/s; Turcotte and
   Schubert eq. 4.125) at 80 Ma is 25-40 km, the range of Te observed at
   80 Ma seafloor (Watts and Zhong 2000, Table 1: Hawaiian Islands 28,
   Oahu 30-32, Kaula 20-30 km); 10 Ma gives a third of it (sqrt(age)).
7. Horizontal motion: a uniform motion of 10 cells over 10 steps moves
   the surface by 10 cells; 0.3 of a cell per step adds up to 3 cells in
   10 steps; a motion that converges keeps every column once at most.

The line loads are carried by strips with free (broken) long sides, plate
nodes 250 m apart (alpha / 70).
"""

from __future__ import annotations

import io
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..'))

from sedarch.config import FlexureSettings, HorizontalMotion as HM  # noqa
from sedarch.numerics import REAL  # noqa: E402
from sedarch.processes.horizontal_motion import HorizontalMotion  # noqa
from sedarch.processes.isostasy import (Flexure, Plate,  # noqa: E402
                                        GRAVITY)

TE = 5000.0
E, NU, RHOM = 7e10, 0.25, 3300.0
QUIET = io.StringIO()


def rigidity(te):
    return E * te ** 3 / (12 * (1 - NU * NU))


def alpha(te):
    return (4 * rigidity(te) / (RHOM * GRAVITY)) ** 0.25


def settings(te=TE, edges=('open',) * 4, spacing=0.0):
    f = FlexureSettings()
    f.te = REAL(te)
    f.edges = list(edges)
    f.plate_spacing = REAL(spacing)
    return f


def strip(f, nx, cs, ny=11):
    return Plate(f, cs, nx, ny, 0, 0, QUIET)


def profile_marks(x, w, a):
    """x of the first zero and of the forebulge (over alpha), bulge/w0"""
    iz = int(np.argmax(w < 0))
    x0 = x[iz - 1] - w[iz - 1] * (x[iz] - x[iz - 1]) / (w[iz] - w[iz - 1])
    ib = int(np.argmin(w))
    return x0 / a, x[ib] / a, w[ib] / w[0]


def main():
    bad = False

    def say(text, ok):
        nonlocal bad
        bad |= not ok
        print(f'{text}  {"ok" if ok else "FAIL"}')

    # 1
    f = settings()
    q = np.zeros((81, 41), REAL)
    q[40, 20] = 1e7
    w0 = Flexure(f, 1000.0, 81, 41, QUIET).solve(q)
    w1 = Plate(f, 1000.0, 81, 41, 0, 0, QUIET).solve(q)
    r = float(w1.max() / w0.max())
    say(f'1. point load: general plate / standard plate {r:.4f}',
        abs(r - 1) < 0.01)

    a, d = alpha(TE), rigidity(TE)
    cs = 250.0
    v0 = 1e9  # N/m
    # 2 continuous: load in the middle of a long strip
    nx = 1201
    p = strip(settings(edges=('open', 'open', 'broken', 'broken'),
                       spacing=cs), nx, cs)
    q = np.zeros((nx, 11), REAL)
    q[600, :] = v0 / cs
    w = p.solve(q)[600:, 5].astype(np.float64)
    x = np.arange(w.size) * cs
    want = v0 * a ** 3 / (8 * d)
    x0, xb, wb = profile_marks(x, w, a)
    say(f'2. continuous plate: w0 {w[0]:.3f} m (eq. 3.130: {want:.3f}), '
        f'zero at {x0:.3f} alpha (2.356), bulge at {xb:.3f} alpha (3.142), '
        f'{wb:.4f} w0 (-0.0432)',
        abs(w[0] / want - 1) < 0.03 and abs(x0 - 3 * math.pi / 4) < 0.05
        and abs(xb - math.pi) < 0.08 and abs(wb + 0.0432) < 0.004)
    wcont = w[0]
    # 3 broken at the west edge, the load V0/2 at the end
    nx = 601
    p = strip(settings(edges=('broken', 'open', 'broken', 'broken'),
                       spacing=cs), nx, cs)
    q = np.zeros((nx, 11), REAL)
    q[0, :] = v0 / cs  # half of the cell is on the plate: V0 / 2
    w = p.solve(q)[:, 5].astype(np.float64)
    x = np.arange(nx) * cs
    want = v0 * a ** 3 / (4 * d)
    x0, xb, wb = profile_marks(x, w, a)
    say(f'3. broken plate: w0 {w[0]:.3f} m (eq. 3.141: {want:.3f}; '
        f'{w[0] / wcont:.2f} x the continuous plate), zero at {x0:.3f} '
        f'alpha (1.571), bulge at {xb:.3f} alpha (2.356), {wb:.4f} w0 '
        '(-0.0670)',
        abs(w[0] / want - 1) < 0.03 and abs(x0 - math.pi / 2) < 0.05 and
        abs(xb - 3 * math.pi / 4) < 0.08 and abs(wb + 0.0670) < 0.005)
    # 4 fixed edge
    p = Plate(settings(edges=('fixed', 'open', 'open', 'open')), 1000.0,
              61, 31, 0, 0, QUIET)
    q = np.zeros((61, 31), REAL)
    q[5:15, 10:20] = 1e5
    w = p.solve(q)
    say(f'4. fixed west edge: largest |w| on it {abs(w[0]).max():.2e} m, '
        f'under the load {w.max():.3f} m', abs(w[0]).max() < 1e-6 and
        w.max() > 0.01)
    # 5 Te maps
    nx, ny = 61, 31
    q = np.zeros((nx, ny), REAL)
    q[30, 15] = 1e7
    fn = settings()
    fm = settings()
    fm.te_map = np.full((nx, ny), REAL(TE))
    fm.plate_spacing = REAL(0)
    w1 = Plate(fn, 1000.0, nx, ny, 0, 0, QUIET).solve(q)
    fm.edges = ['open'] * 4
    w2 = Plate(fm, 1000.0, nx, ny, 0, 0, QUIET).solve(q)
    say(f'5. uniform Te map vs the number: largest difference '
        f'{float(abs(w2 - w1).max()):.1e} m', float(abs(w2 - w1).max()) <
        1e-6)
    fz = settings()
    fz.te_map = np.zeros((nx, ny), REAL)
    fz.te = REAL(0)
    q2 = np.random.default_rng(1).uniform(0, 1e5, (nx, ny)).astype(REAL)
    w = Plate(fz, 1000.0, nx, ny, 0, 0, QUIET).solve(q2)
    airy = q2.astype(np.float64) / (RHOM * GRAVITY)
    err = float(abs(w - airy).max() / airy.max())
    say(f'   Te = 0 map: local isostasy to {err:.1e}', err < 1e-5)
    # step 2 -> 8 km at x = 0, line load at x = -20 km
    from scipy.integrate import solve_bvp
    cs = 250.0
    nx = 1201
    xs = (np.arange(nx) - 600) * cs
    te1d = 2000.0 + 6000.0 * 0.5 * (1 + np.tanh(xs / 2000.0))
    fs = settings(edges=('open', 'open', 'broken', 'broken'), spacing=cs)
    fs.te_map = np.repeat(te1d[:, None], 11, axis=1).astype(REAL)
    fs.te = REAL(te1d.max())
    p = strip(fs, nx, cs)
    q = np.zeros((nx, 11), REAL)
    i0 = 600 - 80
    q[i0, :] = v0 / cs
    wn = p.solve(q)[:, 5].astype(np.float64)
    k = RHOM * GRAVITY
    sig = cs / 2

    def dfun(x):
        return rigidity(2000.0 + 6000.0 * 0.5 * (1 + np.tanh(x / 2000.0)))

    def qfun(x):
        return v0 / (sig * math.sqrt(2 * math.pi)) * \
            np.exp(-0.5 * ((x - xs[i0]) / sig) ** 2)

    def ode(x, y):
        return np.vstack([y[1], y[2] / dfun(x), y[3], qfun(x) - k * y[0]])

    def bc(ya, yb):
        return np.array([ya[0], ya[1], yb[0], yb[1]])

    xm = np.linspace(xs[0] - 200e3, xs[-1] + 200e3, 20001)
    sol = solve_bvp(ode, bc, xm, np.zeros((4, xm.size)), tol=1e-6,
                    max_nodes=500000)
    wr = sol.sol(xs)[0]
    err = float(abs(wn - wr).max() / wr.max())
    say(f'   Te step 2 -> 8 km: largest difference from the 1-D plate '
        f'equation {100 * err:.1f} % of the largest deflection '
        f'({wr.max():.3f} m)', sol.success and err < 0.03)
    # an even load on a plate with four broken sides
    for text, nx, ny, cs, spacing, limit in (
            ('plate nodes = model nodes', 41, 21, 1000.0, 1000.0, 1e-6),
            ('finer plate nodes', 41, 21, 1000.0, 650.0, 0.005),
            ('coarser plate nodes', 41, 21, 1000.0, 1700.0, 0.005)):
        p = Plate(settings(edges=('broken',) * 4, spacing=spacing), cs, nx,
                  ny, 0, 0, QUIET)
        q0 = 1e7
        w = p.solve(np.full((nx, ny), q0, REAL)).astype(np.float64)
        err = float(abs(w * RHOM * GRAVITY / q0 - 1).max())
        say(f'   four broken sides, even load, {text} ({p.hx:.0f} x '
            f'{p.hy:.0f} m on {cs:.0f} m): q / (rho_m g) to {err:.1e}',
            err < limit)
    # a line load on a strip with broken long sides, 10 km wide
    ratio = []
    for cs in (500.0, 1000.0):
        nx, ny = int(200e3 / cs) + 1, int(10e3 / cs) + 1
        for spacing in (500.0, 1000.0, 1500.0):
            p = strip(settings(edges=('open', 'open', 'broken', 'broken'),
                               spacing=spacing), nx, cs, ny)
            q = np.zeros((nx, ny), REAL)
            # over 20 km: resolved by every spacing
            load = np.abs((np.arange(nx) - nx // 2) * cs) < 10e3 - 1
            q[load, :] = v0 / 20e3
            w = p.solve(q)[nx // 2].astype(np.float64).mean()
            u = np.abs((np.arange(nx) - nx // 2)[load]) * cs / a
            want = float((q[load, 0] * cs * np.exp(-u) * (
                np.cos(u) + np.sin(u))).sum()) * a ** 3 / (8 * d)
            ratio.append(w / want)
    say('   strip with broken sides under a load 20 km wide, model cells '
        '500 and 1000 m, plate nodes 500, 1000 and 1500 m: deflection / '
        f'eq. 3.130 {min(ratio):.4f} to {max(ratio):.4f}',
        abs(np.array(ratio) - 1).max() < 0.03 and
        max(ratio) - min(ratio) < 0.01)
    # 6 plate age
    fa = settings()
    fa.plate_age = REAL(80)
    p80 = Plate(fa, 1000.0, 11, 11, 0, 0, QUIET)
    te80 = float(p80.te_model(0)[0, 0])
    te10 = float(p80.te_model(-70000)[0, 0])
    say(f'6. Te at 80 Ma: {te80 / 1000:.1f} km (observed 20-37 km at '
        f'80 Ma); at 10 Ma: {te10 / 1000:.1f} km (ratio '
        f'{te10 / te80:.3f}, sqrt(10/80) = {math.sqrt(1 / 8):.3f})',
        25e3 <= te80 <= 40e3 and abs(te10 / te80 - math.sqrt(1 / 8)) <
        1e-6)
    # 7 horizontal motion
    nx, ny = 40, 20
    m = HM(start=REAL(0), end=REAL(10), east=np.full((1, 1), REAL(1000)),
           north=None)
    hm = HorizontalMotion([m], 100.0, nx, ny, QUIET)
    idx = np.arange(nx * ny)
    for s in range(10):
        moved, src = hm.sources(s, s + 1)
        idx = idx[src]
    ix = idx % nx
    shift = (np.arange(nx * ny) % nx) - ix
    inside = (np.arange(nx * ny) % nx) >= 10
    say('7. 10 cells east in 10 steps: shift '
        f'{sorted(set(shift[inside].tolist()))}',
        set(shift[inside]) == {10})
    m = HM(start=REAL(0), end=REAL(10), east=None,
           north=np.full((1, 1), REAL(300)))
    hm = HorizontalMotion([m], 100.0, nx, ny, QUIET)
    idx = np.arange(nx * ny)
    for s in range(10):
        moved, src = hm.sources(s, s + 1)
        idx = idx[src]
    sh = (np.arange(nx * ny) // nx) - idx // nx
    inside = (np.arange(nx * ny) // nx) >= 4
    say(f'   0.3 cell north per step for 10 steps: shift '
        f'{sorted(set(sh[inside].tolist()))}', set(sh[inside]) == {3})
    east = np.zeros((nx, ny), REAL)
    east[:20] = 500  # the west half moves east into the east half
    m = HM(start=REAL(0), end=REAL(1), east=east, north=None)
    hm = HorizontalMotion([m], 100.0, nx, ny, QUIET)
    moved, src = hm.sources(0, 1)
    counts = np.bincount(src, minlength=nx * ny)
    lost = int((counts == 0).sum())
    say(f'   converging motion: largest use of a column {counts.max()}, '
        f'{lost} columns overridden (5 x {ny} expected)',
        lost == 5 * ny)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
