"""Benchmarks of landformDynamics against analytic solutions.

  python3 validation/landform_benchmarks.py

1. Steady-state river profile: a uniformly uplifted strip drained to a
   base level at one end reaches S = (U / K)^(1/n) (P A)^(-m/n).
2. Linear creep of a step: the surface follows the error-function solution
   z = z0 / 2 erfc(x / (2 sqrt(D t))).
3. Mass balance: on a closed grid the rivers, the offshore spreading and
   creep move ground without making or losing any.
Prints the errors and exits with 1 if one is above its tolerance.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from sedarch.landformDynamics import creep as cr  # noqa: E402
from sedarch.landformDynamics import offshore as of  # noqa: E402
from sedarch.landformDynamics import rivers as rv  # noqa: E402
from sedarch.landformDynamics import routing as ro  # noqa: E402
from sedarch.numerics import REAL  # noqa: E402


def columns(n, nsed=1, nlay=2):
    sed = np.zeros((n, nlay, nsed), REAL)
    sed[:, 0, :] = 1.0 / nsed  # basement fractions
    return sed, np.full(n, nlay, np.int64)


def river_profile(m=0.5, n=1.0, k=2e-6):
    """1 row of nodes, base level at x = 0 (sea), uplift U"""
    nx, ny, cs = 101, 1, 1000.0
    u, rain, dt_a = 1e-3, 1.0, 1e4
    x = np.arange(nx) * cs
    z = np.where(x == 0, -10.0, 1.0 + 1e-3 * x)
    sed, nlay = columns(nx)
    for _ in range(3000):
        z[1:] += u * dt_a
        f = ro.fill_surface(z, 0.0, 1, nx, ny)
        rcv = np.empty(nx, np.int64)
        d = np.empty(nx)
        g = np.empty(nx)
        ro.receivers(f, z, 0.0, 1, nx, ny, cs, rcv, d, g)
        order = ro.stack(f, z, 0.0)
        q = ro.discharge(order, rcv, rain * cs * cs, nx)
        e = np.zeros(nx)
        rv.incise(order, rcv, d, g, q, f, z, 0.0, k, m, n, dt_a, 1, nx, ny,
                  e)
        z -= e
    s = (z[2:] - z[1:-1]) / cs
    q = q[2:]
    expect = (u / k) ** (1.0 / n) * q ** (-m / n)
    err = np.abs(s / expect - 1.0)[5:-5].max()  # away from the ends
    return err


def creep_step():
    nx, ny, cs = 400, 1, 10.0
    d, t = 5.0, 200.0  # m2/ka, ka
    x = (np.arange(nx) - nx / 2 + 0.5) * cs
    z = np.where(x < 0, 10.0, 0.0) + 100.0
    sed, nlay = columns(nx)
    cr.creep(z, sed, nlay, 1, -1e9, d, d, t, 1, nx, ny, cs)
    exact = 100.0 + 5.0 * np.array([math.erfc(v / (2 * math.sqrt(d * t)))
                                    for v in x])
    return np.abs(z - exact).max() / 10.0


def mass_balance():
    rng = np.random.default_rng(1)
    nx, ny, cs = 50, 40, 500.0
    n = nx * ny
    ix = np.arange(nx)[:, None]
    top = 300.0 - 12.0 * ix + rng.normal(0, 3, (nx, ny))
    z = top.ravel(order='F').astype(np.float64)
    sed, nlay = columns(n, 3, 3)
    sed[:, 1, :] = 2.0  # 6 m of sediment above the basement
    before = z.sum()
    sea = 0.0
    lost = 0.0
    for _ in range(10):
        f = ro.fill_surface(z, sea, 1, nx, ny)
        rcv = np.empty(n, np.int64)
        d = np.empty(n)
        g = np.empty(n)
        ro.receivers(f, z, sea, 1, nx, ny, cs, rcv, d, g)
        order = ro.stack(f, z, sea)
        q = ro.discharge(order, rcv, cs * cs, n)
        e = np.zeros(n)
        rv.incise(order, rcv, d, g, q, f, z, sea, 1e-5, 0.5, 1.0, 1e4, 1,
                  nx, ny, e)
        er = np.zeros(e.size)
        la = np.zeros(e.size)
        ts = np.zeros((n, 3), REAL)
        lost += rv.carry(order, rcv, d, g, f, z, sea, e, sed, nlay, 3,
                         cs * cs, True, 0.01, 0.3, 5.0, 1, nx, ny, ts, er,
                         la) / (cs * cs)
        h = z.copy()
        fresh = np.zeros((n, 3), REAL)
        lost += of.spread_down(h, ts, sea, 5, 0.4, 0.0, 1, nx, ny, cs,
                               fresh)
        lost += of.diffuse_fresh(h, fresh, sea, 1e4, 10.0, 1, nx, ny, cs)
        of.lay_down(fresh, sed, nlay, 3, z)
        cr.creep(z, sed, nlay, 3, sea, 10.0, 50.0, 10.0, 1, nx, ny, cs)
    moved = np.abs(z - top.ravel(order='F')).sum()
    return abs(z.sum() - before) / moved, lost


def main():
    bad = False
    for m, n, k in ((0.5, 1.0, 2e-6), (0.4, 1.5, 1.5e-3)):
        err = river_profile(m, n, k)
        ok = err < 0.02
        bad |= not ok
        print(f'river profile m={m} n={n}: max slope error '
              f'{100 * err:.3f} %  {"ok" if ok else "FAIL"}')
    err = creep_step()
    ok = err < 0.01
    bad |= not ok
    print(f'creep of a step: max error {100 * err:.3f} % of the step  '
          f'{"ok" if ok else "FAIL"}')
    rel, lost = mass_balance()
    ok = rel < 1e-5 and lost == 0
    bad |= not ok
    print(f'mass balance (closed grid): change {rel:.2e} of the ground '
          f'moved, lost {lost:g}  {"ok" if ok else "FAIL"}')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
