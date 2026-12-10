"""Benchmarks of landformDynamics against analytic solutions.

  python3 validation/landform_benchmarks.py

1. Steady-state river profile: a uniformly uplifted strip drained to a
   base level at one end reaches S = (U / K)^(1/n) (P A)^(-m/n).
2. Linear creep of a step: the surface follows the error-function solution
   z = z0 / 2 erfc(x / (2 sqrt(D t))).
3. Mass balance: on a closed grid the rivers, the offshore spreading and
   creep move ground without making or losing any.
4. Rain: with rain growing with height (rain_per_km) and erodibility
   K P^e (rain_exponent), the steady profile is
   S = (U / (K P^e))^(1/n) Q^(-m/n), Q the rain summed upstream; and the
   rain periods pick the last period that holds, `rain` outside them.
5. Orographic rain (Smith and Barstad 2004): over sinusoidal terrain the
   rain is the closed form of their eq. 49; over their triangle ridges it
   gives the peaks of their Fig. 3 (2.96 and 2.33 mm/h); a wind from the
   west over a north-south ridge gives the rain of a wind from the south
   over the same ridge turned east-west.
Prints the errors and exits with 1 if one is above its tolerance.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from types import SimpleNamespace  # noqa: E402

from sedarch.landformDynamics import climate as cl  # noqa: E402
from sedarch.landformDynamics import creep as cr  # noqa: E402
from sedarch.landformDynamics.settings import (  # noqa: E402
    OrographicSettings)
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
        q = ro.discharge(order, rcv, np.full(nx, rain * cs * cs), nx)
        e = np.zeros(nx)
        rv.incise(order, rcv, d, g, q, f, z, 0.0, np.full(nx, k), m, n,
                  dt_a, 1, nx, ny, e)
        z -= e
    s = (z[2:] - z[1:-1]) / cs
    q = q[2:]
    expect = (u / k) ** (1.0 / n) * q ** (-m / n)
    err = np.abs(s / expect - 1.0)[5:-5].max()  # away from the ends
    return err


def rain_profile(m=0.5, n=1.0, k=2e-6, per_km=2.0, expo=1.0):
    """As river_profile, with rain growing with height and erodibility
    K P^expo"""
    nx, ny, cs = 101, 1, 1000.0
    u, dt_a = 1e-3, 1e4
    st = SimpleNamespace(rain=1.0, rain_periods=[], rain_per_km=per_km)
    x = np.arange(nx) * cs
    z = np.where(x == 0, -10.0, 1.0 + 1e-3 * x)
    for _ in range(3000):
        z[1:] += u * dt_a
        rain = cl.rain_field(st, 0.0, z, 0.0, nx, ny)
        f = ro.fill_surface(z, 0.0, 1, nx, ny)
        rcv = np.empty(nx, np.int64)
        d = np.empty(nx)
        g = np.empty(nx)
        ro.receivers(f, z, 0.0, 1, nx, ny, cs, rcv, d, g)
        order = ro.stack(f, z, 0.0)
        q = ro.discharge(order, rcv, rain * cs * cs, nx)
        kk = cl.erodibility_field(k, expo, rain)
        e = np.zeros(nx)
        rv.incise(order, rcv, d, g, q, f, z, 0.0, kk, m, n, dt_a, 1, nx,
                  ny, e)
        z -= e
    s = (z[2:] - z[1:-1]) / cs
    expect = (u / kk[2:]) ** (1.0 / n) * q[2:] ** (-m / n)
    land = z >= 0.0
    return (np.abs(s / expect - 1.0)[5:-5].max(), float(rain[land].min()),
            float(rain[land].max()))


def rain_periods():
    """True when the periods pick the right rain"""
    p = [SimpleNamespace(start=0.0, end=10.0, rate=2.0, map=None),
         SimpleNamespace(start=5.0, end=20.0, rate=3.0, map=None),
         SimpleNamespace(start=30.0, end=40.0, rate=0.0,
                         map=np.full((2, 2), 4.0))]
    st = SimpleNamespace(rain=1.0, rain_periods=p, rain_per_km=0.0)
    z = np.zeros(4)
    got = [float(cl.rain_field(st, t, z, -1.0, 2, 2)[0])
           for t in (2.0, 7.0, 15.0, 25.0, 35.0)]
    return got == [2.0, 3.0, 3.0, 1.0, 4.0], got


def orographic_sine():
    """Largest error of the rain over h = A cos(k x), relative to its
    amplitude, against eq. 49 in closed form"""
    o = OrographicSettings()
    nx, cs, a, u = 64, 1000.0, 300.0, 15.0
    k = 2.0 * np.pi / (nx * cs / 2)  # two waves on the grid
    x = np.arange(nx) * cs
    h = np.repeat((a * np.cos(k * x))[:, None], 4, axis=1)
    got = cl.transfer(h, cs, u, 0.0, o)[:, 0]
    sig, nn = u * k, o.buoyancy_frequency ** 2
    m = (np.sqrt(nn - sig * sig) / u if sig * sig < nn
         else 1j * np.sqrt(sig * sig - nn) / u)
    d = ((1 - 1j * m * o.moisture_scale_height)
         * (1 + 1j * sig * o.condensation_time)
         * (1 + 1j * sig * o.fallout_time))
    exact = np.real(o.uplift_sensitivity * 1j * sig * a * np.exp(1j * k * x)
                    / d) * cl.SECONDS_PER_YEAR / cl.WATER_DENSITY
    return np.abs(got - exact).max() / np.abs(exact).max()


def orographic_ridges():
    """Peaks (mm/h) over the triangle ridges of Smith and Barstad's
    Fig. 3 (A = 500 m, half-widths 15 and 40 km, U = 15 m/s, hydrostatic
    as in the paper)"""
    o = OrographicSettings()
    cs, nx = 250.0, 8192
    x = (np.arange(nx) - nx / 2) * cs
    out = []
    for half in (15e3, 40e3):
        h = np.maximum(500.0 * (1.0 - np.abs(x) / half), 0.0)[:, None]
        p = np.maximum(cl.transfer(h, cs, 15.0, 0.0, o, True), 0.0)
        out.append(float(p.max()) * cl.WATER_DENSITY
                   / cl.SECONDS_PER_YEAR * 3600.0)
    return out


def orographic_turn():
    """Largest difference (relative to the peak) between a west wind
    over a N-S ridge and a south wind over the same ridge turned E-W"""
    o = OrographicSettings()
    nx, cs = 60, 1000.0
    x = (np.arange(nx) - 30) * cs
    ridge = 800.0 * np.exp(-(x / 8e3) ** 2)
    hill = ridge[:, None] * np.exp(-(x[None, :] / 20e3) ** 2)
    o.wind_azimuth = 270.0
    pw = cl.orographic_rain(hill, cs, o)
    o.wind_azimuth = 180.0
    ps = cl.orographic_rain(hill.T, cs, o)
    return np.abs(pw - ps.T).max() / np.abs(pw).max()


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
        q = ro.discharge(order, rcv, np.full(n, cs * cs), n)
        e = np.zeros(n)
        rv.incise(order, rcv, d, g, q, f, z, sea, np.full(n, 1e-5), 0.5, 1.0,
                  1e4, 1, nx, ny, e)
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
    for m, n, k, pk, ex in ((0.5, 1.0, 2e-6, 2.0, 1.0),
                            (0.4, 1.5, 1.5e-3, -0.5, 0.5)):
        err, lo, hi = rain_profile(m, n, k, pk, ex)
        ok = err < 0.02
        bad |= not ok
        print(f'rain profile m={m} n={n}, {pk} m/a per km, exponent {ex} '
              f'(rain {lo:.2f} to {hi:.2f} m/a): max slope error {100 * err:.3f} '
              f'%  {"ok" if ok else "FAIL"}')
    ok, got = rain_periods()
    bad |= not ok
    print(f'rain periods: {got}  {"ok" if ok else "FAIL"}')
    err = orographic_sine()
    ok = err < 1e-9
    bad |= not ok
    print(f'orographic rain over sinusoidal terrain: max error {err:.1e} '
          f'of the amplitude  {"ok" if ok else "FAIL"}')
    got = orographic_ridges()
    ok = all(abs(g / p - 1) < 0.03 for g, p in zip(got, (2.96, 2.33)))
    bad |= not ok
    print(f'orographic rain, triangle ridges of Smith and Barstad Fig. 3: '
          f'peaks {got[0]:.2f} and {got[1]:.2f} mm/h (paper 2.96 and 2.33)'
          f'  {"ok" if ok else "FAIL"}')
    err = orographic_turn()
    ok = err < 1e-9
    bad |= not ok
    print(f'orographic rain, wind turned with the ridge: max difference '
          f'{err:.1e} of the peak  {"ok" if ok else "FAIL"}')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
