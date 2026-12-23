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
6. Erosion laws (laws.py): a uniformly uplifted strip fed by creep at its
   head reaches the steady slopes of Whipple and Tucker (2002) for
   "capacity" (eq. 7), "linear_decline" (eq. 14) and "parabolic"
   (eq. 16), of Gasparini et al. (2007) for "abrasion" (eq. 30) and
   "saltation" (eq. 22, the branch next to the transport slope), and the
   root of U = K Qs/W exp(-Qs/Qc) S for "cover" (Turowski et al. 2007,
   eq. 14); Qs is the load reaching each node, U times the area above
   it. Parameters of Gasparini et al. (2007): Kc = 5e-5 /a, a = 1.5,
   b = 1, U = 1e-4 m/a, W = (P A)^1/2. Compared where 40 cells or more
   drain to the node: nearer the head the slopes of the tools laws
   change too much over one cell. Each law also moves ground on a closed
   grid without making or losing any, and the erodibility factor of the
   "detachment" law goes from the rock's to the deposits' over the
   active layer.
7. Non-linear creep (Roering et al. 1999, eq. 8): a uniformly uplifted
   hillslope between a divide and a fixed base reaches the steady slope
   of q = K S / (1 - (S/Sc)^2) = U x, S = Sc^2 (sqrt(K^2 + (2 U x/Sc)^2)
   - K) / (2 U x), x the distance from the divide; K = 3.2 m2/ka and
   Sc = 1.25, their calibration for the Oregon Coast Range; also the
   linear case S = U x / K. Compared from the fourth link from the divide
   on (next to the divide the uplift of a step is large against the drop).
8. Hyperpycnal flows: on a shelf, slope and basin floor, a river load at
   or above the plunging concentration (40 kg/m3) is laid at the foot of
   the slope (where the floor becomes gentler than bypass_slope), a load
   below it near the mouth, across a flat shelf also at the foot of the
   slope, and with bypass_slope 0 at the lowest point;
   nothing is lost; with non-linear creep and plunging, a closed grid
   keeps all its ground.
9. A closed basin without sea: the rivers' load is laid as a flat fill
   rising from the lowest node, nothing is made or lost, also with
   lake_fill_limit; and a whole run whose closed basin fills up to the
   sea warns and goes on.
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
from sedarch.landformDynamics import laws as lw  # noqa: E402
from sedarch.landformDynamics import offshore as of  # noqa: E402
from sedarch.landformDynamics import rivers as rv  # noqa: E402
from sedarch.landformDynamics import routing as ro  # noqa: E402
from sedarch.numerics import REAL  # noqa: E402


def columns(n, nsed=1, nlay=1):
    """(store, layers in use, basement fractions) of n columns"""
    return (np.zeros((n, nlay, nsed), REAL), nlay,
            np.full((n, nsed), 1.0 / nsed))


def river_profile(m=0.5, n=1.0, k=2e-6):
    """1 row of nodes, base level at x = 0 (sea), uplift U"""
    nx, ny, cs = 101, 1, 1000.0
    u, rain, dt_a = 1e-3, 1.0, 1e4
    x = np.arange(nx) * cs
    z = np.where(x == 0, -10.0, 1.0 + 1e-3 * x)
    sed, nlay, rock = columns(nx)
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
    sed, nlay, rock = columns(nx)
    cr.creep(z, sed, nlay, rock, -1e9, d, d, t, 1, nx, ny, cs)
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
    sed, nlay, rock = columns(n, 3, 2)
    sed[:, 0, :] = 2.0  # 6 m of sediment above the basement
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
        lost += rv.carry(order, rcv, d, g, f, z, sea, e, sed, nlay, rock,
                         cs * cs, True, 0.01, 0.3, 5.0, 1, nx, ny, ts, er,
                         la) / (cs * cs)
        h = z.copy()
        fresh = np.zeros((n, 3), REAL)
        lost += of.spread_down(h, ts, sea, 5, 0.4, 0.0, 1, nx, ny, cs,
                               fresh)[0]
        lost += of.diffuse_fresh(h, fresh, sea, 1e4, 10.0, 1, nx, ny, cs)
        of.lay_down(fresh, sed, nlay, z)
        cr.creep(z, sed, nlay, rock, sea, 10.0, 50.0, 10.0, 1, nx, ny, cs)
    moved = np.abs(z - top.ravel(order='F')).sum()
    return abs(z.sum() - before) / moved, lost


def nonlinear_hillslope(sc, k=3.2, u=0.15, nx=52, cs=2.0, dt=0.1,
                        steps=100000):
    """Steady hillslope under non-linear (sc > 0) or linear creep: a strip
    of three rows with fixed edges (the outer rows copy the middle one,
    the divide is a mirror at node 1, the last node the base); returns the
    largest relative slope error from the fourth link on"""
    ny = 3
    z = np.zeros((ny, nx))
    sed, nlay, rock = columns(nx * ny)
    for _ in range(steps):
        z[1, 1:-1] += u * dt
        z[1, 0] = z[1, 2]
        z[0] = z[1]
        z[2] = z[1]
        f = z.ravel()  # index iy * nx + ix
        cr.creep(f, sed, nlay, rock, -1e9, k, k, dt, 2, nx, ny, cs, sc)
        z = f.reshape(ny, nx)
    m = z[1]
    x = (np.arange(1, nx - 1) - 0.5) * cs  # links j -> j + 1, j = 1 ..
    q = u * x
    if sc > 0:
        s = sc * sc * (np.sqrt(k * k + (2 * q / sc) ** 2) - k) / (2 * q)
    else:
        s = q / k
    got = (m[1:-1] - m[2:]) / cs
    return float(np.abs(got / s - 1)[3:].max())


def hyperpycnal(load, conc=40.0, bypass=0.001, shelf=2.0):
    """A river mouth on a shelf (shelf m per km: 0.002), a slope (0.04)
    from 15 to 35 km and a basin floor (1e-4), with a gentle trough along
    the middle;
    1e6 m3/a of water over 1 ka bring load m (over a cell, two grain
    classes, 1600 kg/m3); returns (thickness-cells plunged, lost, laid,
    first and last column with a deposit)"""
    nx, ny, cs = 60, 21, 1000.0
    x = np.arange(nx)[:, None] * 1.0
    y = np.arange(ny)[None, :] * 1.0
    brink = -5 - shelf * 13
    zx = np.where(x <= 15, -5 - shelf * (x - 2),
                  np.where(x <= 35, brink - 40.0 * (x - 15),
                           brink - 800 - 0.1 * (x - 35)))
    z = (zx + 0.5 * np.abs(y - 10)).ravel(order='F')
    n = nx * ny
    to_sea = np.zeros((n, 2), REAL)
    mouth = 10 * nx + 2
    to_sea[mouth] = (0.5 * load, 0.5 * load)
    q = np.zeros(n)
    q[mouth] = 1e6
    h = z.copy()
    pl, gone = of.plunge(to_sea, q, 1000.0, h, 0.0, conc, 1600.0, bypass,
                         1, nx, ny, cs)
    fresh = np.zeros((n, 2), REAL)
    gone += of.spread_down(h, to_sea, 0.0, 0, 0.5, 0.0, 1, nx, ny, cs,
                           fresh)[0]
    t = fresh.sum(axis=1, dtype=np.float64).reshape((nx, ny), order='F')
    cols = np.argwhere(t > 0)[:, 0]
    return pl, gone, float(t.sum()), int(cols.min()), int(cols.max())


def slope_mass_balance():
    """mass_balance with non-linear creep (Sc 0.05) and hyperpycnal flows
    (1 kg/m3) on a closed grid; returns (relative change, lost)"""
    rng = np.random.default_rng(2)
    nx, ny, cs = 50, 40, 500.0
    n = nx * ny
    ix = np.arange(nx)[:, None]
    top = 300.0 - 25.0 * ix + rng.normal(0, 3, (nx, ny))
    z = top.ravel(order='F').astype(np.float64)
    sed, nlay, rock = columns(n, 3, 2)
    sed[:, 0, :] = 2.0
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
        ts = np.zeros((n, 3), REAL)
        lost += rv.carry(order, rcv, d, g, f, z, sea, e, sed, nlay, rock,
                         cs * cs, True, 0.01, 0.3, 5.0, 1, nx, ny, ts,
                         np.zeros(n), np.zeros(n)) / (cs * cs)
        h = z.copy()
        _, gone = of.plunge(ts, q, 1e4, h, sea, 1.0, 1600.0, 0.0, 1, nx, ny,
                            cs)
        lost += gone
        fresh = np.zeros((n, 3), REAL)
        lost += of.spread_down(h, ts, sea, 5, 0.4, 0.0, 1, nx, ny, cs,
                               fresh)[0]
        lost += of.diffuse_fresh(h, fresh, sea, 1e4, 10.0, 1, nx, ny, cs)
        of.lay_down(fresh, sed, nlay, z)
        cr.creep(z, sed, nlay, rock, sea, 10.0, 50.0, 10.0, 1, nx, ny, cs,
                 0.05)
    moved = np.abs(z - top.ravel(order='F')).sum()
    return abs(z.sum() - before) / moved, lost


LAW_CASES = (  # law, K, m, n, step (a), steps, creep (m2/ka)
    ('capacity', 0.0, 0.0, 1.0, 1e5, 3000, 0.0),
    ('linear_decline', 1e-5, 0.5, 1.0, 1e5, 300, 0.0),
    ('parabolic', 1e-4, 0.5, 1.0, 1e3, 3000, 1000.0),
    ('abrasion', 5e-3, 0.0, 0.0, 1e4, 300, 1000.0),
    ('cover', 0.4, 0.0, 1.0, 1e4, 3000, 1000.0),
    ('saltation', 1e-2, -0.25, -0.5, 1e4, 5000, 1000.0),
)


def _root(fun, lo, hi):
    """Root of fun (sign change over [lo, hi]) by bisection"""
    flo = fun(lo)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (fun(mid) > 0) == (flo > 0):
            lo, flo = mid, fun(mid)
        else:
            hi = mid
    return 0.5 * (lo + hi)


def steady_slope(law, q, qs, u, k, m, n, kc, ca, kw, wexp):
    """Steady-state slope of a law (Whipple and Tucker 2002 eq. 14, 16;
    Gasparini et al. 2007 eq. 20, 30; Turowski et al. 2007 eq. 14 with
    Qs = U A; never below the transport slope, where the bed is all
    covered; NaN where no steady state exists): q the discharge (m3/a), qs the load reaching the node
    (m3/a), u the uplift (m/a); the other arguments as in
    [landformDynamics.rivers]"""
    stl = qs / (kc * q ** ca)  # transport slope
    w = kw * q ** wexp
    if law == 'capacity':
        return u * q / (kc * q ** ca)
    if law == 'linear_decline':
        return u / k * q ** -m + stl
    if law == 'parabolic':
        return stl / (1.0 - u * kc * q ** (ca - m) / (4.0 * k * qs))
    if law == 'abrasion':
        return stl / (1.0 - u * w / (k * qs))
    if law == 'cover':  # not below the transport slope: Qs <= Qc
        def cover(a, b, c):
            fun = lambda y: k * a / b * y ** n * math.exp(-c / y) - u
            return c if fun(c) >= 0 else _root(fun, c, c * 1e6)
        return np.array([cover(a, b, c) for a, b, c in zip(qs, w, stl)])
    if law == 'saltation':  # between the transport slope and the peak
        def salt(a, b, c, qq):  # NaN: the peak erosion is below U
            fun = lambda y: k * a / b * (1 - c / y) * qq ** m * y ** n - u
            return math.nan if fun(3 * c) < 0 else _root(fun, c, 3 * c)
        return np.array([salt(a, b, c, qq)
                         for a, b, c, qq in zip(qs, w, stl, q)])
    return u / k * q ** -m * np.ones_like(q)  # detachment, n = 1


def law_profile(law, k, m, n, dt_a, steps, dcreep):
    """Max relative slope error of a law on the uplifted strip"""
    nx, ny, cs = 101, 1, 1000.0
    u, kc, ca, kw, wexp = 1e-4, 5e-5, 1.5, 1.0, 0.5
    x = np.arange(nx) * cs
    z = np.where(x == 0, -10.0, 1.0 + 1e-4 * x)
    sed, nlay, rock = columns(nx)
    change = np.zeros(nx)
    for _ in range(steps):
        z[1:] += u * dt_a
        f = ro.fill_surface(z, 0.0, 1, nx, ny)
        rcv = np.empty(nx, np.int64)
        d = np.empty(nx)
        g = np.empty(nx)
        ro.receivers(f, z, 0.0, 1, nx, ny, cs, rcv, d, g)
        order = ro.stack(f, z, 0.0)
        q = ro.discharge(order, rcv, np.full(nx, cs * cs), nx)
        lw.transport(order, rcv, d, g, f, z, 0.0, q, np.full(nx, k), m, n,
                     lw.LAWS[law], kc, ca, 1.0, kw, wexp, dt_a, sed, nlay,
                     rock, cs * cs, True, 0.0, 1, nx, ny,
                     np.zeros((nx, 1), REAL),
                     np.zeros(nx), np.zeros(nx), change)
        if dcreep > 0:
            cr.creep(z, sed, nlay, rock, 0.0, dcreep, 0.0, dt_a / 1000.0, 1,
                     nx, ny, cs)
            z[0] = -10.0  # the base level stays (creep fills it)
            sed[0] = 0.0
    s = (z[2:] - z[1:-1]) / cs
    q = q[2:]
    expect = steady_slope(law, q, u * (q - cs * cs), u, k, m, n, kc, ca,
                          kw, wexp)
    # nodes with 40 cells or more above them: nearer the head the slope of
    # the tools laws changes too fast over a cell
    return np.abs(s / expect - 1.0)[3:-40].max()


def dry_basin(law=None):
    """A closed basin with no sea, flat floor 0 m, one wall shedding its
    load: 10 steps of rivers alone, lake_fill_limit 5 m. Returns the change
    of the ground (relative to that moved), what was lost, the relief left
    on the old floor (m) and the mean rise of the floor (m)"""
    nx, ny, cs = 30, 12, 500.0
    n = nx * ny
    ix = np.arange(nx)[:, None]
    top = (np.maximum(400.0 - 40.0 * ix, 0.0) +
           1e-3 * ((7 * ix + 3 * np.arange(ny)[None, :]) % 11))
    z = top.ravel(order='F').astype(np.float64)
    z0 = z.copy()
    sed, nlay, rock = columns(n, 2, 2)
    sed[:, 0, :] = 100.0
    lost = 0.0
    change = np.zeros(n)
    sea = -1000.0
    for _ in range(10):
        f = ro.fill_surface(z, sea, 1, nx, ny)
        rcv = np.empty(n, np.int64)
        d = np.empty(n)
        g = np.empty(n)
        ro.receivers(f, z, sea, 1, nx, ny, cs, rcv, d, g)
        order = ro.stack(f, z, sea)
        q = ro.discharge(order, rcv, np.full(n, cs * cs), n)
        ts = np.zeros((n, 2), REAL)
        if law is None:
            e = np.zeros(n)
            rv.incise(order, rcv, d, g, q, f, z, sea, np.full(n, 1e-5),
                      0.5, 1.0, 1e4, 1, nx, ny, e)
            lost += rv.carry(order, rcv, d, g, f, z, sea, e, sed, nlay, rock,
                             cs * cs, True, 0.0, 0.0, 5.0, 1, nx, ny, ts,
                             np.zeros(n), np.zeros(n))
        else:
            out, _ = lw.transport(order, rcv, d, g, f, z, sea, q,
                                  np.full(n, 1e-5), 0.5, 1.0, lw.LAWS[law],
                                  1e-3, 1.5, 1.0, 1.0, 0.5, 1e4, sed, nlay,
                                  rock, cs * cs, True, 5.0, 1, nx, ny, ts,
                                  np.zeros(n), np.zeros(n), change)
            lost += out
        lost += float(ts.sum())
    floor = np.repeat((ix[:, 0] >= 14)[:, None], ny, 1).ravel(order='F')
    moved = np.abs(z - z0).sum()
    return (abs(z.sum() - z0.sum()) / moved, lost, np.ptp(z[floor]),
            (z - z0)[floor].mean())


def full_basin_run():
    """A whole run whose closed basin fills up: it must warn and go on.
    Returns whether it did"""
    import subprocess
    import tempfile
    nx, ny = 20, 8
    top = np.maximum(600.0 - 60.0 * np.arange(nx), -5.0)
    with tempfile.TemporaryDirectory() as d:
        with open(os.path.join(d, 'b.grid'), 'w') as fh:
            fh.write(f'NX = {nx}\nNY = {ny}\n'
                     'CELLSIDE = 1000\n'
                     'BATHYMETRY =\n')
            for _ in range(ny):
                fh.write(' '.join(f'{v:g}' for v in top) + '\n')
        toml = os.path.join(d, 'run.toml')
        with open(toml, 'w') as fh:
            fh.write(f'output = "{d}/result.gridb"\n'
                     '[grid]\ncellside = 1000\n'
                     f'[bathymetry]\nfile = "{d}/b.grid"\n'
                     '[sediments]\ndiameters = [0.1]\nbase_fractions = [1]\n'
                     '[time]\nstep_duration = 100\nstep_count = 5\n'
                     'sealevel = 0\n[landformDynamics]\nedge = "closed"\n'
                     '[landformDynamics.rivers]\nerodibility = 5e-6\n')
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        out = subprocess.run([sys.executable, '-m', 'sedarch', toml],
                             cwd=root, capture_output=True, text=True)
        return (out.returncode == 0 and
                'closed basin is full' in out.stdout + out.stderr)


def law_mass_balance(law):
    """Change of the ground (relative to that moved) of a law over 10
    steps on a closed grid with deposits, lakes and creep"""
    rng = np.random.default_rng(1)
    nx, ny, cs = 50, 40, 500.0
    n = nx * ny
    ix = np.arange(nx)[:, None]
    top = 300.0 - 12.0 * ix + rng.normal(0, 3, (nx, ny))
    z = top.ravel(order='F').astype(np.float64)
    sed, nlay, rock = columns(n, 3, 2)
    sed[:, 0, :] = 2.0
    before = z.sum()
    lost = 0.0
    change = np.zeros(n)
    for _ in range(10):
        f = ro.fill_surface(z, 0.0, 1, nx, ny)
        rcv = np.empty(n, np.int64)
        d = np.empty(n)
        g = np.empty(n)
        ro.receivers(f, z, 0.0, 1, nx, ny, cs, rcv, d, g)
        order = ro.stack(f, z, 0.0)
        q = ro.discharge(order, rcv, np.full(n, cs * cs), n)
        ts = np.zeros((n, 3), REAL)
        out, _ = lw.transport(order, rcv, d, g, f, z, 0.0, q,
                              np.full(n, 1e-3), 0.5, 1.0, lw.LAWS[law],
                              1e-6, 1.5, 1.0, 1.0, 0.5, 1e4, sed, nlay, rock,
                              cs * cs, True, 5.0, 1, nx, ny, ts,
                              np.zeros(n), np.zeros(n), change)
        lost += out
        h = z.copy()
        fresh = np.zeros((n, 3), REAL)
        lost += of.spread_down(h, ts, 0.0, 5, 0.4, 0.0, 1, nx, ny, cs,
                               fresh)[0] * cs * cs
        lost += of.diffuse_fresh(h, fresh, 0.0, 1e4, 10.0, 1, nx, ny,
                                 cs) * cs * cs
        of.lay_down(fresh, sed, nlay, z)
        cr.creep(z, sed, nlay, rock, 0.0, 10.0, 50.0, 10.0, 1, nx, ny, cs)
    moved = np.abs(z - top.ravel(order='F')).sum()
    return abs(z.sum() - before) / moved, lost


def active_layer():
    """Factors over 0, 1, 2 and 4 m of deposits, rock 0.2, deposits 3,
    active layer 2 m: 0.2, 1.6, 3, 3"""
    sed, nlay, rock = columns(4)
    sed[:, 0, 0] = [0.0, 1.0, 2.0, 4.0]
    out = np.zeros(4)
    lw.rock_factor(sed, nlay, np.full(4, 0.2), 3.0, 2.0, out)
    return np.abs(out - [0.2, 1.6, 3.0, 3.0]).max()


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
    for law in (None, 'linear_decline'):
        rel, lost, relief, rise = dry_basin(law)
        ok = rel < 1e-5 and lost == 0 and rise > 5 and relief < 1.0
        bad |= not ok
        print(f'closed basin without sea ({law or "detachment"}): change '
              f'{rel:.2e} of the ground moved, lost {lost:g}; floor raised '
              f'{rise:.1f} m, relief left on it {relief:.2f} m  '
              f'{"ok" if ok else "FAIL"}')
    ok = full_basin_run()
    bad |= not ok
    print(f'run whose closed basin fills up: warns and goes on  '
          f'{"ok" if ok else "FAIL"}')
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
    for case in LAW_CASES:
        with np.errstate(divide='ignore', invalid='ignore'):
            err = law_profile(*case)
        ok = err < 0.01
        bad |= not ok
        print(f'erosion law {case[0]}: max slope error {100 * err:.3f} %  '
              f'{"ok" if ok else "FAIL"}')
    for law in lw.LAWS:
        if law == 'detachment':
            continue
        rel, lost = law_mass_balance(law)
        ok = rel < 1e-5 and lost == 0
        bad |= not ok
        print(f'erosion law {law}, mass balance (closed grid): change '
              f'{rel:.2e} of the ground moved, lost {lost:g}  '
              f'{"ok" if ok else "FAIL"}')
    err = active_layer()
    ok = err < 1e-12
    bad |= not ok
    print(f'erodibility over the active layer: max error {err:.1e}  '
          f'{"ok" if ok else "FAIL"}')
    for sc in (0.0, 1.25):
        err = nonlinear_hillslope(sc)
        ok = err < 0.005
        bad |= not ok
        print(f'{"non-linear creep, Sc " + str(sc) if sc else "linear creep"}'
              f': steady hillslope, max slope error {100 * err:.3f} %  '
              f'{"ok" if ok else "FAIL"}')
    want = {30.0: (30.0, 35), 25.0: (25.0, 35), 20.0: (0.0, 2)}
    for load, (pl0, col) in want.items():
        pl, gone, laid, c0, c1 = hyperpycnal(load)
        ok = (abs(pl - pl0) < 1e-9 and gone == 0 and
              abs(laid - load) < 1e-5 and c0 == col)
        bad |= not ok
        print(f'hyperpycnal flow, {load * 1.6:g} kg/m3 (plunging at 40): '
              f'plunged {pl:g} of {load:g} m, laid from {c0} to {c1} km, '
              f'lost {gone:g}  {"ok" if ok else "FAIL"}')
    pl, gone, laid, c0, c1 = hyperpycnal(30.0, shelf=0.0)
    ok = c0 == c1 == 35 and gone == 0 and abs(laid - 30) < 1e-5
    bad |= not ok
    print(f'hyperpycnal flow across a flat shelf: laid at {c0} km (the foot '
          f'of the slope, 35 km)  {"ok" if ok else "FAIL"}')
    pl, gone, laid, c0, c1 = hyperpycnal(30.0, bypass=0.0)
    ok = c0 == c1 == 59 and gone == 0 and abs(laid - 30) < 1e-5
    bad |= not ok
    print(f'hyperpycnal flow, bypass slope 0: laid at {c0} km (the lowest '
          f'point, 59 km)  {"ok" if ok else "FAIL"}')
    rel, lost = slope_mass_balance()
    ok = rel < 1e-5 and lost == 0
    bad |= not ok
    print(f'non-linear creep and hyperpycnal flows, mass balance (closed '
          f'grid): change {rel:.2e} of the ground moved, lost {lost:g}  '
          f'{"ok" if ok else "FAIL"}')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
