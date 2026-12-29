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
"""Benchmarks of growth in place and uplift (processes/in_place_growth.py
and uplift.py; stage 6, the tests of section 6 of its specification).

  python3 validation/growth_benchmarks.py [--no-numba] [--only N,N]

 1. Constant sea, 5 m/ka ("tropical", eq. 1), steps of 1, 2, 5 and 10 ka
    over 100 ka: the surface never above the sea.
 2. Five cases of rising, falling and steady sea against 400 000 small
    steps (midpoint rule on eq. 2 with the same law of depth): 1e-4 m.
 3. Time to grow from 60 to 30 m depth by eq. 1 (quadrature of dw / G):
    the depth reached within 0.01 m of 30 m.
 4. Drowning depth (eq. 3) at a rise of 0.3, 0.6 and 0.9 G_m: 0.01 m.
 5. The same run in 1, 10 and 100 steps, no time curve: 1e-4 m.
 6. The same with a time curve, against 400 000 small steps: 0.01 m (and
    with the 10 % rule or the step doubling alone, for the record).
 7. The groups add up to the rise of the surface: to rounding.
 8. Mud spread on 50, 100 and 200 m cells, T 1000 m from the centre of a
    disc source: within 5 % of their mean.
 9. Total of T equals total of R: 1e-6.
10. Mud from a straight coast into water of constant depth: T falls as
    e^(-x/L), L = sqrt(D h / w_s), within 2 %.
11. Uplift with a pulse that starts inside a step: exact.
12. Uplift with [structure] sub-steps: the same total as one step.
13. Supply use: constant rate x map grows rate x time x map exactly.
14. A negative factor or map value, and the light keys, as errors.
15. Restart inside a run (example 08): the same bytes.
16. One step of example 48 with and without numba.
17. Numerical choices halved and doubled (TIME_SHARE, DOUBLING_TOLERANCE,
    TABLE_SPACING, CG_TOLERANCE): the tests above still within their
    limits.
18. Two groups held at sea level share the rise (Filippov): exact.
19. bed_speed_curve: the speed of the waves at the bed against linear wave
    theory; growth over a flat bed in the waves, none in the shelter of a
    wall, and growth where the bed is steeper than bed_speed_slope, for the
    waves of both rules; wrong input as errors; restart: the same bytes;
    without the curve no map of it.

--only takes the numbers the run prints (one per group of tests).
"""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)
if '--no-numba' in sys.argv:
    sys.modules['numba'] = None  # import numba then fails

from sedarch.config import GrowthGroup, TectonicsGroup  # noqa: E402
from sedarch.core.curves import Curve  # noqa: E402
from sedarch.errors import InputError  # noqa: E402
from sedarch.processes import in_place_growth as ipg  # noqa: E402
from sedarch.processes import uplift as up  # noqa: E402

failures = 0


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok  " if ok else "FAIL"}   {text}')


def note(text):
    print(f'  note   {text}')


# ---------------------------------------------------------------------------
# Helpers

def group(factor, law='light', ratio=10.0, k=0.08, level=None, time_curve=None,
          mp=None, sed=1):
    g = GrowthGroup()
    g.factor = factor
    g.sed_id = sed
    if law == 'light':
        g.surface_light, g.saturating_light, g.light_extinction = \
            ratio * 100.0, 100.0, k
    elif law == 'level':
        g.level_curve = Curve.from_points(level)
    if time_curve is not None:
        g.time_curve = Curve.from_points(time_curve)
    g.map = mp
    return g


def laws_of(groups, **kw):
    return [ipg.group_law(g, False, **kw) for g in groups]


def run_cells(z0, sea, groups, begin, end, steps=1, share=ipg.TIME_SHARE,
              laws=None, tolerance=ipg.DOUBLING_TOLERANCE):
    """Grow a row of cells; returns (surface, thickness of each group)"""
    z = np.asarray(z0, np.float64).reshape(-1, 1).copy()
    laws = laws or laws_of(groups)
    total = np.zeros((len(groups),) + z.shape)
    edges = np.linspace(begin, end, steps + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        c = ipg.coefficients(groups, z.shape, np.zeros(0), np.zeros(0),
                             [None] * len(groups))
        g, _, _ = ipg.grow(z, a, b, sea, groups, c, laws, share, tolerance)
        total += g
        z += g.sum(axis=0)
    return z[:, 0], total[:, :, 0]


def brute(z0, sea, groups, begin, end, n=400000):
    """Eq. 2 with n small steps (midpoint rule) and the same laws of depth;
    a law with no growth above sea level never takes the surface above it"""
    laws = laws_of(groups)
    z = np.asarray(z0, np.float64).copy()
    dt = (end - begin) / n
    fac = [float(g.factor) * (np.asarray(g.map, float).ravel()
                              if g.map is not None else 1.0) for g in groups]
    stops = [lw.points.size and lw.shallow[0] == 0 for lw in laws]

    def rate(t, zz):
        s = float(sea.evaluate(t)) if len(sea) else 0.0
        w = s - zz
        out = np.zeros_like(zz)
        for g, lw, f in zip(groups, laws, fac):
            ft = float(g.time_curve.evaluate(t)) if len(g.time_curve) else 1.0
            gv = lw.sides(w)[1] if lw.points.size else np.full(w.shape,
                                                               lw.flat)
            if lw.points.size:
                gv = np.where(w < lw.points[0], lw.shallow[0], gv)
            out += f * ft * gv
        return out, s

    for i in range(n):
        t = begin + i * dt
        k1, s0 = rate(t, z)
        zm = z + 0.5 * dt * k1
        k2, sm = rate(t + 0.5 * dt, zm)
        old = z
        z = z + dt * k2
        s1 = float(sea.evaluate(t + dt)) if len(sea) else 0.0
        if any(stops):
            z = np.where((old <= s0 + 1e-12) & (z > s1), np.maximum(old, s1),
                         z)
    return z


# 1 -------------------------------------------------------------------------

def constant_sea():
    sea = Curve([0], [0])
    z0 = -np.linspace(0, 60, 121)
    g = GrowthGroup()
    g.factor, g.sed_id, g.factory = 5.0, 1, 'tropical'
    for dt in (1, 2, 5, 10):
        z, _ = run_cells(z0, sea, [g], 0.0, 100.0, steps=int(100 / dt))
        check(z.max() <= 1e-12, f'steps of {dt} ka: highest point '
              f'{z.max():+.2e} m (sea at 0), deepest start now at '
              f'{z[-1]:.2f} m')


# 2 -------------------------------------------------------------------------

LEVEL_08 = [(-80, 0), (-50, 0.05), (-30, 0.2), (-15, 0.6), (-8, 1), (-2, 1),
            (0, 0)]


def cases():
    return [
        ('steady sea, 5 m/ka', Curve([0], [0]), [group(5.0)],
         -np.array([0.5, 5, 20, 45]), 0.0, 10.0),
        ('rise 3 m/ka, 10 m/ka', Curve([0, 10], [0, 30]), [group(10.0)],
         -np.array([0.5, 15, 25, 40]), 0.0, 10.0),
        ('rise 8 m/ka near drowning', Curve([0, 10], [0, 80]),
         [group(10.0)], -np.array([20, 26, 27.0, 29]), 0.0, 10.0),
        ('fall 2 m/ka', Curve([0, 10], [0, -20]), [group(5.0)],
         -np.array([0.2, 5, 12, 30]), 0.0, 10.0),
        ('rise, fall, rise; light + level curve', Curve(
            [0, 3, 6, 10], [0, 10, 4, 12]),
         [group(6.0), group(1.5, 'level', level=LEVEL_08, sed=2)],
         -np.array([1, 8, 20, 40]), 0.0, 10.0),
    ]


def five_cases():
    worst = 0.0
    for name, sea, groups, z0, a, b in cases():
        z, _ = run_cells(z0, sea, groups, a, b)
        ref = brute(z0, sea, groups, a, b)
        err = float(np.abs(z - ref).max())
        worst = max(worst, err)
        check(err <= 1e-4, f'{name}: end {np.round(z, 4).tolist()} m, '
              f'against small steps within {err:.1e} m')
    return worst


# 3 -------------------------------------------------------------------------

def quadrature(spacing=ipg.TABLE_SPACING, quiet=False):
    gm = 10.0
    w = np.linspace(30.0, 60.0, 300001)
    f = 1.0 / (gm * np.tanh(10.0 * np.exp(-0.08 * w)))
    tstar = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(w)))
    g = group(gm)
    z, _ = run_cells([-60.0], Curve([0], [0]), [g], 0.0, tstar,
                     laws=laws_of([g], spacing=spacing))
    err = abs(-z[0] - 30.0)
    if not quiet:
        check(err <= 0.01, f'60 to 30 m in {tstar:.4f} ka (quadrature of '
              f'eq. 1): reached {-z[0]:.4f} m, {err:.4f} m off')
    return err


# 4 -------------------------------------------------------------------------

def drowning(spacing=ipg.TABLE_SPACING, quiet=False):
    gm = 10.0
    worst = 0.0
    for share in (0.3, 0.6, 0.9):
        r = share * gm
        wd = math.log(10.0 / math.atanh(share)) / 0.08  # eq. 3
        w0 = wd + np.linspace(-0.2, 0.2, 2001)
        g = group(gm)
        sea = Curve([0, 100], [0, 100 * r])
        z, _ = run_cells(-w0, sea, [g], 0.0, 30.0,
                         laws=laws_of([g], spacing=spacing))
        end_depth = float(sea.evaluate(30.0)) - z
        up_ = end_depth < w0
        model = float(w0[up_].max()) if up_.any() else float('nan')
        err = abs(model - wd)
        worst = max(worst, err)
        if not quiet:
            check(err <= 0.01, f'rise {share:g} G_m: keeps up from '
                  f'{model:.3f} m, eq. 3 gives {wd:.3f} m')
    return worst


# 5, 6 ----------------------------------------------------------------------

SEA_5 = Curve([0, 4, 7, 12, 20], [0, 12, 9, 25, 40])


def steps_alone():
    groups = [group(8.0), group(1.5, 'level', level=LEVEL_08, sed=2)]
    z0 = -np.array([2.0, 10, 25, 50])
    out = [run_cells(z0, SEA_5, groups, 0.0, 20.0, steps=n)[0]
           for n in (1, 10, 100)]
    d = max(float(np.abs(out[0] - o).max()) for o in out[1:])
    check(d <= 1e-4, f'1, 10 and 100 steps: {np.round(out[0], 5).tolist()} '
          f'm, most difference {d:.1e} m')


TIME_CURVES = {
    'steep': [(0, 0.2), (8, 1.0), (14, 0.3), (20, 0.6)],
    'gentle': [(0, 0.6), (10, 1.0), (20, 0.6)],
}


def with_time_curve(share=ipg.TIME_SHARE, quiet=False, ref=None,
                    tolerance=ipg.DOUBLING_TOLERANCE):
    z0 = -np.array([2.0, 10, 25, 50])
    ref = ref or {}
    worst = 0.0
    for name, tc in TIME_CURVES.items():
        groups = [group(8.0, time_curve=tc),
                  group(1.5, 'level', level=LEVEL_08, sed=2)]
        if name not in ref:
            ref[name] = brute(z0, SEA_5, groups, 0.0, 20.0)
        for n in (1, 10, 100):
            z, _ = run_cells(z0, SEA_5, groups, 0.0, 20.0, steps=n,
                             share=share, tolerance=tolerance)
            err = float(np.abs(z - ref[name]).max())
            worst = max(worst, err)
            if not quiet:
                check(err <= 0.01, f'{name} time curve {tc}, {n} step(s): '
                      f'within {err:.4f} m of small steps')
        if not quiet:
            for what, sh, tl in (('10 % rule and step doubling',
                                  ipg.TIME_SHARE, ipg.DOUBLING_TOLERANCE),
                                 ('10 % rule alone', ipg.TIME_SHARE, 0.0),
                                 ('step doubling alone', 0.0,
                                  ipg.DOUBLING_TOLERANCE),
                                 ('neither', 0.0, 0.0)):
                zz = z0.reshape(-1, 1).astype(np.float64)
                lw = laws_of(groups)
                c = ipg.coefficients(groups, zz.shape, np.zeros(0),
                                     np.zeros(0), [None] * len(groups))
                t0 = time.perf_counter()
                for _ in range(20):
                    g, npc, _ = ipg.grow(zz, 0.0, 20.0, SEA_5, groups, c, lw,
                                         sh, tl)
                ms = (time.perf_counter() - t0) / 20 * 1000
                off = float(np.abs(zz[:, 0] + g.sum(axis=0)[:, 0] -
                                   ref[name]).max())
                note(f'{name}, {what}, one step: {off:.4f} m off, '
                     f'{npc} pieces, {ms:.1f} ms')
    return worst, ref


# 7 -------------------------------------------------------------------------

def add_up():
    groups = [group(6.0), group(1.5, 'level', level=LEVEL_08, sed=2),
              group(0.7, 'none', sed=3)]
    z0 = -np.linspace(-2, 60, 63)
    z, parts = run_cells(z0, SEA_5, groups, 0.0, 20.0, steps=3)
    d = float(np.abs(parts.sum(axis=0) - (z - z0)).max())
    check(d <= 1e-11, f'three groups, 63 cells: parts and rise differ by '
          f'{d:.1e} m at most')


# 8, 9, 10 ------------------------------------------------------------------

D, H, WS = 0.3, 10.0, 1e-4  # m2/s, m, m/s (section 8 of the specification)


def disc(cell, tol=ipg.CG_TOLERANCE):
    """A square of 20 km centred on a disc source of 800 m radius, R = 1 as
    the share of each cell inside the disc (sub-sampled 10 x 10, so the
    source area is the same on every grid; a stepped disc of whole cells
    makes the test depend on the cell, not the solver), every cell wet,
    L = 250 m set by clarity_distance, no flux at the edge. T itself along
    the centre row at 1000 m"""
    size = 20000.0
    n = int(round(size / cell)) + 1
    x = np.arange(n) * cell - size / 2
    xx, yy = np.meshgrid(x, x, indexing='ij')
    off = (np.arange(10) + 0.5) / 10 - 0.5
    rate = sum((np.hypot(xx + a * cell, yy + b * cell) <= DISC_A)
               for a in off for b in off) / 100.0
    t, it = ipg.spread_mud(rate, np.full(xx.shape, H), cell, DISC_L, tol=tol)
    i0 = n // 2
    v = float(np.interp(DISC_R, x[i0:], t[i0:, i0]))
    return v, float(t.sum()), float(rate.sum()), it


def _disc_exact(a, r, L):
    """T(r) outside a disc of radius a with R = 1 inside, for the continuous
    equation L^2 lap T - T + R = 0: (a/L) I1(a/L) K0(r/L), by power series
    and the integral K0(z) = int_0^inf exp(-z cosh s) ds (no SciPy)"""
    x = a / L
    i1 = sum((x / 2) ** (2 * k + 1) / (math.factorial(k) *
             math.factorial(k + 1)) for k in range(40))
    s = np.linspace(0.0, 20.0, 200001)
    f = np.exp(-(r / L) * np.cosh(s))
    k0 = float((f[:-1] + f[1:]).sum() * 0.5 * (s[1] - s[0]))
    return x * i1 * k0


DISC_L, DISC_A, DISC_R = 250.0, 800.0, 1000.0  # m (checker's setup)


def mud_grids(tol=ipg.CG_TOLERANCE, quiet=False):
    vals, sums = [], []
    for cell in (50.0, 100.0, 200.0):
        v, st, sr, it = disc(cell, tol)
        vals.append(v)
        sums.append(abs(st - sr) / sr)
    vals = np.array(vals)
    dev = float(np.max(np.abs(vals / vals.mean() - 1)))
    ex = _disc_exact(DISC_A, DISC_R, DISC_L)
    off = float(np.max(np.abs(vals / ex - 1)))
    if quiet:
        return max(dev, off), max(sums), list(vals)
    shown = ", ".join(f"{v:.4f}" for v in vals)
    check(off <= 0.05, f'L = {DISC_L:.0f} m (clarity_distance), disc of '
          f'{DISC_A:.0f} m: T at {DISC_R:.0f} m on 50, 100 and 200 m cells: '
          f'{shown}; the exact continuous solution (a/L) I1(a/L) K0(r/L) '
          f'is {ex:.4f}, all within {100 * off:.1f} % of it')
    check(dev <= 0.05, f'the three within {100 * dev:.1f} % of their mean')
    check(max(sums) <= 1e-6, f'sums of T and R differ by '
          f'{max(sums):.1e} of R at most')
    return dev, max(sums)


def coast():
    cell = 10.0
    nx, ny = 401, 3
    depth = np.full((nx, ny), H)
    depth[0] = -1.0  # land
    rate = np.zeros((nx, ny))
    rate[1] = 1.0
    t, _ = ipg.spread_mud(rate, depth, cell, None, D, WS)
    L = math.sqrt(D * H / WS)
    x = (np.arange(nx) - 1) * cell
    sel = (x >= L) & (x <= 6 * L)
    slope = np.polyfit(x[sel], np.log(t[sel, 1]), 1)[0]
    fit = -1.0 / slope
    check(abs(fit / L - 1) <= 0.02, f'decay length {fit:.1f} m against L = '
          f'sqrt(D h / w_s) = {L:.1f} m ({100 * (fit / L - 1):+.2f} %)')
    t2, _ = ipg.spread_mud(rate, depth, cell, 120.0)
    fit2 = -1.0 / np.polyfit(x[sel], np.log(t2[sel, 1]), 1)[0]
    check(abs(fit2 / 120 - 1) <= 0.02, f'clarity_distance 120 m: decay '
          f'length {fit2:.1f} m')
    t0, _ = ipg.spread_mud(rate, depth, cell, 0.0)
    check(np.array_equal(t0, np.where(depth > 0, rate, 0)),
          'clarity_distance 0: T = R, no spreading')


# 11, 12 --------------------------------------------------------------------

def uplift_pulse():
    g = TectonicsGroup()
    g.factor = -0.5
    g.map = np.array([[1.0, 2.0]])
    g.time_curve = Curve([0, 3.3, 3.3, 6.0, 8.5, 20], [0, 0, 1, 1, 0.4, 0.4])
    # exact: 0 to 3.3: 0; 3.3 to 6: 2.7; 6 to 8.5: 2.5 x 0.7; 8.5 to 10: 0.6
    exact = -0.5 * (2.7 + 2.5 * 0.7 + 1.5 * 0.4)
    t = np.zeros((1, 2), np.float32)
    up.add_uplift(t, 0.0, 10.0, [g])
    err = float(np.abs(t[0] - exact * np.array([1, 2])).max())
    check(err <= 1e-6 * abs(exact), f'pulse from 3.3 ka in a step of 10 ka: '
          f'{t[0].tolist()} m against {exact:.4f} x map, error {err:.1e}')
    one = up.uplift((1, 2), 0.0, 10.0, [g])
    sub = sum(up.uplift((1, 2), a, b, [g]) for a, b in
              zip(np.linspace(0, 10, 8)[:-1], np.linspace(0, 10, 8)[1:]))
    d = float(np.abs(one - sub).max())
    check(d <= 1e-12, f'7 sub-steps against one step: {d:.1e} m')


# 13, 14 --------------------------------------------------------------------

def supply():
    rng = np.random.default_rng(3)
    mp = rng.uniform(0, 2, (1, 9))
    g = group(0.7, 'none', mp=mp.T)
    z0 = np.linspace(-20, 20, 9)
    z, _ = run_cells(z0, Curve([0, 3], [0, 4]), [g], 0.0, 3.0)
    want = 0.7 * 3.0 * mp[0]
    err = float(np.abs((z - z0) - want).max())
    check(err <= 1e-12, f'rate x time x map at any height, within {err:.1e} '
          'm')


def errors():
    bad = []
    for what, g in (('factor -1', group(-1.0)),
                    ('map value -0.1', group(1.0, mp=np.array([[1, -0.1]])))):
        try:
            ipg.check_groups([g], (1, 2))
            bad.append(what)
        except InputError:
            pass
    check(not bad, 'negative factor and map value refused' +
          (f'; accepted: {bad}' if bad else ''))
    from sedarch.config import read_run
    base = ('output = "{o}"\n[grid]\ncellside = 100\n[bathymetry]\n'
            'values = [[-5, -10], [-6, -12]]\n[sediments]\ndiameters = '
            '[1, 0.1]\nbase_fractions = [0.5, 0.5]\n[time]\nstart = 0\n'
            'step_duration = 1\nstep_count = 1\n')
    tries = [
        ('surface_light = 2000\nlight_extinction = 0.1\n', 'give both'),
        ('surface_light = 2000\nsaturating_light = 200\n', 'need'),
        ('light_extinction = 0.1\n', 'needs surface_light'),
        ('surface_light = 2000\nsaturating_light = 200\nlight_extinction '
         '= 0.1\nlevel_curve = [[-10, 1]]\n', 'not both'),
        ('clarity_distance = -1\n', '0 (no spreading)'),
        ('mud_mixing = 0\n', 'above 0'),
        ('mud_mixing = 0.3\nclarity_distance = 100\n', 'not both'),
    ]
    with tempfile.TemporaryDirectory() as d:
        for more, want in tries:
            p = os.path.join(d, 'r.toml')
            with open(p, 'w') as f:
                f.write(base.format(o=os.path.join(d, 'r.gridb')) +
                        '[[growth]]\nfactor = 1\nsed_id = 1\n' + more)
            msg = ''
            try:
                read_run(p)
            except InputError as e:
                msg = str(e)
            check(want in msg, f'{more.strip()!r}: ' + (msg.split(': ', 1)[-1]
                                                       or 'accepted'))
        p = os.path.join(d, 'r.toml')
        with open(p, 'w') as f:
            f.write(base.format(o=os.path.join(d, 'r.gridb')) +
                    '[[growth]]\nfactor = 1\nsed_id = 1\nsurface_light = '
                    '2000\nsaturating_light = 200\nlight_extinction = 0.1\n'
                    'clarity_distance = 150\n[[growth]]\nfactor = 1\n'
                    'sed_id = 2\nfactory = "tropical"\n')
        cfg = read_run(p)
        lw = ipg.group_law(cfg.growth[1], False)
        ok = cfg.growth_clarity_distance == 150 and \
            abs(lw.deep[0] - math.tanh(10.0)) < 1e-12 and lw.shallow[0] == 0
        check(ok, 'light keys read; "tropical" is eq. 1 with I0/Ik = 10, '
              'k = 0.08 (G(0+) = tanh 10, none above sea level)')
        two = ('[[growth]]\nfactor = 1\nsed_id = 1\nmud_mixing = {0}\n'
               '[[growth]]\nfactor = 1\nsed_id = 2\nmud_mixing = {1}\n')
        for x, y, want in ((0.3, 0.3, ''), (0.3, 0.5, 'gives another')):
            with open(p, 'w') as f:
                f.write(base.format(o=os.path.join(d, 'r.gridb')) +
                        two.format(x, y))
            msg = ''
            try:
                read_run(p)
            except InputError as e:
                msg = str(e)
            check((want in msg) if want else not msg,
                  f'mud_mixing {x} and {y} in two groups: ' +
                  (msg.split(': ', 1)[-1] if msg else 'accepted'))
    bad = []
    for k in ('level_curve', 'time_curve', 'energy_curve', 'clarity_curve',
              'bed_speed_curve'):
        g = group(1.0, 'none')
        setattr(g, k, Curve.from_points([(-10, 1), (10, -0.2)]))
        try:
            ipg.check_groups([g], (1, 2))
            bad.append(k)
        except InputError:
            pass
    check(not bad, 'a value below 0 in a level, time, energy, clarity or '
          'bed-speed curve refused' + (f'; accepted: {bad}' if bad else ''))


def held_jump():
    """Filippov sharing on two groups held at a jump: A grows a = 5 m/ka
    below sea level and nothing above it (light law, I0/Ik = 1e3 so
    tanh = 1); B grows b = 1 m/ka at any height. The sea rises at sigma;
    for b <= sigma <= a + b the surface stays at sea level, B lays down
    b t and A the rest, (sigma - b) t"""
    a, b, span = 5.0, 1.0, 10.0
    for sigma in (1.5, 3.0, 5.5):
        groups = [group(a, 'light', ratio=1e3, k=0.08),
                  group(b, 'level', level=[(-100, 1), (100, 1)], sed=2)]
        sea = Curve([0, span], [0, sigma * span])
        z, parts = run_cells([0.0], sea, groups, 0.0, span)
        want = np.array([(sigma - b) * span, b * span])
        err = max(float(np.abs(parts[:, 0] - want).max()),
                  abs(z[0] - sigma * span))
        check(err <= 1e-9, f'sea rising {sigma} m/ka: A {parts[0, 0]:.6f} m '
              f'and B {parts[1, 0]:.6f} m against {want[0]:g} and '
              f'{want[1]:g}; surface at sea level within {err:.1e} m')


# 15, 16 --------------------------------------------------------------------

def example(name, steps, more=(), numba=True, out=None, extra=''):
    """Run an example with its output in a scratch folder; returns (code,
    log, result path, seconds)"""
    folder = os.path.join(ROOT, 'examples')
    full = next(x for x in sorted(os.listdir(folder))
                if x.startswith(name + '_'))
    d = out or tempfile.mkdtemp(prefix='growth_')
    path = os.path.join(d, f'{name}.gridb')
    with open(os.path.join(ROOT, 'examples', full, 'run.toml')) as f:
        text = f.read()
    run = os.path.join(d, f'{name}.toml')
    with open(run, 'w') as f:
        f.write(text + '\n' + extra)
    sets = ['--set', f'output="{path}"']
    if steps:
        sets += ['--set', f'time.step_count={steps}']
    code = ('import sys\n' + ("sys.modules['numba'] = None\n"
                              if not numba else '') +
            f'sys.path.insert(0, {ROOT!r})\n'
            'from sedarch.cli import main\n'
            f'sys.exit(main({sets + list(more) + [run]!r}))\n')
    t0 = time.time()
    r = subprocess.run([sys.executable, '-c', code], cwd=ROOT,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr, path, time.time() - t0


def surface(path):
    from sedarch.io.result_file import read_result
    return np.asarray(read_result(path).layers[-1].surface, float)


def restart():
    d = tempfile.mkdtemp(prefix='growth_')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    code, log, path, _ = example('08', 4, extra=more, out=d)
    if code:
        check(False, log[-500:])
        return
    with open(path, 'rb') as f:
        whole = f.read()
    ck = os.path.join(d, '08_2.ckpt')
    if not os.path.exists(ck):
        check(False, 'no checkpoint ' + ' '.join(os.listdir(d)))
        return
    code, log, path, _ = example('08', 4, more=['--restart', ck], extra=more,
                                 out=d)
    with open(path, 'rb') as f:
        again = f.read()
    check(code == 0 and whole == again and len(whole) > 0,
          'example 08, restart after step 2 of 4: the same bytes' +
          ('' if code == 0 else ': ' + log[-300:]))


def with_and_without_numba():
    a = example('48', 1)
    b = example('48', 1, numba=False)
    if a[0] or b[0]:
        check(False, (a[1] if a[0] else b[1])[-500:])
        return
    dz = np.abs(surface(a[2]) - surface(b[2]))
    check(dz.max() <= 1e-3, f'example 48, one step: most difference '
          f'{dz.max():.2e} m ({a[3]:.0f} s with, {b[3]:.0f} s without)')


# 17 ------------------------------------------------------------------------

def numerical_choices():
    for x in (0.5, 2.0):
        sp = ipg.TABLE_SPACING * x
        e3 = quadrature(sp, quiet=True)
        e4 = drowning(sp, quiet=True)
        check(e3 <= 0.01 and e4 <= 0.01, f'table spacing {sp:g} m: 60 to '
              f'30 m off by {e3:.4f} m, drowning depths by {e4:.4f} m')
    _, ref = with_time_curve(quiet=True)
    for x in (0.5, 2.0):
        sh = ipg.TIME_SHARE * x
        e6, _ = with_time_curve(sh, quiet=True, ref=ref)
        check(e6 <= 0.01, f'time-curve rule {100 * sh:g} %: within '
              f'{e6:.4f} m of small steps')
    for x in (0.5, 2.0):
        tl = ipg.DOUBLING_TOLERANCE * x
        e6, _ = with_time_curve(quiet=True, ref=ref, tolerance=tl)
        check(e6 <= 0.01, f'step-doubling tolerance {tl:g} m: within '
              f'{e6:.4f} m of small steps')
    _, _, base = mud_grids(quiet=True)
    for x in (0.5, 2.0):
        tol = ipg.CG_TOLERANCE * x
        _, tot, vals = mud_grids(tol, quiet=True)
        mv = float(np.max(np.abs(np.array(vals) / np.array(base) - 1)))
        check(mv <= 1e-4 and tot <= 1e-6, f'CG tolerance {tol:g}: T at 1000 '
              f'm moves by {mv:.1e} of itself, totals {tot:.1e}')


# 19 ------------------------------------------------------------------------

def orbital():
    """Speed at the bed of a flat floor against linear wave theory, for a
    wave of significant height Hs: pi Hs / (T sinh(k d)), with the shoaling
    from deep water sqrt(cg0 / cg), and no loss"""
    from sedarch.processes import wave_fronts as wf
    from sedarch.processes.wave_power import spend_power
    hs, period, d = 1.5, 6.0, 10.0
    omega = 2.0 * math.pi / period
    lo, hi = 1e-9, 10.0                  # by bisection of the dispersion law
    for _ in range(200):
        k = 0.5 * (lo + hi)
        lo, hi = (k, hi) if 9.81 * k * math.tanh(k * d) < omega ** 2 else \
            (lo, k)
    cg = 0.5 * (1.0 + 2.0 * k * d / math.sinh(2.0 * k * d)) * omega / k
    want = math.pi * hs * math.sqrt(9.81 / (2.0 * omega) / cg) / (
        period * math.sinh(k * d))
    top = np.full((6, 4), -d)            # cells of 1 m: almost no friction
    for name, u in (
            ('shoreface', wf.wave_front_source(
                top, 1.0, 0.0, 90.0, hs / math.sqrt(2.0), period,
                miche=0.0)['ubot']),
            ('average', spend_power(top, 1.0, 0.0, 90.0, hs, period,
                                    1e-3)['ub'])):
        u = math.sqrt(2.0) * u[3, 1]
        check(abs(u - want) <= 1e-5, f'{name}: speed at the bed {u:.6f} m/s '
              f'against {want:.6f}')


def bed_speed_run(folder, name, rule, curve, amplitude=0.75, more='',
                  wave=True, steps=2, extra=()):
    """20 x 4 cells of 10 m, 20 m of water, a wall in the cells 8 and 9,
    waves from the east; returns (code, log, path)"""
    z = [[5.0 if i in (8, 9) else -20.0 for i in range(20)]] * 4
    path = os.path.join(folder, name + '.gridb')
    text = (f'output = "{path}"\n[grid]\ncellside = 10\n[bathymetry]\n'
            f'values = {z}\n[sediments]\ndiameters = [1]\nbase_fractions = '
            f'[1]\n[time]\nstart = 0\nstep_duration = 1\nstep_count = '
            f'{steps}\n[wave_fronts]\ntransport = "{rule}"\n')
    if wave:
        text += ('[[wave]]\nfactor = 1\nsed_factor = 0\nsources = [[90, '
                 f'{amplitude!r}, 6]]\n')
    text += ('[[growth]]\nfactor = 1\nsed_id = 1\n' +
             (f'bed_speed_curve = {curve}\n' if curve else '') + more)
    run = os.path.join(folder, name + '.toml')
    with open(run, 'w') as f:
        f.write(text)
    r = subprocess.run([sys.executable, '-m', 'sedarch', *extra, run],
                       cwd=ROOT, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr, path


def bed_speed_growth():
    from sedarch.io.records import read_records
    orbital()
    curve = [[0.05, 0], [0.05, 1]]       # a step; the waves give 0.2 m/s
    start = np.array([[5.0 if i in (8, 9) else -20.0] * 4 for i in range(20)])
    with tempfile.TemporaryDirectory() as d:
        for rule in ('average', 'shoreface'):
            for steep in (False, True):
                code, log, path = bed_speed_run(
                    d, rule, rule, curve,
                    more='bed_speed_slope = 30\n' if steep else '')
                if code:
                    check(False, log[-300:])
                    continue
                rise = surface(path) - start
                want = np.zeros(20)
                want[10:] = 2.0          # 1 m/ka for 2 ka, in the waves
                if steep:                # next to the wall, on both its
                    want[7] = 2.0        # sides, the bed is steeper; so is
                    want[8:10] = 2.0     # the wall itself
                check(abs(rise - want[:, None]).max() <= 1e-5,
                      f'{rule}' + (', not where steeper than 30 degrees'
                                   if steep else '') +
                      f': grown {rise[10:].min():.6f} m in the waves, '
                      f'{rise[:7].max():g} m in the shelter of a wall, '
                      f'{rise[7].max():.6f} m at the foot of its lee side')
        code, log, path = bed_speed_run(d, 'none', 'shoreface', '')
        keys = {r.keyword for r in read_records(path)} if code == 0 else set()
        check(code == 0 and 'WAVE_HEIGHT' in keys and
              'WAVE_BED_SPEED' not in keys,
              'without the curve no WAVE_BED_SPEED is written')
        rules = ('[[fuzzy_set]]\nname = "a"\nvariable = "water_depth"\n'
                 'points = [[0, 1], [1, 1]]\n[[fuzzy_set]]\nname = "b"\n'
                 'variable = "growth"\npoints = [[0, 0], [1, 1]]\n'
                 '[[fuzzy_rule]]\nwhen = ["a"]\nthen = "b"\n')
        for what, c, wave, more, want in (
                ('no [[wave]]', curve, False, '', 'needs [[wave]]'),
                ('a value below 0', [[0, -1], [1, 1]], True, '',
                 'value below 0'),
                ('a slope without the curve', '', True,
                 'bed_speed_slope = 30\n', 'needs bed_speed_curve'),
                ('a slope of 90 degrees', curve, True,
                 'bed_speed_slope = 90\n', 'below 90'),
                ('with fuzzy rules', curve, True, rules,
                 'remove level_curve')):
            code, log, _ = bed_speed_run(d, 'bad', 'shoreface', c, wave=wave,
                                         more=more)
            check(code != 0 and want in log,
                  f'{what}: ' + log.strip().splitlines()[-1][-90:])
        for rule in ('average', 'shoreface'):
            more = ('bed_speed_slope = 30\n[checkpoint]\nevery = 2\n'
                    'keep = "all"\n')
            name = 'again_' + rule
            code, log, path = bed_speed_run(d, name, rule, curve, more=more,
                                            steps=4)
            whole = open(path, 'rb').read() if code == 0 else b''
            code, log, path = bed_speed_run(
                d, name, rule, curve, more=more, steps=4,
                extra=('--restart', os.path.join(d, name + '_2.ckpt')))
            with open(path, 'rb') as f:
                again = f.read()
            check(code == 0 and len(whole) > 0 and whole == again,
                  f'{rule}, restart after step 2 of 4: the same bytes' +
                  ('' if code == 0 else ': ' + log[-300:]))


TESTS = [
    ('Constant sea', constant_sea), ('Five cases', five_cases),
    ('60 to 30 m', quadrature), ('Drowning depth', drowning),
    ('Steps, no time curve', steps_alone),
    ('Steps, time curve', lambda: with_time_curve()),
    ('Groups add up', add_up), ('Mud on three grids and totals', mud_grids),
    ('Mud from a coast', coast), ('Uplift', uplift_pulse),
    ('Supply', supply), ('Errors', errors), ('Restart', restart),
    ('With and without numba', with_and_without_numba),
    ('Numerical choices', numerical_choices),
    ('Two groups held at a jump (Filippov)', held_jump),
    ('Growth by the speed of the waves at the bed', bed_speed_growth),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--no-numba', action='store_true')
    ap.add_argument('--only', default='')
    a = ap.parse_args()
    only = {int(x) for x in a.only.split(',') if x}
    for i, (name, fn) in enumerate(TESTS, 1):
        if only and i not in only:
            continue
        t0 = time.time()
        print(f'{i}. {name}')
        fn()
        print(f'         ({time.time() - t0:.1f} s)')
    print('all ok' if not failures else f'{failures} FAILED')
    return 0 if not failures else 1


if __name__ == '__main__':
    sys.exit(main())
