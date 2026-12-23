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
"""Benchmarks of the slope dispersion (processes/slope_diffusion.py).

  python3 validation/slope_diffusion_benchmarks.py [options]

  --no-numba   run as if numba were not installed
  --only N,N   these tests only
  --table      only the table of sub-steps and errors of the diffusion number
SEDARCH_PRECISION=32 runs everything in single precision, with the limits
marked (32).

 1. Cosine surface, one size, against the exact solution: the error falls in
    step with the sub-step.
 2. Spreading hill against the exact solution: four times less error when the
    cell is halved.
 3. Shoreline with the level curve of example 04, four sizes, against cells
    of 50 m: 2.5 times less error when the cell is halved.
 4. One group split into two, one for each size, or each with a part of the
    diffusivity: the same.
 5. Sand and mud with their own level curves: mass kept, no new highs or
    lows, more sand near the shore and less in deep water.
 6. Steady slope fed with two sizes: F_i as p_i / M_i, slope
    q sum(p_i / M_i) / K.
 7. Mass of each size with eight layers in the bed, maps, curves, two groups.
 8. Single peak, single pit, checkerboard: no new highs or lows at diffusion
    numbers 0.25 to 20.
 9. The solver against a direct solver.
10. Thin sediment over rock of one more size, which cannot move: no negative
    layer, and the flux stops when the sediment is gone.
11. Rock that can move is worn as it lies: one size as with thick sediment,
    mass of each size, nothing worn while cover remains, the rock protected
    by a grain that cannot move, no film of rounding left on bare rock.
12. Flat surface: no change. Grid turned by 90 degrees: the same, turned.
13. One sub-step against equations 4 to 6 written out in plain Python (dense
    matrix, bisection).
14. Mean and largest value of a curve over a range, against sums of small
    parts.
15. Sizes in another order, a size split into two, sources, the mobilities:
    the same result.
16. Sub-steps: their number, the diffusion number reached, the time curve and
    the moving sea.
17. Cells where nothing moves are not mixed; a size with mobility 0 stays.
18. With and without numba: the same (starts this script again).
19. Keys of the run file: the old key factor, and bad values.
20. Runs: mass, [structure] sub-steps, sources, a restart in the middle.
21. [stability] diffusion_number and the explicit schemes.
"""

from __future__ import annotations

import argparse
import io
import math
import os
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)
if '--no-numba' in sys.argv:
    sys.modules['numba'] = None  # import numba then fails

from sedarch._jit import HAVE_NUMBA  # noqa: E402
from sedarch.config import StabilitySettings, read_run  # noqa: E402
from sedarch.core.curves import Curve  # noqa: E402
from sedarch.core.strata import Strata  # noqa: E402
from sedarch.errors import InputError  # noqa: E402
from sedarch.io import toml  # noqa: E402
from sedarch.model.stability import DISPERSION, Stability  # noqa: E402
from sedarch.numerics import REAL, SINGLE  # noqa: E402
from sedarch.processes import slope_diffusion as D  # noqa: E402

SIZES = [2, 0.5, 0.1, 0.02]  # mm
failures = 0


def limit(double, single):
    return single if SINGLE else double


def check(ok, text):
    global failures
    failures += not ok
    print(f'   {"pass" if ok else "FAIL"}  {text}')


def below(x, most, text):
    check(x <= most, f'{text}: {x:.2e} (limit {most:.0e})')


def group(k, level=None, time=None, map=None):
    return SimpleNamespace(diffusivity=k, level_curve=level or Curve(),
                           time_curve=time or Curve(), map=map)


def level_curve_04():
    v = toml.parse_file(os.path.join(
        ROOT, 'examples/04_birdsfoot_lobes/curves/disp_level.toml'))
    rows = [[float(x.text) for x in r.items] for r in v.find('curve').items]
    return Curve(*zip(*rows))


def bed(top, fractions, thickness=0.0, rock=None, ncopy=1):
    """Surface and layers: one layer (m) of the fractions over the rock"""
    f = np.asarray(fractions, float)
    s = Strata(*top.shape, f if rock is None else rock, ncopy)
    s.open_layer()
    s.lay(np.asarray(thickness * f * np.ones(top.shape + (len(f),)), REAL))
    s.open_layer()
    return np.array(top, REAL), s


def run(top, s, dx, time, groups, mob, number=1.0, sea=None, depth=0.1,
        begin=0.0, st=None):
    """Dispersion for time (ka); mob: for all groups, or one row for each"""
    mob = np.asarray(mob, float)
    if mob.ndim == 1:
        mob = [mob] * len(groups)
    return D.diffuse_slopes(top, s, dx, begin, begin + time, sea or Curve(),
                            groups, mob, depth, number, st)


def mass(s):
    return s.store.sum(axis=(0, 1), dtype=np.float64)


# 1 --------------------------------------------------------------------------

def cosine():
    n, dx, k, time = 100, 100.0, 1000.0, 400.0
    x = (np.arange(n) + 0.5) / n
    start = 10 * np.cos(math.pi * x)[:, None] * np.ones((1, 3))
    exact = start * math.exp(-k * time * (math.pi / (n * dx)) ** 2)
    errors = []
    for steps in (1, 2, 4, 8, 16):
        top, s = bed(start, [1.0], 50.0)
        _, used = run(top, s, dx, time, [group(k)], [1.0],
                      k * time / dx ** 2 / steps)
        errors.append(np.abs(top - exact).max())
        check(used == steps, f'{used} sub-step(s): error {errors[-1]:.4f} m')
    for a, b in zip(errors, errors[1:]):
        check(1.7 < a / b < 2.1, f'error {a / b:.2f} times less')


# 2 --------------------------------------------------------------------------

def hill():
    k, time, size, high = 1000.0, 200.0, 800.0, 20.0
    errors = []
    for dx in (400.0, 200.0, 100.0) if SINGLE or not HAVE_NUMBA else \
            (400.0, 200.0, 100.0, 50.0):
        n = int(8000 / dx)
        x = (np.arange(n) + 0.5) * dx - 4000
        r2 = x[:, None] ** 2 + x[None] ** 2
        top, s = bed(high * np.exp(-r2 / (2 * size ** 2)), [1.0], 50.0)
        wide = size ** 2 + 2 * k * time
        exact = high * size ** 2 / wide * np.exp(-r2 / (2 * wide))
        run(top, s, dx, time, [group(k)], [1.0], 0.25)
        errors.append(np.abs(top - exact).max())
        print(f'         cells of {dx:g} m: error {errors[-1]:.4f} m')
    for a, b in zip(errors, errors[1:]):
        check(3.3 < a / b < 5, f'error {a / b:.2f} times less')


# 3 --------------------------------------------------------------------------

def coast(dx, length=8000.0, gentle=False):
    """A coast of cells of dx (m): the mean of the cells of a surface given
    every 25 m"""
    n = int(length / 25)
    x = (np.arange(n) + 0.5) * 25 / length
    X, Y = np.meshgrid(x, x, indexing='ij')
    bays = np.cos(2 * math.pi * Y) * np.sin(math.pi * X)
    h = 15 - 40 * X + 3 * bays if gentle else \
        45 - 110 * X + 8 * bays + 3 * np.cos(6 * math.pi * X)
    return coarser(h, int(dx / 25))


def coarser(a, k):
    n, m = a.shape
    return a.reshape(n // k, k, m // k, k).mean(axis=(1, 3))


def shoreline():
    """The level curve changes within 5 m of height at the shore. On the
    gentle coast a cell of 400 m spans 1 m, on the steep one 3 m, where the
    first halving is not in the range of the limit yet: it is reported"""
    curve = level_curve_04()
    time, steps = 100.0, 40
    mob = D.mobility_of_sizes(SIZES)
    for gentle in (True, False):
        tops = {}
        for dx in (50.0, 100.0, 200.0, 400.0):
            top, s = bed(coast(dx, 16000.0, gentle), [0.2, 0.3, 0.3, 0.2],
                         50.0)
            # The same sub-steps for all cells
            number = 1000 * 10 * mob.max() * time / dx ** 2 / steps
            _, used = run(top, s, dx, time, [group(1000.0, curve)], mob,
                          number)
            tops[dx] = top.astype(float)
            if used != steps:
                check(False, f'{used} sub-steps, not {steps}')
        print(f'         {"gentle" if gentle else "steep"} coast')
        errors = []
        for dx in (400.0, 200.0, 100.0):
            errors.append(np.abs(tops[dx] -
                                 coarser(tops[50.0], int(dx / 50))).max())
            print(f'         cells of {dx:g} m: error {errors[-1]:.4f} m')
        for k, (a, b) in enumerate(zip(errors, errors[1:])):
            text = f'error {a / b:.2f} times less'
            if gentle or k:
                check(a / b >= 2.5, text)
            else:
                print('         ' + text)


def table():
    """Sub-steps and errors for the diffusion number"""
    print('Test coast, 80 x 80 cells, four sizes, 20 ka, level curve of '
          'example 04,\ndiffusivity 200 m2/ka; error: largest difference from '
          'the limit 0.125')
    curve = level_curve_04()
    mob = D.mobility_of_sizes(SIZES)
    print(f'{"limit":>7}' + ''.join(f'{f"{dx:g} m: steps":>15}{"error (m)":>11}'
                                    for dx in (100, 250)))
    out = {}
    for dx in (100.0, 250.0):
        start = coast(100.0) if dx == 100 else coast(250.0, 20000.0)
        for number in (0.125, 0.25, 0.5, 1, 2, 4):
            top, s = bed(start, [0.2, 0.3, 0.3, 0.2], 50.0)
            _, used = run(top, s, dx, 20.0, [group(200.0, curve)], mob,
                          number)
            out[dx, number] = used, top
    for number in (0.25, 0.5, 1, 2, 4):
        print(f'{number:7g}' + ''.join(
            f'{out[dx, number][0]:15d}'
            f'{np.abs(out[dx, number][1] - out[dx, 0.125][1]).max():11.4f}'
            for dx in (100.0, 250.0)))


# 4, 5 -----------------------------------------------------------------------

def split_group():
    curve = level_curve_04()
    mob = np.array([0.8, 2.0])
    out = []
    for groups, m in (([group(300.0, curve)], [mob]),
                      ([group(300.0, curve), group(300.0, curve)],
                       [mob * [1, 0], mob * [0, 1]]),
                      ([group(100.0, curve), group(200.0, curve)],
                       [mob, mob])):
        top, s = bed(coast(200.0), [0.5, 0.5], 5.0)
        run(top, s, 200.0, 30.0, groups, m)
        out.append((top, s.store))
    for k, what in ((1, 'a group for each size'), (2, 'a third and two '
                                                   'thirds')):
        for j, part in enumerate(('surface', 'layers')):
            below(np.abs(out[0][j] - out[k][j]).max(), limit(1e-9, 1e-5),
                  f'{what}: {part} (m)')


def sand_and_mud():
    x = (np.arange(80) + 0.5) / 80
    start = np.maximum(20 - 65 * x, -32)[:, None] + \
        2 * np.cos(2 * math.pi * x) * np.ones((80, 1))
    sand = Curve([-25, -10, 0, 20], [0, 0.5, 4, 4])
    mud = Curve([-60, -30, -10, 0, 20], [2, 3, 4, 4, 1])
    top, s = bed(start, [0.5, 0.5], 60.0)
    before = mass(s)
    first = top.astype(float)
    moved, used = run(top, s, 100.0, 400.0, [group(300.0, sand),
                                             group(300.0, mud)],
                      [[1, 0], [0, 1]])
    below(np.abs(mass(s) - before).max() / moved, limit(1e-12, 1e-6),
          'change of mass over volume moved')
    check(top.max() <= first.max() and top.min() >= first.min(),
          f'surface from {top.min():.2f} to {top.max():.2f} m, at the start '
          f'{first.min():.2f} to {first.max():.2f} m')
    share = s.mean_fractions(1.0)[:, :, 0]
    near = share[(top < -5) & (top > -15)].mean()
    deep = share[top < -27].mean()
    check(near > 0.55 and deep < 0.45, 'share of sand in the top metre (0.5 '
          f'at the start): {near:.2f} at 5 to 15 m, {deep:.2f} below 27 m')


# 6 --------------------------------------------------------------------------

def steady_slope():
    n, dx, k = 12, 100.0, 1000.0
    mob = np.array([1.0, 2.0])
    p = np.array([0.5, 0.5])
    flux = 8.0  # m2/ka
    dt = 1.0
    slope = flux * (p / mob).sum() / k
    top, s = bed(np.zeros((n, 1)), p, 20.0)
    for _ in range(4000):
        load = np.zeros((n, 1, 2), REAL)
        load[0, 0] = p * flux * dt / dx
        s.lay(load)
        top[0, 0] += REAL(flux * dt / dx)
        run(top, s, dx, dt, [group(k)], mob)
        if top[-1, 0] > 0:
            s.take(np.where(np.arange(n)[:, None] == n - 1, top, 0))
            top[-1, 0] = 0
    got = -np.diff(top[2:-2, 0].astype(float)).mean() / dx
    below(abs(got / slope - 1), limit(1e-3, 1e-3),
          f'slope {got:.6f}, exact {slope:.6f}: relative error')
    f = s.mean_fractions(0.1)[3:-3, 0]
    want = (p / mob) / (p / mob).sum()
    below(np.abs(f - want).max(), 1e-3, f'shares {f[2, 0]:.4f} {f[2, 1]:.4f},'
          f' exact {want[0]:.4f} {want[1]:.4f}: error')


# 7 --------------------------------------------------------------------------

def random_bed(shape=(30, 24), nsed=3, layers=8, thick=0.15, seed=3, high=30):
    rng = np.random.default_rng(seed)
    rock = rng.random(shape + (nsed,))
    s = Strata(*shape, rock / rock.sum(axis=2, keepdims=True))
    for _ in range(layers):
        s.open_layer()
        s.lay((rng.random(shape + (nsed,)) ** 2 * thick).astype(REAL))
    s.open_layer()
    x = np.linspace(1, -1, shape[0])[:, None]
    top = high * x + 0.2 * high * rng.random(shape)
    return np.array(top, REAL), s, rng


def two_groups(shape, rng):
    return ([group(400.0, level_curve_04(), map=rng.random(shape)),
             group(900.0, time=Curve([0, 5, 10], [1, 0.2, 2]))],
            [[0.5, 1.0, 2.0], [0.0, 3.0, 1.0]])


def balance(top0, top, s0, s, text):
    """Mass of each size, the rock worn included, against the surface.
    Returns the rock worn (m)"""
    gain = (s.thickness() - s0.thickness()).astype(float)
    rock = gain - (top.astype(float) - top0)
    rocks = np.array([s.as_map(s.basement[:, i]) for i in range(s.nsed)])
    came = (rock * rocks).sum(axis=(1, 2))
    return rock, np.abs(mass(s) - mass(s0) - came).max()


def mass_of_sizes():
    for number in (1.0, 6.0):
        top, s, rng = random_bed(thick=3.0)
        first, s0 = top.astype(float), s.copy()
        groups, mob = two_groups(top.shape, rng)
        moved, used = run(top, s, 100.0, 10.0, groups, mob, number)
        check(moved > 50 and used > 1, f'{moved:.0f} m moved in {used} '
              'sub-steps')
        below(np.abs(mass(s) - mass(s0)).max() / moved, limit(1e-12, 1e-6),
              'each size: change over volume moved')
        below(abs(top.sum(dtype=float) - first.sum()) / moved,
              limit(1e-12, 1e-5), 'surface: change over volume moved')
        below(np.abs((s.thickness() - s0.thickness()) - (top - first)).max(),
              limit(1e-11, 1e-4), 'surface against layers, any cell (m)')
        check(s.store.min() >= 0, 'no negative thickness')


# 8 --------------------------------------------------------------------------

def no_new_extremes():
    n = 21
    flat = np.zeros((n, n))
    peak, pit = flat.copy(), flat.copy()
    peak[10, 10], pit[10, 10] = 10, -10
    board = 5.0 * ((np.add.outer(np.arange(n), np.arange(n)) % 2) * 2 - 1)
    worst = 0.0
    for start in (peak, pit, board):
        for number in (0.25, 0.5, 1, 2, 5, 20):
            for f, mob in (([1.0], [1.0]), ([0.3, 0.3, 0.4], [0.5, 1, 4])):
                top, s = bed(start, f, 0.3)
                lo, hi = start.min(), start.max()
                # Three sub-steps of this number
                run(top, s, 100.0, 3 * number * 1e4 / 1e3 / max(mob),
                    [group(1e3)], mob, number)
                worst = max(worst, lo - top.min(), top.max() - hi)
    below(worst, limit(1e-12, 1e-6), 'beyond the highest or lowest (m)')


# 9 --------------------------------------------------------------------------

def direct(h, cx, cy):
    """Equation 4 as a full matrix"""
    nx, ny = h.shape
    a = np.eye(nx * ny)
    for ix in range(nx):
        for iy in range(ny):
            for jx, jy, c in ((ix + 1, iy, cx[ix, iy] if ix + 1 < nx else 0),
                              (ix, iy + 1, cy[ix, iy] if iy + 1 < ny else 0)):
                if c:
                    i, j = ix * ny + iy, jx * ny + jy
                    a[i, i] += c
                    a[j, j] += c
                    a[i, j] -= c
                    a[j, i] -= c
    return np.linalg.solve(a, h.ravel()).reshape(h.shape)


def solver():
    rng = np.random.default_rng(4)
    for scale in (0.1, 1.0, 20.0, 1000.0):
        h = 1000 * rng.random((22, 17))
        cx = scale * rng.random((21, 17)) ** 8
        cy = scale * rng.random((22, 16)) ** 8
        cx[rng.random(cx.shape) < 0.2] = 0
        below(np.abs(D.solve_surface(h, cx, cy) - direct(h, cx, cy)).max(),
              1e-9, f'conductances up to {scale:g}: error (m)')


# 10, 11 ---------------------------------------------------------------------

def thin_sediment():
    rng = np.random.default_rng(5)
    x = np.linspace(0, 30, 30)
    start = 60 - 2 * x[:, None] + 3 * rng.random((30, 30))
    rock, mob = [0, 0, 0, 1], [0.5, 1, 3, 0]
    top, s = bed(start, [0.3, 0.4, 0.3, 0], 0.2, rock)
    first, before = top.astype(float), mass(s)
    moved, _ = run(top, s, 100.0, 100.0, [group(500.0)], mob)
    bare = (s.thickness() < 1e-6).sum()
    check(bare > 50, f'{bare} of 900 cells ran bare')
    check(s.store.min() >= 0, 'no negative thickness')
    below((first - 0.2 - top).max(), limit(1e-11, 1e-5),
          'rock worn at any cell (m)')
    check(s.store[:, :, 3].max() == 0, 'none of the rock in the layers')
    below(np.abs(mass(s) - before).max() / moved, limit(1e-12, 1e-6),
          'each size: change over volume moved')
    # No sediment at all
    top, s = bed(start, [0.3, 0.4, 0.3, 0], rock=rock)
    before = top.copy()
    moved, _ = run(top, s, 100.0, 50.0, [group(500.0)], mob)
    check(moved == 0 and np.array_equal(top, before), 'bare rock: no flux')


def worn_rock():
    # One size: rock and sediment give the same surface
    tops = []
    for thick in (0.0, 0.05, 100.0):
        top, s = bed(coast(400.0), [1.0], thick)
        run(top, s, 400.0, 100.0, [group(500.0, level_curve_04())], [1.3])
        tops.append(top)
    for t, what in zip(tops, ('bare rock', '5 cm of cover')):
        below(np.abs(t - tops[-1]).max(), limit(1e-9, 1e-4),
              f'one size, {what} against thick sediment (m)')
    top, s, rng = random_bed(layers=2)
    first, s0 = top.astype(float), s.copy()
    groups = [group(400.0, level_curve_04()), group(900.0)]
    moved, _ = run(top, s, 100.0, 10.0, groups, [[0.5, 1, 2], [0.2, 3, 1]])
    rock, change = balance(first, top, s0, s, 'rock')
    check(rock.max() > 0.5, f'up to {rock.max():.2f} m of rock worn')
    check(rock.min() > -limit(1e-11, 1e-4) and s.store.min() >= 0,
          'never less than none, no negative thickness')
    below(change / moved, limit(1e-12, 1e-6),
          'each size, rock included: change over volume moved')
    left = s.thickness()[rock > 1e-3]
    check(left.max() > 0, 'sediment lies over rock that was worn before')
    # One sub-step: rock is worn only where the cover is all gone
    for thick in (0.02, 0.15):
        top, s, rng = random_bed(layers=2, thick=thick)
        first, s0 = top.astype(float), s.copy()
        moved, used = run(top, s, 100.0, 5.0, groups,
                          [[0.5, 1, 2], [0.2, 3, 1]], 1e9)
        rock, change = balance(first, top, s0, s, 'rock')
        worn = rock > limit(1e-9, 1e-4)
        check(used == 1 and 20 < worn.sum() < worn.size - 20,
              f'rock worn in {worn.sum()} of {worn.size} cells')
        below(s.thickness()[worn].max(), limit(1e-12, 1e-6),
              'cover left where rock was worn (m)')
        below(np.abs(rock[~worn]).max(), limit(1e-12, 1e-5),
              'rock worn under cover (m)')
        below(change / moved, limit(1e-12, 1e-6),
              'each size, rock included: change over volume moved')
    # A slope of bare rock, one sub-step, by hand: the outflow of the highest
    # cell is d / sum(f_i / G_i), with the fractions of the rock
    f, mob = np.array([0.25, 0.75]), np.array([1.0, 2.0])
    top, s = bed(np.array([[10.0], [0.0]]), f)
    run(top, s, 100.0, 1.0, [group(1000.0)], mob)
    k = 0.1 / (f / mob).sum()
    drop = 10 / (1 + 2 * k)
    below(abs((10 - top[0, 0]) - k * drop), limit(1e-12, 1e-6),
          'two cells of rock, by hand (m)')
    got = s.by_class(s.store[s.as_map(np.arange(2)).ravel()[1]].sum(axis=0))
    below(np.abs(got / got.sum() - f).max(), limit(1e-12, 1e-6),
          'the sediment has the fractions of the rock')
    top, s = bed(np.array([[10.0], [0.0]]), f)
    moved, _ = run(top, s, 100.0, 1.0, [group(1000.0)], [1.0, 0.0])
    check(moved == 0, 'a size of the rock cannot move: it is not worn')
    dust_on_rock()
    no_film_on_rock()
    # Cover that the sub-step does not use up
    top, s = bed(np.array([[1.0], [0.0]]), [1.0, 0.0], 0.08,
                 rock=[0.0, 1.0])
    run(top, s, 100.0, 1.0, [group(500.0)], [1.0, 1.0])
    check(s.store[:, :, 1].max() == 0 and top[0, 0] < 1,
          f'{1 - top[0, 0]:.3f} m of 0.08 m of cover gone: no rock worn')


def dust_on_rock():
    """Sediment as thin as rounding over the rock counts for nothing"""
    start = coast(400.0)
    tops = []
    for dust in (0.0, 1e-18, 1e-12):
        top, s = bed(start, [0.0, 1.0], dust, rock=[1.0, 0.0])
        run(top, s, 400.0, 100.0, [group(500.0)], [1.0, 4.0])
        tops.append(top)
    below(max(np.abs(t - tops[0]).max() for t in tops[1:]),
          limit(1e-9, 1e-5), 'rock with dust of another size against bare '
          'rock (m)')


def no_film_on_rock():
    """Several steps of several sub-steps over bare rock: a cell whose
    sediment is used up holds exactly nothing, real thin cover stays"""
    for rock, mob, what in (
            ([0.1, 0.8, 0.1], [0.6, 1.3, 2.9], 'three sizes'),
            ([0.3, 0.0, 0.7], [0.6, 1.3, 2.9], 'a size of fraction 0'),
            ([0.1, 0.8, 0.1], [0.02, 1.0, 50.0], 'sizes far apart')):
        for cover in (0.0, 0.3):
            top, s, rng = random_bed(layers=3, thick=cover)
            s.basement[:] = np.array(rock, s.basement.dtype)
            films = bare = used = 0
            lost = 0.0
            for step in range(5):
                first, s0 = top.astype(float), s.copy()
                groups = [group(700.0), group(300.0, level_curve_04())]
                moved, n = run(top, s, 100.0, 40.0, groups, mob,
                               begin=40.0 * step)
                _, change = balance(first, top, s0, s, 'rock')
                lost = max(lost, change / moved)
                # The whole cover of a cell: one size may get as thin as this
                # in a real cover, as others take its place
                t = s.store.sum(axis=(1, 2), dtype=float)
                films += ((t > 0) & (t < 1e-9)).sum()
                bare += (t == 0).sum()
                used += n
                s.open_layer()
            check(films == 0 and bare > 100 and used >= 15,
                  f'{what}, {cover:g} m of cover: {films} films, {bare} bare '
                  f'cells in 5 steps of {used // 5} sub-steps')
            below(lost, limit(1e-12, 1e-6), 'each size, rock included: '
                  'change over volume moved')
    # A real cover of 1e-6 m that cannot move stays, and protects the rock
    start = coast(400.0)
    for rock in ([1.0, 0.0], [0.5, 0.5]):
        top, s = bed(start, [0.0, 1.0], 1e-6, rock=rock)
        before, t0 = s.thickness(), top.copy()
        moved, n = run(top, s, 400.0, 1000.0, [group(500.0)], [1.0, 0.0])
        check(n > 1 and moved == 0 and np.array_equal(top, t0) and
              np.array_equal(s.thickness(), before),
              '1e-6 m that cannot move stays and the rock is not worn')
    # Beside a mobile size that is used up: only the other one is left
    top, s = bed(start, [0.5, 0.5], 2e-6, rock=[1.0, 0.0])
    before = s.store[:, :, 1].sum(axis=1)
    run(top, s, 400.0, 1000.0, [group(500.0)], [1.0, 0.0])
    check(np.array_equal(s.store[:, :, 1].sum(axis=1), before),
          '1e-6 m that cannot move stays under what passes over it')
    # One size is used up and the other stays, however thin: no remainder of
    # the one
    h = np.linspace(40, 0, 60)[:, None] * np.ones((60, 4)) + \
        np.random.default_rng(2).random((60, 4))
    top, s = bed(h, [1.0, 0.0], 0.01, rock=[0.0, 1.0])
    s.store[:, 0, 1] = 1e-20
    run(top, s, 100.0, 200.0, [group(500.0)], [1.0, 0.0])
    t = s.store.sum(axis=1, dtype=float)
    left = ((t[:, 0] > 0) & (t[:, 0] < 1e-13)).sum()
    check(left == 0 and (t[:, 0] == 0).sum() > 100 and (t[:, 1] > 0).all(),
          f'one size used up beside another: {left} remainders, '
          f'{(t[:, 0] == 0).sum()} cells without it')


# 12 -------------------------------------------------------------------------

def flat_and_turned():
    top, s = bed(np.full((9, 7), 3.25), [0.5, 0.5], 1.0)
    before = s.store.copy(), top.copy()
    moved, _ = run(top, s, 100.0, 100.0, [group(1e3)], [1, 2])
    check(moved == 0 and np.array_equal(s.store, before[0]) and
          np.array_equal(top, before[1]), 'flat surface: nothing changes')
    out = []
    for turns in range(4):
        top, s, rng = random_bed()
        groups, mob = two_groups(top.shape, rng)
        maps = [np.stack([s.as_map(a[:, i]) for i in range(3)], 2)
                for a in (s.basement, *(s.store[:, j] for j in range(8)))]
        t = np.rot90(top, turns).copy()
        r = Strata(*t.shape, np.rot90(maps[0], turns))
        for a in maps[1:]:
            r.open_layer()
            r.lay(np.rot90(a, turns).astype(REAL))
        r.open_layer()
        groups[0].map = np.rot90(groups[0].map, turns)
        run(t, r, 100.0, 10.0, groups, mob)
        lay = np.stack([r.as_map(r.store[:, :9].sum(axis=1)[:, i])
                        for i in range(3)], 2)
        out.append((np.rot90(t, -turns), np.rot90(lay, -turns)))
    for k in (1, 2, 3):
        below(max(np.abs(a - b).max() for a, b in zip(out[0], out[k])),
              limit(1e-11, 1e-4), f'turned by {90 * k} degrees (m)')


# 13 -------------------------------------------------------------------------

def root(fn, lo, hi):
    """x with fn(x) = 1 of a rising function"""
    for _ in range(200):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if fn(m) < 1 else (lo, m)
    return 0.5 * (lo + hi)


def reference(h, layers, rock, lam, sea, depth, groups, mob):
    """One sub-step. layers: for each cell the layers from the top, lists of
    thicknesses of the sizes"""
    nsed = len(mob[0])
    cells = [(x, y) for x in range(h.shape[0]) for y in range(h.shape[1])]

    def off_the_top(lay, t):  # (amounts in the top t, what is left)
        got, rest = np.zeros(nsed), []
        for a in lay:
            part = 1.0 if a.sum() <= t else t / a.sum()
            got += a * part
            t -= (a * part).sum()
            rest.append(a * (1 - part))
        return got, rest

    def k_of(at, c, n):  # Diffusivity of each size between two cells
        up = c if at[c] >= at[n] else n
        lo, hi = sorted((at[c] - sea, at[n] - sea))
        k = np.zeros(nsed)
        for g, m in zip(groups, mob):
            x, y = g.level_curve.x, g.level_curve.y
            z = np.unique([lo, hi] + [v for v in x if lo < v < hi])
            v = np.interp(z, x, y) if len(x) else np.ones(len(z))
            mean = v[0] if len(z) == 1 else \
                ((v[1:] + v[:-1]) / 2 * np.diff(z)).sum() / (hi - lo)
            k += g.diffusivity * mean * m * \
                (1 if g.map is None else g.map[up])
        return k

    mix, below_ = {}, {}
    share = {}
    for c in cells:
        mix[c], below_[c] = off_the_top(layers[c], depth)
        share[c] = mix[c] / depth
    at = h
    for _ in range(2):
        cx, cy = np.zeros(h.shape), np.zeros(h.shape)
        for c in cells:
            for d, out in (((1, 0), cx), ((0, 1), cy)):
                n = c[0] + d[0], c[1] + d[1]
                if n in share:
                    up = c if at[c] >= at[n] else n
                    k = k_of(at, c, n)
                    out[c] = (k * share[up]).sum()
                    bare = 1 - share[up].sum()
                    if bare > 0:
                        used = rock[up] > 0
                        if (k[used] > 0).all():
                            out[c] += bare / (rock[up] / k)[used].sum()
        hs = direct(h, lam * cx[:-1], lam * cy[:, :-1])
        inflow = {c: np.zeros(nsed) for c in cells}
        new, share2, layers2 = h.copy(), {}, {}
        for c in sorted(cells, key=lambda c: -hs[c]):
            send = {}
            for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                n = c[0] + d[0], c[1] + d[1]
                if n in inflow and hs[n] < hs[c]:
                    send[n] = lam * k_of(at, c, n) * (hs[c] - hs[n])
            g = sum(send.values()) if send else np.zeros(nsed)
            have = mix[c] + inflow[c]
            all_ = sum(below_[c]).sum()

            def total(x):  # x > 0: taken up (E), x < 0: left behind (B)
                a = have + off_the_top(below_[c], max(x, 0))[0]
                return (a / (depth + g + max(-x, 0))).sum()
            worn = np.zeros(nsed)
            if total(all_) >= 1:
                x = root(total, -1000.0, all_)
                a, rest = off_the_top(below_[c], max(x, 0))
                f = (have + a) / (depth + g + max(-x, 0))
                end = [(have + a) - f * g] + rest
            else:
                a = have + sum(below_[c])
                if (a[g == 0] > 0).any() or \
                        (a / np.where(g > 0, g, 1)).sum() >= 1:
                    thin = root(lambda x: (a / (g - x + 1e-300)).sum(),
                                -depth, 0.0)
                    f = a / (g - thin + 1e-300)
                else:
                    f = np.where(g > 0, a / np.where(g > 0, g, 1), 0)
                    if (g[rock[c] > 0] > 0).all():
                        r = rock[c] > 0
                        worn = rock[c] * (1 - f.sum()) / \
                            (rock[c][r] / g[r]).sum()
                end = [a - f * g]
            share2[c], layers2[c] = f, end
            new[c] += inflow[c].sum()
            for n, v in send.items():
                q = f * v + np.where(g > 0, worn * v / np.where(g > 0, g, 1),
                                     0)
                inflow[n] += q
                new[c] -= q.sum()
        share, at = share2, new
    return at, {c: sum(layers2[c]) for c in cells}, share


def against_reference():
    worst = [0.0, 0.0]
    cases = 0
    for seed in range(12 if HAVE_NUMBA else 4):
        for moves in (True, False):  # The rock
            top, s, rng = random_bed((6, 5), 3, 4, (0.6, 0.05, 2.0)[seed % 3],
                                     seed, 12)
            groups = [group(400.0, level_curve_04(), map=rng.random((6, 5))),
                      group(700.0)]
            mob = [[0.5, 1.0, 2.0], [0.0 if seed % 2 else 0.1, 3.0, 1.0]]
            if not moves:  # A size of its own
                s.store[:, :, 2] = 0
                s.basement[:] = [0, 0, 1]
                mob = [[0.5, 1.0, 0.0], [0.1, 3.0, 0.0]]
            cell = s.as_map(np.arange(s.ncol))
            lay = {(x, y): [s.store[cell[x, y], j].astype(float)
                            for j in range(s.count - 1, -1, -1)]
                   for x in range(6) for y in range(5)}
            rock = {c: s.basement[cell[c]] for c in lay}
            time = 10.0
            h, total, share = reference(top.astype(float), lay, rock,
                                        time / 1e4, -3.0, 0.1, groups,
                                        np.array(mob))
            _, used = run(top, s, 100.0, time, groups, mob, 1e9,
                          Curve([0], [-3.0]))
            cases += used == 1
            worst[0] = max(worst[0], np.abs(top - h).max())
            worst[1] = max(worst[1], max(
                np.abs(s.store[cell[c]].sum(axis=0, dtype=float) -
                       total[c]).max() for c in total))
    print(f'         {cases} cases of one sub-step')
    below(worst[0], limit(1e-9, 1e-5), 'surface (m)')
    below(worst[1], limit(1e-9, 1e-5), 'thickness of each size (m)')


# 14 -------------------------------------------------------------------------

def curve_means():
    x = np.array([-50, -20, -20, 0, 10.0])
    y = np.array([1, 3, 0.5, 4, 2.0])
    worst = most = 0.0
    for lo, hi in ((-70, -60), (-70, 30), (-30, -10), (-20, -20), (-19, -18),
                   (-5, 5), (12, 20), (-60, -45), (5, 40), (-20, 0)):
        n = 200000
        z = lo + (np.arange(n) + 0.5) * (hi - lo) / n
        v = np.array([y[0]] * n)
        for k in range(len(x)):
            if k + 1 < len(x) and x[k + 1] > x[k]:
                on = (z >= x[k]) & (z < x[k + 1])
                v[on] = y[k] + (z[on] - x[k]) * (y[k + 1] - y[k]) / \
                    (x[k + 1] - x[k])
        v[z >= x[-1]] = y[-1]
        mean = D._curve_mean(x, y, 0, 5, float(lo), float(hi))
        worst = max(worst, abs(mean - v.mean()))
        top = D._curve_most(x, y, 0, 5, float(lo), float(hi))
        most = max(most, v.max() - top)
    below(worst, 1e-4, 'mean')
    below(most, 1e-9, 'a value above the largest')
    a = D._curve_mean(x, y, 0, 5, -10.0, -10.0 + 1e-13)
    below(abs(a - D._curve_at(x, y, 0, 5, -10.0)), 1e-12, 'heights almost '
          'equal: the value there')
    check(D._curve_mean(x, y, 0, 0, 0.0, 1.0) == 1, 'no curve: 1')


# 15 -------------------------------------------------------------------------

def same_sediment():
    f = np.array([0.5, 0.3, 0.2])
    mob = np.array([0.5, 1.0, 3.0])
    half = np.array([0.4, 0.6])  # Every size in two parts
    tops, stores = [], []
    for k in range(3):
        if k == 0:
            g, m, n = f, mob, 1
        elif k == 1:
            g, m, n = f[::-1], mob[::-1], 1
        else:
            g, m, n = np.outer(f, half).ravel(), np.repeat(mob, 2), 2
        top, s = bed(coast(200.0), g, 0.6, ncopy=n)
        run(top, s, 200.0, 60.0, [group(400.0, level_curve_04())], m)
        a = s.store.astype(float)
        tops.append(top)
        stores.append(a if k == 0 else a[:, :, ::-1] if k == 1 else
                      a.reshape(a.shape[:2] + (3, 2)).sum(axis=3))
    for k, what in ((1, 'sizes in another order'), (2, 'two sources')):
        below(max(np.abs(tops[k] - tops[0]).max(),
                  np.abs(stores[k] - stores[0]).max()), limit(1e-11, 1e-4),
              f'{what} (m)')
    m = D.mobility_of_sizes([2, 1, 0.25, 0.02])
    below(np.abs(m - [0.812252, 1, 1.515717, 3.233635]).max(), 1e-6,
          'mobility at 2, 1, 0.25, 0.02 mm')
    check(np.allclose(D.mobility_of_sizes([4, 1], 0.5), [0.5, 1]),
          'exponent 0.5: 1/2 at 4 mm')
    check(np.array_equal(D.mobility_of_sizes([4] * 6, 0.5, [1, 0, 3], 2),
                         [1, 1, 0, 0, 3, 3]), 'given, two sources')


# 16 -------------------------------------------------------------------------

def sub_steps():
    x = np.linspace(10, -10, 20)[:, None] * np.ones((1, 4))
    for number, want in ((1.0, 6), (0.5, 12), (0.25, 24), (3.0, 2),
                         (100.0, 1)):
        top, s = bed(x, [0.5, 0.5], 5.0)
        st = Stability(StabilitySettings())
        _, used = run(top, s, 100.0, 30.0, [group(1000.0)], [1.0, 2.0],
                      number, st=st)
        t = st.totals[DISPERSION]
        check(used == want and t.most == want and
              abs(t.number - 6 / want) < 1e-9 and t.limit == number and
              not t.capped, f'limit {number:g}: {used} sub-steps, number '
              f'{t.number:.3f}')
    # The time curve counts by its mean over the sub-step
    tops = []
    for g in (group(1000.0, time=Curve([0, 10], [0, 2])), group(1000.0)):
        top, s = bed(x, [1.0], 5.0)
        run(top, s, 100.0, 10.0, [g], [1.0], 100.0)
        tops.append(top)
    below(np.abs(tops[0] - tops[1]).max(), limit(1e-12, 1e-6),
          'time curve from 0 to 2 against 1, one sub-step (m)')
    top, s = bed(x, [1.0], 5.0)
    before = top.copy()
    moved, used = run(top, s, 100.0, 10.0,
                      [group(1e3, time=Curve([0, 20, 20], [0, 0, 1]))], [1.0])
    check(used == 0 and np.array_equal(top, before), 'time curve 0: nothing')
    # A sea that rises: the level curve from the sea in the middle of the step
    tops = []
    curve = Curve([-5, 0, 5], [1, 10, 2])
    for sea in (Curve([0, 10], [-4, 4]), Curve([0], [0])):
        top, s = bed(x, [1.0], 5.0)
        run(top, s, 100.0, 10.0, [group(1e2, curve)], [1.0], 100.0, sea)
        tops.append(top)
    check(np.array_equal(*tops), 'sea from -4 to 4 m: as at 0 m, one '
          'sub-step')
    # Parts of a step
    top, s = bed(coast(400.0), [0.5, 0.5], 5.0)
    moved, used = run(top, s, 400.0, 1000.0, [group(800.0,
                                                    level_curve_04())],
                      [1.0, 2.0])
    check(used > 3, f'a long step: {used} sub-steps')


# 17 -------------------------------------------------------------------------

def cells_at_rest():
    start = np.zeros((20, 3))
    start[:4] = 5.0
    top, s, _ = random_bed((20, 3), thick=3.0)
    top[...] = start
    before = s.store.copy()
    # Above 2 m only: from the scarp up, and the first cell below it
    run(top, s, 100.0, 1.0, [group(100.0, Curve([2, 2], [0, 1]))], [1, 1, 1])
    same = s.as_map((s.store == before).all(axis=(1, 2)))
    check(same[5:].all() and np.array_equal(top[5:], start[5:]),
          'the plain below the scarp: not mixed, not changed')
    check(not same[:5].any() and top[4].min() > 0, 'the cells above and at '
          'its foot have changed')
    top, s = bed(coast(400.0), [0.4, 0.6], 3.0)
    before = s.thickness()
    run(top, s, 400.0, 200.0, [group(500.0)], [0.0, 1.0])
    a = s.store[:, :, 0].sum(axis=1, dtype=float)
    below(np.abs(a - 1.2).max(), limit(1e-12, 1e-5), 'mobility 0: the size '
          'stays where it is (m)')
    check(np.abs(s.thickness() - before).max() > 0.01, 'and the other one '
          'moves')


# 18 -------------------------------------------------------------------------

def scenario():
    top, s, rng = random_bed()
    groups, mob = two_groups(top.shape, rng)
    run(top, s, 100.0, 10.0, groups, mob)
    top2, s2, _ = random_bed(layers=2, thick=0.02)
    run(top2, s2, 100.0, 10.0, groups, mob, 8.0)
    return {'top': top, 'store': s.store, 'top2': top2, 'store2': s2.store}


def with_and_without_numba():
    if not HAVE_NUMBA:
        print('         numba is not there')
        return
    mine = scenario()
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'r.npz')
        r = subprocess.run([sys.executable, os.path.abspath(__file__),
                            '--no-numba', '--scenario', path])
        check(r.returncode == 0, 'the run without numba')
        with np.load(path) as f:
            worst = max(np.abs(mine[k] - f[k]).max() for k in mine)
            same = all(np.array_equal(mine[k], f[k]) for k in mine)
    below(worst, limit(1e-12, 1e-5), 'largest difference (m)'
          f'{", the same bits" if same else ""}')


# 19 -------------------------------------------------------------------------

BASE = '''
[grid]
cellside = 100
[bathymetry]
{ bathymetry }
[sediments]
{ sediments }
[time]
start = 0
step_duration = 5
step_count = 4
sealevel_curve = [[0, -5], [20, 5]]
{ more }
'''
SEDIMENTS = 'diameters = [1, 0.1]\nbase_fractions = [0.5, 0.5]\n'


def run_file(folder, groups, sediments=SEDIMENTS, name='r.toml', more='',
             output='r.gridb'):
    n, m = 14, 9
    rows = ', '.join('[' + ', '.join(
        f'{20 - 3 * ix + 4 * math.sin(1.3 * ix * iy):.3f}' for ix in range(n))
        + ']' for iy in range(m))
    text = f'output = "{os.path.join(folder, output)}"\n' + BASE.replace(
        '{ bathymetry }', f'values = [{rows}]').replace(
        '{ sediments }', sediments).replace('{ more }', more + groups)
    path = os.path.join(folder, name)
    with open(path, 'w') as f:
        f.write(text)
    return path


def keys():
    group_ = '[[dispersion]]\n'
    ok = group_ + 'diffusivity = 500\n'
    bad = [
        (group_ + 'level_curve = [[0, 1]]\n', SEDIMENTS, '', 'needs '
         'diffusivity'),
        (group_ + 'diffusivity = 500\nfactor = 0.05\n', SEDIMENTS, '',
         'both diffusivity and factor'),
        (group_ + 'diffusivity = -1\n', SEDIMENTS, '', '0 or more'),
        (group_ + 'diffusivity = nan\n', SEDIMENTS, '', ''),
        (group_ + 'diffusivity = inf\n', SEDIMENTS, '', ''),
        (group_ + 'diffusivity = "500"\n', SEDIMENTS, '', 'must be a number'),
        (group_ + 'factor = -0.1\n', SEDIMENTS, '', '0 or more'),
        (ok + 'level_curve = [[0, 1], [5, -1]]\n', SEDIMENTS, '',
         'level_curve'),
        (ok + 'time_curve = [[0, -1]]\n', SEDIMENTS, '', 'time_curve'),
        (ok + 'mobility = [1]\n', SEDIMENTS, '', 'one for each of the 2'),
        (ok + 'mobility = [1, 2, 3]\n', SEDIMENTS, '',
         'one for each of the 2'),
        (ok + 'mobility = [1, -2]\n', SEDIMENTS, '', '0 or more'),
        (ok + 'mobility = [1, nan]\n', SEDIMENTS, '', ''),
        (ok + 'mobility = [1, "a"]\n', SEDIMENTS, '', 'numbers only'),
        (ok + 'mobility = 1\n', SEDIMENTS, '', 'array'),
        (ok, SEDIMENTS + 'mobility = [1]\n', '', 'one for each of the 2'),
        (ok, SEDIMENTS + 'mobility = [1, -1]\n', '', '0 or more'),
        (ok, SEDIMENTS + 'mobility = [true, 1]\n', '', 'numbers only'),
        # no diameters: an error since stage 7 (no sediments are made up)
        (ok, 'base_fractions = [0.5, 0.5]\nmobility = [1, 2, 3]\n', '',
         'diameters is needed'),
        (ok, SEDIMENTS + 'mobility_exponent = -0.1\n', '', 'from 0 to 2'),
        (ok, SEDIMENTS + 'mobility_exponent = 2.1\n', '', 'from 0 to 2'),
        (ok, SEDIMENTS + 'mobility_exponent = nan\n', '', ''),
        (ok, SEDIMENTS + 'mobility_exponent = [1]\n', '', 'must be a number'),
        (ok, SEDIMENTS + 'mobility_exponent = 1\nmobility = [1, 1]\n', '',
         'both mobility and'),
        (ok, SEDIMENTS.replace('0.1', '0'), '', 'diameters must be above 0'),
        (ok, SEDIMENTS.replace('0.1', '-0.1'), '',
         'diameters must be above 0'),
        (ok, SEDIMENTS, '[stability]\ndiffusion_number = 0\n', 'above 0'),
        (ok, SEDIMENTS, '[stability]\ndiffusion_number = -1\n', 'above 0'),
        (ok, SEDIMENTS, '[stability]\ndiffusion_number = inf\n', ''),
        (ok, SEDIMENTS, '[stability]\ndiffusion_number = "a"\n',
         'must be a number'),
    ]
    with tempfile.TemporaryDirectory() as d:
        for k, (groups, sediments, more, want) in enumerate(bad):
            path = run_file(d, groups, sediments, more=more)
            message = ''
            try:
                read_run(path)
            except InputError as e:
                message = str(e)
            except Exception as e:  # noqa: BLE001
                message = ''
                print(f'         {type(e).__name__}: {e}')
            given = message.replace(d + os.sep, '')
            line = message.startswith(path) or 'r.toml' in message
            check(bool(message) and want in message and line and
                  any(c.isdigit() for c in given), given or
                  f'no message for {groups!r} {sediments!r} {more!r}')
        a = read_run(run_file(d, group_ + 'factor = 0.05\n')).dispersion[0]
        b = read_run(run_file(d, ok)).dispersion[0]
        check(a.diffusivity == b.diffusivity == 500,
              'factor 0.05: diffusivity 500')
        c = read_run(run_file(d, ok + 'mobility = [0, 2]\n',
                              SEDIMENTS + 'mobility_exponent = 2\n',
                              more='[stability]\ndiffusion_number = 7\n'))
        check(list(c.dispersion[0].mobility) == [0, 2] and
              c.mobility_exponent == 2 and c.stability.diffusion_number == 7,
              'mobility 0, exponent 2, diffusion number 7: read')


# 20 -------------------------------------------------------------------------

def sedarch(*args):
    r = subprocess.run([sys.executable, '-m', 'sedarch', *args], cwd=ROOT,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def whole_runs():
    from sedarch.io.result_file import read_result
    old = '[[dispersion]]\nfactor = 0.05\nlevel_curve = [[-10, 1], [0, 8], ' \
        '[10, 1]]\n'
    new = old.replace('factor = 0.05', 'diffusivity = 500')

    def result(path):
        r = read_result(path).layers[-1]
        return r.surface, np.stack([np.asarray(s) for s in r.sed], 2)

    with tempfile.TemporaryDirectory() as d:
        def go(name, groups, sediments=SEDIMENTS, more='', *args):
            out = f'{name}.gridb'
            path = run_file(d, groups, sediments, f'{name}.toml', more, out)
            code, log = sedarch(*args, path)
            if code:
                check(False, f'{name}: {log[-600:]}')
            return os.path.join(d, out), log, path

        a, log, _ = go('a', old)
        check('diffusivity = 10000 x factor' in log and 'NaN' not in log,
              'the log tells what factor is')
        check('slope dispersion' in log and '1.000' in log.split(
            'slope dispersion')[-1], 'sub-steps in the [stability] report')
        b, log, _ = go('b', new)
        check('old key' not in log and all(
            np.array_equal(x, y) for x, y in zip(result(a), result(b))),
            'diffusivity 500: the result of factor 0.05')
        c, _, _ = go('c', new, SEDIMENTS + 'mobility = [1, 1.995262315]\n')
        below(np.abs(result(c)[0] - result(a)[0]).max(), limit(1e-6, 1e-4),
              'mobility given as numbers: the same (m)')
        c, _, _ = go('c2', new, SEDIMENTS + 'mobility_exponent = 1\n')
        check(np.abs(result(c)[0] - result(a)[0]).max() > 1e-3,
              'exponent 1: another result')
        c, _, _ = go('c5', new, SEDIMENTS + 'mixing_depth = 0.5\n')
        check(np.abs(result(c)[0] - result(a)[0]).max() > 1e-4,
              'mixing depth 0.5 m: another result')
        _, log, _ = go('c6', new, more='[stability]\ndiffusion_number = 0.2\n')
        row = log.split('\n  slope dispersion')[1].split()
        check(float(row[2]) <= 0.2 and float(row[3]) == 0.2,
              f'diffusion_number 0.2: {row[1]} sub-steps of {row[2]}')
        c, _, _ = go('c3', new + 'mobility = [1, 10]\n')
        e, _, _ = go('c4', new, SEDIMENTS + 'mobility_exponent = 1\n')
        below(np.abs(result(c)[0] - result(e)[0]).max(), limit(1e-6, 1e-4),
              'mobility of the group instead: the same (m)')
        # Sources
        rain = '[pelagic]\nrate = 0.01\ncomposition = [0, 1]\n'
        p, _, _ = go('p', new, more='[provenance]\nbasement = "old_land"\n'
                     'pelagic = "rain"\n' + rain)
        q, _, _ = go('q', new, more=rain)
        below(np.abs(result(p)[0] - result(q)[0]).max(), limit(1e-9, 1e-4),
              'with sources: the same surface (m)')
        # Sub-steps of [structure], restart
        more = '[structure]\nsubsteps = 3\n[[tectonics]]\nfactor = 1\n' \
            'map = { values = [' + ', '.join(
                '[' + ', '.join('0.1' if x < 5 else '-0.05'
                                for x in range(14)) + ']'
                for _ in range(9)) + '] }\n[checkpoint]\nevery = 2\n' \
            'keep = "all"\n'
        r, log, path = go('r', new, more=more)
        check('\n  slope dispersion' in log and
              log.split('\n  slope dispersion')[1].split()[0] == '12',
              '4 steps of 3 sub-steps: 12 calls')
        with open(r, 'rb') as f:
            whole = f.read()
        size = len(whole)
        code, log = sedarch('--restart', os.path.join(d, 'r_2.ckpt'), path)
        with open(r, 'rb') as f:
            again = f.read()
        check(code == 0 and size > 0 and whole == again,
              'restart after step 2: the same bytes')


# 21 -------------------------------------------------------------------------

def stability_of_others():
    def seen(n):
        st = Stability(StabilitySettings(diffusion_number=REAL(n)))
        log = []
        st.describe(log.append)
        return float(st.diffusion_number()), st.dispersion_number(), log
    check(seen(0)[:2] == (0, 1), 'not given: 1 for dispersion, the own count '
          'of the explicit schemes')
    check(seen(0.125)[:2] == (0.125, 0.125), '0.125: for all of them')
    check(seen(0.25)[:2] == (0.25, 0.25), '0.25: for all of them')
    check(seen(4)[:2] == (0, 4) and 'slope dispersion only' in seen(4)[2][0],
          '4: for slope dispersion only, and the log says so')
    st = Stability(StabilitySettings())
    st.record(DISPERSION, 3, 1.5, 1.0, 0)
    out = io.StringIO()
    st.report(lambda t: print(t, file=out))
    check('WARNING' not in out.getvalue(), 'no warning of the explicit limit '
          'for slope dispersion')


TESTS = [('Cosine surface', cosine),
         ('Spreading hill', hill),
         ('Shoreline', shoreline),
         ('One group split into two', split_group),
         ('Sand and mud with their own curves', sand_and_mud),
         ('Steady slope fed with two sizes', steady_slope),
         ('Mass of each size', mass_of_sizes),
         ('Peak, pit, checkerboard', no_new_extremes),
         ('Solver', solver),
         ('Thin sediment over rock that cannot move', thin_sediment),
         ('Rock worn as it lies', worn_rock),
         ('Flat surface, turned grid', flat_and_turned),
         ('One sub-step against plain Python', against_reference),
         ('Mean of a curve', curve_means),
         ('The same sediment told in other ways', same_sediment),
         ('Sub-steps', sub_steps),
         ('Cells and sizes at rest', cells_at_rest),
         ('With and without numba', with_and_without_numba),
         ('Keys of the run file', keys),
         ('Whole runs', whole_runs),
         ('Diffusion number of the explicit schemes', stability_of_others)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of '
                                'processes/slope_diffusion.py')
    p.add_argument('--no-numba', action='store_true')
    p.add_argument('--only', default='')
    p.add_argument('--table', action='store_true')
    p.add_argument('--scenario', help=argparse.SUPPRESS)
    a = p.parse_args()
    if a.scenario:
        np.savez(a.scenario, **scenario())
        return 0
    if a.table:
        table()
        return 0
    print(f'{32 if SINGLE else 64} bit, '
          f'{"with" if HAVE_NUMBA else "without"} numba')
    only = [int(x) for x in a.only.split(',') if x]
    for k, (name, fn) in enumerate(TESTS, 1):
        if only and k not in only:
            continue
        print(f'{k}. {name}')
        fn()
    print(f'\n{failures} failure(s)' if failures else '\nAll passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
