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
"""Benchmarks of the sediment layers (core/strata.py) and of the exchange
between bed and flow (core/exchange.py).

  python3 validation/strata_exchange_benchmarks.py [options]

  --no-numba   run as if numba were not installed (fewer operations in 1, a
               smaller grid in 16, no 15)
  --only N,N   these tests only
SEDARCH_PRECISION=32 runs everything in single precision, with the limits
marked (32).

 1. Mass of every class after a million random operations, with and without
    the basement in reach; no thickness below 0.
 2. The uptake fills the capacity: sum(L_i / M_i) = E.
 3. One grain class: erosion = M E for any mixing depth.
 4. Equal mobilities: the same as bulk erosion of the mixed layer, and a
    deposit in proportion to the load.
 5. Long erosion of a uniform deposit: the surface tends to
    (f_i / M_i) / sum(f_j / M_j), the eroded sediment to the deposit.
 6. Half the step of E: half the error.
 7. Deposition: sum(L_i / M_i) = C, and the path compared with a solution
    by bisection in 60 digits.
 8. Thin deposit: composition (L_i / M_i) / sum(L_j / M_j).
 9. Classes in another order: the same result.
10. Provenance: the copies add to the run without provenance.
11. Bulk erosion through several layers into the basement, and the content
    of the mixing layer over several layers, by hand.
12. Save, restore, continue: identical.
13. The operations on layers: join, remove, add from two surfaces,
    rearrange, limits, mobility 0, one column against the map.
14. With and without numba: the same (starts this script again).
15. Erosion into finer and into coarser sediment, and build-up, along a
    river on grids of 100, 50 and 25 m; reported, not pass or fail.
16. Time and memory on 160 x 100 columns and 200 layers; reported.
17. Bulk erosion by a flow (rivers that cut rock): the uptake fills the
    capacity, the bed is taken as it lies, and a grain that cannot move
    stops the cut; by hand.
18. Bare rock is worn away as it lies.
19. Cover thinner than the mixing layer: the exact solution, with and
    without grains that cannot move, which protect the rock.
20. Two limits at once (capacity and greatest thickness): the first one met
    holds; the number of steps; a load just short of the capacity.
21. Maps: basement, mixing depth, rearranged columns, sources, very thin
    layers; by hand.
22. A grain that cannot move in the load settles, and the flow then erodes.
23. A removal that takes a whole layer but for rounding leaves nothing.
24. Diameters beyond the sediments, and mixing depths, of a run file.
25. The compiled code on disk: two runs at once, an older source, a damaged
    file, a folder that cannot be written; NUMBA_DISABLE_JIT.
"""

from __future__ import annotations

import argparse
import math
import os
import pickle
import subprocess
import sys
import tempfile
import time
import tracemalloc
from decimal import Decimal, localcontext

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..'))
if '--no-numba' in sys.argv:
    sys.modules['numba'] = None  # import numba then fails

from sedarch._jit import HAVE_NUMBA, njit  # noqa: E402
from sedarch.core import exchange as X  # noqa: E402
from sedarch.core import strata as S  # noqa: E402
from sedarch.errors import InputError  # noqa: E402
from sedarch.numerics import REAL, SINGLE  # noqa: E402

DEPTH = 0.1
MOB = np.array([0.2, 1.0, 2.5])
LOAD = np.array([0.5, 0.3, 0.2])
failures = 0


def limit(double, single):
    return single if SINGLE else double


def check(ok, text):
    global failures
    failures += not ok
    print(f'   {"pass" if ok else "FAIL"}  {text}')


def below(x, most, text):
    check(x <= most, f'{text}: {x:.2e} (limit {most:.0e})')


def one_cell(fractions, layers=(), rock=None, ncopy=1):
    """One column; layers: thicknesses (m) of each sediment, from below"""
    s = S.Strata(1, 1, fractions if rock is None else rock, ncopy)
    for x in layers:
        s.open_layer()
        s.lay(np.asarray(x, REAL).reshape(1, 1, -1))
    s.open_layer()
    return s


# 1 --------------------------------------------------------------------------

@njit
def _exact_add(total, rest, i, x):
    """Kahan sum of x into total[i]"""
    y = x - rest[i]
    t = total[i] + y
    rest[i] = (t - total[i]) - y
    total[i] = t


@njit
def _random_operations(store, n, rock, mob, loads, count, seed, deep, ledger,
                       carry, moved, smallest):
    """Operations on random columns. Each column has a load of its own.
    ledger (Kahan): sediment brought in less that taken out of the model;
    moved: sum of everything moved, by class"""
    np.random.seed(seed)
    ncol, _, nsed = store.shape
    work = np.zeros((4, nsed))
    before = np.zeros(nsed)
    new = np.zeros(nsed, store.dtype)
    m = np.zeros(nsed)
    for _ in range(count):
        c = np.random.randint(0, ncol)
        lay = store[c]
        load = loads[c]
        what = np.random.randint(0, 5)
        for i in range(nsed):
            before[i] = np.float64(load[i])
            m[i] = mob[i] * (0.5 + np.random.random())
        size = 0.3 * np.random.random() ** 3
        if what == 1 and not deep:
            size *= 10.0  # Often down into the basement
        if what == 0:  # New sediment
            for i in range(nsed):
                new[i] = REAL(size * np.random.random())
                _exact_add(ledger, carry, i, np.float64(new[i]))
                moved[i] += np.float64(new[i])
            S.lay_column(lay, n, new)
        elif what == 1:
            S.take_column(lay, n, rock, size, load, not deep)
        elif what == 2:  # The load leaves the model
            if np.random.random() < 0.3:
                for i in range(nsed):
                    _exact_add(ledger, carry, i, -before[i])
                    load[i] = REAL(0.0)
        else:
            X.exchange_column(
                lay, n, rock, load, m, 2.0 * np.random.random() *
                X.capacity_filled(load, m) + 0.1 * size, 0.1, 0.05, 0.2,
                0.1, work)
        for i in range(nsed):
            moved[i] += abs(np.float64(load[i]) - before[i])
            if np.float64(load[i]) < smallest[0]:
                smallest[0] = np.float64(load[i])
            for j in range(n):
                if np.float64(lay[j, i]) < smallest[0]:
                    smallest[0] = np.float64(lay[j, i])


def random_operations():
    count = 1000000 if HAVE_NUMBA else 30000
    nlay = 20
    rock = np.array([0.7, 0.3, 0.0, 0.0])
    mob = np.array([0.2, 0.2, 1.0, 2.5])
    for deep in (True, False):
        s = S.Strata(8, 5, rock)
        rng = np.random.default_rng(1)
        start = np.zeros(4)
        ledger, carry, moved = np.zeros(4), np.zeros(4), np.zeros(4)
        smallest = np.zeros(1)
        loads = np.zeros((s.ncol, 4), REAL)
        for j in range(nlay):
            s.open_layer()
            # deep: more sediment than can be taken
            x = rng.random((8, 5, 4)).astype(REAL) * REAL(
                200 if deep and j == 0 else 0.1)
            s.lay(x)
            start += x.sum(axis=(0, 1), dtype=np.float64)
            _random_operations(s.store, s.count, s.basement[0], mob, loads,
                               count // nlay, j, deep, ledger, carry, moved,
                               smallest)
        end = np.array([math.fsum(s.store[:, :, i].ravel().tolist() +
                                  loads[:, i].tolist()) for i in range(4)])
        gap = end - start - ledger
        where = 'basement out of reach' if deep else 'basement in reach'
        if not deep:  # What came from the basement has its composition
            supply = gap.sum()
            gap = gap - supply * rock
            where += f' ({supply:.3g} m from it)'
        else:
            check(bool((s.store[:, 0].sum(axis=1) > 1).all()),
                  'the thick lowest layer was not used up')
        below(float((np.abs(gap) / moved).max()), limit(1e-12, 1e-5),
              f'{count} operations, {where}, {moved.sum():.3g} m moved; '
              'error / mass moved')
        check(smallest[0] >= 0 and s.store.min() >= 0,
              f'smallest thickness {smallest[0]:g}')


# 2 to 6 ---------------------------------------------------------------------

def erode_one(s, mob, e, depth=DEPTH, step=X.STEP, most=None):
    load = s.new_load()
    thick = X.erode(s, load, mob, e, depth, most, step)[0, 0]
    return load[0, 0].astype(np.float64), float(thick)


def uptake():
    worst = 0.0
    rng = np.random.default_rng(2)
    for _ in range(50 if HAVE_NUMBA else 10):
        f = rng.random(4) + 0.01
        mob = 10.0 ** rng.uniform(-1.5, 0.5, 4)
        s = one_cell(f, [rng.random(4) * 0.1 for _ in range(5)])
        e = 10.0 ** rng.uniform(-3, 0)
        got, _ = erode_one(s, mob, e)
        worst = max(worst, abs((got / mob).sum() / e - 1))
    below(worst, limit(1e-10, 1e-5), 'relative error of sum(L / M) = E, '
          'random columns and mobilities')


def one_class():
    for depth in (0.03, 0.1, 0.3, 1.0):
        s = one_cell([1.0], [[0.2], [0.1]])
        got, thick = erode_one(s, [0.7], 0.5, depth)
        below(max(abs(thick / 0.35 - 1), abs(got[0] / 0.35 - 1)),
              limit(1e-12, 1e-6), f'mixing depth {depth} m, erosion / (M E) '
              '- 1')


def equal_mobilities():
    # One step of E that takes 5 % of the mixed layer: as bulk erosion
    layers = [[0.4, 0.1, 0.0], [0.01, 0.02, 0.03], [0.0, 0.01, 0.02]]
    s = one_cell([1, 1, 1], layers)
    mixed = s.mean_fractions(DEPTH)[0, 0]
    got, thick = erode_one(s, [0.5, 0.5, 0.5], 0.01)
    below(float(np.abs(got - mixed * 0.005).max()) / 0.005,
          limit(1e-12, 1e-5), 'uptake against the mixed layer, one step')
    # All the steps, in a deposit mixed already
    s = one_cell([5, 3, 2], [[0.5, 0.3, 0.2]])
    b = one_cell([5, 3, 2], [[0.5, 0.3, 0.2]])
    got, _ = erode_one(s, [0.5, 0.5, 0.5], 3.0)
    bulk = b.take(1.5)[0][0, 0]
    below(float(np.abs(got - bulk).max()), limit(1e-12, 1e-5),
          'erosion of 1.5 m of a mixed deposit into the same basement '
          'against bulk erosion (m)')
    load = LOAD.astype(REAL).reshape(1, 1, 3).copy()
    s = one_cell([1, 1, 1])
    thick = X.settle(s, load, [0.5, 0.5, 0.5], 1.2)[0, 0]
    laid = s.column(0, 0)[-1]
    below(float(np.abs(laid / thick - LOAD).max()), limit(1e-12, 1e-6),
          'deposit in proportion to the load')
    below(abs(thick - 0.4), limit(1e-12, 1e-6), 'thickness laid down (m)')


def long_erosion():
    f = np.array([0.3, 0.5, 0.2])
    target = f / MOB / (f / MOB).sum()
    s = one_cell(f, [f * 50])
    erode_one(s, MOB, 5.0)
    got, thick = erode_one(s, MOB, 5.0)
    surface = s.mean_fractions(DEPTH)[0, 0]
    print('   surface ' + ' '.join(f'{x:.6f}' for x in surface) +
          ', expected ' + ' '.join(f'{x:.6f}' for x in target))
    below(float(np.abs(surface - target).max()), limit(1e-10, 1e-5),
          'armoured surface')
    below(float(np.abs(got / thick - f).max()), limit(1e-10, 1e-5),
          'composition of the sediment eroded')


def half_step():
    f = np.array([0.3, 0.5, 0.2])
    res = []
    for step in (0.1, 0.05, 0.025, 0.0125):
        s = one_cell(f, [f])
        res.append(erode_one(s, MOB, 0.08, step=step)[0])
    d = [float(np.abs(a - b).max()) for a, b in zip(res, res[1:])]
    print('   differences between steps 0.1, 0.05, 0.025 and 0.0125: ' +
          ', '.join(f'{x:.3e}' for x in d) + ' m')
    for a, b in zip(d, d[1:]):
        check(1.7 < a / b < 2.3, f'ratio {a / b:.3f} (2 expected)')


# 7, 8 -----------------------------------------------------------------------

def exact_settle(load, mob, capacity):
    """Load left, by bisection in 60 digits"""
    with localcontext() as ctx:
        ctx.prec = 60
        a = [Decimal(float(x)) for x in load]
        m = [Decimal(float(x)) for x in mob]
        cap = Decimal(float(capacity))

        def filled(s):
            return sum(x / y * (-s / y).exp() for x, y in zip(a, m))
        lo, hi = Decimal(0), Decimal(1)
        while filled(hi) > cap:
            hi *= 2
        for _ in range(190):
            mid = (lo + hi) / 2
            if filled(mid) > cap:
                lo = mid
            else:
                hi = mid
        return np.array([float(x * (-lo / y).exp()) for x, y in zip(a, m)])


def deposition():
    rng = np.random.default_rng(3)
    fill = path = mass = 0.0
    for k in range(60):
        load0 = rng.random(4).astype(REAL)
        mob = 10.0 ** rng.uniform(-2, 1, 4)
        r = float((load0.astype(np.float64) / mob).sum())
        # from a thousandth to nearly all of the filled capacity kept
        c = r * (1 - 10.0 ** rng.uniform(-6, -0.01)) if k % 2 else \
            r * 10.0 ** rng.uniform(-3, -0.01)
        load = load0.reshape(1, 1, 4).copy()
        s = one_cell([1, 1, 1, 1])
        X.settle(s, load, mob, c)
        left = load[0, 0].astype(np.float64)
        laid = s.column(0, 0)[-1].astype(np.float64)
        fill = max(fill, abs((left / mob).sum() / c - 1))
        path = max(path, float(np.abs(left - exact_settle(load0, mob,
                                                          c)).max()))
        mass = max(mass, float(np.abs(left + laid - load0).max()))
    below(fill, limit(1e-10, 1e-5), 'relative error of sum(L / M) = C')
    below(path, limit(1e-12, 1e-6), 'load left against 60 digits (m)')
    below(mass, limit(1e-15, 1e-6), 'load before = load left + deposit (m)')
    load = LOAD.astype(REAL).reshape(1, 1, 3).copy()
    s = one_cell([1, 1, 1])
    thick = X.settle(s, load, MOB, 0.0)[0, 0]
    check(not load.any() and abs(thick - 1) < limit(1e-14, 1e-6),
          f'capacity 0: all laid down, {thick:g} m of 1 m')
    load = LOAD.astype(REAL).reshape(1, 1, 3).copy()
    s = one_cell([1, 1, 1])
    thick = X.settle(s, load, MOB, 0.0, most=0.4)[0, 0]
    laid = s.column(0, 0)[-1].astype(np.float64)
    path = -MOB * np.log(load[0, 0].astype(np.float64) / LOAD)
    below(abs(laid.sum() - 0.4), limit(1e-12, 1e-6),
          'greatest thickness 0.4 m, error (m)')
    below(float(np.ptp(path) / path.mean()), limit(1e-10, 1e-5),
          'the same path s for every class then')


def thin_deposit():
    share = LOAD / MOB / (LOAD / MOB).sum()
    r = (LOAD / MOB).sum()
    for part in (1e-2, 1e-4, 1e-6):
        load = LOAD.astype(REAL).reshape(1, 1, 3).copy()
        s = one_cell([1, 1, 1])
        X.settle(s, load, MOB, r * (1 - part))
        laid = s.column(0, 0)[-1].astype(np.float64)
        err = float(np.abs(laid / laid.sum() - share).max())
        # the error falls with the thickness
        below(err, limit(part * 3, max(part * 3, 1e-1 if part < 1e-5 else
                                       3e-3)),
              f'{laid.sum():.1e} m laid down, composition')


# 9, 10 ----------------------------------------------------------------------

def history(order, ncopy=1, split=None, steps=40):
    """A run of mixed operations on 6 x 4 columns with the classes in this
    order; split (classes, sources): parts of each source"""
    rng = np.random.default_rng(4)
    nc = len(order)
    f = rng.random((6, 4, nc)) + 0.05
    sp = np.ones((nc, 1)) if split is None else split

    def spread(a):  # Classes to sediments, in the order asked for
        a = np.asarray(a)[..., order]
        a = a[..., None] * sp[order]
        return a.reshape(a.shape[:-2] + (nc * ncopy,))

    s = S.Strata(6, 4, spread(f), ncopy)
    load = s.new_load()
    mob = 10.0 ** rng.uniform(-1, 0.5, (6, 4, nc))
    top = np.zeros((6, 4))
    for _ in range(steps):
        s.open_layer()
        x = spread(rng.random((6, 4, nc)) * 0.05).astype(REAL)
        top += s.lay(x)
        out, taken = s.take(rng.random((6, 4)) * 0.05)
        load += out
        top -= taken
        for _ in range(3):
            top += X.exchange(s, load, mob[..., order],
                              rng.random((6, 4)) * 0.3, DEPTH, 0.15, 0.2)
    return s, load, top


def class_order():
    order = np.array([2, 0, 3, 1])
    a, la, ta = history(np.arange(4))
    b, lb, tb = history(order)
    err = max(float(np.abs(a.layers[..., order] - b.layers).max()),
              float(np.abs(la[..., order] - lb).max()),
              float(np.abs(ta - tb).max()))
    below(err, limit(1e-13, 1e-5), 'layers, load and surface of 4 classes '
          'in two orders (m)')


def provenance():
    split = np.array([[0.2, 0.5, 0.3], [1, 0, 0], [0.6, 0.0, 0.4],
                      [0.1, 0.1, 0.8]])
    a, la, ta = history(np.arange(4))
    b, lb, tb = history(np.arange(4), 3, split)
    err = max(float(np.abs(a.layers - b.by_class(b.layers)).max()),
              float(np.abs(la - b.by_class(lb)).max()),
              float(np.abs(ta - tb).max()))
    below(err, limit(1e-13, 1e-5), 'sum of 3 copies against the run without '
          'provenance (m)')
    err = float(np.abs(b.layers[..., 4:6]).max())
    below(err, 0.0, 'a source that gave none of a class has none of it')
    below(float(np.abs(b.by_source(b.top_fractions()).sum(-1) - 1).max()),
          1e-12, 'parts of the sources at the surface add to 1')


# 11 -------------------------------------------------------------------------

def through_layers():
    layers = np.array([[0.5, 0.5, 0.0], [0.0, 0.0, 0.0], [0.1, 0.0, 0.3],
                       [0.0, 0.2, 0.0]])
    rock = np.array([0.25, 0.25, 0.5])
    tol = limit(1e-14, 1e-6)
    s = one_cell(rock, layers)
    load, taken = s.take(0.4)
    hand = [0.05, 0.2, 0.15]
    below(float(np.abs(load[0, 0] - hand).max()), tol, '0.4 m: one layer and '
          'half of the next but one (m)')
    load, taken = s.take(3.2, load=load)
    hand = layers.sum(axis=0) + 2.0 * rock
    below(float(np.abs(load[0, 0] - hand).max()), tol * 4,
          '3.6 m in all: every layer and 2 m of the basement (m)')
    check(not s.layers.any() and s.count == 5,
          f'all emptied, {s.count} layers still in place')
    s = one_cell(rock, layers)
    load, taken = s.take(5.0, use_rock=False)
    check(abs(taken[0, 0] - 1.6) < tol and not s.layers.any(),
          f'without the basement: {taken[0, 0]:g} m of 1.6 m')
    # Mixing layer of 2 m over the 1.6 m: all the cover is mixed, no rock
    s = one_cell(rock, layers)
    cover = layers.sum(axis=0)
    got, _ = erode_one(s, MOB, 1e-6, 2.0)
    below(float(np.abs(got / 1e-6 / MOB - cover / 1.6).max()),
          limit(2e-6, 1e-5), 'fractions of a mixing layer of 2 m over 4 '
          'layers of 1.6 m')
    below(float(np.abs(s.column(0, 0)[-1] - (cover - got)).max()),
          limit(1e-12, 1e-6), 'cover laid back in the top layer, without '
          'rock (m)')
    # Through all the cover: what is taken is the cover and the rock as it is
    for depth in (0.1, 0.4, 2.0):
        s = one_cell(rock, layers)
        room = (cover / MOB).sum() + 2.0 * (rock / MOB).sum()
        got, thick = erode_one(s, MOB, room, depth)
        below(float(np.abs(got - cover - 2.0 * rock).max()),
              limit(1e-12, 1e-5), f'mixing depth {depth} m: every layer and '
              '2 m of the basement (m)')
        check(not s.layers.any(), 'no deposit left')
    # A mixing layer that ends inside a layer
    s = one_cell(rock, layers)
    erode_one(s, MOB, 1e-6, 0.4)
    below(float(np.abs(s.column(0, 0)[2] - layers[2] * 0.5).max()),
          limit(1e-5, 1e-5), 'half of the layer it ends in is left (m)')


# 12 -------------------------------------------------------------------------

def save_restore():
    rng = np.random.default_rng(5)

    def go_on(s, load, seed):
        r = np.random.default_rng(seed)
        for _ in range(30):
            s.open_layer()
            s.lay(r.random((7, 3, 3)).astype(REAL) * REAL(0.1))
            X.exchange(s, load, MOB, r.random((7, 3)), DEPTH)

    s = S.Strata(7, 3, rng.random((7, 3, 3)) + 0.1, reserve=10)
    load = s.new_load()
    go_on(s, load, 1)
    saved = pickle.dumps((s, load), protocol=5)
    back, bload = pickle.loads(saved)
    other = s.copy()
    go_on(s, load, 2)
    go_on(back, bload, 2)
    check(np.array_equal(s.layers, back.layers) and
          np.array_equal(load, bload) and
          np.array_equal(s.basement, back.basement) and
          s.store.shape == back.store.shape and back.count == 60,
          f'30 layers, saved ({len(saved)} bytes), restored, 30 more: '
          'identical')
    check(other.count == 30 and not np.shares_memory(other.store, s.store),
          'a copy is independent')


# 13 -------------------------------------------------------------------------

def layer_operations():
    tol = limit(1e-14, 1e-6)
    rng = np.random.default_rng(6)
    s = S.Strata(5, 4, [2, 1, 1])
    below(float(np.abs(s.top_fractions() - [0.5, 0.25, 0.25]).max()), 1e-15,
          'no deposit: composition of the basement, scaled to add to 1')
    z0 = rng.random((5, 4)) * 10
    z1 = z0 + rng.random((5, 4)) * 2
    z2 = z1 + rng.uniform(-1, 1, (5, 4))
    f = rng.random((5, 4, 3))
    out1 = s.add_between(z0, z1, f)
    out2 = s.add_between(z1, z2, [0.2, 0.3, 0.5])
    below(float(np.abs(s.thickness() - np.maximum(z2 - z0, 0)).max()),
          tol * 10, 'layers from three surfaces: thickness (m)')
    check(not out1.any() and bool((out2.sum(-1) > 0)[z2 < z1].all()) and
          not s.layer_map(1)[z2 < z1].any(),
          'erosion where the surface fell')
    up = z2 > z1
    below(float(np.abs(s.top_fractions()[up] - [0.2, 0.3, 0.5]).max()),
          limit(1e-14, 1e-5), 'composition where it rose')
    before = s.deposit()
    s.open_layer()
    check(s.drop_empty_top() and s.count == 2 and not s.drop_empty_top(),
          'an empty top layer is removed, one with sediment is not')
    s.join_top()
    check(s.count == 1 and float(np.abs(s.deposit() - before).max()) <= tol
          and not s.store[:, 1:].any(), 'top layer joined to the one below')
    src = np.arange(20)
    src[3], src[7], src[8] = 5, 5, 3  # 5 twice, 8 takes the old 3
    old = s.copy()
    s.rearrange(src)
    same = np.array_equal(s.layers, old.layers[src])
    s.store[3] += 1
    check(same and np.array_equal(s.layers[7], old.layers[5]),
          'a column used twice becomes two independent columns')
    s = one_cell([1, 1, 1], [[1, 1, 1]])
    _, thick = erode_one(s, MOB, 5.0, most=0.123)
    below(abs(thick - 0.123), 1e-15, 'greatest thickness eroded (m)')
    # Nothing eroded: not mixed
    s = one_cell([1, 1, 1], [[1, 0, 0], [0, 0.02, 0]])
    old = s.layers.copy()
    erode_one(s, MOB, 0.0)
    erode_one(s, [0.0, 0.0, 1.0], 1.0)
    check(np.array_equal(old, s.layers), 'nothing eroded: nothing mixed')
    # A load in balance, apart from rounding, does not mix the bed either
    s, load, _ = history(np.arange(4), steps=5)
    mob = np.array([0.1, 0.3, 1.0, 2.0])
    X.settle(s, load, mob, 0.01)
    old = s.layers.copy()
    change = X.exchange(s, load, mob, 0.01, DEPTH)
    few = float(np.abs(change).max())
    check(few < limit(1e-15, 1e-7) and
          float(np.abs(old - s.layers).max()) <= few,
          'a load that fills the capacity: nothing mixed')
    # Grains that cannot move
    s = one_cell([1, 1, 1], [[1, 1, 1]])
    got, _ = erode_one(s, [0.0, 1.0, 1.0], 1.0)
    check(got[0] == 0 and got[1] > 0, 'mobility 0: not taken up')
    load = LOAD.astype(REAL).reshape(1, 1, 3).copy()
    s = one_cell([1, 1, 1])
    X.settle(s, load, [0.0, 1.0, 1.0], 10.0)
    check(load[0, 0, 0] == 0 and load[0, 0, 1] == REAL(LOAD[1]),
          'mobility 0: settles at once, the rest stays in the flow')
    s = one_cell([1, 0, 0], [[0.1, 0.2, 0.3], [0.0, 0.1, 0.1]])
    want = np.array([0.5, 0.15, 0.0], REAL)
    got = np.zeros(3, REAL)
    S.take_sediments_column(s.store[0], s.count, want, got)
    below(float(np.abs(got - [0.1, 0.15, 0]).max() + abs(want[0] - 0.4)),
          tol, 'single sediments taken from the top down (m)')
    # One column after the other against the whole map
    s, load, _ = history(np.arange(4), steps=5)
    t, tl = s.copy(), load.copy()
    cap = rng.random((6, 4)) * 0.3
    change = X.exchange(s, load, np.array([0.1, 0.3, 1, 2]), cap, DEPTH)
    work = X.work_space(4)
    mob = X.copy_mobility([0.1, 0.3, 1, 2], 4)
    err = 0.0
    flat = np.ascontiguousarray(tl.swapaxes(0, 1)).reshape(24, 4)
    for c in range(24):
        ix, iy = c % 6, c // 6
        d = X.exchange_column(t.store[c], t.count, t.basement[c], flat[c],
                              mob, cap[ix, iy], DEPTH, math.inf, math.inf,
                              X.STEP, work)
        err = max(err, abs(d - change[ix, iy]))
    check(err == 0 and np.array_equal(t.layers, s.layers) and
          np.array_equal(t.load_map(flat), load),
          'one column at a time: identical to the map')
    bad = 0
    for call in (lambda: S.Strata(2, 2, [0, 0, 0]),
                 lambda: S.Strata(2, 2, [1, -1, 1]),
                 lambda: s.add_between(np.zeros((6, 4)), np.ones((6, 4)),
                                       np.zeros(4)),
                 lambda: s.rearrange(np.full(24, -1)),
                 lambda: s.load_map(np.zeros((3, 3), REAL)),
                 lambda: X.erode(s, load, MOB, 1, DEPTH),
                 lambda: X.erode(s, load, np.ones(4), 1, 0.0)):
        try:
            call()
        except (InputError, ValueError):
            bad += 1
    check(bad == 7, f'{bad} of 7 wrong inputs refused')


# 14 -------------------------------------------------------------------------

def scenario():
    split = np.array([[0.2, 0.8], [1, 0], [0.6, 0.4], [0.1, 0.9]])
    s, load, top = history(np.arange(4), 2, split, steps=60)
    return {'layers': s.layers, 'load': load, 'top': top}


def with_and_without_numba():
    code = ("import sys; sys.modules['numba'] = None; "
            "import sedarch.model.simulation")
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
    r = subprocess.run([sys.executable, '-c', code], cwd=root,
                       capture_output=True, text=True)
    check(r.returncode == 0, 'the whole program loads without numba' +
          ('' if r.returncode == 0 else ': ' + r.stderr[-200:]))
    if not HAVE_NUMBA:
        print('   numba is not here: nothing to compare')
        return
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'plain.npz')
        subprocess.run([sys.executable, os.path.abspath(__file__),
                        '--no-numba', '--scenario', path], check=True)
        with np.load(path) as f:
            other = {k: f[k] for k in f.files}
        path = os.path.join(d, 'disabled.npz')
        subprocess.run([sys.executable, os.path.abspath(__file__),
                        '--scenario', path], check=True,
                       env=dict(os.environ, NUMBA_DISABLE_JIT='1'))
        with np.load(path) as f:
            disabled = {k: f[k] for k in f.files}
    mine = scenario()
    err = max(float(np.abs(mine[k] - other[k]).max()) for k in mine)
    below(err, limit(1e-13, 1e-6), '60 steps of mixed operations, largest '
          'difference (m)' + ('; bit for bit the same' if err == 0 else ''))
    check(all(np.array_equal(other[k], disabled[k]) for k in mine),
          'NUMBA_DISABLE_JIT=1: the same as without numba')


# 15 -------------------------------------------------------------------------

@njit
def _river(store, n, basement, top, mob, feed, k, dx, dt, nstep, depth, base,
           step):
    """Flow down a row of cells: the capacity q_ref = k slope (m2/ka) carries
    the load from cell to cell. feed: what comes in (m2/ka of each class).
    Returns what left (m2 of each class)"""
    nx = top.shape[0]
    nsed = store.shape[2]
    work = np.zeros((4, nsed))
    load = np.zeros(nsed, store.dtype)
    gone = np.zeros(nsed)
    for _ in range(nstep):
        for i in range(nsed):
            load[i] = REAL(feed[i] * dt / dx)
        for c in range(nx):
            low = top[c + 1] if c + 1 < nx else base
            slope = max((top[c] - low) / dx, 0.0)
            top[c] += X.exchange_column(
                store[c], n, basement[c], load, mob, k * slope * dt / dx,
                depth, math.inf, math.inf, step, work)
        for i in range(nsed):
            gone[i] += np.float64(load[i]) * dx
    return gone


def river(case, dx, depth, noise=1e-3, ka=5.0):
    """10 km of river, slope 0.001, sand that is easily moved and gravel
    that is not; k = 1e6 m2/ka, 5 ka; noise: standard deviation
    (m) of random bumps on the first surface. Returns (change of the surface,
    surface, coarse part of the mixing layer, what left)"""
    nx = int(round(10000 / dx))
    k = 1.0e6
    mob = np.array([0.2, 1.0, 2.5])
    coarse, fine = np.array([0.8, 0.15, 0.05]), np.array([0.05, 0.15, 0.8])
    mix = np.array([0.4, 0.3, 0.3])
    s0 = 1.0e-3
    if case == 'finer':  # A coarse top layer over fine sediment
        lower, upper, feed = fine, coarse, 0.0
    elif case == 'coarser':
        lower, upper, feed = coarse, fine, 0.0
    else:  # Three times the load the slope can carry
        lower, upper, feed = mix, mix, 3.0
    s = S.Strata(nx, 1, lower)
    s.open_layer()
    s.lay(np.broadcast_to(upper * 0.5, (nx, 1, 3)).astype(REAL))
    s.open_layer()
    top = (nx - np.arange(nx)) * dx * s0
    top += np.random.default_rng(8).normal(0, 1, nx) * noise
    start = top.copy()
    qfeed = feed * k * s0 * mix / (mix / mob).sum()
    nstep = int(math.ceil(ka / (0.25 * dx * dx / (k * mob.max()))))
    gone = _river(s.store, s.count, s.basement, top, mob, qfeed, k, dx,
                  ka / nstep, nstep, depth, -0.0 if feed else -3.0, X.STEP)
    return top - start, top, s.mean_fractions(depth)[:, 0, 0], gone


def roughness(a):
    """Standard deviation of a about the mean of the two neighbours (waves of
    two cells, as false oscillations are), and how often a turns by more than
    1 % of its range"""
    saw = float((a[1:-1] - 0.5 * (a[:-2] + a[2:])).std())
    turns, way, last = 0, 0, a[0]
    least = 0.01 * np.ptp(a)
    for x in a:
        if way == 0 and abs(x - last) > least:
            way, last = np.sign(x - last), x
        elif way and (x - last) * way > 0:
            last = x
        elif way and (last - x) * way > least:
            turns, way, last = turns + 1, -way, x
    return saw, turns


def moving_flow():
    if not HAVE_NUMBA:
        print('   left out without numba (too slow)')
        return
    print('   10 km of river, three classes, 5 ka. Waves: standard deviation '
          'about the mean\n   of the two neighbours, of the surface and of '
          'the coarse part of the mixing layer;\n   turns: reversals of the '
          'coarse part along the river. Bumps: none, or 1 mm at\n   the '
          'start (waves of the surface then 1.2 mm)')
    print('   case     depth  grid  mean change  coarse     left  | no bumps: '
          'waves     turns | bumps: waves      turns')
    rows = [(0.1, dx) for dx in (100.0, 50.0, 25.0)] + \
        [(d, 50.0) for d in (0.03, 0.3, 1.0)]
    for case in ('finer', 'coarser', 'build-up'):
        for depth, dx in rows:
            text = ''
            for noise in (0.0, 1e-3):
                z, top, f, gone = river(case, dx, depth, noise)
                if not noise:
                    text += f'   {case:9s}{depth:5.2f}{dx:6.0f}' \
                        f'{z.mean():11.4f} m{f.mean():8.4f}' \
                        f'{gone.sum():6.0f} m2'
                waves, turns = roughness(f)
                text += f' |{roughness(top)[0] * 1e3:8.3f} mm' \
                    f'{waves:8.4f}{turns:5d}'
            print(text)


# 16 -------------------------------------------------------------------------

def time_and_memory():
    nx, ny, nlay = (160, 100, 200) if HAVE_NUMBA else (16, 10, 20)
    cells = nx * ny
    rng = np.random.default_rng(7)
    f = np.array([0.3, 0.3, 0.4])
    amount = rng.random((nx, ny)) * 0.2
    sed = (rng.random((nx, ny, 3)) * 0.2).astype(REAL)
    cap = rng.random((nx, ny)) * 0.1
    warm = S.Strata(nx, ny, f)  # Compile first
    warm.open_layer()
    load = warm.new_load()
    warm.take(amount)
    warm.top_fractions()
    X.exchange(warm, load, MOB, cap, DEPTH)
    used = {}

    def clock(name, fn):
        t = time.perf_counter()
        r = fn()
        used.setdefault(name, []).append(time.perf_counter() - t)
        return r

    s = S.Strata(nx, ny, f)
    load = s.new_load()
    for _ in range(nlay):
        clock('open a layer', s.open_layer)
        clock('lay down a load', lambda: s.lay(sed))
        clock('bulk erosion (0 to 0.2 m)', lambda: s.take(amount))
        load[:] = 0
        clock('selective erosion (capacity 0 to 0.1 m)',
              lambda: X.exchange(s, load, MOB, cap, DEPTH))
        clock('selective deposition (half the capacity)',
              lambda: X.exchange(s, load, MOB, cap * 0.5, DEPTH))
        clock('composition of the surface', s.top_fractions)
    clock('rearrange (all columns)',
          lambda: s.rearrange(np.arange(cells)[::-1]))
    data = clock('save', lambda: pickle.dumps(s, protocol=5))
    clock('restore', lambda: pickle.loads(data))
    # Erosion under many empty layers: the worst case for the search
    e = S.Strata(nx, ny, f, reserve=nlay)
    for _ in range(nlay):
        e.open_layer()
    clock(f'bulk erosion under {nlay} empty layers',
          lambda: [e.take(amount) for _ in range(5)])
    used[f'bulk erosion under {nlay} empty layers'][0] /= 5
    print(f'   {nx} x {ny} columns, {nlay} layers, 3 classes, {REAL.__name__}'
          f', {"numba" if HAVE_NUMBA else "no numba"}')
    print('   operation                                    per call (ms)  '
          'per cell (ns)')
    for name, t in used.items():
        m = sum(t) / len(t)
        print(f'   {name:45s}{m * 1e3:10.3f}{m / cells * 1e9:15.0f}')
    total = sum(sum(used[k]) for k in list(used)[:6])
    print(f'   all {nlay} steps of the first six: {total:.3f} s')
    bare = s.ncol * s.count * s.nsed * s.store.itemsize
    tracemalloc.start()
    m = S.Strata(nx, ny, f)
    for _ in range(nlay):
        m.open_layer()
    now, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    tracemalloc.start()
    m = S.Strata(nx, ny, f, reserve=nlay)
    for _ in range(nlay):
        m.open_layer()
    now2, peak2 = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    print(f'   memory: {bare / 1e6:.1f} MB of thickness; held {now / 1e6:.1f}'
          f' MB, at most {peak / 1e6:.1f} MB while growing; with the room '
          f'reserved {now2 / 1e6:.1f} MB, at most {peak2 / 1e6:.1f} MB')


# 17 -------------------------------------------------------------------------

def cut(s, mob, room, most=math.inf):
    load = np.zeros(s.nsed, REAL)
    got = X.cut_column(s.store[0], s.count, s.basement[0], load,
                       np.asarray(mob, float), room, most)
    return load.astype(float), got


def bulk_by_flow():
    layers = np.array([[0.5, 0.5, 0.0], [0.0, 0.0, 0.0], [0.1, 0.0, 0.3]])
    rock = np.array([0.25, 0.25, 0.5])
    tol = limit(1e-13, 2e-6)
    full = (layers / MOB).sum(axis=1)  # capacity each layer fills
    s = one_cell(rock, layers)
    load, got = cut(s, MOB, full[2] + 0.3 * full[0])
    hand = layers[2] + 0.3 * layers[0]
    below(float(np.abs(load - hand).max()), tol,
          'capacity for one layer and 0.3 of the next (m)')
    check(abs(got - hand.sum()) < tol, f'thickness {got:g} m of 0.7 m')
    s = one_cell(rock, layers)
    load, got = cut(s, MOB, full.sum() + 2.0 * (rock / MOB).sum())
    below(float(np.abs(load - layers.sum(axis=0) - 2.0 * rock).max()),
          tol * 4, 'capacity for every layer and 2 m of the basement (m)')
    s = one_cell(rock, layers)
    load, got = cut(s, MOB, 1e9, 0.9)
    below(float(np.abs(load - layers[2] - 0.5 * layers[0]).max()), tol,
          'ample capacity, at most 0.9 m (m)')
    s = one_cell(rock, layers)
    load, got = cut(s, [1.0, 0.0, 1.0], 1e9)
    check(abs(got - 0.4) < tol and load[1] == 0,
          f'a layer with a grain that cannot move stays: {got:g} m of 0.4 m')


# 18 -------------------------------------------------------------------------

def bare_rock():
    rock = np.array([0.25, 0.25, 0.5])
    fill = (rock / MOB).sum()
    for e in (1e-9, 1e-4, 0.05, 3.0):
        s = one_cell(rock, [[0, 0, 0]])
        got, thick = erode_one(s, MOB, e)
        below(max(float(np.abs(got / (e / fill) - rock).max()),
                  abs(thick * fill / e - 1)), limit(1e-12, 1e-6),
              f'bare rock, capacity {e:g} m: uptake / (E / sum(f / M)) '
              'against the rock')
        check(not s.layers.any(), 'no deposit left')
    s = one_cell(rock)
    got, thick = erode_one(s, MOB, 1e9, most=0.3)
    below(float(np.abs(got - 0.3 * rock).max()) + abs(thick - 0.3),
          limit(1e-14, 1e-7), 'ample capacity, at most 0.3 m (m)')
    s = one_cell(rock)
    got, thick = erode_one(s, [0.0, 1.0, 2.5], 1.0)
    check(thick == 0 and not got.any() and not s.layers.any(),
          'rock with a grain that cannot move stays, and is not mixed')


# 19 -------------------------------------------------------------------------

COVER = np.array([0.02, 0.01, 0.03])  # m


def by_small_steps(cover, mob, e, count):
    s = np.array(cover, float)
    for _ in range(count):
        s -= s * mob * (e / count) / s.sum()
    return s


def thin_cover():
    rock = np.array([0.25, 0.25, 0.5])
    full = (COVER / MOB).sum()
    # Very small erosion: less cover, the top of the rock where it was
    for e in (1e-9, 1e-6, 1e-3):
        s = one_cell(rock, [COVER * 0.4, COVER * 0.6])
        before = s.thickness()[0, 0]
        got, thick = erode_one(s, MOB, e)
        after = s.deposit()[0, 0]
        below(float(np.abs(after + got - COVER).max()), limit(1e-15, 1e-8),
              f'capacity {e:g} m: cover left + uptake = cover (m)')
        below(abs(float(before - s.thickness()[0, 0]) - thick),
              limit(1e-15, 2e-8), 'top of the rock unchanged (m)')
    # The exact solution against small steps
    e = 0.6 * full
    s = one_cell(rock, [COVER])
    erode_one(s, MOB, e)
    left = s.deposit()[0, 0]
    d = [float(np.abs(by_small_steps(COVER, MOB, e, n) - left).max())
         for n in (100, 1000, 10000)]
    print('   exact less 100, 1000 and 10000 steps: ' +
          ', '.join(f'{x:.2e}' for x in d) + ' m')
    if not SINGLE:
        for a, b in zip(d, d[1:]):
            check(9 < a / b < 11, f'ratio {a / b:.3f} (10 expected)')
    else:
        below(d[-1], 1e-6, 'difference from 10000 steps (m)')
    # Uptake fills the capacity, over many mobilities and parts of it
    rng = np.random.default_rng(11)
    worst = 0.0
    for _ in range(200 if HAVE_NUMBA else 40):
        c = rng.random(4) * 0.02
        mob = 10.0 ** rng.uniform(-2, 1, 4)
        e = (c / mob).sum() * rng.uniform(0.001, 1.5)
        got, _ = erode_one(one_cell(rng.random(4) + 0.01, [c]), mob, e)
        worst = max(worst, abs((got / mob).sum() / e - 1))
    below(worst, limit(1e-10, 1e-5), 'relative error of sum(L / M) = E')
    # No jump where the cover is used up
    tiny = limit(1e-9, 1e-5) * full
    res = []
    for e in (full - tiny, full, full + tiny):
        s = one_cell(rock, [COVER])
        got, thick = erode_one(s, MOB, e)
        res.append((got, s.deposit()[0, 0]))
    jump = max(float(np.abs(x - y).max()) for a, b in zip(res, res[1:])
               for x, y in zip(a, b))
    below(jump, 3 * MOB.max() * tiny, 'just below, at and just above the '
          'capacity that uses up the cover (m)')
    below(float(np.abs(res[2][0] - COVER).max()),
          MOB.max() * tiny + limit(1e-15, 1e-8), 'uptake there against the '
          'cover (m)')
    # A greatest thickness, in the cover and in the rock
    for most in (0.025, 0.08):
        s = one_cell(rock, [COVER])
        got, thick = erode_one(s, MOB, 1e3, most=most)
        below(abs(thick - most) + abs(got.sum() - most), limit(1e-14, 1e-7),
              f'at most {most} m (m)')
    below(float(np.abs(got - COVER - 0.02 * rock).max()), limit(1e-14, 1e-7),
          'cover and 0.02 m of rock (m)')
    # Grains that cannot move protect the rock
    s = one_cell(rock, [COVER])
    got, thick = erode_one(s, [0.0, 1.0, 2.5], 10.0)
    below(float(np.abs(got - COVER * [0, 1, 1]).max()), limit(1e-15, 1e-8),
          'mobility 0: all the others taken, no rock (m)')
    below(float(np.abs(s.deposit()[0, 0] - COVER * [1, 0, 0]).max()),
          limit(1e-15, 1e-8), 'they stay as cover (m)')
    # They fill their share of the mixing layer: E = sum(S (1 - exp(-M s)) /
    # M) + S0 s, here with 90 % of them, M = 1 and E = 5 mm
    for m in (1.0, 1e-12):
        for cover, want in ((0.05, 4.7802198e-4), (0.0999999, 4.8888087e-4)):
            s = one_cell([0.9, 0.1], [[0.9 * cover, 0.1 * cover]])
            got, _ = erode_one(s, [0.0, m], 0.005 / m)
            below(abs(got[1] / want - 1) + got[0], limit(1e-7, 1e-4),
                  f'{cover:g} m of cover, 90 % cannot move, M = {m:g}: '
                  'uptake')
    s = one_cell([0.9, 0.1], [[0.045, 0.005]])
    got, thick = erode_one(s, [0.0, 1.0], 0.005, most=2e-4)
    below(abs(thick - 2e-4), limit(1e-15, 1e-9), 'the same, at most 0.2 mm '
          '(m)')
    s = one_cell([0.0, 1.0], [[0.045, 0.005]])
    got, thick = erode_one(s, [0.0, 1.0], 1e3)
    below(abs(thick - 0.005) + abs(got[1] - 0.005), limit(1e-12, 1e-8),
          'no rock taken, though the rock has no such grains (m)')


# 20 -------------------------------------------------------------------------

def two_limits():
    tol = limit(1e-10, 1e-5)
    # Deposition: capacity reached before the greatest thickness
    load = LOAD.astype(REAL).reshape(1, 1, 3).copy()
    cap = 0.9 * (LOAD / MOB).sum()
    thick = X.settle(one_cell([1, 1, 1]), load, MOB, cap, most=0.5)[0, 0]
    check(thick < 0.4 and
          abs((load[0, 0] / MOB).sum() / cap - 1) < tol,
          f'deposition to the capacity: {thick:.4f} m, less than 0.5 m')
    # Thin cover: either limit first, each less than the whole cover
    full = (COVER / MOB).sum()
    rock = np.array([0.25, 0.25, 0.5])
    alone, a = erode_one(one_cell(rock, [COVER]), MOB, 0.3 * full)
    both, b = erode_one(one_cell(rock, [COVER]), MOB, 0.3 * full, most=0.05)
    check(a < 0.05 and np.array_equal(alone, both), 'thin cover, capacity '
          f'first: {b:.4f} m, less than 0.05 m')
    got, b = erode_one(one_cell(rock, [COVER]), MOB, 0.9 * full, most=0.01)
    below(abs(b - 0.01), limit(1e-15, 1e-9), 'thin cover, greatest '
          'thickness first (m)')
    # 1.9 steps of E are 2, followed by hand
    f = np.array([0.3, 0.5, 0.2])
    e = 1.9 * X.STEP * DEPTH / MOB.max()
    got, _ = erode_one(one_cell(f, [f * 5]), MOB, e)
    surf, want = f * DEPTH, np.zeros(3)
    for _ in range(2):
        out = surf * MOB * (e / 2) / surf.sum()
        want += out
        surf += f * out.sum() - out
    below(float(np.abs(got / want - 1).max()), tol, 'steps of E: rounded up')
    # A load half a percent short of the capacity takes up the rest
    load = LOAD.astype(REAL).reshape(1, 1, 3).copy()
    cap = (LOAD / MOB).sum() * 1.005
    X.exchange(one_cell(f, [f]), load, MOB, cap, DEPTH)
    below(abs((load[0, 0].astype(float) / MOB).sum() / cap - 1), tol,
          'load 0.5 % short of the capacity: filled')


# 21 -------------------------------------------------------------------------

def maps_by_hand():
    tol = limit(1e-12, 1e-6)
    rng = np.random.default_rng(21)
    f = rng.random((4, 3, 3)) + 0.1
    f /= f.sum(axis=2, keepdims=True)
    s = S.Strata(4, 3, f)
    err = max(float(np.abs(s.basement[iy * 4 + ix] - f[ix, iy]).max())
              for ix in range(4) for iy in range(3))
    below(err, 1e-15, 'basement of column iy nx + ix: that of node (ix, iy)')
    square = rng.random((3, 3, 3)) + 0.1
    square /= square.sum(axis=2, keepdims=True)
    t = S.Strata(3, 3, [1, 1, 1])
    t.set_basement(square)
    below(float(np.abs(t.top_fractions() - square).max()), 1e-15,
          'the same for a square map given later')
    src = np.arange(12)
    src[[2, 5, 9]] = 9, 2, 0
    s.rearrange(src)
    want = f.swapaxes(0, 1).reshape(12, 3)[src]
    below(float(np.abs(s.basement - want).max()), 1e-15,
          'rearranged columns take their basement with them')
    # A very thin top layer is the surface
    s = one_cell([1, 1, 1], [[0, 0, 1], [1e-5, 0, 0]])
    check(np.array_equal(s.top_fractions()[0, 0], [1, 0, 0]),
          'a top layer of 0.01 mm is the surface')
    # 0.3 m of layers and 0.7 m of basement
    s = one_cell([0.5, 0.5, 0], [[0, 0, 0.2], [0, 0.1, 0]])
    below(float(np.abs(s.mean_fractions(1.0)[0, 0] -
                       [0.35, 0.45, 0.2]).max()), tol,
          'mean of the top 1 m, 0.7 m of it basement')
    # Each node with its own mixing depth
    layers = [[0.4, 0.1, 0.0], [0.0, 0.0, 0.03]]
    depth = np.array([[0.05, 0.1], [0.2, 0.4]])
    s = S.Strata(2, 2, [1, 1, 1])
    for x in layers:
        s.open_layer()
        s.lay(np.broadcast_to(np.array(x, REAL), (2, 2, 3)).copy())
    load = s.new_load()
    X.erode(s, load, MOB, 0.02, depth)
    err = max(float(np.abs(load[i, j] - erode_one(
        one_cell([1, 1, 1], layers), MOB, 0.02, depth[i, j])[0]).max())
        for i in range(2) for j in range(2))
    below(err, limit(1e-14, 1e-7), 'a map of mixing depths: every node its '
          'own (m)')
    check(len(np.unique(load[:, :, 2])) == 4, 'four depths, four results')
    # The same for erosion and deposition in one call: the load of two nodes
    # settles, that of the others is below the capacity
    s = S.Strata(2, 2, [1, 1, 1])
    for x in layers:
        s.open_layer()
        s.lay(np.broadcast_to(np.array(x, REAL), (2, 2, 3)).copy())
    s.open_layer()
    load = s.new_load()
    load[0, 0] = load[1, 0] = 0.1 * LOAD
    X.exchange(s, load, MOB, 0.02, depth)
    err, results = 0.0, []
    for i in range(2):
        for j in range(2):
            t = one_cell([1, 1, 1], layers)
            one = t.new_load()
            one[0, 0] = 0.1 * LOAD if j == 0 else 0.0
            X.exchange(t, one, MOB, 0.02, depth[i, j])
            c = j * 2 + i
            err = max(err, float(np.abs(load[i, j] - one[0, 0]).max()),
                      float(np.abs(s.store[c, :s.count] -
                                   t.store[0, :t.count]).max()))
            results.append(float(load[i, j, 2]))
    below(err, limit(1e-14, 1e-7), 'exchange() with a map of mixing depths: '
          'every node its own (m)')
    check(load[0, 0].sum() < 0.1 and load[0, 1].sum() > 0 and
          results[1] != results[3], 'nodes that lose and nodes that gain, '
          'and the depth counts')
    # A surface that falls below the layers
    s = S.Strata(1, 1, [0.5, 0.25, 0.25])
    s.add_between(np.zeros((1, 1)), np.ones((1, 1)), [1, 0, 0])
    out = s.add_between(np.ones((1, 1)), np.full((1, 1), -2.0), [0, 1, 0])
    below(float(np.abs(out[0, 0] - [2, 0.5, 0.5]).max()), tol,
          'surface 2 m below the layers: the rest from the basement (m)')
    s = S.Strata(1, 1, np.ones(6), 3)  # 2 classes, 3 sources
    got = s.by_source(np.array([[[1.0, 2, 3, 10, 20, 30]]]))
    check(np.array_equal(got[0, 0], [11, 22, 33]) and np.array_equal(
        s.by_class(np.array([[[1.0, 2, 3, 10, 20, 30]]]))[0, 0], [6, 60]),
        f'sums by source {got[0, 0]}')


# 22 -------------------------------------------------------------------------

def trace_that_cannot_move():
    mob = np.array([0.0, 1.0, 2.5])
    f = np.array([0.0, 0.5, 0.5])
    for x in (1e-30, 0.02):
        s = one_cell(f, [f])
        load = np.array([x, 0.01, 0.0], REAL).reshape(1, 1, 3)
        change = X.exchange(s, load, mob, 0.05, DEPTH)[0, 0]
        check(load[0, 0, 0] == 0, f'{x:g} m in the load: settled')
        filled = float((load[0, 0, 1:].astype(float) / mob[1:]).sum() / 0.05)
        if x < 1e-9:
            below(abs(filled - 1), limit(1e-10, 1e-5),
                  'the load then fills the capacity')
        else:  # 20 % of the mixing layer, so of the room 0.04, is theirs
            check(0.8 < filled < 0.9, 'the load then fills '
                  f'{filled:.3f} of the capacity, they cover the rest')
        below(abs(s.thickness()[0, 0] - 1 - change), limit(1e-14, 1e-6),
              'change of the surface = change of the layers (m)')
    s = one_cell(f, [f])
    load = np.array([0.02, 0.01, 0.0], REAL).reshape(1, 1, 3)
    change = X.exchange(s, load, mob, 0.05, DEPTH, most_laid=0.005)[0, 0]
    below(abs(change - 0.005) + abs(float(load[0, 0, 0]) - 0.015),
          limit(1e-15, 1e-8), 'at most 5 mm laid down: no erosion while some '
          'is left (m)')


# 23 -------------------------------------------------------------------------

def rounding_dust():
    rng = np.random.default_rng(23)
    small = limit(1e-12, 1e-5)
    rock = np.array([0.2, 0.3, 0.5])
    count = 2000 if HAVE_NUMBA else 200
    ways = {'take': 0, 'take single sediments': 0, 'cut_column': 0,
            'erode_column, greatest thickness': 0, 'thin cover, capacity': 0,
            'settle': 0}
    off = 0.0
    work = X.work_space(3)
    for _ in range(count):
        x = (rng.random((4, 3)) * 10.0 ** rng.uniform(-3, 1)).astype(REAL)
        y = x.astype(np.float64)
        # The three top layers, added up in another order
        amount = float(sum(y[3]) + sum(y[1]) + sum(y[2]))
        for way in ways:
            lay, load = x.copy(), np.zeros(3, REAL)
            if way == 'take':
                S.take_column(lay, 4, rock, amount, load, True)
            elif way == 'take single sediments':
                want = np.array([y[3, i] + y[1, i] + y[2, i]
                                 for i in range(3)], REAL)
                S.take_sediments_column(lay, 4, want, load)
                # A sum in single precision can be more than the layers hold
                if want.any() or (lay[0] < x[0] * (1 - 1e-4)).any():
                    ways[way] += 1
            elif way == 'cut_column':
                X.cut_column(lay, 4, rock, load, MOB, math.inf, amount)
            elif way == 'erode_column, greatest thickness':
                # The mixing layer then ends at the base of layer 1
                X.erode_column(lay, 4, rock, load, np.ones(3), 1e3 * amount,
                               float(sum(y[1])), float(sum(y[2]) + sum(y[3])),
                               X.STEP, work)
            elif way == 'thin cover, capacity':
                lay[0] = 0
                room = float(sum(y[3] / MOB) + sum(y[1] / MOB) +
                             sum(y[2] / MOB))
                X.erode_column(lay, 4, rock, load, MOB, room, 2 * amount,
                               math.inf, X.STEP, work)
            else:
                lay[:] = 0
                load[:] = x[1]
                X.settle_column(lay, 4, load, MOB, 0.0, float(sum(y[1])),
                                work)
                ways[way] += int(load.any())
                off = max(off, float(np.abs(lay[3] - x[1]).max()) / amount)
                continue
            t = lay.astype(np.float64).sum(axis=1) / amount
            if way != 'erode_column, greatest thickness':
                ways[way] += int(((t[1:] > 0) & (t[1:] < small)).any())
            else:  # The mixing layer is laid back in the top layer
                ways[way] += int(((t[1:3] > 0) & (t[1:3] < small)).any())
            held = lay.astype(np.float64).sum(axis=0) + load
            if way != 'thin cover, capacity':
                off = max(off, float(np.abs(held - y.sum(axis=0)).max()) /
                          amount)
            else:
                off = max(off, float(np.abs(held - y[1:].sum(axis=0)).max())
                          / amount)
    for way, n in ways.items():
        check(n == 0, f'{way}: {n} of {count} left a remainder of rounding '
              'errors')
    below(off, limit(1e-13, 2e-5), 'sediment made or lost / amount')


# 24 -------------------------------------------------------------------------

def run_file_limits():
    from sedarch.config import MIN_MIXING_DEPTH, read_run
    got = X.copy_mobility([1, 2, 3, 4, 5], 3)
    check(np.array_equal(got, [1, 2, 3]), '5 mobilities, 3 sediments: the '
          'first three')
    got = X.copy_mobility([1, 2, 3], 4, 2)
    check(np.array_equal(got, [1, 1, 2, 2]), '3 mobilities, 2 classes of 2 '
          'copies: the first two')
    try:
        X.copy_mobility([1, 2], 3)
        message = ''
    except InputError as e:
        message = str(e)
    check('2 mob' in message and '3 sed' in message, message or 'no message')
    text = '[sediments]\nmixing_depth = '
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'r.toml')
        for x, ok in ((1e-50, False), (1e-6, False), (0, False),
                      (MIN_MIXING_DEPTH, True), (0.1, True)):
            with open(path, 'w') as f:
                f.write(text + f'{x:g}\n')
            try:
                read_run(path)
                message = ''
            except InputError as e:
                message = str(e).replace(d + os.sep, '')
            check(('mixing_depth must be at least' in message) != ok,
                  f'mixing_depth {x:g}: {message or "read"}')


# 25 -------------------------------------------------------------------------

def compiled_code():
    if not HAVE_NUMBA:
        print('   numba is not here: nothing to test')
        return
    from sedarch import _jit
    with tempfile.TemporaryDirectory() as d:
        a = _jit._CodeFiles(d, 'f', 'new')
        b = _jit._CodeFiles(d, 'f', 'new')  # Another run, started as well
        a.save(('int',), 'code for int')
        b.save(('float',), 'code for float')
        check(a.load(('float',)) == 'code for float' and
              b.load(('int',)) == 'code for int' and a.load(('x',)) is None,
              'two runs at once: each set of types has its own code')
        old = _jit._CodeFiles(d, 'f', 'old')  # Started before an edit
        old.save(('int',), 'old code')
        check(a.load(('int',)) in (None, 'code for int') and
              old.load(('float',)) is None, 'code of an older source is '
              'never used')
        a.save(('int',), 'code for int')
        check(old.load(('int',)) is None and
              len([p for p in os.listdir(d)]) == 2, 'older code is removed')
        for p in os.listdir(d):
            with open(os.path.join(d, p), 'r+b') as f:
                f.truncate(20)
        check(a.load(('int',)) is None, 'a damaged file is not used')
        _jit._CodeFiles(os.path.join(d, 'none'), 'f', 'new').save(1, 'x')
        check(True, 'a folder that cannot be written: no error')
        # Four runs that compile at the same time, with nothing on disk
        env = dict(os.environ, NUMBA_CACHE_DIR=os.path.join(d, 'cache'))
        paths = [os.path.join(d, f'{i}.npz') for i in range(5)]

        def start(path):
            return subprocess.Popen([sys.executable, os.path.abspath(
                __file__), '--scenario', path], env=env)
        runs = [start(p) for p in paths[:4]]
        codes = [r.wait() for r in runs] + [start(paths[4]).wait()]
        mine = scenario()
        same = not any(codes)
        for p in paths if same else []:
            with np.load(p) as f:
                same &= all(np.array_equal(mine[k], f[k]) for k in mine)
        check(same, 'four runs that start on an empty folder, and one after '
              'them: the same result')


TESTS = [('Random operations', random_operations),
         ('Uptake fills the capacity', uptake),
         ('One grain class', one_class),
         ('Equal mobilities', equal_mobilities),
         ('Long erosion of a uniform deposit', long_erosion),
         ('Step of E halved', half_step),
         ('Deposition', deposition),
         ('Thin deposit', thin_deposit),
         ('Classes in another order', class_order),
         ('Provenance', provenance),
         ('Through several layers', through_layers),
         ('Save, restore, continue', save_restore),
         ('Operations on layers', layer_operations),
         ('With and without numba', with_and_without_numba),
         ('Moving flow (reported)', moving_flow),
         ('Time and memory (reported)', time_and_memory),
         ('Bulk erosion by a flow', bulk_by_flow),
         ('Erosion of bare rock', bare_rock),
         ('Cover thinner than the mixing layer', thin_cover),
         ('Two limits at once', two_limits),
         ('Maps by hand', maps_by_hand),
         ('A load with a grain that cannot move', trace_that_cannot_move),
         ('Removals equal to a layer', rounding_dust),
         ('Limits of the run file', run_file_limits),
         ('Compiled code on disk', compiled_code)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of core/strata.py '
                                'and core/exchange.py')
    p.add_argument('--no-numba', action='store_true')
    p.add_argument('--only', default='')
    p.add_argument('--scenario', help=argparse.SUPPRESS)
    a = p.parse_args()
    if a.scenario:
        np.savez(a.scenario, **scenario())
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
