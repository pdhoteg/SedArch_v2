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
"""Benchmarks of the fuzzy-logic growth rules of [[fuzzy_set]] and
[[fuzzy_rule]] (sedarch/processes/fuzzy.py; Nordlund 1999, Computers &
Geosciences 25, 449-456).

1. Membership: piecewise linear between the points, the end degrees
   beyond them.
2. Two rules worked by hand: "if water_depth is moderate and slope is
   gentle then growth is high" and "if clastic_rate is high then growth
   is none". At depth 6 m (moderate 0.6), slope 3.5 deg (gentle 0.3) and
   clastic rate 0.8 m/ka (high 0.8) the first rule is 0.3 true and the
   second 0.8 true; the scaled conclusions do not overlap, so the
   centroid is (0.3 x 3 + 0.4 x 1/3) / (0.3 + 0.4) = 1.47619 m/ka.
3. "not": 1 - membership; where no rule is true there is no growth.
4. A light curve from three rules (shallow, middle, deep water): the
   rate falls with depth, is the "fast" set's centroid in the shallowest
   water and 0 below the deepest set, and follows the curve of Bosscher
   and Schlager (1992), 3 tanh(10 exp(-0.08 depth)) m/ka, within 0.4
   m/ka (three sets 15 m apart).
5. Growth: under water the thickness grown is the rate of the rules
   times the factor of the group and the duration, all of it into the
   group's class; on land nothing grows.

Run from the SedArch_Python_GUI_v1 folder:
    python3 validation/fuzzy_benchmarks.py
"""

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(
    __file__))))

from sedarch.processes import fuzzy as fz  # noqa: E402

FAIL = []


def check(name, ok, text):
    print(f'{"ok  " if ok else "FAIL"} {name}: {text}')
    if not ok:
        FAIL.append(name)


def bench_membership():
    p = np.array([[0, 0], [10, 1], [20, 1], [30, 0]])
    v = fz.membership(p, [-5, 5, 15, 25, 40])
    ok = np.allclose(v, [0, 0.5, 1, 0.5, 0])
    check('1 membership', ok, 'degrees ' + ', '.join(f'{x:g}' for x in v) +
          ' at -5, 5, 15, 25, 40 (0, 0.5, 1, 0.5, 0)')


SETS = {
    'moderate': ('water_depth', np.array([[0, 0], [10, 1], [1000, 1]])),
    'gentle': ('slope', np.array([[0, 1], [5, 0]])),
    'muddy': ('clastic_rate', np.array([[0, 0], [1, 1]])),
    'high': ('growth', np.array([[2, 0], [3, 1], [4, 0]])),
    'none': ('growth', np.array([[0, 1], [1, 0]])),
}


def bench_two_rules():
    rules = [([('moderate', False), ('gentle', False)], 'high'),
             ([('muddy', False)], 'none')]
    inp = {'water_depth': np.array([6.0]), 'slope': np.array([3.5]),
           'clastic_rate': np.array([0.8])}
    v = float(fz.infer(SETS, rules, inp)[0])
    exact = (0.3 * 3 + 0.4 / 3) / 0.7
    check('2 two rules', abs(v - exact) < 1e-4,
          f'{v:.5f} m/ka, by hand {exact:.5f}')


def bench_not():
    rules = [([('moderate', False), ('muddy', True)], 'high')]
    inp = {'water_depth': np.array([10.0, 10.0, 0.0]),
           'clastic_rate': np.array([0.0, 1.0, 0.0])}
    v = fz.infer(SETS, rules, inp)
    ok = abs(v[0] - 3) < 1e-9 and v[1] == 0 and v[2] == 0
    check('3 not', ok, f'clear water {v[0]:g}, muddy {v[1]:g}, dry or at '
          f'sea level {v[2]:g} m/ka')


def bench_light_curve():
    sets = {
        'shallow': ('water_depth', np.array([[0, 1], [25, 1], [40, 0]])),
        'middle': ('water_depth', np.array([[25, 0], [40, 1], [55, 0]])),
        'deep': ('water_depth', np.array([[40, 0], [55, 1], [70, 0]])),
        'fast': ('growth', np.array([[2.9, 0], [3, 1], [3.1, 0]])),
        'medium': ('growth', np.array([[1.1, 0], [1.2, 1], [1.3, 0]])),
        'slow': ('growth', np.array([[0.2, 0], [0.3, 1], [0.4, 0]])),
    }
    rules = [([('shallow', False)], 'fast'), ([('middle', False)], 'medium'),
             ([('deep', False)], 'slow')]
    d = np.arange(0, 101, 1.0)
    v = fz.infer(sets, rules, {'water_depth': d})
    ref = 3 * np.tanh(10 * np.exp(-0.08 * d))
    mono = bool(np.all(np.diff(v) <= 1e-12))
    top = 3.0
    err = float(np.max(np.abs(v - ref)[d <= 70]))
    ok = mono and abs(v[0] - top) < 1e-3 and v[-1] == 0 and err < 0.4
    check('4 light curve', ok,
          f'rate falls with depth: {mono}; {v[0]:.3f} m/ka at 0 m (the '
          f'"fast" centroid {top:.3f}), {v[30]:.2f} at 30 m, {v[50]:.2f} '
          f'at 50 m, 0 below 70 m; within {err:.2f} m/ka of 3 tanh(10 '
          'exp(-0.08 depth)) down to 70 m')


def bench_growth():
    from sedarch.config import GrowthGroup
    from sedarch.core.column_grid import ColumnGrid
    from sedarch.core.sediment_column import SedColumn
    from sedarch.numerics import REAL
    from sedarch.processes.growth import grow_sediment
    SedColumn.reset_sediments()
    SedColumn.set_num_sediments(2)
    SedColumn.set_sed_trans_from_diam(np.array([0.25, 0.5]))
    nx, ny = 41, 3
    depth = np.repeat(np.linspace(-5, 75, nx)[:, None], ny, axis=1)
    top = (-depth).astype(REAL)
    cols = ColumnGrid()
    cols.create_basement(nx, ny, [1, 0])
    for iy in range(ny):
        for ix in range(nx):
            cols(ix, iy).push_back()
    sets = {
        'shallow': ('water_depth', np.array([[0, 1], [25, 1], [40, 0]])),
        'middle': ('water_depth', np.array([[25, 0], [40, 1], [55, 0]])),
        'fast': ('growth', np.array([[2.9, 0], [3, 1], [3.1, 0]])),
        'medium': ('growth', np.array([[1.1, 0], [1.2, 1], [1.3, 0]])),
    }
    rules = [(0, [('shallow', False)], 'fast'),
             (0, [('middle', False)], 'medium')]
    g = GrowthGroup()
    g.factor = REAL(0.5)
    g.sed_id = REAL(2)
    t0 = top.astype(float)
    rate = fz.infer(sets, [(c, t) for _, c, t in rules],
                    {'water_depth': depth})
    grow_sediment(top, cols, 0.0, 2.0, np.array([[0.0], [0.0]], REAL), [g],
                  None, None, None, (sets, rules, 50.0))
    grown = top.astype(float) - t0
    lay = np.array([[float(cols(ix, iy).layers[-1][1]) for iy in range(ny)]
                    for ix in range(nx)])
    deep = depth > 3.5
    err = float(np.max(np.abs(grown - rate * 0.5 * 2.0)[deep]))
    land = float(np.max(np.abs(grown[depth <= 0])))
    SedColumn.reset_sediments()
    check('5 growth', err < 1e-5 and land == 0 and
          np.allclose(lay, grown, atol=1e-6),
          f'grown = rule rate x factor x duration within {err:.1e} m under '
          f'water (to {float(grown.max()):.2f} m in 2 ka), into class 2; '
          f'none on land ({land:g} m)')


def main():
    bench_membership()
    bench_two_rules()
    bench_not()
    bench_light_curve()
    bench_growth()
    print('all ok' if not FAIL else 'FAILED: ' + ', '.join(FAIL))
    return 0 if not FAIL else 1


if __name__ == '__main__':
    sys.exit(main())
