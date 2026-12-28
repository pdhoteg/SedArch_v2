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
"""Benchmarks of slope failure ([slope_failure],
sedarch/processes/slope_failure.py): the angles are those of the true
steepness of the ground, whatever its direction to the grid.

1. A plane of 25 degrees in the directions 0 to 90 degrees to the grid: the
   steepness the rule measures is 25 degrees.
2. A long ridge of 25 degrees with a critical angle of 15, at 0, 22.5 and 45
   degrees to the grid: what is left stands at 15 degrees.
3. A cone of 25 degrees on a flat floor: the debris reaches as far along the
   grid (0 degrees) as at 22.5 and 45 degrees to it, and fills its box as a
   circle does (pi / 4). The reach is that of the debris thicker than 1 m;
   the thicker parts are reported.
4. Tests 2 and 3 with cells of half the size.
5. A rough cone of two sediments, one of them fine: the volume of every
   sediment is kept, and the calls settle within the pass limit.
6. The same ground mirrored and turned by 90 degrees gives the mirrored and
   the turned result but for the fixed order of the nodes: the part of the
   debris that lies elsewhere, reported, and the centre of the debris of a
   smooth cone, which stays within a cell of the centre of the cone.

Run from the SedArch_Python_GUI_v2 folder:
    python3 validation/slope_failure_benchmarks.py
"""

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..'))
from sedarch.numerics import REAL  # noqa: E402
from sedarch.processes.slope_failure import (MAX_PASSES, _fail,  # noqa: E402
                                             _stand, _tan_deg)

FAIL = []
CRITICAL, RUNOUT, TURBIDITE = 15.0, 2.0, 0.3  # degrees


def check(name, ok, text):
    print(f'{"ok  " if ok else "FAIL"} {name}: {text}')
    if not ok:
        FAIL.append(name)


def fail(z, cs, second=None):
    """Let the ground z (m, all of it deposit) fail; second: the fraction of
    a second, fine sediment. Returns the ground, the thickness of every
    sediment before and after, settled and the number of passes"""
    nx, ny = z.shape
    share = np.zeros_like(z) if second is None else second
    top = z.astype(REAL).copy(order='C')
    store = np.zeros((nx * ny, 3, 2), REAL)
    store[:, 1, 0] = (z * (1.0 - share)).T.ravel()  # node iy * nx + ix
    store[:, 1, 1] = (z * share).T.ravel()
    before = store.sum(axis=(0, 1), dtype=np.float64)
    tanc = np.full(2, _tan_deg(CRITICAL))
    r = _fail(top, store, 2, np.full((nx * ny, 2), 0.5), np.zeros_like(top),
              np.float64(cs), REAL(1e6), tanc, np.array([False, True]),
              second is not None, _tan_deg(RUNOUT), _tan_deg(TURBIDITE),
              False, False, MAX_PASSES, 0.0)
    return (top.astype(np.float64), before,
            store.sum(axis=(0, 1), dtype=np.float64), r[3], r[4])


def axes(cs, half=3000.0):
    g = np.arange(-round(half / cs), round(half / cs) + 1) * cs
    return np.meshgrid(g, g, indexing='ij')


def cone(cs, height=150.0):
    x, y = axes(cs)
    return np.clip(height - np.hypot(x, y) * math.tan(math.radians(25)), 0,
                   None)


def bench_plane():
    cs, t = 50.0, math.tan(math.radians(25))
    worst = 0.0
    for a in np.radians(np.arange(0, 91, 7.5)):
        # Heights of the lower neighbours along x and y of a node at 0 whose
        # ground falls at 25 degrees in the direction a
        z = _stand(-t * math.cos(a) * cs, -t * math.sin(a) * cs, t * cs)
        worst = max(worst, abs(z))
    check('1 steepness of a plane', worst < 1e-9,
          f'height at which a node stands at 25 degrees: at most '
          f'{worst:.1e} m off the plane, 0 to 90 degrees to the grid')


def ridge(cs, a):
    """Median steepness (degrees) left on the flanks of the ridge at a
    degrees to the grid"""
    x, y = axes(cs)
    q = x * math.cos(math.radians(a)) + y * math.sin(math.radians(a))
    z = np.clip(600 - np.abs(q) * math.tan(math.radians(25)), 0, None)
    top, _, _, settled, _ = fail(z, cs)
    gx, gy = np.gradient(top, cs)
    dip = np.degrees(np.arctan(np.hypot(gx, gy)))
    on = ((np.abs(x) < 1500) & (np.abs(y) < 1500) & (np.abs(q) > 150) &
          (np.abs(q) < 700))
    return float(np.median(dip[on])), settled


def bench_ridge():
    for name, cs in (('2 ridge', 50.0), ('4 ridge, half the cells', 25.0)):
        left = [ridge(cs, a) for a in (0.0, 22.5, 45.0)]
        ok = all(s and abs(d / CRITICAL - 1) < 0.05 for d, s in left)
        check(name, ok,
              f'left at {", ".join(f"{d:.2f}" for d, _ in left)} degrees at '
              f'0, 22.5 and 45 degrees to the grid (want {CRITICAL:g}), '
              f'cells of {cs:g} m')


def reach(top, cs, thick):
    """Mean reach (m) of the debris thicker than thick at 0, 22.5 and 45
    degrees to the grid, and the part of its box it fills"""
    n = top.shape[0]
    c = n // 2
    r = np.arange(0.0, c * cs, cs / 10)
    out = np.zeros(16)
    for k in range(16):
        a = math.radians(22.5 * k)
        x, y = c + r * math.cos(a) / cs, c + r * math.sin(a) / cs
        i = np.clip(np.floor(x).astype(int), 0, n - 2)
        j = np.clip(np.floor(y).astype(int), 0, n - 2)
        u, v = x - i, y - j
        z = (top[i, j] * (1 - u) * (1 - v) + top[i + 1, j] * u * (1 - v) +
             top[i, j + 1] * (1 - u) * v + top[i + 1, j + 1] * u * v)
        out[k] = r[np.nonzero(z > thick)[0].max()]
    on = top > thick
    i, j = np.nonzero(on)
    box = on.sum() / ((np.ptp(i) + 1) * (np.ptp(j) + 1))
    return np.array([out[::4].mean(), out[1::2].mean(),
                     out[2::4].mean()]), box


def bench_cone():
    kept = []
    for name, cs in (('3 cone', 50.0), ('4 cone, half the cells', 25.0)):
        top, _, _, settled, passes = fail(cone(cs), cs)
        rows = [reach(top, cs, h) for h in (1.0, 5.0, 10.0)]
        r, box = rows[0]
        off = np.abs(r / r.mean() - 1).max()
        kept.append(r.mean())
        text = '; '.join(
            f'> {h} m {a[0]:.0f}, {a[1]:.0f}, {a[2]:.0f} m, box {b:.2f}'
            for h, (a, b) in zip((1, 5, 10), rows))
        check(name, settled and off < 0.1 and abs(box - math.pi / 4) < 0.08,
              f'reach at 0, 22.5 and 45 degrees and part of the box filled '
              f'(circle {math.pi / 4:.2f}): {text}; reach over 1 m at most '
              f'{100 * off:.0f} % off its mean; {passes} passes')
    change = kept[1] / kept[0] - 1
    check('4 reach, half the cells', abs(change) < 0.1,
          f'{100 * change:+.0f} % (want within 10)')


def rough():
    """A rough cone beside the middle and the share of its fine sediment"""
    cs = 50.0
    x, y = axes(cs)
    rng = np.random.default_rng(3)
    z = np.clip(400 - np.hypot(x - 420, y + 310) *
                math.tan(math.radians(25)), 0, None)
    z = z + 5.0 * rng.random(z.shape)
    return cs, z, 0.2 + 0.4 * rng.random(z.shape)


def bench_volume():
    cs, z, share = rough()
    _, before, after, settled, passes = fail(z, cs, share)
    err = float(np.abs(after / before - 1).max())
    check('5 volume', settled and err < 1e-12,
          f'every sediment kept within {err:.1e}; settled in {passes} '
          f'passes (limit {MAX_PASSES})')


def bench_symmetry():
    cs, z, share = rough()
    base = fail(z, cs, share)[0]
    moved = np.clip(base - z, 0, None).sum()
    parts = []
    for f in (lambda g: g[::-1], lambda g: g[:, ::-1], np.rot90,
              np.transpose):
        got = fail(np.ascontiguousarray(f(z)), cs,
                   np.ascontiguousarray(f(share)))[0]
        parts.append(np.abs(got - f(base)).sum() / 2 / moved)
    x, y = axes(cs)
    top = fail(cone(cs), cs)[0]
    centre = math.hypot((top * x).sum(), (top * y).sum()) / top.sum()
    check('6 mirrored and turned ground', centre < cs,
          'part of the debris that lies elsewhere: ' +
          ', '.join(f'{n} {100 * p:.1f} %' for n, p in zip(
              ('mirrored in x', 'in y', 'turned by 90 degrees',
               'x and y exchanged'), parts)) +
          f'; centre of the debris of a smooth cone {centre:.0f} m off '
          f'(cells of {cs:g} m)')


def main():
    bench_plane()
    bench_ridge()
    bench_cone()
    bench_volume()
    bench_symmetry()
    print('all ok' if not FAIL else f'{len(FAIL)} failed: ' +
          ', '.join(FAIL))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
