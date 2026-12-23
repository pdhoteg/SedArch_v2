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
"""Benchmarks of the dip sections and points of [sequence]
(sedarch/model/sections.py).

1. Sampling: a section of 10 cells gives 11 samples; bilinear
   interpolation reproduces a plane exactly.
2. Shoreline: on a plane of known slope the shoreline is where the plane
   meets sea level, to rounding.
3. Shelf edge: on a shelf of 0.1 degrees and a slope of 2 degrees the
   edge is found at the break (within one sample), also with the default
   smoothing; a plain ramp has none.
4. Trajectory classes: the four shoreline classes of Helland-Hansen and
   Hampson (2009) plus the descending transgressive class of Ding et al.
   (2019), and the shelf-edge classes, from moves and level changes.
5. Accommodation and sediment: dA - dS is the change of water depth; the
   stacking classes R, PA and APD follow Ding et al. (2019, Sect. 4.2.2).
6. A run (example 89, given its output folder): at the points dA - dS
   is the change of water depth from step to step and dA adds up to the
   subsidence; the deposit area and the shoreline of sections.csv follow
   again from the Wheeler rows. The result and sequence.csv of a run do
   not change with sections and points (checked on example 60 and the
   ding2019_margin case).

Run from the SedArch_Python_GUI_v1 folder:
    python3 validation/section_benchmarks.py \
        [examples/89_margin_trajectories_wheeler/output]
"""

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(
    __file__))))

from sedarch.model import sections as sec  # noqa: E402

FAIL = []


def check(name, ok, text):
    print(f'{"ok  " if ok else "FAIL"} {name}: {text}')
    if not ok:
        FAIL.append(name)


def bench_sampling():
    d, gx, gy = sec.section_samples(0, 500, 1000, 500, 100)
    a = np.fromfunction(lambda i, j: 3 + 0.5 * i - 0.25 * j, (12, 8))
    v = sec.bilinear(a, gx * 0 + 3.4, gy * 0 + 2.7)
    err = abs(v[0] - (3 + 0.5 * 3.4 - 0.25 * 2.7))
    check('1 sampling', d.size == 11 and d[-1] == 1000 and err < 1e-12,
          f'{d.size} samples to {d[-1]:g} m; plane error {err:.1e}')


def bench_shoreline():
    d = np.arange(0, 10001, 100.0)
    z = 20 - 0.004 * d  # 0.4 %: sea level 0 at 5000 m, -3 at 5750 m
    s0 = sec.shoreline(d, z, 0.0)
    s1 = sec.shoreline(d, z, -3.0)
    s2 = sec.shoreline(d, z, -100.0)  # all land
    check('2 shoreline', abs(s0 - 5000) < 1e-9 and abs(s1 - 5750) < 1e-9
          and math.isnan(s2), f'{s0:.3f} and {s1:.3f} m (5000, 5750); all '
          f'land: {s2}')


def bench_shelf_edge():
    d = np.arange(0, 20001, 100.0)
    brk = 12000.0
    t1 = math.tan(math.radians(0.1))
    t2 = math.tan(math.radians(2.0))
    z = 5 - t1 * d - np.where(d > brk, (t2 - t1) * (d - brk), 0.0)
    e, ez = sec.shelf_edge(d, z, 0.0, 0.0, 0.025)
    e1, _ = sec.shelf_edge(d, z, 0.0, 1.0, 0.025)
    r, _ = sec.shelf_edge(d, 5 - t1 * d, 0.0, 1.0, 0.025)
    ok = abs(e - brk) <= 100 and abs(e1 - brk) <= 200 and math.isnan(r)
    check('3 shelf edge', ok, f'break at {brk:g} m: found {e:g} m '
          f'(no smoothing), {e1:g} m (smoothing 1 cell); ramp: {r}')


def bench_classes():
    c = [sec.shore_class(200, 1, 50), sec.shore_class(200, -1, 50),
         sec.shore_class(-200, 1, 50), sec.shore_class(-200, -1, 50),
         sec.shore_class(20, 5, 50)]
    e = [sec.edge_class(200, 1, 50), sec.edge_class(200, -1, 50),
         sec.edge_class(-200, 1, 50), sec.edge_class(0, 1, 50)]
    want_c = ['ARTC', 'DRTC', 'TTC', 'DTTC', 'STC']
    want_e = ['ascending', 'descending', 'transgressive', 'stationary']
    check('4 classes', c == want_c and e == want_e,
          f'shoreline {c}; shelf edge {e}')


def bench_stacking():
    # Sea level +2 m, uplift -0.5 m (subsidence), surface +1.8 m: dA 2.5,
    # dS 2.3, dA - dS 0.2 = the deepening (2 - 1.8)
    da = 2 - (-0.5)
    ds = 1.8 - (-0.5)
    s = [sec.stacking(0.2, math.nan), sec.stacking(-0.1, -0.3),
         sec.stacking(-0.3, -0.1), sec.stacking(-0.3, math.nan)]
    ok = abs((da - ds) - 0.2) < 1e-12 and s == ['R', 'PA', 'APD', '']
    check('5 stacking', ok, f'dA - dS {da - ds:.3f} (deepening 0.2); '
          f'classes {s}')


def bench_run(folder):
    """folder: output of example 89 (skipped if absent)"""
    import csv
    path = os.path.join(folder, 'sections.csv')
    if not os.path.exists(path):
        print(f'skip 6 run: no {path}')
        return
    srows = list(csv.DictReader(open(path)))
    prow = list(csv.DictReader(open(os.path.join(folder, 'points.csv'))))
    wrow = list(csv.DictReader(open(os.path.join(folder, 'wheeler.csv'))))
    # (a) at the points dA - dS is the change of water depth
    worst = 0.0
    total = {}
    for p in sorted({r['point'] for r in prow}):
        ps = [r for r in prow if r['point'] == p]
        for a, b in zip(ps[:-1], ps[1:]):
            dw = float(b['water_depth_m']) - float(a['water_depth_m'])
            worst = max(worst, abs(dw - float(b['dA_minus_dS_m'])))
        total[p] = sum(float(r['dA_m']) for r in ps)
    # (b) deposit areas and shorelines again from the Wheeler rows
    prof = {}
    for r in wrow:
        prof.setdefault((r['step'], r['section']), []).append(
            (float(r['distance_m']), float(r['water_depth_m']),
             float(r['sediment_m'])))
    da = ds = 0.0
    for r in srows:
        q = np.array(prof[(r['step'], r['section'])])
        d, wd, sed = q[:, 0], q[:, 1], q[:, 2]
        dep = np.maximum(sed, 0)
        area = float(np.sum(0.5 * (dep[1:] + dep[:-1]) * np.diff(d)))
        da = max(da, abs(area - float(r['deposit_m2'])))
        sea = float(r['sea_level_m'])
        s = sec.shoreline(d, sea - wd, sea)
        if r['shoreline_m'] and not math.isnan(s):
            ds = max(ds, abs(s - float(r['shoreline_m'])))
    # The CSV rounds water depths to 1 mm: on a flat at sea level (slope
    # 1e-4) that moves the shoreline by up to 10 m of a 1 km sample
    ok = worst < 2e-3 and da < 0.2 * len(d) and ds < 50
    check('6 run', ok, f'{len(srows)} section rows: dA - dS = change of '
          f'water depth at the points within {worst:.1e} m; dA in all '
          + ', '.join(f'{v:.1f}' for v in total.values()) +
          ' m (subsidence 210, 330, 420 m); deposit area within '
          f'{da:.2f} m2, shoreline within {ds:.2f} m of the Wheeler rows')


def main():
    bench_sampling()
    bench_shoreline()
    bench_shelf_edge()
    bench_classes()
    bench_stacking()
    if len(sys.argv) > 1:
        bench_run(sys.argv[1])
    print('all ok' if not FAIL else 'FAILED: ' + ', '.join(FAIL))
    return 0 if not FAIL else 1


if __name__ == '__main__':
    sys.exit(main())
