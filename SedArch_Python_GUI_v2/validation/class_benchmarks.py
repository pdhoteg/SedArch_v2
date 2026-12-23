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
"""Benchmarks of the environment classes of paleoEnvironment (ENV_CLASS).

  python3 validation/class_benchmarks.py

1. Dune sand (Kocurek and Nielson 1986, p. 796): sand with its mode at
   0.1-0.3 mm builds dunes; a mode above 0.3 mm, a mode below 0.1 mm, or a
   second peak at 0.3-0.65 mm (zibars) does not; a coarse tail without a
   peak there does not stop dunes.
2. A homoclinal ramp (0.1 degrees, Burchette and Wright 1992, Fig. 1) of
   carbonate sediment: inner ramp to the fair-weather wave base, mid ramp
   to the storm wave base, outer ramp below; no slope and no basin; the
   zone edges fall at the wave-base depths to within one cell.
3. The same ramp with clastic sediment: shoreface above the fair-weather
   wave base, the rest as before.
4. A distally steepened ramp: gentle to 60 m, a 5 degree slope to 300 m,
   then a flat floor: the steep part is slope, the floor beyond it basin,
   the gentle part above the slope outer ramp.
5. A rimmed shelf: a reef band (the reef builders' sediment the largest
   part of the deposit) with shallow water behind it is reef and lagoon; a
   pond closed by land is lake; with open_edges = [] all water is lake.
6. Land: wind-laid dust above wind-laid sand is loess; dry dune sand is
   aeolian dune; the same sand within its own thickness of the water
   table, or where water laid less than the wind, is sand sheet; where
   water laid more it is alluvial; a deflation lag of granules is sand
   sheet; bare land with no deposit is none.
7. [[facies]] environments: a class with environments = ["reef"] takes
   only deposits of reef nodes.
8. [[facies]] fraction: a deposit of sand alone is sand, also where the
   thickness is the last digit less than the sum of its sediments.

Case 5 has the open sea on the east edge only.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..'))

from sedarch.paleoEnvironment import classes as C  # noqa: E402
from sedarch.paleoEnvironment.settings import Classes  # noqa: E402

FW, SW = 10.0, 40.0
DIAM = np.array([0.004, 0.25, 0.5, 1.0, 0.03])   # mm per class
CS = 1000.0


def aux(carb=(), reef=(), **maps):
    a = {'diam': DIAM, 'carbonate': np.isin(np.arange(1, 6), carb),
         'reef': np.isin(np.arange(1, 6), reef), 'dust_diameter': 0.0625,
         'water_table_height': 0.0}
    a.update(maps)
    return a


def profile(depth, ny=5):
    """Surface (nx x ny) of a profile of water depths along x"""
    return np.repeat(-np.asarray(depth, np.float64)[:, None], ny, axis=1)


def deposit(nx, ny, k, h=0.1):
    d = np.zeros((nx, ny, len(DIAM)))
    d[:, :, k - 1] = h
    return d


def edge_depth(out, row, cls):
    """Index of the first node of class cls along x"""
    idx = np.nonzero(out[:, row] == cls)[0]
    return idx[0] if idx.size else -1


def ramp(sed):
    angle = 0.1
    x = np.arange(400) * CS
    depth = 0.5 + x * math.tan(math.radians(angle))
    top = profile(depth)
    nx, ny = top.shape
    out = C.classify(top, 0.0, CS, deposit(nx, ny, sed), Classes(FW, SW),
                     aux(carb=(2,)))
    return depth, out


def steepened():
    gentle = 60.0 / 0.1 * 1  # dummy, replaced below
    d = []
    z = 2.0
    while z < 60:
        d.append(z)
        z += CS * math.tan(math.radians(0.1))
    while z < 300:
        d.append(z)
        z += CS * math.tan(math.radians(5.0))
    d += [300.0] * 60
    del gentle
    top = profile(d)
    nx, ny = top.shape
    out = C.classify(top, 0.0, CS, deposit(nx, ny, 2), Classes(FW, SW),
                     aux(carb=(2,)))
    return np.array(d), out


def rimmed(edges=('east',)):
    nx, ny = 40, 20
    depth = np.full((nx, ny), 60.0)
    depth[:30, :] = 5.0          # shelf top behind the rim
    depth[:5, :] = -3.0          # land on the west
    depth[8:12, 8:12] = 2.0      # pond inside an island
    depth[7, 7:13] = depth[12, 7:13] = -2.0
    depth[7:13, 7] = depth[7:13, 12] = -2.0
    top = -depth
    dep = np.zeros((nx, ny, len(DIAM)))
    dep[28:31, :, 2] = 0.5       # reef builders' sediment (class 3)
    dep[28:31, :, 0] = 0.1
    c = Classes(FW, SW)
    c.open_edges = edges
    out = C.classify(top, 0.0, CS, dep, c, aux(carb=(2, 3), reef=(3,)))
    return out


def land():
    nx, ny = 8, 1
    top = np.full((nx, ny), 5.0)
    dep = np.zeros((nx, ny, len(DIAM)))
    ws = np.zeros((nx, ny))
    wd = np.zeros((nx, ny))
    we = np.zeros((nx, ny))
    wl = np.zeros((nx, ny))
    # 0 loess: dust 0.2 over sand 0.05
    dep[0, 0, 4] = 0.2
    dep[0, 0, 1] = 0.05
    wd[0, 0] = 0.2
    ws[0, 0] = 0.05
    # 1 dry dune sand, mode 0.25 mm
    dep[1, 0, 1] = 0.3
    dep[1, 0, 2] = 0.05
    ws[1, 0] = 0.35
    # 2 the same at the water table
    dep[2, 0] = dep[1, 0]
    ws[2, 0] = 0.35
    top[2, 0] = 0.3
    # 3 the same where water laid less than the wind
    dep[3, 0] = dep[1, 0]
    ws[3, 0] = 0.35
    wl[3, 0] = 0.1
    # 4 water laid more than the wind
    dep[4, 0, 1] = 0.5
    ws[4, 0] = 0.1
    wl[4, 0] = 0.4
    # 5 a granule lag of a deflated surface
    dep[5, 0, 3] = 0.3
    we[5, 0] = 1.0
    # 6 bare land, eroded, nothing left
    we[6, 0] = 1.0
    # 7 a deposit with no wind (other processes)
    dep[7, 0, 0] = 0.2
    out = C.classify(top, 0.0, CS, dep, Classes(FW, SW),
                     aux(wind_sand=ws, wind_dust=wd, wind_eroded=we,
                         water_laid=wl))
    return [C.NAMES[k] for k in out[:, 0]]


def facies_environments():
    from sedarch.config import FaciesClass
    from sedarch.model.facies import Facies
    f = Facies()
    a = FaciesClass(name='boundstone', environments=[C.REEF])
    b = FaciesClass(name='other')
    f.classes = [a, b]
    sed = np.zeros(len(DIAM))
    sed[2] = 1.0
    return f.class_of(sed, 1.0, 5.0, C.REEF), \
        f.class_of(sed, 1.0, 5.0, C.LAGOON)


def facies_pure_sand():
    from sedarch.config import FaciesClass
    from sedarch.model.facies import Facies
    f = Facies()
    f.classes = [FaciesClass(name='sand', sediments=[2, 3],
                             has_fraction=True, fraction_min=0.5,
                             fraction_max=1.0),
                 FaciesClass(name='mud')]
    g = Facies()  # Sand alone, and nothing else
    g.classes = [FaciesClass(name='sand', sediments=[2, 3],
                             has_fraction=True, fraction_min=1.0,
                             fraction_max=1.0),
                 FaciesClass(name='no sand', sediments=[2, 3],
                             has_fraction=True, fraction_max=0.0),
                 FaciesClass(name='mixed')]
    sed = np.zeros(len(DIAM))
    sed[1], sed[2] = 0.095, 0.032
    h = float(sed.sum())
    mixed = sed.copy()
    mixed[0] = 1e-3 * h
    mud = np.zeros(len(DIAM))
    mud[0] = h
    return [c.class_of(sed, x, 5.0) for c in (f, g)
            for x in (h, np.nextafter(h, 0.0), np.nextafter(h, 1.0))] + \
        [g.class_of(mixed, float(mixed.sum()), 5.0), g.class_of(mud, h, 5.0)]


def main():
    bad = False

    def say(text, ok):
        nonlocal bad
        bad |= not ok
        print(f'{text}  {"ok" if ok else "FAIL"}')

    sheet = C.sheet_by_grains
    d = np.array([0.08, 0.15, 0.25, 0.35, 0.5, 1.0])
    cases = [([0, 0.3, 1, 0, 0, 0], False), ([0, 0.3, 1, 0.4, 0.2, 0.1], False),
             ([0, 0.3, 1, 0.2, 0.4, 0.1], True), ([0, 0, 0.3, 0.5, 1, 0], True),
             ([1, 0.3, 0, 0, 0, 0], True), ([0, 0, 0.2, 0, 0.1, 1], True)]
    got = [sheet(np.array(v, float), d) for v, _ in cases]
    say('1. dune sand: mode 0.25 dune, + falling coarse tail dune, + peak '
        'at 0.5 sheet, mode 0.5 sheet, mode 0.08 sheet, mode 1 sheet: ' +
        ' '.join('sheet' if g else 'dune' for g in got),
        got == [c for _, c in cases])
    for sed, inner in ((2, C.INNER), (1, C.SHOREFACE)):
        depth, out = ramp(sed)
        k_mid = edge_depth(out, 2, C.MID)
        k_out = edge_depth(out, 2, C.OUTER)
        step = depth[1] - depth[0]
        n = np.bincount(out.ravel(), minlength=len(C.NAMES))
        ok = (abs(depth[k_mid] - FW) <= step and
              abs(depth[k_out] - SW) <= step and
              n[C.SLOPE] == 0 and n[C.BASIN] == 0 and n[inner] > 0)
        say(f'{2 if sed == 2 else 3}. {"carbonate" if sed == 2 else "clastic"}'
            f' ramp: {C.NAMES[inner]} to {depth[k_mid - 1]:.2f} m, mid ramp '
            f'from {depth[k_mid]:.2f} m, outer ramp from {depth[k_out]:.2f} '
            f'm (wave bases {FW:g}, {SW:g}); slope {n[C.SLOPE]}, basin '
            f'{n[C.BASIN]}', ok)
    depth, out = steepened()
    row = out[:, 2]
    s0 = edge_depth(out, 2, C.SLOPE)
    b0 = edge_depth(out, 2, C.BASIN)
    say(f'4. distally steepened ramp: slope from {depth[s0]:.1f} m, basin '
        f'from {depth[b0]:.1f} m, outer ramp above the slope '
        f'{int((row[:s0] == C.OUTER).sum())} nodes',
        s0 > 0 and b0 > s0 and abs(depth[s0] - 60) < 20 and
        depth[b0] >= 290 and (row[s0:b0] == C.SLOPE).all() and
        (row[b0:] == C.BASIN).all())
    out = rimmed()
    n = np.bincount(out.ravel(), minlength=len(C.NAMES))
    ok = (out[29, 10] == C.REEF and out[20, 10] == C.LAGOON and
          out[10, 10] == C.LAKE and out[35, 10] == C.OUTER and
          out[2, 10] == C.NONE)
    say(f'5. rimmed shelf: reef {n[C.REEF]}, lagoon {n[C.LAGOON]}, lake '
        f'{n[C.LAKE]}, outer ramp {n[C.OUTER]}', ok)
    out = rimmed(())
    wet = out > C.LOESS
    say(f'   open_edges = []: {int((out[wet] == C.LAKE).sum())} of '
        f'{int(wet.sum())} wet nodes lake (reefs {int((out == C.REEF).sum())})',
        ((out[wet] == C.LAKE) | (out[wet] == C.REEF)).all())
    got = land()
    want = ['loess', 'aeolian_dune', 'sand_sheet', 'sand_sheet', 'alluvial',
            'sand_sheet', 'none', 'alluvial']
    say('6. land: ' + ', '.join(got), got == want)
    a, b = facies_environments()
    say(f'7. [[facies]] environments: reef node class {a}, lagoon node class '
        f'{b}', a == 1 and b == 2)
    got = facies_pure_sand()
    say(f'8. [[facies]] fraction: sand alone [0.5, 1] and [1, 1], '
        f'0.1 % mud, mud alone: classes {got}',
        got == [1, 1, 1, 1, 1, 1, 3, 2])
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
