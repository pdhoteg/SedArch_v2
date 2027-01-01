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
"""Benchmarks of the wear of bare basement ([sediments] loose_basement and
rock_wear; processes/wave_power.py eq. 9, processes/slope_diffusion.py).

  python3 validation/rock_wear_benchmarks.py [--no-numba] [--only N,N]

 1. The default k gives the measured rate: 0.06 mm/a at 1 m below the sea
    under waves at the breaking limit (Trenhaile and Layzell 1980, p. 209),
    by its formula and through wave_power on a plane beach of 1:50 in cells
    of 5 m, where E = 0.06 mm/a x h / 1 m within 5 % from 0.5 to 2 m deep
    (cells of 100 m are shown: friction across a cell lowers it).
 2. Bare rock under a large K wears at k V^2: no cell loses more than
    k V^2 x the time, the highest exactly that; the surface keeps its volume
    and each size gains what the rock gave in the fractions of the basement.
 3. k halved and doubled: on a ramp where the wear is the limit, the rock
    worn halves and doubles where the rock stays bare (at the foot of the
    ramp the worn grains cover it), and the sum is within 1/40 of that of the
    same time cut into 64 calls; under real waves on a rocky ramp it falls and
    rises with k, never by more than k does.
 4. rock_wear = 0: no rock is worn; each size keeps its mass.
 5. Slope dispersion: with loose_basement = false bare rock is not worn,
    with true it is; mass of each size.
 6. One step with and without numba: the same surface within 1e-9 m.
 7. Run files: the keys, their errors, and a whole run with waves wears
    less rock with the default than with loose_basement = true.
"""

from __future__ import annotations

import argparse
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
from sedarch.config import read_run  # noqa: E402
from sedarch.core.curves import Curve  # noqa: E402
from sedarch.core.strata import Strata  # noqa: E402
from sedarch.errors import InputError  # noqa: E402
from sedarch.numerics import REAL  # noqa: E402
from sedarch.processes import slope_diffusion as D  # noqa: E402
from sedarch.processes import wave_power as W  # noqa: E402

failures = 0
DX = 100.0
DIAMETERS = np.array([0.5, 0.2, 0.05])  # mm
ROCK = np.array([0.5, 0.3, 0.2])


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok  " if ok else "FAIL"}   {text}')


def group(azimuths, amplitude=1.0, period=10.0, sed_factor=1.0):
    """Sources of Hs = 2 x amplitude"""
    return SimpleNamespace(
        factor=1.0, sed_factor=sed_factor, time_curve=Curve(),
        sources=np.array([(a, amplitude, period) for a in azimuths], float).T)


def bed(top, thickness=0.0, fractions=(0.2, 0.4, 0.4), rock=ROCK):
    s = Strata(*top.shape, np.array(rock), 1)
    s.open_layer()
    s.lay(np.asarray((thickness * np.ones(top.shape))[:, :, None] *
                     np.array(fractions), REAL))
    s.open_layer()
    return np.array(top, REAL), s


def sizes(s):
    return s.store.sum(axis=(0, 1), dtype=np.float64)


def ramp(nx=40, ny=6, slope=0.01, top=-0.5):
    """A plane slope down to the east (x), m"""
    x = np.arange(nx)[:, None] * DX + np.zeros(ny)[None, :]
    return top - slope * x


def plane_beach(dx=DX):
    x = np.arange(int(8000 / dx))[:, None] * dx + np.zeros(5)[None, :]
    return 3.0 - x / 50.0  # 1:50, land to the west


def waves_on(top, s, k=None, groups=None, time=2.0):
    """One call of the waves over time (ka) with the rock law (k; None:
    loose rock). Returns the rock worn (m, summed over the cells)"""
    groups = groups or [group([90])]
    w, p = W.sediment_constants(DIAMETERS)
    ks = W.median_roughness(s, DIAMETERS, 0.1)
    out = W.wave_power(top, DX, 0.0, 0.0, groups, ks)
    before = sizes(s).sum()
    W.carry_by_waves(top, s, DX, 0.0, time,
                     W.transport_rates(out['u3'], out['u5'], w, p),
                     W.bed_in_motion(out['surf'], 0.1),
                     wear=None if k is None else W.rock_wear(out['v2'], k))
    return sizes(s).sum() - before


# 1 --------------------------------------------------------------------------

def measured_rate():
    h = W.ROCK_WEAR_DEPTH
    v2 = W.G * (math.sqrt(2.0) * W.GAMMA * h) ** 2 / (4.0 * h)
    e = W.ROCK_WEAR * v2
    check(abs(e - 0.06) < 1e-12, f'k = {W.ROCK_WEAR:.4f} m/ka per (m/s)^2: '
          f'E = {e:.4f} m/ka at V^2 = {v2:.3f} (m/s)^2, h = 1 m (0.06 mm/a, '
          'Vale of Glamorgan)')
    for dx in (5.0, DX):
        z = plane_beach(dx)
        out = W.wave_power(z, dx, 0.0, 0.0,
                           [group([90], amplitude=1.0, period=12.0)], 0.0005)
        e = W.rock_wear(out['v2'])
        depth = -z
        pick = (depth >= 0.5) & (depth <= 2.0)
        ratio = e[pick] / (0.06 * depth[pick])
        text = (f'plane beach of 1:50, cells of {dx:g} m, Hs 2 m, 12 s: E / '
                f'(0.06 mm/a x h / 1 m) {ratio.min():.3f} to '
                f'{ratio.max():.3f} from 0.5 to 2 m deep ({pick.sum()} '
                'cells)')
        if dx == DX:  # Friction across the cell lowers the height it leaves
            print('  note   ' + text)
        else:
            check(pick.sum() > 0 and np.abs(ratio - 1).max() < 0.05, text)


# 2 --------------------------------------------------------------------------

def wear_limited(wear=0.5, time=2.0, calls=1):
    """Bare rock ramp, K = 1e5 m2/ka for all sizes, wear (m/ka) everywhere.
    calls: the time is cut into so many. Returns (rock lost per cell, the
    surface before and after, strata, the sizes before)"""
    z = ramp()
    top, s = bed(z)
    start = top.astype(float)
    before = sizes(s)
    rates = np.full((len(DIAMETERS),) + z.shape, 1e5)
    for m in range(calls):
        W.carry_by_waves(top, s, DX, time * m / calls, time * (m + 1) / calls,
                         rates, np.full(z.shape, 0.1),
                         wear=np.full(z.shape, wear))
    lost = np.maximum(start - top.astype(float), 0.0)
    return lost, start, top.astype(float), s, before


def bare_rock():
    wear, time = 0.5, 2.0
    lost, start, end, s, before = wear_limited(wear, time)
    most = wear * time
    check(lost.max() <= most * (1 + 1e-9),
          f'no cell loses more than k V^2 x time = {most:g} m: most '
          f'{lost.max():.6g} m')
    top_row = lost[0]
    check(np.abs(top_row - most).max() < 1e-9 * most,
          f'the highest cells, which get no inflow, lose exactly {most:g} m '
          f'({top_row.min():.9g} to {top_row.max():.9g})')
    change = end.sum() - start.sum()
    check(abs(change) < 1e-9 * lost.sum(),
          f'the volume of the surface is kept: {change:.2e} m against '
          f'{lost.sum():.3g} m worn')
    gained = sizes(s) - before
    rock = gained.sum()
    check(np.abs(gained - rock * s.basement[0]).max() < 1e-9 * rock,
          f'each size gains what {rock:.4g} m of rock gave in the fractions '
          'of the basement')


# 3 --------------------------------------------------------------------------

def halved_doubled():
    def worn(f, calls=1):
        """Rock worn in each cell and in all (m)"""
        _, start, end, s, _ = wear_limited(0.05 * f, calls=calls)
        cover = s.store[:, :s.count].astype(float).sum(axis=(1, 2)).reshape(
            s.ny, s.nx).T
        return start - (end - cover), sizes(s).sum()
    # The worn grains gather at the foot of the ramp and cover the rock there,
    # earlier the faster it is worn: the rock worn is proportional to k only
    # where it stays bare, and the sum only nearly
    got = {f: worn(f) for f in (0.5, 1.0, 2.0)}
    upper = slice(0, got[1.0][0].shape[0] // 2)
    for f in (0.5, 2.0):
        r = got[f][0][upper] / got[1.0][0][upper]
        check(np.abs(r - f).max() < 1e-9, f'wear-limited ramp, k x {f:g}: '
              f'rock worn in the upper half x {r.min():.9f} to {r.max():.9f}')
    for f in got:
        fine = worn(f, 64)[1]
        part = abs(got[f][1] / fine - 1)
        check(part <= 1 / 40, f'the same, k x {f:g}: rock worn in all '
              f'{got[f][1]:.2f} m, in 64 calls {fine:.2f} m: within one of '
              'the 40 cells of the ramp')
    z = ramp(nx=60, slope=0.002, top=0.5)
    k = W.ROCK_WEAR
    got = {}
    for f in (0.5, 1.0, 2.0):
        top, s = bed(z, 0.0)
        got[f] = waves_on(top, s, k * f)
    a, b = got[0.5] / got[1.0], got[2.0] / got[1.0]
    check(0 < got[1.0] and 0.5 - 1e-9 <= a < 1 and 1 < b <= 2 + 1e-9,
          f'waves on a rocky ramp (Hs 2 m, 10 s), 2 ka: rock worn '
          f'{got[1.0]:.4g} m (summed); k / 2: x {a:.3f}, k x 2: x {b:.3f}')
    top, s = bed(z, 0.0)
    loose = waves_on(top, s, None)
    check(loose > got[2.0], f'loose basement: {loose:.4g} m, '
          f'{loose / got[1.0]:.3g} times the default')


# 4 --------------------------------------------------------------------------

def zero_wear():
    z = ramp(nx=60, slope=0.002, top=0.5)
    top, s = bed(z, 0.05)
    before = sizes(s)
    waves_on(top, s, 0.0)
    after = sizes(s)
    check(np.abs(after - before).max() < 1e-9 * before.sum(),
          f'rock_wear = 0: no rock worn, each size kept (largest change '
          f'{np.abs(after - before).max():.2e} m)')


# 5 --------------------------------------------------------------------------

def dispersion():
    z = ramp(nx=30, slope=0.05, top=20.0)
    g = [SimpleNamespace(diffusivity=1000.0, level_curve=Curve(),
                         time_curve=Curve(), map=None)]
    mob = [np.ones(len(DIAMETERS))]
    for loose in (False, True):
        top, s = bed(z, 0.02)
        before = sizes(s)
        start = top.astype(float)
        D.diffuse_slopes(top, s, DX, 0.0, 10.0, Curve(), g, mob, 0.1,
                         loose_basement=loose)
        gained = sizes(s) - before
        change = top.astype(float).sum() - start.sum()
        if not loose:
            check(np.abs(gained).max() < 1e-9 * before.sum() and
                  abs(change) < 1e-9 * before.sum(),
                  'loose_basement = false: bare rock not worn, each size '
                  f'kept (largest change {np.abs(gained).max():.2e} m)')
        else:
            rock = gained.sum()
            check(rock > 0 and np.abs(gained - rock * s.basement[0]).max()
                  < 1e-9 * rock, f'loose_basement = true: {rock:.4g} m of '
                  'rock worn, in the fractions of the basement')


# 6 --------------------------------------------------------------------------

ONE_STEP = r'''
import sys
if sys.argv[2] == 'no': sys.modules['numba'] = None
sys.path.insert(0, sys.argv[3])
sys.argv = sys.argv[:2]
import numpy as np
from validation import rock_wear_benchmarks as B
from sedarch._jit import HAVE_NUMBA
z = B.ramp(nx=60, slope=0.002, top=0.5)
top, s = B.bed(z, 0.02)
B.waves_on(top, s, B.W.ROCK_WEAR)
np.save(sys.argv[1], np.asarray(top, float))
print(HAVE_NUMBA)
'''


def numba_or_not():
    with tempfile.TemporaryDirectory() as d:
        out = {}
        for how in ('yes', 'no'):
            path = os.path.join(d, how + '.npy')
            r = subprocess.run([sys.executable, '-c', ONE_STEP, path, how,
                                ROOT], cwd=ROOT, capture_output=True,
                               text=True)
            if r.returncode:
                check(False, (r.stdout + r.stderr)[-500:])
                return
            out[how] = (np.load(path), r.stdout.strip())
    diff = np.abs(out['yes'][0] - out['no'][0]).max()
    check(out['yes'][1] == 'True' and out['no'][1] == 'False' and
          diff < 1e-9, f'one call with numba ({out["yes"][1]}) and without '
          f'({out["no"][1]}): largest difference {diff:.2e} m')


# 7 --------------------------------------------------------------------------

BASE = """
[grid]
cellside = 100
[sediments]
diameters = [0.3, 0.08]
base_fractions = [0.5, 0.5]
[time]
start = 0
step_duration = 2
step_count = 3
"""
WAVE = '[[wave]]\nsources = [[90, 0.8, 8]]\nfactor = 1\n'


def run_files():
    values = 'values = [' + ', '.join(
        '[' + ', '.join(f'{2.0 - 0.6 * i + 0.3 * np.sin(1.3 * i * j):.3f}'
                        for i in range(22)) + ']' for j in range(12)) + ']\n'
    with tempfile.TemporaryDirectory() as d:
        def write(name, extra):
            path = os.path.join(d, name + '.toml')
            base = BASE.replace('[sediments]\n', '[sediments]\n' + extra)
            with open(path, 'w') as f:
                f.write(f'output = "{os.path.join(d, name)}.gridb"\n' + base +
                        '[bathymetry]\n' + values + WAVE)
            return path

        def bedrock(name, extra):
            """The bedrock the waves wore (km3, the balance of the log)"""
            r = subprocess.run([sys.executable, '-m', 'sedarch',
                                write(name, extra)], cwd=ROOT,
                               capture_output=True, text=True)
            if r.returncode:
                check(False, (r.stdout + r.stderr)[-500:])
                return 0.0
            for line in (r.stdout + r.stderr).splitlines():
                w = line.split()
                if len(w) > 5 and w[0] == 'waves' and w[5] == 'tested':
                    return float(w[4])
            check(False, 'no balance of the waves in the log')
            return 0.0

        cfg = read_run(write('a', ''))
        check(not cfg.loose_basement and cfg.rock_wear < 0,
              'default: loose_basement = false, rock_wear of ROCK_WEAR')
        cfg = read_run(write('b', 'rock_wear = 0.2\n'))
        check(abs(float(cfg.rock_wear) - 0.2) < 1e-6, 'rock_wear = 0.2 read')
        cfg = read_run(write('c', 'loose_basement = true\n'))
        check(cfg.loose_basement, 'loose_basement = true read')
        for extra, want in (('rock_wear = -1\n', '0 or more'),
                            ('loose_basement = 1\n', 'true or false'),
                            ('loose_basement = true\nrock_wear = 0.1\n',
                             'not used with')):
            message = ''
            try:
                read_run(write('bad', extra))
            except InputError as e:
                message = str(e)
            check(want in message, message.replace(d + os.sep, '') or
                  f'no message for {extra!r}')
        law = bedrock('law', '')
        loose = bedrock('loose', 'loose_basement = true\n')
        check(0 < law < loose, f'whole run (3 steps of 2 ka): bedrock worn '
              f'by the waves {law:.4g} km3 (rock law), {loose:.4g} km3 '
              '(loose basement)')


TESTS = [('The measured rate', measured_rate),
         ('Bare rock under a large K', bare_rock),
         ('k halved and doubled', halved_doubled),
         ('rock_wear = 0', zero_wear),
         ('Slope dispersion', dispersion),
         ('With and without numba', numba_or_not),
         ('Run files', run_files)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of the rock wear')
    p.add_argument('--no-numba', action='store_true')
    p.add_argument('--only', default='')
    a = p.parse_args()
    print(f'{"with" if HAVE_NUMBA else "without"} numba')
    only = [int(x) for x in a.only.split(',') if x]
    for k, (name, fn) in enumerate(TESTS, 1):
        if not only or k in only:
            print(f'{k}. {name}')
            fn()
    print(f'\n{failures} failure(s)' if failures else '\nAll passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
