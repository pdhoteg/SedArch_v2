#!/usr/bin/env python3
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
"""Values that were fixed in the code and are inputs now: each default given
in the run file changes no byte of the result, another value moves the result
the way its equation says, and a wrong value stops the run with its name.

  python3 validation/input_values_benchmarks.py [--no-numba]

1. fresh_mud_stress, fresh_mud_rate of [[channel]] (example 13)
2. bed_smoothing of [wave_currents] (example 22)
3. manning of [[sheet_flow]] (example 23)
4. anoxic_rate, hardground_rate of [organic] (example 44)
5. the notice of open_depth of [tide] (example 06)
"""

import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, os.path.join(ROOT, 'examples')]
if '--no-numba' in sys.argv:
    os.environ['NUMBA_DISABLE_JIT'] = '1'

import numpy as np  # noqa: E402

failures = 0


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok    " if ok else "FAIL  "} {text}', flush=True)


def records(path):
    """Name -> the arrays of that name in the result, in the order written"""
    from sedarch_check import read_gridb
    out = {}
    for name, value in read_gridb(path):
        out.setdefault(name, []).append(value)
    return out


class Case:
    """The first steps of an example, with lines added to one of its tables"""

    def __init__(self, folder, example, table, steps):
        name = [d for d in os.listdir(os.path.join(ROOT, 'examples'))
                if d.startswith(example)][0]
        self.run = os.path.join(folder, example + '.toml')
        self.out = os.path.join(folder, example + '.gridb')
        with open(os.path.join(ROOT, 'examples', name, 'run.toml')) as f:
            self.text = f.read()
        self.table, self.steps = table, steps

    def go(self, *lines, without=()):
        """(exit code, log, bytes of the result)"""
        text = '\n'.join(x for x in self.text.splitlines()
                         if not x.startswith(tuple(without) or '\0'))
        head = re.compile('^' + re.escape(self.table) + '.*$', re.M)
        text = head.sub(lambda m: '\n'.join((m.group(0),) + lines), text)
        with open(self.run, 'w') as f:
            f.write(text + '\n')
        if os.path.exists(self.out):
            os.remove(self.out)
        p = subprocess.run(
            [sys.executable, '-m', 'sedarch', '--set',
             f'output="{self.out}"', '--set',
             f'time.step_count={self.steps}', self.run],
            cwd=ROOT, capture_output=True, text=True)
        data = b''
        if os.path.exists(self.out):
            with open(self.out, 'rb') as f:
                data = f.read()
        return p.returncode, p.stdout + p.stderr, data

    def result(self, *lines):
        code, log, _ = self.go(*lines)
        if code:
            raise RuntimeError(log[-500:])
        return {k: v[-1] for k, v in records(self.out).items()}

    def same(self, *lines):
        a, b = self.go(), self.go(*lines)
        check(a[0] == 0 and b[0] == 0 and len(a[2]) > 0 and a[2] == b[2],
              ', '.join(lines) + ': the defaults, the same bytes')
        return a

    def refused(self, *lines):
        for line in lines:
            code, log = self.go(line)[:2]
            key = line.split()[0]
            said = [x for x in log.splitlines() if key in x]
            check(code != 0 and bool(said), f'{line}: refused' +
                  ('' if said else ': ' + log[-200:]))


def fresh_mud(folder):
    print('1. Mud just laid (example 13, 3 steps)')
    c = Case(folder, '13', '[[channel]]', 1 if '--no-numba' in sys.argv else 3)
    c.same('fresh_mud_stress = 0.1', 'fresh_mud_rate = 0.09')

    def far(r):  # mean distance of the deposit from the source (m)
        top = r[[k for k in r if k.startswith('SURFACE')][-1]]
        up = np.maximum(top.astype(float) - r['BATHYMETRY'], 0.0)
        ix, iy = np.indices(up.shape)
        d = np.hypot(ix * r['CELLSIDE'] - 40500, iy * r['CELLSIDE'] - 31750)
        return float((up * d).sum() / up.sum())

    base, held = far(c.result()), far(c.result('fresh_mud_rate = 0'))
    check(held < base, 'with a rate of 0 all mud that settles stays: the '
          f'deposit lies {held:.0f} m from the source on average, {base:.0f} '
          'with the default')
    from sedarch.processes import turbidity as T
    us, w = 0.02, 1e-4  # 0.4 Pa; m/s of mud that settles
    kept = [T.mud_kept(us, w, t, 0.09) for t in (0.0, 0.1, 0.2, 0.4)]
    check(all(x < y for x, y in zip(kept, kept[1:])) and kept[-1] == 1.0,
          'under 0.4 Pa the share that stays rises with the stress: ' +
          ', '.join(f'{x:.3f}' for x in kept) + ' at 0, 0.1, 0.2, 0.4 Pa')
    kept = [T.mud_kept(us, w, 0.1, m) for m in (0.0, 0.09, 0.5, 9.0)]
    check(all(x > y for x, y in zip(kept, kept[1:])) and kept[0] == 1.0,
          'and falls with the rate: ' + ', '.join(f'{x:.3f}' for x in kept) +
          ' at 0, 0.09, 0.5, 9 kg/N/s')
    c.refused('fresh_mud_stress = -0.1', 'fresh_mud_stress = 101',
              'fresh_mud_rate = -1', 'fresh_mud_rate = 101')
    river = Case(folder, '04', '[[channel]]', 1)
    river.refused('fresh_mud_stress = 0.1', 'fresh_mud_rate = 0.09')


def smoothing(folder):
    print('2. Smoothing of the bed for the drift (example 22, 1 step)')
    from sedarch.processes import wave_currents as W
    c = Case(folder, '22', '[wave_currents]', 1)
    base = c.same('bed_smoothing = 200')[2]
    other = c.go('bed_smoothing = 100')
    check(other[0] == 0 and other[2] != base, 'half the length: another '
          'result')
    rng = np.random.default_rng(3)
    x = np.arange(120)[:, None] * 50.0
    bed = -30.0 + 0.01 * x + rng.standard_normal((120, 80))
    off = [float(np.abs(W.contours(bed, 50.0, k)[0][30:-30, 30:-30] -
                        0.01).mean()) for k in (0.0, 100.0, 200.0, 400.0)]
    check(off[0] > off[1] > off[2] > off[3], 'a rough bed of slope 0.01: the '
          'slope is off by ' + ', '.join(f'{v:.2g}' for v in off) +
          ' at 0, 100, 200 and 400 m')
    c.refused('bed_smoothing = -1', 'bed_smoothing = 1e999')


def roughness(folder):
    print('3. Manning n of the sheet flow (example 23, 3 steps)')
    c = Case(folder, '23', '[[sheet_flow]]', 3)
    c.same('manning = 0.03')
    a, b = c.result(), c.result('manning = 0.06')
    on = a['SFLOW_DEPTH_MAP'] > 0
    ratio = b['SFLOW_DEPTH_MAP'][on] / a['SFLOW_DEPTH_MAP'][on]
    check(on.any() and np.abs(ratio / 2 ** 0.6 - 1).max() < 1e-5,
          'twice n: the flow is 2^0.6 times as deep everywhere')
    check(all(np.array_equal(a[k], b[k]) for k in a
              if k != 'SFLOW_DEPTH_MAP'), 'and nothing else changes')
    c.refused('manning = 0', 'manning = -0.03', 'manning = 1')


def organic(folder):
    print('4. Organic matter (example 44, 2 steps)')
    c = Case(folder, '44', '[organic]', 2)
    c.same('anoxic_rate = 1', 'hardground_rate = 0.2')
    base = c.result()['TOC_MAP']
    slow = c.result('anoxic_rate = 10')['TOC_MAP']
    check((slow <= base).all() and slow.sum() < base.sum(), 'anoxic_rate 10: '
          f'less is kept (TOC at most {slow.max():.2f} against '
          f'{base.max():.2f} %)')
    check(not c.result('hardground_rate = 1e6')['TOC_MAP'].any(),
          'a hardground_rate above every rate: nothing is kept')
    check((c.result('hardground_rate = 0')['TOC_MAP'] >= base).all(),
          'a hardground_rate of 0: nowhere less')
    c.refused('anoxic_rate = 0', 'anoxic_rate = -1', 'hardground_rate = -1',
              'hardground_rate = 1e999')


def shallow_bay(folder):
    print('5. The notice of open_depth (example 06, 1 step)')
    c = Case(folder, '06', '[tide]', 1)
    for deep, said in (('0.01', False), ('5000', True)):
        code, log, _ = c.go(f'open_depth = {deep}', without=('open_depth',))
        check(code == 0 and ('shallower than open_depth' in log) == said,
              f'open_depth = {deep}: ' + ('said' if said else 'not said'))


def main():
    print('without numba' if '--no-numba' in sys.argv else 'with numba')
    with tempfile.TemporaryDirectory(prefix='inputs_') as folder:
        for part in (fresh_mud, smoothing, roughness, organic, shallow_bay):
            part(folder)
    print(f'\n{failures} failure(s)')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
