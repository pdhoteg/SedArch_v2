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
"""Benchmarks of the run loop (model/loop.py, model/start.py and the step of
model/simulation.py; stage 7, the tests of section 5 of its specification).

  python3 validation/loop_benchmarks.py [--only N,N] [--steps N]
        [--examples 12,34 | --all] [--main PATH] [--jobs N]

 1. Only supply, only growth, only uplift, each with 1, 3 and 10 sub-steps:
    the same total, to rounding.
 2. The test problem of section 2.3 (one line of points: spreading, growth
    that depends on depth, uplift, a sea cycle): errors within 10 % of the
    table; half the step gives about half the error.
 3. Mean sea level of a sub-step, eq. 5, for a curve with a peak inside
    the step: exact to rounding.
 4. Time after 4000 steps of 0.1 ka from -23 030 ka: -22 630 ka exactly
    in double precision (eq. 2), also in a run.
 5. Eq. 1 after each process, in the examples: the run does not stop on
    it; the processes whose code is not opened (frozen) are listed when
    they raise the bedrock.
 6. Eq. 6 in the examples: the largest error of each process that reports
    its volumes within 1e-9 of the volume it moved.
 7. A fault put into each process on purpose (1 mm too much in one cell,
    as sediment and as a surface without sediment): found, with the right
    process named.
 8. Stop and restart at three times in a run: the same bytes as the run in
    one go.
 9. The same run twice: the same bytes.
10. substeps = 1 with [testing] old_sea_level and old_mobility: the same
    records as the stage 6 code (--main PATH: a copy of it), compared by
    name; the starting layer may hold more maps, all 0 (section 2.7).
    It needs the stage 6 code as --main and is not expected to pass against
    later code.
11. continue_from at half time: the difference from the run in one go (and
    that of the stage 6 code with --main).
12. Wrong input: 2.4, 0 and -1 steps; 0 and -1 ka; no diameters: an error
    with file, line and key.
13. The check run (--check-step) on example 09 (sensitive to the step since
    the stage 4 waves) with 1, 2 and 4 sub-steps, and on 12, 34, 61, 102.
14. One step with and without numba: the same result.
15. Window program, viewer and command line: open, run, stop and show.
16. Speed with substeps = 1 against the stage 6 code (--main), with the
    balance passes off ([testing] no_balance): not more than 5 % slower.
    The cost of the balance passes (eqs. 1 and 6 after every process,
    kept by the decision of 23 December) is reported on its own, as a
    share of the run time, with no limit.

Every run is made in a scratch folder: the examples are copied there with
their files, so nothing is written into the program folder. --steps gives
the steps of the example runs of tests 5 to 9 (default 3); --examples the
examples of tests 5, 6, 8 and 9 (default: all with --all, else a set of
twelve). --only takes the numbers above.
"""

from __future__ import annotations

import argparse
import io
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(
    __file__)), '..'))
sys.path.insert(0, ROOT)

from sedarch.core.curves import Curve  # noqa: E402
from sedarch.errors import InputError  # noqa: E402
from sedarch.model.loop import (curve_mean, layer_time,  # noqa: E402
                                substep_spans, substep_time)
from sedarch.numerics import REAL  # noqa: E402

failures = 0
ARGS = None
# Examples of tests 5, 6, 8 and 9 when --all is not given: one or more of
# each process
SET = ('02', '05', '12', '16', '24', '34', '36', '48', '61', '88', '91',
       '102')


def check(ok, text):
    global failures
    print(('   ok    ' if ok else '   FAILED ') + text)
    failures += 0 if ok else 1


def note(text):
    print('         ' + text)


# Runs in scratch folders -------------------------------------------------

def example_dir(num):
    folder = os.path.join(ROOT, 'examples')
    return next(x for x in sorted(os.listdir(folder))
                if x.split('_')[0] == num and
                os.path.isdir(os.path.join(folder, x)))


def all_examples():
    folder = os.path.join(ROOT, 'examples')
    return sorted(x.split('_')[0] for x in os.listdir(folder)
                  if re.match(r'^\d+_', x) and
                  os.path.isfile(os.path.join(folder, x, 'run.toml')))


def scratch(prefix='loop_'):
    return tempfile.mkdtemp(prefix=prefix)


def copy_example(num, d, root=ROOT):
    """Copy example num of root into d/examples (the run files name their
    files from the program folder); returns the run file"""
    full = example_dir(num)
    dst = os.path.join(d, 'examples', full)
    if not os.path.isdir(dst):
        shutil.copytree(os.path.join(root, 'examples', full), dst,
                        ignore=shutil.ignore_patterns('output'))
    return os.path.join(dst, 'run.toml')


def run_cli(run, d, sets=(), more=(), numba=True, root=ROOT, extra='',
            threads='1'):
    """Run the command line on run (in folder d); returns (code, log,
    seconds). threads: numba threads (1, as runs go side by side; None: as
    numba chooses)"""
    if extra:
        with open(run, 'a') as f:
            f.write('\n' + extra)
    code = ('import sys\n' + ("sys.modules['numba'] = None\n"
                              if not numba else '') +
            f'sys.path.insert(0, {root!r})\n'
            'from sedarch.cli import main\n'
            f'sys.exit(main({list(more) + [x for s in sets for x in ("--set", s)] + [run]!r}))\n')
    env = dict(os.environ)
    if threads:
        env['NUMBA_NUM_THREADS'] = threads
    t0 = time.time()
    r = subprocess.run([sys.executable, '-c', code], cwd=d,
                       capture_output=True, text=True, env=env)
    return r.returncode, r.stdout + r.stderr, time.time() - t0


def run_example(num, steps, d=None, more=(), numba=True, root=ROOT,
                extra='', out='r.gridb', sets=(), threads='1'):
    """Run example num in a scratch folder; returns (code, log, result,
    seconds)"""
    d = d or scratch()
    run = copy_example(num, d, root)
    path = os.path.join(d, out)
    s = [f'output="{path}"'] + list(sets)
    if steps:
        s.append(f'time.step_count={steps}')
    code, log, sec = run_cli(run, d, s, more, numba, root, extra, threads)
    return code, log, path, sec


def read_bytes(path):
    with open(path, 'rb') as f:
        return f.read()


def _layers(path):
    """The records of a result file by layer (the header first; a layer
    starts at its TIME): a list of {name: [(value bytes, value), ...]}"""
    from sedarch.io.records import read_records
    out = [{}]
    for r in read_records(path):
        if r.is_blank:
            continue
        if r.keyword == 'TIME':  # each layer starts with its time
            out.append({})
        v = r.value
        b = v.encode() if isinstance(v, str) else (
            b'' if v is None else str(v.dtype).encode() + bytes(
                str(v.shape), 'ascii') + v.tobytes())
        out[-1].setdefault(r.keyword, []).append((b, v))
    return out


def same_by_name(new, old, prior=None):
    """A result against one of the stage 6 code, record by record by name
    (stage 7, section 2.7): the same layers with the same records; a record
    the stage 6 code does not have in the starting layer may be there, as
    zeros (with continue_from, prior: the earlier result, whose last layer
    is the starting layer, or the map that layer had there), and the order
    inside a layer does not count. Gives (same, why)"""
    a, b = _layers(new), _layers(old)
    start, had = 1, {}
    if prior is not None:
        p = _layers(prior)
        start, had = len(p) - 1, p[-1]
    if len(a) != len(b):
        return False, f'{len(a) - 1} layers, the stage 6 code {len(b) - 1}'
    for k, (x, y) in enumerate(zip(a, b)):
        where = 'the header' if k == 0 else f'layer {k - 1}'
        for key, vals in y.items():
            if [v[0] for v in x.get(key, [])] != [v[0] for v in vals]:
                return False, f'{where}: {key} differs'
        for key, vals in x.items():
            if key in y:
                continue
            zero = all(isinstance(v[1], np.ndarray) and not v[1].any()
                       for v in vals) or \
                [v[0] for v in had.get(key, [])] == [v[0] for v in vals]
            if k != start or not zero:
                return False, f'{where}: {key} is new' + (
                    '' if zero else ' and not 0')
    return True, ''


def end_surface(path):
    from sedarch.io.result_file import read_result
    res = read_result(path)
    lay = res.layers[-1]
    t = lay.maps.get('TECTONICS')
    s = np.asarray(lay.surface, np.float64)
    return s + (np.asarray(t, np.float64) if t is not None and t.size
                else 0.0)


def simulate(text, d, settings=()):
    """Run a run file given as text in process; returns the Simulation"""
    from sedarch.model.simulation import Simulation
    path = os.path.join(d, 'r.toml')
    with open(path, 'w') as f:
        f.write(text.format(o=os.path.join(d, 'r.gridb')))
    log = io.StringIO()
    old = os.getcwd()
    os.chdir(d)
    try:
        sim = Simulation(path, err=log, settings=list(settings))
        ok = sim.run() and sim.ok
    finally:
        os.chdir(old)
    sim.log_text = log.getvalue()
    sim.ran = ok
    return sim


# 1 ------------------------------------------------------------------------

BASE = ('output = "{o}"\n[grid]\ncellside = 100\n[bathymetry]\n'
        'values = {bathy}\n[sediments]\ndiameters = [1, 0.1]\n'
        'base_fractions = [0.5, 0.5]\n[time]\nstart = {start}\n'
        'step_duration = {dt}\nstep_count = {n}\nsubsteps = {sub}\n'
        'sealevel = 0\nsealevel_curve = [[{start}, 0], [{end}, 0]]\n')


def bowl(n=9, depth=-200.0):
    """A closed basin (n x n nodes): deep in the middle, the rim at -20 m"""
    x = np.linspace(-1, 1, n)
    r = np.sqrt(x[:, None] ** 2 + x[None, :] ** 2)
    z = -20.0 + (depth + 20.0) * np.clip(1 - r, 0, 1)
    return '[' + ', '.join('[' + ', '.join(f'{v:.6g}' for v in row) + ']'
                           for row in z) + ']'


def substeps_same():
    span, dt = 20.0, 5.0
    n = int(span / dt)
    flat = '[' + ', '.join(['[' + ', '.join(['-300'] * 6) + ']'] * 6) + ']'
    cases = {
        'growth': ('[[growth]]\nfactor = 1\nsed_id = 1\n'
                   'level_curve = [[-1000, 1], [1000, 1]]\n', flat),
        'uplift': ('[[tectonics]]\nfactor = 0.5\n', flat),
        'supply': ('[[channel]]\nfactor = 1\nsources = [[400, 400, 5, '
                   '1e-5, 1e-5]]\n', bowl()),
    }
    with tempfile.TemporaryDirectory() as d:
        for what, (more, bathy) in cases.items():
            totals = []
            for sub in (1, 3, 10):
                text = BASE.format(o='{o}', bathy=bathy, start=0, end=span,
                                   dt=dt, n=n, sub=sub) + more
                sim = simulate(text, d)
                if not sim.ran:
                    check(False, f'{what}, {sub} sub-step(s): the run failed: '
                          + sim.log_text[-400:])
                    break
                s = sim.state
                area = float(s.cellside) ** 2
                vol = float(np.asarray(s.strata.inventory()).sum()) * area
                if what == 'uplift':
                    totals.append(float(np.asarray(s.tectonics,
                                                   np.float64).sum()) * area)
                elif what == 'supply':
                    rv = next(p for p in sim.transport if p.name == 'rivers')
                    got = [float(np.sum(x)) for x in rv.counts()]
                    rock = sum(x.rock for x in rv.runs.values())
                    totals.append(got[0])
                    gap = abs(vol + got[1] - got[0] - rock) / got[0]
                    check(gap <= 1e-9, f'supply, {sub} sub-step(s): supplied '
                          f'{got[0]:.6g} m3, in the grid {vol:.6g} m3, out '
                          f'over the edges {got[1]:.6g} m3, from the rock '
                          f'{rock:.6g} m3: {gap:.1e} apart')
                else:
                    totals.append(vol)
            if len(totals) == 3:
                ref = totals[0]
                rel = max(abs(x - ref) for x in totals) / max(abs(ref), 1e-30)
                want = {'growth': 1.0 * span * 36 * 1e4,
                        'uplift': 0.5 * span * 36 * 1e4,
                        'supply': 2e-5 * span * 1000 * 365.25 * 86400}[what]
                exact = abs(ref - want) / want
                check(rel <= 1e-12 and exact <= 1e-6,
                      f'only {what}, 1, 3 and 10 sub-steps: totals '
                      f'{", ".join(f"{x:.10g}" for x in totals)} m3, '
                      f'{rel:.1e} apart; {exact:.1e} from {want:.10g} m3')


# 2 ------------------------------------------------------------------------
# The test problem of section 2.3, written from its text: one line of
# points (40 km, 201 nodes) with spreading (diffusion, one implicit step a
# sub-step), growth up to the sea that falls with depth, uplift (0.5 m/ka at
# one end to -1 m/ka at the other) and a sea cycle of 20 m amplitude and
# 40 ka period, for 100 ka. The sub-steps come from model/loop.py.

TABLE = {2: (0.640, 27.5), 1: (0.284, 12.8), 0.5: (0.124, 5.3),
         0.25: (0.060, 2.3)}


def _problem():
    from scipy.linalg import solve_banded
    L, N, T = 40e3, 201, 100.0
    dx = L / (N - 1)
    x = np.linspace(0, L, N)
    z0 = 60 - 0.006 * x + 8 * np.sin(2 * np.pi * x / 13e3)

    def sea(t):
        return 20.0 * np.sin(2 * np.pi * t / 40.0)

    def spread(z, a, b):
        h = b - a
        w = sea(b) - z
        k = 2e5 * np.where(w < 0, 0.3, np.exp(-np.maximum(w, 0) / 30.0))
        kf = 0.5 * (k[1:] + k[:-1]) * h / dx ** 2
        ab = np.zeros((3, N))
        ab[1] = 1
        ab[1, :-1] += kf
        ab[1, 1:] += kf
        ab[0, 1:] = -kf
        ab[2, :-1] = -kf
        return solve_banded((1, 1), ab, z)

    def grow(z, a, b):  # stands for the exact growth of stage 6
        n = max(1, int(math.ceil((b - a) / 0.02)))
        d = (b - a) / n
        for i in range(n):
            w = sea(a + (i + 1) * d) - z
            g = 3 * np.tanh(10 * np.exp(-0.08 * np.maximum(w, 0))) * (w > 0)
            z = z + np.minimum(g * d, np.maximum(w, 0))
        return z

    def lift(z, a, b):
        return z + (b - a) * np.interp(x, [0, L], [0.5, -1.0])

    def run(h, strang=False):
        z = z0.copy()
        nstep = int(round(T / h))
        for a, b in substep_spans(0.0, 0, nstep, T):
            if strang:
                m = 0.5 * (a + b)
                z = grow(lift(z, a, m), a, m)
                z = spread(z, a, b)
                z = lift(grow(z, m, b), m, b)
            else:
                z = lift(grow(spread(z, a, b), a, b), a, b)
        return z
    return run, z0


def test_problem():
    run, z0 = _problem()
    ref = run(0.02, True)
    note(f'mean change {np.abs(ref - z0).mean():.2f} m (55.8 in the table)')
    errs = {}
    for h, (mean, big) in TABLE.items():
        e = np.abs(run(h) - ref)
        errs[h] = e.mean()
        ok = abs(e.mean() - mean) <= 0.1 * mean and \
            abs(e.max() - big) <= 0.1 * big
        check(ok, f'step {h} ka, fixed order: {e.mean():.3f} / {e.max():.2f} '
              f'm against {mean} / {big}')
    hs = sorted(errs)
    ratios = [errs[a] / errs[b] for a, b in zip(hs, hs[1:])]
    check(all(0.35 <= r <= 0.6 for r in ratios),
          'half the step gives about half the error: ' +
          ', '.join(f'{r:.2f}' for r in ratios))


# 3, 4 ---------------------------------------------------------------------

def sea_mean():
    c = Curve([0.0, 0.3, 1.0, 2.0], [0.0, 10.0, 0.0, -4.0])
    cases = [((0.0, 1.0), 5.0),
             ((0.1, 0.8), None),
             ((0.5, 1.5), None),
             ((0.3, 0.3), 10.0)]
    worst = 0.0
    for (a, b), want in cases:
        if want is None:  # by many small trapezoids
            t = np.linspace(a, b, 200001)
            v = np.interp(t, [0, 0.3, 1, 2], [0, 10, 0, -4])
            want = float(np.trapezoid(v, t) / (b - a)) \
                if hasattr(np, 'trapezoid') else float(np.trapz(v, t) /
                                                       (b - a))
            tol = 1e-8
        else:
            tol = 1e-12
        got = curve_mean(c, a, b)
        worst = max(worst, abs(got - want))
        check(abs(got - want) <= tol, f'mean from {a} to {b} ka: {got:.12g} '
              f'm against {want:.12g}')
    two = 0.5 * (float(c(0.0)) + float(c(1.0)))
    note(f'the mean of the two ends over 0 to 1 ka would be {two:g} m, not 5')
    from sedarch.model.processes import mean_sea_level
    got = float(mean_sea_level(c, REAL(0.0), REAL(1.0)))
    check(abs(got - 5.0) <= 1e-12, f'the processes use it: {got:.12g} m')


def time_steps():
    t = layer_time(-23030.0, 4000, 0.1)
    check(t == -22630.0, f'4000 steps of 0.1 ka from -23 030 ka end at '
          f'{t!r} ka')
    adds = REAL(-23030.0)
    for _ in range(4000):
        adds = REAL(adds + REAL(0.1))
    note(f'adding 0.1 ka 4000 times would give {float(adds)!r} ka')
    sub = [substep_time(-23030.0, 3999, j, 7, 0.1) for j in range(8)]
    check(sub[-1] == -22630.0 and all(b > a for a, b in zip(sub, sub[1:])),
          'the 7 sub-steps of the last step end at the end of the step')
    flat = '[[-300, -300], [-300, -300]]'
    with tempfile.TemporaryDirectory() as d:
        text = BASE.format(o='{o}', bathy=flat, start=-23030, end=-22630,
                           dt=0.1, n=4000, sub=1)
        sim = simulate(text, d)
        check(sim.ran and float(sim.state.time) == -22630.0,
              f'a run of 4000 steps of 0.1 ka ends at '
              f'{float(sim.state.time)!r} ka' if sim.ran else
              'the run failed: ' + sim.log_text[-300:])


# 5, 6 ---------------------------------------------------------------------

ROW = re.compile(r'^  (\S.{0,21}?)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+'
                 r'(-?[\d.]+)  (.*)$')


def balance_rows(log):
    """The rows of the balance table of a log"""
    rows = []
    on = False
    for line in log.splitlines():
        if line.startswith('Balance of each process'):
            on = True
            continue
        if on:
            if line.startswith('  process'):
                continue
            m = ROW.match(line)
            if not m:
                break
            rows.append((m.group(1).strip(), float(m.group(2)),
                         m.group(6)))
    return rows


def _examples():
    if ARGS.all:
        return all_examples()
    if ARGS.examples:
        return ARGS.examples.split(',')
    return list(SET)


RUNS = {}


def _example_runs():
    """Runs of the examples (tests 5 and 6), made once"""
    if RUNS:
        return RUNS

    def one(num):
        return num, run_example(num, ARGS.steps)
    with ThreadPoolExecutor(ARGS.jobs) as ex:
        for num, r in ex.map(one, _examples()):
            RUNS[num] = r
    return RUNS


def eq1():
    runs = _example_runs()
    stopped, broken = [], {}
    for num, (code, log, _, _) in sorted(runs.items()):
        if 'the balance does not close' in log:
            stopped.append(num + ': ' + log.split('the balance does not '
                                                   'close: ')[1][:200])
        for name, _, check_text in balance_rows(log):
            if 'eq. 1 broken' in check_text:
                broken.setdefault(name, []).append(num)
    bad = [s for s in stopped if 'eq. 1' in s]
    check(not bad, f'{len(runs)} example(s), {ARGS.steps} step(s): no stop on '
          'eq. 1' + (': ' + '; '.join(bad) if bad else ''))
    failed = [n for n, r in runs.items() if r[0] and
              'the balance does not close' not in r[1]]
    check(not failed, 'every run ended normally' +
          (': ' + ', '.join(sorted(failed)) if failed else ''))
    for name, nums in sorted(broken.items()):
        note(f'{name} (frozen) raised the bedrock in example(s) '
             f'{", ".join(nums)}')


def eq6():
    runs = _example_runs()
    worst = {}
    untested = set()
    summed = set()  # tested on the sum of the sediments in some run
    stops = []
    for num, (code, log, _, _) in sorted(runs.items()):
        if 'the balance does not close' in log and 'eq. 6' in log:
            stops.append(num + ': ' + log.split('the balance does not '
                                                 'close: ')[1][:240])
        for name, _, text in balance_rows(log):
            m = re.search(r'largest error ([\d.e+-]+)', text)
            if m:
                e = float(m.group(1))
                if e >= worst.get(name, (-1, ''))[0]:
                    worst[name] = (e, num)
                if 'for each sediment' not in text:
                    summed.add(name)
            else:
                untested.add(name)
    check(not stops, 'no stop on eq. 6' + (': ' + '; '.join(stops)
                                            if stops else ''))
    for name, (e, num) in sorted(worst.items()):
        how = 'on the sum of the sediments (it reports only its total)' \
            if name in summed else 'for each sediment'
        check(e <= 1e-9, f'{name}, tested {how}: largest error {e:.2g} of '
              f'the volume moved (example {num})')
    if untested:
        note('measured only (they do not report their volumes): ' +
             ', '.join(sorted(untested)))


# 7 ------------------------------------------------------------------------

FAULT = r'''
import sys, io, os
sys.path.insert(0, {root!r})
import numpy as np
from sedarch.model import simulation as sm
from sedarch.model.loop import BalanceError
from sedarch.numerics import REAL
name, kind = {name!r}, {kind!r}
orig = sm.Simulation.run_transport
def run_transport(self, t):
    for p in self.transport:
        if p.name == name and not getattr(p, '_planted', False):
            run = p.run
            def planted(t, s, run=run):
                rock = s.top - s.strata.thickness()
                ok = run(t, s)
                if ok and t.step == 1:
                    # at the cell nearest the centre where the process did
                    # not lower the bedrock (a fault in a cell it wears
                    # would only make it wear less)
                    nx, ny = s.top.shape
                    held = (s.top - s.strata.thickness()) - rock >= -1e-9
                    if not held.any():
                        held[:] = True
                    ii, jj = np.nonzero(held)
                    k = np.argmin((ii - nx // 2) ** 2 + (jj - ny // 2) ** 2)
                    i, j = int(ii[k]), int(jj[k])
                    if kind == 'swap':
                        # 1 mm of one sediment becomes another in the
                        # layer of a cell that holds most of one: the
                        # thickness and the surface stay as they were
                        st = s.strata
                        used = st.store[:, :st.count]
                        c, l, k = np.unravel_index(int(np.argmax(used)),
                                                   used.shape)
                        if st.nsed < 2 or used[c, l, k] < 0.001:
                            print('NO SEDIMENT TO SWAP')
                            raise SystemExit
                        st.store[c, l, k] -= REAL(0.001)
                        st.store[c, l, (k + 1) % st.nsed] += REAL(0.001)
                        return ok
                    if kind == 'sediment':
                        add = np.zeros((nx, ny, s.strata.nsed), REAL)
                        add[i, j, 0] = REAL(0.001)
                        s.strata.lay(add)
                    s.top[i, j] += REAL(0.001)
                return ok
            p.run = planted
            p._planted = True
    return orig(self, t)
sm.Simulation.run_transport = run_transport
log = io.StringIO()
sim = sm.Simulation({run!r}, err=log, settings={sets!r})
sim.run()
text = log.getvalue()
k = text.find('the balance does not close')
print(text[k:k + 400] if k >= 0 else 'NOT FOUND ' + text[-300:])
'''


def _process_examples():
    """A run of each process with more than one sediment, if any:
    {process name: (example, reports, for each sediment)}"""
    want = {}
    for num, (code, log, _, _) in sorted(_example_runs().items()):
        many = _sediments(log) > 1
        for row in balance_rows(log):
            if row[0] in ('structure', 'compaction'):
                continue
            got = want.get(row[0])
            if got is None or (many and not got[3]):
                want[row[0]] = (num, 'recorded only' not in row[-1],
                                'for each sediment' in row[-1], many)
    return {k: v[:3] for k, v in want.items()}


def _sediments(log):
    """The sediments of a run, from its log (1 if not found)"""
    m = re.search(r'(\d+) sediment\(s\)', log)
    return int(m.group(1)) if m else 1


def faults():
    gaps, sums = [], []
    for name, (num, reports, each) in sorted(_process_examples().items()):
        for kind in ('sediment', 'swap', 'surface'):
            if kind == 'sediment' and not reports:
                # eq. 6 cannot be tested without the volumes of the process
                gaps.append(f'{name} (example {num})')
                continue
            if kind == 'swap' and not each:
                # eq. 6 on the sum of the sediments cannot see it
                if reports:
                    sums.append(f'{name} (example {num})')
                continue
            d = scratch('fault_')
            run = copy_example(num, d)
            sets = [f'output="{os.path.join(d, "r.gridb")}"',
                    'time.step_count=3']
            code = FAULT.format(root=ROOT, name=name, kind=kind, run=run,
                                sets=sets)
            r = subprocess.run([sys.executable, '-c', code], cwd=d,
                               capture_output=True, text=True)
            out = (r.stdout + r.stderr).strip()
            found = out.startswith('the balance does not close') and \
                f'{name} at' in out
            what = '1 mm of one sediment made another' if kind == 'swap' \
                else f'1 mm too much as {kind}'
            check(found, f'{name} (example {num}), {what}: ' +
                  out.replace('\n', ' ')[:200])
            shutil.rmtree(d, ignore_errors=True)
    if gaps:
        note('NOT COVERED: 1 mm too much as sediment or of one sediment made '
             'another, in a process that does not report its volumes (eq. 6 '
             'only measured): ' + ', '.join(gaps))
    if sums:
        note('NOT COVERED: 1 mm of one sediment made another, in a process '
             'that reports only the total of the sediments (eq. 6 on their '
             'sum): ' + ', '.join(sums))


# 8, 9 ---------------------------------------------------------------------

def restart_three():
    for num in _examples()[:6] if not ARGS.all else _examples():
        d = scratch('restart_')
        steps = max(ARGS.steps, 5)  # three distinct times before the end
        code, log, path, _ = run_example(num, steps, d)
        if code:
            check(False, f'example {num}: ' + log[-300:])
            continue
        whole = read_bytes(path)
        from sedarch.io.result_file import read_result
        times = [lay.time for lay in read_result(path).layers[1:]]
        cut = sorted({times[0], times[len(times) // 2], times[-2]})
        more = ('[checkpoint]\ntimes = [' + ', '.join(f'{t:.9g}' for t in cut)
                + ']\nkeep = "all"\n')
        code, log, path2, _ = run_example(num, steps, d, extra=more,
                                          out='c.gridb')
        ckpts = sorted(f for f in os.listdir(d) if f.endswith('.ckpt'))
        same = code == 0 and read_bytes(path2) == whole
        for ck in ckpts:
            code, log, path3, _ = run_example(
                num, steps, d, more=['--restart', os.path.join(d, ck)],
                out='c.gridb')
            same = same and code == 0 and read_bytes(path3) == whole
        check(same and len(ckpts) == 3, f'example {num}, {steps} steps, '
              f'restart from {len(ckpts)} checkpoint(s): the same bytes')
        shutil.rmtree(d, ignore_errors=True)


def twice():
    runs = _example_runs()
    for num in sorted(runs)[:6] if not ARGS.all else sorted(runs):
        a = runs[num]
        if a[0]:
            continue
        b = run_example(num, ARGS.steps)
        check(b[0] == 0 and read_bytes(a[2]) == read_bytes(b[2]),
              f'example {num}, the same run twice: the same bytes')


# 10, 11, 16 ---------------------------------------------------------------

OLD = '[testing]\nold_sea_level = true\nold_mobility = true\n'


def like_main():
    if not ARGS.main:
        note('needs --main PATH (a copy of the stage 6 code)')
        return
    nums = all_examples() if ARGS.all else _examples()
    same = []
    for num in nums:
        a = run_example(num, ARGS.steps, root=ARGS.main)
        b = run_example(num, ARGS.steps, extra=OLD)
        ok, why = (False, 'a run failed') if a[0] or b[0] else \
            same_by_name(b[2], a[2])
        same.append(ok)
        if not ok:
            check(False, f'example {num}: {why}')
    check(all(same), f'{sum(same)} of {len(same)} example(s), {ARGS.steps} '
          'step(s): the same records as the stage 6 code (by name; the '
          'starting layer may hold more maps, as zeros)')


CONTINUE_DROP = re.compile(r'^\s*(diameters|base_fractions|'
                           r'initial_tectonics)\s*=')


def continued_text(text, prior):
    """The run file of a run that continues prior: without [grid],
    [bathymetry], the sediment keys and [time] start"""
    out, skip, table = [], False, ''
    for line in text.splitlines():
        head = re.match(r'^\s*\[+\s*([A-Za-z_.]+)', line)
        if head:
            table = head.group(1)
            skip = table in ('grid', 'bathymetry')
        if skip or CONTINUE_DROP.match(line) or \
                (table == 'time' and re.match(r'^\s*start\s*=', line)):
            continue
        out.append(line)
    return f'continue_from = "{prior}"\n' + '\n'.join(out) + '\n'


def _continue(num, steps, root):
    d = scratch('continue_')
    code, log, whole, _ = run_example(num, steps, d, root=root)
    code2, log2, half, _ = run_example(num, steps // 2, d, root=root,
                                       out='h.gridb')
    if code or code2:
        return None, (log if code else log2)[-300:]
    run = os.path.join(d, 'examples', example_dir(num), 'run.toml')
    with open(run) as f:
        text = f.read()
    run2 = os.path.join(d, 'cont.toml')
    with open(run2, 'w') as f:
        f.write(continued_text(text, half))
    path = os.path.join(d, 'c.gridb')
    code, log, _ = run_cli(run2, d, [f'output="{path}"',
                                     f'time.step_count={steps - steps // 2}'],
                           root=root)
    if code:
        return None, log[-300:]
    dz = np.abs(end_surface(path) - end_surface(whole))
    shutil.rmtree(d, ignore_errors=True)
    return float(dz.mean()), ''


def continue_half():
    # not 88: continue_from with maps of 5000 m cells stops in the stage 6
    # code too (the maps are checked against the default cell of 100 m)
    for num in ('12', '24', '34', '61', '102'):
        new, why = _continue(num, 6, ROOT)
        if new is None:
            check(False, f'example {num}: ' + why)
            continue
        text = f'example {num}, 6 steps, continued after 3: mean ' \
            f'difference {new:.3g} m'
        if ARGS.main:
            old, why = _continue(num, 6, ARGS.main)
            text += f' (stage 6 code: {old:.3g} m)' if old is not None \
                else ' (stage 6 code failed)'
            ok = old is not None and new <= max(3 * old, 1e-6)
        else:
            ok = new <= 0.25
        check(ok, text)


def speed():
    if not ARGS.main:
        note('needs --main PATH (a copy of the stage 6 code)')
        return
    nums = ARGS.examples.split(',') if ARGS.examples else \
        ('34', '61', '88', '102', '12')
    off = OLD + 'no_balance = true\n'
    for num in nums:
        best = []
        # the stage 6 code, the new code without and with the balance, in
        # turn, five times
        for root, extra in ((ARGS.main, ''), (ROOT, off), (ROOT, OLD)) * 5:
            r = run_example(num, 0, root=root, extra=extra, threads=None)
            best.append(r[3] if r[0] == 0 else float('nan'))
        # the best of five of each
        old, bare, full = min(best[0::3]), min(best[1::3]), min(best[2::3])
        check(bare <= 1.05 * old, f'example {num}, balance off: {bare:.2f} '
              f's against {old:.2f} s ({100 * (bare / old - 1):+.1f} %)')
        note(f'example {num}, the balance passes: {full:.2f} s with, '
             f'{bare:.2f} s without, {full - bare:+.2f} s, '
             f'{100 * (full - bare) / full:.1f} % of the run (no limit)')


# 12 -----------------------------------------------------------------------

def wrong_input():
    from sedarch.config import read_run
    good = BASE.format(o='{o}', bathy='[[-10, -10], [-10, -10]]', start=0,
                       end=10, dt=1, n=10, sub=1)
    tries = [('step_count = 10', 'step_count = 2.4', 'step_count'),
             ('step_count = 10', 'step_count = 0', 'step_count'),
             ('step_count = 10', 'step_count = -1', 'step_count'),
             ('step_duration = 1', 'step_duration = 0', 'step_duration'),
             ('step_duration = 1', 'step_duration = -1', 'step_duration'),
             ('substeps = 1', 'substeps = 0', 'substeps'),
             ('diameters = [1, 0.1]\n', '', 'diameters'),
             ('base_fractions = [0.5, 0.5]\n', '', 'base_fractions')]
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'r.toml')
        for old, new, key in tries:
            text = good.format(o=os.path.join(d, 'r.gridb')).replace(old, new)
            with open(p, 'w') as f:
                f.write(text)
            msg = ''
            try:
                read_run(p)
            except InputError as e:
                msg = str(e)
            ok = 'r.toml' in msg and key in msg and re.search(r':\d+', msg)
            check(bool(ok), f'{(new or "no " + key)!r}: ' + (msg or
                                                           'accepted'))
        text = good.format(o=os.path.join(d, 'r.gridb')) + \
            '[structure]\nsubsteps = 2\n'
        with open(p, 'w') as f:
            f.write(text)
        msg = ''
        try:
            read_run(p)
        except InputError as e:
            msg = str(e)
        check('substeps' in msg, '[time] substeps 1 and [structure] substeps '
              '2: ' + (msg or 'accepted'))


# 13, 14, 15 ---------------------------------------------------------------

def check_runs():
    # 09 first: the stage 4 waves made it sensitive to the step (12 to 15 %
    # of the change at one sub-step), with 1, 2 and 4 sub-steps
    for num, subs in (('09', 1), ('09', 2), ('09', 4), ('12', 1),
                      ('34', 1), ('61', 1), ('102', 1)):
        d = scratch('check_')
        code, log, _, sec = run_example(num, 0, d, more=['--check-step'],
                                        sets=[f'time.substeps={subs}'])
        name = num if subs == 1 else f'{num}, {subs} sub-steps'
        k = log.find('Check of the step (')
        if code or k < 0:
            check(False, f'example {name}: ' + log[-300:])
            continue
        part = log[k:].split('\n\nCheck completed')[0]
        for line in part.splitlines()[1:]:
            note(line.strip())
        told = 'cannot be shown to help' in part
        check(True, f'example {name} ({sec:.0f} s): the step difference is '
              + ('not larger than the scatter' if told else
                 'larger than the scatter'))
        if num == '61':
            check(told, 'example 61: says that step and scatter cannot be '
                  'told apart')
        shutil.rmtree(d, ignore_errors=True)


def numba_on_off():
    for num in ('34', '05'):
        a = run_example(num, 1)
        b = run_example(num, 1, numba=False)
        if a[0] or b[0]:
            check(False, (a[1] if a[0] else b[1])[-400:])
            continue
        dz = np.abs(end_surface(a[2]) - end_surface(b[2]))
        same = read_bytes(a[2]) == read_bytes(b[2])
        text = f'example {num}, one step: largest difference ' \
            f'{dz.max():.2e} m' + (' (the same bytes)' if same else '') + \
            f' ({a[3]:.0f} s with numba, {b[3]:.0f} s without)'
        ok = dz.max() <= 1e-3
        if not ok and ARGS.main:  # a difference the stage 6 code has too
            c = run_example(num, 1, root=ARGS.main)
            e = run_example(num, 1, numba=False, root=ARGS.main)
            if not (c[0] or e[0]):
                old = np.abs(end_surface(c[2]) - end_surface(e[2])).max()
                text += f'; the stage 6 code: {old:.2e} m'
                ok = dz.max() <= old
        check(ok, text)


GUI = r'''
import os, sys
os.environ['QT_QPA_PLATFORM'] = 'offscreen'
sys.path.insert(0, {root!r})
from PySide6.QtWidgets import QApplication
app = QApplication([])
import sedarch_gui as G
out = []
for stop in (False, True):
    w = G.SimulationWorker({run!r}, {root!r}, {d!r})
    if stop:
        w.progress.connect(lambda *a: w.cancel())
    w.finished.connect(lambda ok, msg: out.append((ok, msg)))
    w.run()
print('RUN', out)
win = G.MainWindow()
v = win.findChild(G.VizWidget)
v.load_result({result!r})
print('SHOWN', v is not None)
'''


def window_viewer_cli():
    d = scratch('gui_')
    code, log, path, _ = run_example('12', 2, d)
    check(code == 0 and os.path.getsize(path) > 0, 'command line: example 12, '
          '2 steps')
    run = os.path.join(d, 'examples', example_dir('12'), 'run.toml')
    with open(run, 'a') as f:
        f.write(f'\noutput = "{os.path.join(d, "g.gridb")}"\n'
                if 'output' not in open(run).read() else '')
    text = open(run).read()
    text = re.sub(r'^output\s*=.*$', f'output = "{os.path.join(d, "g.gridb")}"',
                  text, count=1, flags=re.M)
    text = re.sub(r'step_count\s*=\s*\d+', 'step_count = 3', text, count=1)
    with open(run, 'w') as f:
        f.write(text)
    r = subprocess.run([sys.executable, '-c', GUI.format(
        root=ROOT, run=run, d=d, result=path)], cwd=d, capture_output=True,
        text=True)
    out = r.stdout + r.stderr
    ok = "RUN [(True, 'Run completed successfully.'), (False, " \
        "'Run cancelled.')]" in out and 'SHOWN True' in out
    check(ok, 'window program: a run, a run stopped after its first step, '
          'and a result shown in the viewer' +
          ('' if ok else ': ' + out[-400:]))
    shutil.rmtree(d, ignore_errors=True)


TESTS = [
    ('Only supply, growth or uplift with 1, 3 and 10 sub-steps',
     substeps_same),
    ('The test problem of section 2.3', test_problem),
    ('Mean sea level of a sub-step (eq. 5)', sea_mean),
    ('Time after 4000 steps (eq. 2)', time_steps),
    ('Eq. 1 after each process, examples', eq1),
    ('Eq. 6 per process, examples', eq6),
    ('A fault put into each process', faults),
    ('Restart at three times', restart_three),
    ('The same run twice', twice),
    ('substeps = 1 and the old switches against the stage 6 code',
     like_main),
    ('continue_from at half time', continue_half),
    ('Wrong input', wrong_input),
    ('The check run', check_runs),
    ('One step with and without numba', numba_on_off),
    ('Window program, viewer and command line', window_viewer_cli),
    ('Speed with substeps = 1', speed),
]


def main():
    global ARGS
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', default='')
    ap.add_argument('--steps', type=int, default=3)
    ap.add_argument('--examples', default='')
    ap.add_argument('--all', action='store_true')
    ap.add_argument('--main', default='')
    ap.add_argument('--jobs', type=int, default=4)
    ARGS = ap.parse_args()
    only = {int(x) for x in ARGS.only.split(',') if x}
    for i, (name, fn) in enumerate(TESTS, 1):
        if only and i not in only:
            continue
        t0 = time.time()
        print(f'{i}. {name}')
        fn()
        print(f'         ({time.time() - t0:.1f} s)', flush=True)
    print('all ok' if not failures else f'{failures} FAILED')
    return 0 if not failures else 1


if __name__ == '__main__':
    sys.exit(main())
