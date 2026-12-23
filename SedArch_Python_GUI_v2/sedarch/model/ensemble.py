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
"""Ensembles and sensitivity (python -m sedarch --ensemble ensemble.toml): a
base run file is run many times, each member with some of its values changed
(config.apply_setting); the measures of each member (model/measures.py) are
collected in members.csv, and their sensitivity to the parameters in
sensitivity.csv (or, calibrating, the best fit in best.csv). The members run
as separate SedArch processes, several at a time.

Methods:
  latin_hypercube  members runs; each parameter's range cut into members
                   equal parts, one value in each, the parts paired at
                   random (seed); sensitivity: Spearman rank correlation of
                   each measure with each parameter
  grid             every combination of levels values per parameter (from
                   min to max); sensitivity as above
  morris           trajectories x (parameters + 1) runs: Morris elementary
                   effects on a grid of levels values, each step of a
                   trajectory changing one parameter by levels / (2 (levels
                   - 1)) of its range; sensitivity: mu* (mean of |effect|),
                   mu and sigma, effects in measure units per whole range
  list             values given per parameter, one member each
  calibrate        a Nelder-Mead simplex search (in each parameter's range
                   scaled to [0, 1], from start, first steps of
                   initial_step) for the values with the least misfit to
                   the [[target]] tables: the mean of ((measure - value) /
                   sigma)^2; stops when the simplex is smaller than
                   tolerance or after max_runs members; best.csv holds the
                   best member
"""

from __future__ import annotations

import math
import os
import subprocess
import sys
import threading
import time
from dataclasses import dataclass, field

from ..config import read_run, resolve_path
from ..errors import InputError
from ..io import toml
from ..io.toml import TomlError
from .measures import measure_text, read_measures

NAN = float('nan')
BAD_MISFIT = 1e30  # Misfit of a failed member
MASK64 = (1 << 64) - 1


@dataclass
class Parameter:
    key: str = ''
    min: float = 0.0
    max: float = 0.0
    has_range: bool = False
    log: bool = False
    levels: int = 0  # grid (0: the ensemble's)
    values: list = field(default_factory=list)  # list
    start: float = 0.0  # calibrate: first guess
    has_start: bool = False


@dataclass
class Target:
    """calibrate: an observed value of a measure"""
    measure: str = ''
    index: int = -1  # of the measure
    value: float = 0.0
    sigma: float = 1.0
    has_value: bool = False


@dataclass
class Ensemble:
    file: str = ''
    run: str = ''
    output: str = ''
    method: str = 'latin_hypercube'
    members: int = 0
    levels: int = 0
    trajectories: int = 10
    threads: int = 0
    seed: int = 1
    keep_results: bool = False
    max_runs: int = 100  # calibrate
    tolerance: float = 0.01  # calibrate (unit range)
    initial_step: float = 0.25
    params: list = field(default_factory=list)
    measures: list = field(default_factory=list)
    targets: list = field(default_factory=list)


class Random:
    """Random numbers that are the same on every platform (splitmix64)"""

    def __init__(self, seed):
        self.s = seed & MASK64

    def next(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & MASK64
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return z ^ (z >> 31)

    def uniform(self):
        return (self.next() >> 11) * (1.0 / 9007199254740992.0)

    def below(self, n):
        return self.next() % n

    def shuffle(self, v):
        for i in range(len(v) - 1, 0, -1):
            j = self.below(i + 1)
            v[i], v[j] = v[j], v[i]


def _number(v, what):
    if not v.is_number():
        raise InputError(f'{v.where()}: {what} must be a number, not '
                         f'{v.kind_name()}')
    from ..io.numbers import parse_float
    return float(parse_float(v.text))


def _int(v, what, lo):
    x = _number(v, what)
    if x != math.floor(x) or x < lo or x > 1e6:
        raise InputError(f'{v.where()}: {what} must be a whole number of at '
                         f'least {lo}')
    return int(x)


def _text(v, what):
    if not v.is_string():
        raise InputError(f'{v.where()}: {what} must be a string')
    return v.text


def _read_parameter(t) -> Parameter:
    p = Parameter()
    has_min = has_max = False
    for k, v in t.fields:
        if k == 'key':
            p.key = _text(v, k)
        elif k == 'min':
            p.min = _number(v, k)
            has_min = True
        elif k == 'max':
            p.max = _number(v, k)
            has_max = True
        elif k == 'scale':
            s = _text(v, k)
            if s not in ('linear', 'log'):
                raise InputError(f'{v.where()}: scale must be "linear" or '
                                 '"log"')
            p.log = s == 'log'
        elif k == 'levels':
            p.levels = _int(v, k, 1)
        elif k == 'start':
            p.start = _number(v, k)
            p.has_start = True
        elif k == 'values':
            if not v.is_array() or not v.items:
                raise InputError(f'{v.where()}: values must be an array of '
                                 'numbers')
            p.values = [_number(e, 'values') for e in v.items]
        else:
            raise InputError(f"{v.where()}: unknown key '{k}' in "
                             '[[parameter]] (key, min, max, scale, levels, '
                             'values, start)')
    if not p.key or any(c in p.key for c in '=, \t"'):
        raise InputError(f'{t.where()}: a [[parameter]] needs a key (a path '
                         'in the run file, e.g. "dispersion[1].factor", '
                         'without spaces or commas)')
    if has_min != has_max:
        raise InputError(f'{t.where()}: give both min and max')
    p.has_range = has_min
    if p.has_range and not p.max > p.min:
        raise InputError(f'{t.where()}: max must be above min')
    if p.log and p.has_range and not p.min > 0:
        raise InputError(f'{t.where()}: scale = "log" needs min > 0')
    if p.has_start and p.has_range and (p.start < p.min or
                                        p.start > p.max):
        raise InputError(f'{t.where()}: start must be between min and max')
    return p


def _read_target(t) -> Target:
    g = Target()
    for k, v in t.fields:
        if k == 'measure':
            g.measure = _text(v, k)
        elif k == 'value':
            g.value = _number(v, k)
            g.has_value = True
        elif k == 'sigma':
            g.sigma = _number(v, k)
            if not g.sigma > 0:
                raise InputError(f'{v.where()}: sigma must be above 0')
        else:
            raise InputError(f"{v.where()}: unknown key '{k}' in [[target]] "
                             '(measure, value, sigma)')
    if not g.measure or not g.has_value:
        raise InputError(f'{t.where()}: a [[target]] needs measure and '
                         'value')
    return g


def read_ensemble(file) -> Ensemble:
    """Read and check an ensemble file. Raises InputError."""
    from .simulation import run_folder
    try:
        root = toml.parse_file(file)
    except TomlError as ex:
        raise InputError(str(ex))
    e = Ensemble(file=file)
    for k, v in root.fields:
        if k in ('run', 'output', 'method'):
            setattr(e, k, _text(v, k))
        elif k == 'members':
            e.members = _int(v, k, 1)
        elif k == 'levels':
            e.levels = _int(v, k, 2)
        elif k == 'trajectories':
            e.trajectories = _int(v, k, 1)
        elif k == 'max_runs':
            e.max_runs = _int(v, k, 2)
        elif k in ('tolerance', 'initial_step'):
            x = _number(v, k)
            if not x > 0 or x > 1:
                raise InputError(f'{v.where()}: {k} must be above 0 and at '
                                 "most 1 (a part of each parameter's range)")
            setattr(e, k, x)
        elif k == 'target':
            if not v.is_array() or not v.table_array:
                raise InputError(f'{v.where()}: targets are [[target]] '
                                 'tables')
            e.targets += [_read_target(t) for t in v.items]
        elif k == 'threads':
            e.threads = _int(v, k, 0)
        elif k == 'seed':
            e.seed = _int(v, k, 0)
        elif k == 'keep_results':
            if not v.is_bool():
                raise InputError(f'{v.where()}: keep_results must be true or '
                                 'false')
            e.keep_results = v.text == 'true'
        elif k == 'parameter':
            if not v.is_array() or not v.table_array:
                raise InputError(f'{v.where()}: parameters are [[parameter]] '
                                 'tables')
            e.params += [_read_parameter(t) for t in v.items]
        elif k != 'measure':
            raise InputError(
                f"{v.where()}: unknown key '{k}' in an ensemble file (run, "
                'output, method, members, levels, trajectories, seed, '
                'threads, keep_results, max_runs, tolerance, initial_step, '
                '[[parameter]], [[measure]], [[target]])')
    folder = run_folder(file)
    e.measures = read_measures(root, folder)
    if not e.run:
        raise InputError(f'{file}: run (the base run file) must be given')
    if not e.output:
        raise InputError(f'{file}: output (the folder of the members) must '
                         'be given')
    if not e.params:
        raise InputError(f'{file}: no [[parameter]] tables')
    if not e.measures:
        raise InputError(f'{file}: no [[measure]] tables')
    m = e.method
    if m not in ('latin_hypercube', 'grid', 'morris', 'list', 'calibrate'):
        raise InputError(f'{file}: method must be "latin_hypercube", "grid", '
                         '"morris", "list" or "calibrate"')
    if (m == 'calibrate') == (not e.targets):
        raise InputError(f'{file}: [[target]] tables are ' +
                         ('needed by' if m == 'calibrate' else 'only for') +
                         ' method calibrate')
    if m == 'calibrate' and e.max_runs < len(e.params) + 1:
        raise InputError(f'{file}: max_runs must be at least '
                         f'{len(e.params) + 1} (the first simplex)')
    for g in e.targets:
        for i, ms in enumerate(e.measures):
            if ms.name == g.measure:
                g.index = i
        if g.index < 0:
            raise InputError(f"{file}: target measure '{g.measure}' is not "
                             'one of the [[measure]] tables')
    for p in e.params:
        if (not p.values) if m == 'list' else (not p.has_range):
            raise InputError(f"{file}: parameter '{p.key}' needs " +
                             ('values (method list)' if m == 'list' else
                              'min and max'))
        if m == 'list' and len(p.values) != len(e.params[0].values):
            raise InputError(f'{file}: every parameter needs as many values '
                             '(method list)')
    if m == 'latin_hypercube' and e.members < 2:
        raise InputError(f'{file}: method latin_hypercube needs members (at '
                         'least 2)')
    e.run = resolve_path(e.run, folder)
    e.output = resolve_path(e.output, folder)
    return e


def value_at(p: Parameter, u):
    """Value of a parameter at u in [0, 1] of its range"""
    if p.log:
        a, b = math.log10(p.min), math.log10(p.max)
        return math.pow(10.0, a + u * (b - a))
    return p.min + u * (p.max - p.min)


def unit_of(p: Parameter, v):
    """Place in [0, 1] of value v in the range of parameter p"""
    if p.log:
        a, b = math.log10(p.min), math.log10(p.max)
        return (math.log10(v) - a) / (b - a)
    return (v - p.min) / (p.max - p.min)


def number_text(v) -> str:
    return '%.6g' % v


def _as_written(v):
    return float(number_text(v))


@dataclass
class Design:
    """The members: one value per parameter each; for morris also the place
    of each in its trajectory"""
    values: list = field(default_factory=list)
    unit: list = field(default_factory=list)  # position in [0, 1] (morris)
    changed: list = field(default_factory=list)  # morris: parameter changed
    # from the member before (-1: first of a trajectory)


def make_design(e: Ensemble) -> Design:
    d = Design()
    k = len(e.params)
    rng = Random(e.seed)
    if e.method == 'list':
        for i in range(len(e.params[0].values)):
            d.values.append([p.values[i] for p in e.params])
    elif e.method == 'latin_hypercube':
        n = e.members
        cols = []
        for j in range(k):
            perm = list(range(n))
            rng.shuffle(perm)
            cols.append([value_at(e.params[j], (perm[i] + rng.uniform()) / n)
                         for i in range(n)])
        for i in range(n):
            d.values.append([cols[j][i] for j in range(k)])
    elif e.method == 'grid':
        lev = [p.levels if p.levels > 0 else (e.levels if e.levels > 0
                                              else 3) for p in e.params]
        idx = [0] * k
        while True:
            d.values.append([value_at(e.params[j], idx[j] / (lev[j] - 1)
                                      if lev[j] > 1 else 0.5)
                             for j in range(k)])
            j = k - 1  # The last parameter changes fastest
            while j >= 0:
                idx[j] += 1
                if idx[j] != lev[j]:
                    break
                idx[j] = 0
                j -= 1
            if j < 0:
                break
    else:  # morris
        p = e.levels if e.levels > 0 else 4
        delta = p / (2.0 * (p - 1))
        bases = [j / (p - 1) for j in range(p)
                 if j / (p - 1) + delta <= 1 + 1e-9]
        for _ in range(e.trajectories):
            u = [0.0] * k
            step = [0.0] * k
            for j in range(k):
                b = bases[rng.below(len(bases))]
                up = rng.below(2) == 0
                u[j] = b if up else b + delta
                step[j] = delta if up else -delta
            order = list(range(k))
            rng.shuffle(order)
            for m in range(k + 1):
                if m > 0:
                    u[order[m - 1]] += step[order[m - 1]]
                d.values.append([value_at(e.params[j], u[j])
                                 for j in range(k)])
                d.unit.append(list(u))
                d.changed.append(order[m - 1] if m > 0 else -1)
    # The values as written, so that the runs use exactly what is reported
    d.values = [[_as_written(x) for x in v] for v in d.values]
    return d


def member_name(i, n) -> str:
    width = 3 if n < 1000 else len(str(n))
    return 'member_' + str(i + 1).zfill(width)


def member_settings(e: Ensemble, values):
    return [f'{p.key}={number_text(v)}' for p, v in zip(e.params, values)]


def read_member_measures(path, e: Ensemble):
    """name,value lines of a member's measures.csv (None if not readable)"""
    try:
        with open(path) as f:
            lines = f.read().split('\n')
    except OSError:
        return None
    values = [NAN] * len(e.measures)
    for line in lines[1:]:
        c = line.find(',')
        if c < 0:
            continue
        name, v = line[:c], line[c + 1:]
        for i, m in enumerate(e.measures):
            if m.name == name and v != 'nan':
                values[i] = float(v)
    return values


def ranks(x):
    """Ranks from 1, ties sharing their mean rank"""
    n = len(x)
    idx = sorted(range(n), key=lambda i: x[i])
    r = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and x[idx[j + 1]] == x[idx[i]]:
            j += 1
        for m in range(i, j + 1):
            r[idx[m]] = (i + j) / 2.0 + 1
        i = j + 1
    return r


def pearson(a, b):
    n = len(a)
    if n < 3:
        return NAN
    ma = mb = 0.0
    for i in range(n):
        ma += a[i]
        mb += b[i]
    ma /= n
    mb /= n
    sab = saa = sbb = 0.0
    for i in range(n):
        sab += (a[i] - ma) * (b[i] - mb)
        saa += (a[i] - ma) * (a[i] - ma)
        sbb += (b[i] - mb) * (b[i] - mb)
    if not saa > 0 or not sbb > 0:
        return NAN
    return sab / math.sqrt(saa * sbb)


def sensitivity(e: Ensemble, d: Design, ok, y):
    """(a, b, c) per measure and parameter (measure-major): morris mu*, mu,
    sigma; else Spearman"""
    out = []
    k, nm, n = len(e.params), len(e.measures), len(d.values)
    for im in range(nm):
        for j in range(k):
            a = b = c = NAN
            if e.method == 'morris':
                ee = []
                for i in range(1, n):
                    if d.changed[i] != j or not ok[i] or not ok[i - 1]:
                        continue
                    y1, y0 = y[i][im], y[i - 1][im]
                    if math.isnan(y1) or math.isnan(y0):
                        continue
                    du = d.unit[i][j] - d.unit[i - 1][j]
                    ee.append((y1 - y0) / du)
                if ee:
                    sa = sm = 0.0
                    for x in ee:
                        sa += abs(x)
                        sm += x
                    a = sa / len(ee)
                    b = sm / len(ee)
                    if len(ee) > 1:
                        v = 0.0
                        for x in ee:
                            v += (x - b) * (x - b)
                        c = math.sqrt(v / (len(ee) - 1))
            elif e.method != 'list':
                px, py = [], []
                for i in range(n):
                    if ok[i] and not math.isnan(y[i][im]):
                        px.append(d.values[i][j])
                        py.append(y[i][im])
                a = pearson(ranks(px), ranks(py))
            out.append((a, b, c))
    return out


def _say(*text):
    print(*text, sep='', file=sys.stderr)


class Runner:
    """Runs members as separate SedArch processes, several at a time"""

    def __init__(self, e: Ensemble, program, ensfile, width):
        self.e = e
        self.program = list(program)
        self.ensfile = ensfile
        self.width = width  # members in all (or at most): name width
        self.threads = 1
        self.count = 0  # members started so far
        self.done = 0  # members finished (progress lines)
        self.t0 = time.monotonic()
        self.lock = threading.Lock()
        self.budget = False  # the run has [budget]: one file per member
        self.sequence = []  # [sequence] files (key, name): one per member

    def run(self, values, total=0):
        """Run one member per vector of values as the next members; total:
        the members in all for the progress lines (0: not known). Returns
        (ok, y)."""
        e = self.e
        n = len(values)
        first = self.count
        ok = [False] * n
        y = [None] * n
        nxt = [0]

        def worker():
            while True:
                with self.lock:
                    i = nxt[0]
                    nxt[0] += 1
                if i >= n:
                    return
                name = member_name(first + i, self.width)
                folder = os.path.join(e.output, name)
                os.makedirs(folder, exist_ok=True)
                result = os.path.join(folder, 'result.gridb')
                csv = os.path.join(folder, 'measures.csv')
                if os.path.exists(csv):
                    os.remove(csv)
                args = self.program + [e.run]
                for s in member_settings(e, values[i]):
                    args += ['--set', s]
                args += ['--set', f"output='{result}'", '--measures',
                         self.ensfile]
                # One budget and sequence file per member
                if self.budget:
                    path = os.path.join(folder, 'budget.csv')
                    args += ['--set', f"budget.file='{path}'"]
                for key, fname in self.sequence:
                    path = os.path.join(folder, fname)
                    args += ['--set', f"sequence.{key}='{path}'"]
                try:
                    with open(os.path.join(folder, 'run.log'), 'w') as log:
                        rc = subprocess.run(args, stdout=log,
                                            stderr=subprocess.STDOUT).returncode
                except OSError:
                    rc = -1
                v = read_member_measures(csv, e) if rc == 0 else None
                good = v is not None
                y[i] = v if good else [NAN] * len(e.measures)
                if not e.keep_results and os.path.exists(result):
                    os.remove(result)
                ok[i] = good
                with self.lock:
                    secs = time.monotonic() - self.t0
                    prog = ''
                    if total > 0:
                        self.done += 1
                        prog = f'{self.done} of {total}, '
                    _say(f'  {name}' + (' done' if good else
                                        ' FAILED (see its run.log)') +
                         f' ({prog}{secs:.0f} s)')

        nt = min(self.threads, n)
        pool = [threading.Thread(target=worker) for _ in range(nt)]
        for t in pool:
            t.start()
        for t in pool:
            t.join()
        self.count += n
        return ok, y


def misfit(e: Ensemble, y, good):
    """Misfit of a member: mean of ((measure - observed) / sigma)^2 over the
    targets"""
    if not good:
        return BAD_MISFIT
    total = 0.0
    for g in e.targets:
        v = y[g.index]
        if math.isnan(v):
            return BAD_MISFIT
        r = (v - g.value) / g.sigma
        total += r * r
    return total / len(e.targets)


@dataclass
class _Member:
    stage: str
    values: list
    y: list
    ok: bool
    f: float


@dataclass
class _Vertex:
    u: list
    f: float
    member: int


def calibrate(e: Ensemble, runner: Runner, run_text) -> bool:
    """Calibration: a Nelder-Mead simplex search in the unit cube of the
    parameters for the least misfit to the targets. The trial points of an
    iteration (reflection, expansion, outside and inside contraction) are
    run together, so the search takes the same path at any number of
    threads; a point already run (same values) is not run again."""
    k = len(e.params)
    members: list[_Member] = []
    stop = 'max_runs reached'

    def evaluate(us, stages):
        """Run the points not run yet (as the next members); None when that
        would pass max_runs"""
        todo, todo_stage = [], []
        which = []
        for i, u in enumerate(us):
            v = [_as_written(value_at(e.params[j], u[j])) for j in range(k)]
            found = -1
            for m, mem in enumerate(members):
                if mem.values == v:
                    found = m
                    break
            if found < 0:
                for t, tv in enumerate(todo):
                    if tv == v:
                        found = len(members) + t
                        break
            if found < 0:
                found = len(members) + len(todo)
                todo.append(v)
                todo_stage.append(stages[i])
            which.append(found)
        if len(members) + len(todo) > e.max_runs:
            return None
        if todo:
            ok, y = runner.run(todo)
            for t, v in enumerate(todo):
                members.append(_Member(todo_stage[t], v, y[t], ok[t],
                                       misfit(e, y[t], ok[t])))
        return [_Vertex(u, members[which[i]].f, which[i])
                for i, u in enumerate(us)]

    def clamp(u):
        return [0.0 if x < 0 else (1.0 if x > 1 else x) for x in u]

    def along(c, w, t):  # c + t (c - w)
        return clamp([c[j] + t * (c[j] - w[j]) for j in range(k)])

    # The first simplex: the start and one step along each parameter
    u0 = [unit_of(p, p.start) if p.has_start else 0.5 for p in e.params]
    us = [list(u0)]
    for j in range(k):
        u = list(u0)
        u[j] += e.initial_step if u[j] + e.initial_step <= 1 else \
            -e.initial_step
        us.append(clamp(u))
    iterations = 0
    simplex = evaluate(us, ['start'] * (k + 1))
    if simplex is None:
        _say(f'ERROR: max_runs is below the {k + 1} runs of the first '
             'simplex')
        return False
    while True:
        simplex.sort(key=lambda v: (v.f, v.member))
        size = 0.0
        for i in range(1, k + 1):
            for j in range(k):
                size = max(size, abs(simplex[i].u[j] - simplex[0].u[j]))
        _say(f'Iteration {iterations}: best misfit '
             f'{measure_text(simplex[0].f)}, simplex size '
             f'{measure_text(size)}')
        if size < e.tolerance:
            stop = 'simplex smaller than tolerance'
            break
        c = [0.0] * k
        for i in range(k):
            for j in range(k):
                c[j] += simplex[i].u[j] / k
        w = simplex[k].u
        t = evaluate([along(c, w, 1), along(c, w, 2), along(c, w, 0.5),
                      along(c, w, -0.5)],
                     ['reflect', 'expand', 'contract_out', 'contract_in'])
        if t is None:
            break
        iterations += 1
        f1, fs, fw = simplex[0].f, simplex[k - 1].f, simplex[k].f
        r, x, oc, ic = t
        shrink = False
        if r.f < f1:
            simplex[k] = x if x.f < r.f else r
        elif r.f < fs:
            simplex[k] = r
        elif r.f < fw:
            if oc.f <= r.f:
                simplex[k] = oc
            else:
                shrink = True
        elif ic.f < fw:
            simplex[k] = ic
        else:
            shrink = True
        if shrink:
            s = [along(simplex[0].u, simplex[i].u, -0.5)
                 for i in range(1, k + 1)]
            sv = evaluate(s, ['shrink'] * k)
            if sv is None:
                break
            for i in range(1, k + 1):
                simplex[i] = sv[i - 1]

    # members.csv
    n = len(members)
    best = 0
    for i in range(1, n):
        if members[i].f < members[best].f:
            best = i
    mpath = os.path.join(e.output, 'members.csv')
    failed = sum(0 if m.ok else 1 for m in members)
    lines = ['member,status,stage' + ''.join(',' + p.key for p in e.params) +
             ''.join(',' + m.name for m in e.measures) + ',misfit']
    for i, m in enumerate(members):
        lines.append(member_name(i, runner.width) + ',' +
                     ('ok' if m.ok else 'failed') + ',' + m.stage +
                     ''.join(',' + number_text(v) for v in m.values) +
                     ''.join(',' + measure_text(v) for v in m.y) + ',' +
                     measure_text(m.f))
    if not _write(mpath, lines):
        return False
    _say(f"\nMembers: '{mpath}'" + (f' ({failed} failed)' if failed else ''))

    # best.csv
    b = members[best]
    bpath = os.path.join(e.output, 'best.csv')
    lines = ['kind,name,value,observed,sigma',
             f'member,{member_name(best, runner.width)},,,',
             f'misfit,,{measure_text(b.f)},,']
    for j in range(k):
        lines.append(f'parameter,{e.params[j].key},'
                     f'{number_text(b.values[j])},,')
    for i, m in enumerate(e.measures):
        line = f'measure,{m.name},{measure_text(b.y[i])}'
        target = next((g for g in e.targets if g.index == i), None)
        if target is not None:
            line += (f',{number_text(target.value)},'
                     f'{number_text(target.sigma)}')
        else:
            line += ',,'
        lines.append(line)
    if not _write(bpath, lines):
        return False
    _say(f'\nCalibration: {n} run(s), {iterations} iteration(s), stopped: '
         f'{stop}')
    _say(f'Best: {member_name(best, runner.width)}, misfit '
         f'{measure_text(b.f)}')
    _say(f"  {'target':<24}{'observed':>12}{'model':>12}{'sigma':>12}")
    for g in e.targets:
        _say(f'  {g.measure:<24}{number_text(g.value):>12}'
             f'{measure_text(b.y[g.index]):>12}{number_text(g.sigma):>12}')
    _say('To run it:')
    _say(f'  {run_text} {e.run}' + ''.join(
        f' --set {s}' for s in member_settings(e, b.values)))
    _say(f"Best: '{bpath}'")
    return failed == 0 or b.f < BAD_MISFIT


def _write(path, lines) -> bool:
    try:
        with open(path, 'w', newline='\n') as f:
            f.write('\n'.join(lines) + '\n')
    except OSError:
        _say(f"ERROR: cannot write '{path}'")
        return False
    return True


def run_ensemble(file, program=None) -> bool:
    """Run the ensemble described by file; program: the command that runs
    one member (default: this Python with -m sedarch). Returns False on an
    input error or when a member failed."""
    from .simulation import run_folder
    if program is None:
        program = [sys.executable, '-m', 'sedarch']
    try:
        e = read_ensemble(file)
    except InputError as ex:
        _say(f'ERROR: {ex}')
        return False
    cal = e.method == 'calibrate'
    d = Design() if cal else make_design(e)
    n = len(d.values)
    k = len(e.params)
    _say(f'Ensemble: {e.method}, ' +
         (f'at most {e.max_runs}' if cal else str(n)) +
         f' member(s), {k} parameter(s), {len(e.measures)} measure(s)' +
         (f', {len(e.targets)} target(s)' if cal else ''))
    _say(f"Base run file: '{e.run}'")
    _say(f"Members in: '{e.output}'")
    if not cal and n < 1:
        _say('ERROR: no members')
        return False
    # Check the base run file with the settings of the first member
    first = [p.start if p.has_start else value_at(p, 0.5)
             for p in e.params] if cal else d.values[0]
    try:
        base = read_run(e.run, run_folder(e.run), member_settings(e, first))
    except InputError as ex:
        _say(f'ERROR: {ex}')
        return False
    try:
        os.makedirs(e.output, exist_ok=True)
    except OSError:
        _say(f"ERROR: cannot make the folder '{e.output}'")
        return False

    runner = Runner(e, program, os.path.abspath(file),
                    e.max_runs if cal else n)
    runner.budget = bool(base.budget_file)
    q = base.sequence
    runner.sequence = [(k, n) for k, n in (
        ('file', 'sequence.csv'), ('section_file', 'sections.csv'),
        ('point_file', 'points.csv'), ('wheeler_file', 'wheeler.csv'))
        if q.on and getattr(q, k)]
    threads = e.threads if e.threads > 0 else (os.cpu_count() or 1)
    runner.threads = max(threads, 1)
    if cal:
        _say(f'Calibrating, {runner.threads} member(s) at a time...')
        return calibrate(e, runner, 'python -m sedarch')
    _say(f'Running {n} member(s), {min(runner.threads, n)} at a time...')
    ok, y = runner.run(d.values, n)
    failed = ok.count(False)

    # members.csv
    mpath = os.path.join(e.output, 'members.csv')
    lines = ['member,status' + ''.join(',' + p.key for p in e.params) +
             ''.join(',' + m.name for m in e.measures)]
    for i in range(n):
        lines.append(member_name(i, n) + ',' + ('ok' if ok[i] else 'failed') +
                     ''.join(',' + number_text(v) for v in d.values[i]) +
                     ''.join(',' + measure_text(v) for v in y[i]))
    if not _write(mpath, lines):
        return False
    _say(f"\nMembers: '{mpath}'" + (f' ({failed} failed)' if failed else ''))

    # sensitivity.csv
    if e.method != 'list':
        sens = sensitivity(e, d, ok, y)
        morris = e.method == 'morris'
        spath = os.path.join(e.output, 'sensitivity.csv')
        lines = ['measure,parameter,mu_star,mu,sigma,rank' if morris else
                 'measure,parameter,spearman,rank']
        _say('\nSensitivity (' + ('Morris mu*, per whole range' if morris
                                  else 'Spearman rank correlation') +
             '), most influential first:')
        for im, m in enumerate(e.measures):
            row = sens[im * k:(im + 1) * k]

            def key(j):
                v = abs(row[j][0])
                return -1.0 if math.isnan(v) else v
            order = sorted(range(k), key=lambda j: -key(j))
            rank = [0] * k
            for r, j in enumerate(order):
                rank[j] = r + 1
            for j in range(k):
                line = f'{m.name},{e.params[j].key},{measure_text(row[j][0])}'
                if morris:
                    line += (f',{measure_text(row[j][1])},'
                             f'{measure_text(row[j][2])}')
                lines.append(line + f',{rank[j]}')
            _say(f'  {m.name}:' + ','.join(
                f' {e.params[j].key} {measure_text(row[j][0])}'
                for j in order))
        if not _write(spath, lines):
            return False
        _say(f"Sensitivity: '{spath}'")
    return failed == 0
