"""Mean and standard deviation of several runs of one model.

Every input is a run, or a statistics file written by this tool (it
counts as N_REALIZATIONS runs). When the output file exists already it is
merged with the inputs. At every node and step the tool keeps the mean of
the surface and of each map, and the standard deviation as
<name>_STDV (SURFACE_STDV for the surfaces, SEALEVEL_STDV and TIME_STDV
for the step values). PERMH and PERMV, which spread over decades, are
combined as logarithms: their mean is the geometric mean and their
_STDV the geometric standard deviation (a factor, 1 for no spread).
Sets of runs are merged exactly (pooled mean and variance), so the order
of the inputs does not matter.
"""
from __future__ import annotations

import os

import numpy as np

from ..core.gridfile import read_result, write_result
from ..core.result import ToolError

SUMMARY = 'Mean and standard deviation of several runs (Monte Carlo)'
LOGNORMAL = ('PERMH', 'PERMV')
COUNT = 'N_REALIZATIONS'
TINY = 1e-10


class Stats:
    """n runs: per quantity (mean, standard deviation) arrays"""

    def __init__(self, r):
        self.r = r
        self.n = int(r.header.pop(COUNT, 1))
        self.q = {}
        sd = lambda key, like: r.maps.pop(key, None) if key in r.maps \
            else np.zeros_like(like)  # noqa: E731
        self.q['SURFACE'] = (r.surface, sd('SURFACE_STDV', r.surface))
        for key in [k for k in r.maps if not k.endswith('_STDV')]:
            self.q[key] = (r.maps[key], sd(key + '_STDV', r.maps[key]))
        for key, v in (('TIME', r.time), ('SEALEVEL', r.sealevel)):
            self.q[key] = (v, r.step_values.pop(key + '_STDV',
                                                np.zeros_like(v)))
        for key in [k for k in r.maps if k.endswith('_STDV')]:
            r.maps.pop(key)

    def merge(self, other, where):
        if other.r.surface.shape != self.r.surface.shape:
            raise ToolError(f"'{where}' has another grid or number of steps")
        missing = set(self.q) ^ set(other.q)
        if missing:
            raise ToolError(f"'{where}' does not hold the same maps "
                            f"({sorted(missing)[0]})")
        na, nb = self.n, other.n
        n = na + nb
        for key, (ma, sa) in self.q.items():
            mb, sb = other.q[key]
            log = key in LOGNORMAL
            if log:
                ma, mb = np.log(np.maximum(ma, TINY)), np.log(np.maximum(mb, TINY))
                sa, sb = np.log(np.maximum(sa, 1)), np.log(np.maximum(sb, 1))
            mean = (na * ma + nb * mb) / n
            ss = sa ** 2 * (na - 1) + sb ** 2 * (nb - 1) + \
                na * nb / n * (ma - mb) ** 2
            sd = np.sqrt(np.maximum(ss, 0) / (n - 1))
            self.q[key] = (np.exp(mean), np.exp(sd)) if log else (mean, sd)
        self.n = n

    def result(self):
        r = self.r
        r.header[COUNT] = float(self.n)
        r.surface, r.maps['SURFACE_STDV'] = self.q['SURFACE']
        r.time, r.step_values['TIME_STDV'] = self.q['TIME']
        r.sealevel, r.step_values['SEALEVEL_STDV'] = self.q['SEALEVEL']
        for key, (m, s) in self.q.items():
            if key not in ('SURFACE', 'TIME', 'SEALEVEL'):
                r.maps[key], r.maps[key + '_STDV'] = m, s
        return r


def from_file(path):
    r = read_result(path)
    if COUNT not in r.header:   # a run: its values are the PERMH/V means
        for key in LOGNORMAL:   # with no spread (factor 1)
            if key in r.maps:
                r.maps[key + '_STDV'] = np.ones_like(r.maps[key])
    return Stats(r)


def arguments(p):
    p.add_argument('stats', help='statistics file (.grid, .gridb); merged '
                   'into when it exists')
    p.add_argument('inputs', nargs='+', help='result files of the runs')


def run(args):
    out = os.path.realpath(args.stats)
    for f in args.inputs:
        if os.path.realpath(f) == out:
            raise ToolError(f"'{f}' is the statistics file itself")
    files = ([args.stats] if os.path.isfile(args.stats) else []) + \
        list(args.inputs)
    total = from_file(files[0])
    print(f'{files[0]}: {total.n} run(s)')
    for f in files[1:]:
        s = from_file(f)
        print(f'{f}: {s.n} run(s)')
        total.merge(s, f)
    write_result(total.result(), args.stats)
    print(f'Wrote {args.stats}: statistics of {total.n} runs')
