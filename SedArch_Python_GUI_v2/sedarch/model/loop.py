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
"""The run loop of stage 7: time, sub-steps, the mean sea level of a span
and the balance of each process.

Time (stage 7 eqs. 2 and 3): the start of layer step n is t0 + n dt and
the start of sub-step j of N is t0 + (n + j / N) dt, always computed from
the whole numbers n and j in double precision, never added up step by
step.

Sea level of a span (eq. 5): the exact mean of the piecewise-linear curve
over the span, the area under its straight pieces divided by the length.
Beyond its ends the curve keeps its end values, as Curve.evaluate does;
without points it is 0.

Balance: eq. 1 says the surface is the top of the bedrock plus the
deposits, z = b + sum h. Only structure may raise b. After every other
process the loop takes b = z - tectonics - deposit and checks that it did
not go up. Where it went down the process wore bedrock, which enters the
deposit with the fractions of the basement. Eq. 6 says, for each sediment
k, that the change of its solid volume in the grid is what the process
took in less what it gave out (plus its share of the worn bedrock). It is
tested for each sediment where the process reports its volumes for each,
else on their sum, and the report says which. The grid is measured in one
pass over the layers of each column after each process. A process that reports its volumes (Operator.volumes)
is tested to BALANCE_SHARE of the volume it moved; one that does not is
only measured and the report says so.
"""

from __future__ import annotations

import math

import numpy as np

from .._jit import HAVE_NUMBA, njit
from ..errors import InputError

try:
    from numba import prange
except ImportError:  # without numba: the loop runs in plain Python
    prange = range

# Eq. 1: bedrock may not rise by more than this (m) at a node in a process
# other than structure. The surface and the deposit are held in
# double precision (REAL), and b is their difference, so it can move by
# the rounding of the larger of the two. ASSUMED: 1e-6 m, far above the
# rounding of 64-bit numbers at the heights of the examples (< 1e-10 m at
# 10 km) and far below the 1 mm of the planted faults of the tests.
BEDROCK_RISE = 1e-6

# Eq. 6: largest error, as a share of the volume a process moved (taken in,
# given out and moved inside the grid), from the specification (section 5:
# 1e-9 of the volume moved)
BALANCE_SHARE = 1e-9

# Eq. 6, floor (m3 per node): a process that moves almost nothing is held
# to the rounding of the volumes of the grid. ASSUMED: 1e-9 m times the
# cell area at each node.
BALANCE_FLOOR = 1e-9
# Numbers in the layers in use above which they are summed on several
# threads (ASSUMED: speed only, no effect on any result)
PARALLEL_SUM = 4_000_000


# Time

def layer_time(t0, n, dt) -> float:
    """Start of layer step n (eq. 2), in double precision"""
    return float(t0) + float(n) * float(dt)


def substep_time(t0, n, j, nsub, dt) -> float:
    """Start of sub-step j of nsub in layer step n (eq. 3); j = nsub is the
    end of the layer step"""
    if j == nsub:
        return layer_time(t0, n + 1, dt)
    return float(t0) + (float(n) + float(j) / float(nsub)) * float(dt)


def substep_spans(t0, n, nsub, dt):
    """(begin, end) of each sub-step of layer step n, in double precision"""
    return [(substep_time(t0, n, j, nsub, dt),
             substep_time(t0, n, j + 1, nsub, dt)) for j in range(nsub)]


# Sea level

def curve_mean(curve, a, b, empty=0.0) -> float:
    """Exact mean of a piecewise-linear curve from a to b (eq. 5); the value
    at a if b is not after a; empty without points"""
    a, b = float(a), float(b)
    if not len(curve):
        return float(empty)
    if not b > a:
        return float(curve.evaluate(a))
    x = np.asarray(curve.x, np.float64)
    # Cut at every point inside the span: on each piece the curve is a
    # straight line, whose mean is its value at the middle
    cuts = np.concatenate(([a], x[(x > a) & (x < b)], [b]))
    cuts = np.unique(cuts)
    mid = 0.5 * (cuts[:-1] + cuts[1:])
    return float((np.diff(cuts) * curve.evaluate(mid)).sum() / (b - a))


# Input of the loop

def whole_steps(value, what, where='') -> int:
    """A count of steps: a whole number of at least 1. Raises InputError
    naming where (file, line and key)."""
    v = float(value)
    at = (where + ': ') if where else ''
    if not math.isfinite(v) or v != math.floor(v) or v < 1:
        raise InputError(f'{at}{what} must be a whole number of at least 1, '
                         f'not {value:g}' if isinstance(value, float) else
                         f'{at}{what} must be a whole number of at least 1, '
                         f'not {value}')
    return int(v)


# Balance

class BalanceError(RuntimeError):
    """A process that broke eq. 1 or eq. 6: the run stops"""

    def __init__(self, process, time, what):
        super().__init__(f'{process} at {time:.6g} ka: {what}')
        self.process = process
        self.time = time
        self.what = what


class Volumes:
    """What a process reports for one sub-step: volumes (m3 of solid, per
    sediment class and copy, as Strata.inventory counts them) taken into the
    grid (supply, growth, rain) and given out of it (over the edges,
    dissolved); worn bedrock is measured by the loop"""

    __slots__ = ('inflow', 'outflow', 'moved', 'summed')

    def __init__(self, nsed, summed=False):
        self.inflow = np.zeros(nsed)
        self.outflow = np.zeros(nsed)
        self.moved = 0.0  # m3 moved inside the grid (for the tolerance)
        # True: the process counts its volumes for all sediments together
        # (in the first column); eq. 6 is then tested on the sum
        self.summed = summed


def counted(nsed, inflow=0.0, outflow=0.0, moved=0.0) -> Volumes:
    """Volumes of a process that counts all sediments together (m3)"""
    v = Volumes(nsed, True)
    v.inflow[0] = inflow
    v.outflow[0] = outflow
    v.moved = moved
    return v


def _row_by_sediment(flat, c, m, nsed, out):
    """out[c, k] = the sum of flat[c, k::nsed][:m // nsed]: one pass along
    the row of column c, one sum for each sediment (with two or three
    sediments in separate numbers, which the compiler keeps in registers)"""
    if nsed == 1:
        a = 0.0
        for i in range(m):
            a += np.float64(flat[c, i])
        out[c, 0] = a
    elif nsed == 2:
        a = 0.0
        b = 0.0
        for i in range(0, m, 2):
            a += np.float64(flat[c, i])
            b += np.float64(flat[c, i + 1])
        out[c, 0] = a
        out[c, 1] = b
    elif nsed == 3:
        a = 0.0
        b = 0.0
        d = 0.0
        for i in range(0, m, 3):
            a += np.float64(flat[c, i])
            b += np.float64(flat[c, i + 1])
            d += np.float64(flat[c, i + 2])
        out[c, 0] = a
        out[c, 1] = b
        out[c, 2] = d
    else:
        for k in range(nsed):
            a = 0.0
            for i in range(k, m, nsed):
                a += np.float64(flat[c, i])
            out[c, k] = a


_row = njit(fastmath=True)(_row_by_sediment)


@njit(fastmath=True)
def _sediment_sums(flat, m, nsed, out):
    """out[c, k] = the solid of sediment k in the first m numbers of the
    row of column c, on one thread"""
    for c in range(flat.shape[0]):
        _row(flat, c, m, nsed, out)


@njit(parallel=True, fastmath=True)
def _sediment_sums_parallel(flat, m, nsed, out):
    """The same, on several threads, one column each"""
    for c in prange(flat.shape[0]):
        _row(flat, c, m, nsed, out)


def column_sums(strata):
    """(thickness of each column as a map (nx, ny), the solid of each
    sediment in each column (columns, nsed)), m, double precision: one pass
    over the layers in use. With numba in compiled loops, for a large array
    on several threads (their start takes some 0.2 s, which a small array
    never repays); without numba by numpy. The sums only check the balance:
    their order of adding (fastmath) does not touch the result"""
    n = strata.count
    nsed = strata.nsed
    m = n * nsed
    if HAVE_NUMBA:
        flat = strata.store.reshape(strata.ncol, -1)
        per = np.empty((strata.ncol, nsed))
        if m * strata.ncol > PARALLEL_SUM:
            _sediment_sums_parallel(flat, m, nsed, per)
        else:
            _sediment_sums(flat, m, nsed, per)
    else:
        per = strata.store[:, :n].sum(axis=1, dtype=np.float64)
    return strata.as_map(per.sum(axis=1)), per


class Balance:
    """Eqs. 1 and 6 after each process. totals[name] holds, per process,
    the sums over the run of the measured change, the reported inflow and
    outflow, the bedrock worn (m3) and the largest error of eq. 6 found,
    and whether the process reports (tested) or not (recorded), and whether
    for each sediment or for their sum."""

    def __init__(self, strata, cellside):
        self.area = float(cellside) ** 2
        self.nsed = strata.nsed
        self.totals: dict[str, dict] = {}
        self.per = None  # solid of each sediment of each column, m
        self.rock = None
        self.thick = None  # thickness of each column at the last check
        self.top = None  # the surface at the last check

    def start(self, strata, top, tectonics):
        """Remember the state before the next process. The sums of the
        last check are kept when the surface has not changed since: between
        two steps only an empty layer is opened"""
        if self.top is not None and self.top.shape == top.shape and \
                np.array_equal(self.top, top):
            return
        self.thick, self.per = column_sums(strata)
        # b = z - deposit (eq. 1); the tectonics is in z and b alike
        self.rock = np.asarray(top, np.float64) - self.thick
        self.top = np.array(top, copy=True)

    def moved(self, source, split=None, strata=None, time=0.0):
        """Columns moved (Strata.rearrange: column c becomes a copy of
        column source[c]): their sums move with them. Where they shared
        their layers (split) eq. 6 is tested: each sediment changes by what
        comes in and goes out over the edges (and under a thrust)"""
        if self.thick is None:
            return
        nx, ny = self.thick.shape
        src = np.asarray(source)
        if split is not None:
            old = self.per
            self.thick, self.per = column_sums(strata)
            inflow = old[src[split.enters]].sum(axis=0) * self.area
            out = split.leaves | (split.under >= 0)
            outflow = (old[out] * split.moving[out][:, None]).sum(axis=0) * \
                self.area
            change = (self.per.sum(axis=0) - old.sum(axis=0)) * self.area
            r = self.row('lateral motion', True, True)
            r['change'] += change
            r['inflow'] += inflow
            r['outflow'] += outflow
            at = split.share != 1
            at[split.joins[split.joins >= 0]] = True
            moved = float(inflow.sum() + outflow.sum() +
                          self.per[at].sum() * self.area)
            r['moved'] += moved
            rest = change - inflow + outflow
            k = int(np.argmax(np.abs(rest)))
            err = abs(float(rest[k]))
            r['error'] = max(r['error'], err)
            if err > BALANCE_SHARE * moved + \
                    BALANCE_FLOOR * self.area * self.thick.size:
                raise BalanceError('lateral motion', time, f'sediment {k + 1}'
                                   f' changed by {float(change[k]):.6g} m3, '
                                   f'{err:.3g} m3 more or less than came in '
                                   'and went out (eq. 6)')
            return
        col = self.thick.ravel(order='F')[src]
        self.thick = col.reshape((ny, nx)).swapaxes(0, 1)
        self.per = self.per[src]

    def row(self, name, tested, each=False):
        r = self.totals.get(name)
        if r is None:
            r = self.totals[name] = {
                'change': np.zeros(self.nsed), 'inflow': np.zeros(self.nsed),
                'outflow': np.zeros(self.nsed), 'worn': 0.0,
                'error': 0.0, 'moved': 0.0, 'tested': tested,
                'each': each, 'raised': 0.0}
        r['tested'] = r['tested'] and tested
        r['each'] = r['each'] and each
        return r

    def after(self, name, time, strata, top, tectonics, volumes=None,
              structure=False, layers=True):
        """Check eqs. 1 and 6 for the process just run; raises
        BalanceError. volumes: what it reports (None: not reported, eq. 6
        recorded only; for all sediments together (summed): eq. 6 on their
        sum; else for each sediment). structure: it may raise the bedrock.
        layers False: the
        process left the layers as they were (structure that moved and
        folded nothing), so only the surface is compared."""
        each = volumes is not None and not volumes.summed and \
            volumes.inflow.size == self.nsed
        r = self.row(name, volumes is not None, each)
        if layers:
            thick, per = column_sums(strata)  # one pass over the layers
        else:  # the sums kept, moved with any columns moved
            thick, per = self.thick, self.per
        change = (per.sum(axis=0) - self.per.sum(axis=0)) * self.area
        rock = np.asarray(top, np.float64) - thick
        db = rock - self.rock
        r['change'] += change
        worn = 0.0
        worn_each = np.zeros(self.nsed)
        if structure:
            r['raised'] += float(np.where(db > 0, db, 0.0).sum()) * self.area
        else:
            up = db > BEDROCK_RISE
            if up.any():
                i = np.argwhere(up)[0]
                what = (f'the bedrock rose by {db[tuple(i)]:.6g} m at node '
                        f'(ix, iy) = ({i[0]}, {i[1]}); only structure may '
                        'raise it (eq. 1)')
                raise BalanceError(name, time, what)
            down = np.where(db < 0, -db, 0.0)
            worn = float(down.sum()) * self.area
            r['worn'] += worn
            if each and worn > 0:
                # the worn bedrock enters with the fractions of the basement
                f = strata.as_map(strata.basement)
                worn_each = np.einsum('ij,ijk->k', down, f) * self.area
        if volumes is not None and not each:
            # eq. 6 for all sediments together
            v = Volumes(self.nsed, True)
            v.inflow[0] = float(volumes.inflow.sum())
            v.outflow[0] = float(volumes.outflow.sum())
            v.moved = volumes.moved
            volumes = v
        if volumes is not None:
            r['inflow'] += volumes.inflow
            r['outflow'] += volumes.outflow
            moved = volumes.moved + float(np.abs(volumes.inflow).sum()) + \
                float(np.abs(volumes.outflow).sum()) + worn
            r['moved'] += moved
            tol = BALANCE_SHARE * moved + \
                BALANCE_FLOOR * self.area * rock.size
            if each:
                # what is left of each sediment after the reported volumes
                # and its share of the worn bedrock
                rest = change - volumes.inflow + volumes.outflow - worn_each
                k = int(np.argmax(np.abs(rest)))
                err = abs(float(rest[k]))
            else:
                err = abs(float((change - volumes.inflow +
                                 volumes.outflow).sum()) - worn)
            r['error'] = max(r['error'], err)
            if err > tol:
                if each:
                    what = (f'sediment {k + 1} changed by '
                            f'{float(change[k]):.6g} m3, the process '
                            f'reports {float(volumes.inflow[k] - volumes.outflow[k]):.6g}'
                            f' m3 and wore {float(worn_each[k]):.6g} m3 of '
                            f'it from the bedrock; {err:.3g} m3 apart '
                            '(eq. 6)')
                else:
                    put = float((volumes.inflow - volumes.outflow).sum())
                    what = (f'the grid changed by {float(change.sum()):.6g} '
                            f'm3, the process reports {put:.6g} m3 and wore '
                            f'{worn:.6g} m3 of bedrock; {err:.3g} m3 apart '
                            '(eq. 6, all sediments together)')
                raise BalanceError(name, time, what)
        self.per = per
        self.rock = rock
        self.thick = thick
        self.top = np.array(top, copy=True)

    def report(self, say):
        """The balance of each process over the run, in the log"""
        if not self.totals:
            return
        say('Balance of each process over the run (km3 of solid; eq. 6 '
            'tested where the process reports its volumes, else only '
            'measured):')
        say(f'  {"process":<22}{"change":>12}{"in":>12}{"out":>12}'
            f'{"bedrock":>12}  check')
        for name, r in self.totals.items():
            ch = r['change'].sum() * 1e-9
            text = (f'  {name:<22}{ch:12.6f}{r["inflow"].sum() * 1e-9:12.6f}'
                    f'{r["outflow"].sum() * 1e-9:12.6f}'
                    f'{r["worn"] * 1e-9:12.6f}  ')
            if r['tested']:
                share = r['error'] / r['moved'] if r['moved'] > 0 else 0.0
                text += ('tested for each sediment' if r['each'] else
                         'tested on the sum of the sediments (the process '
                         'reports only its total)') + \
                    f', largest error {share:.2g} of the volume moved'
            else:
                text += 'recorded only (the process does not report its ' \
                    'volumes)'
            say(text)


__all__ = ['BALANCE_SHARE', 'BEDROCK_RISE', 'Balance', 'BalanceError',
           'Volumes', 'counted', 'curve_mean', 'layer_time',
           'substep_spans', 'substep_time', 'whole_steps']
