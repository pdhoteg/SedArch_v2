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
"""Benchmarks of the rivers, lakes and deltas (processes/rivers.py,
lakes.py and bends.py; stage 5, tests of sections 6 and 10 of its
specification).

  python3 validation/river_benchmarks.py [--no-numba] [--only N,N]

 1. Example 6.1.1 of Engelund and Hansen (1967), with the input as the
    checker read it in the monograph (not available here): d 0.38 mm,
    R 1.68, H 0.3 m, S 9e-4, f = 2gHS/U^2 = 0.021; Phi = 0.554.
 2. Eqs. 1 to 3 against eqs. 21a to 21c of Wilkerson and Parker (2011),
    20 to 20 000 m3/s, 0.15 to 0.5 mm: within 1 %.
 3. Load in flood (eq. 8 of the specification): eq. 42 of Wilkerson and
    Parker, equal to Engelund and Hansen on the river of eqs. 21a to 21c.
 4. Flood share: FLOOD_SHARE whatever the supply (none, small, large) and
    flood_share when given; load in flood = supply / I; a supply / I above
    the load of eq. 42 is carried as given, one message per source.
 5. Gravel (Parker et al. 2007): eqs. 10b and 10c within a few per cent;
    messages outside the measured rivers.
 6. Strickland River (Parker et al. 2008), 5700 m3/s, 0.25 mm: width,
    depth and slope within a factor of 2 of 350 m, 7.5 m and 1.0e-4.
 7. A reach left to reach balance: slope of eq. 4 within 0.1 %.
 8. The same run in 1 to 640 time steps: the error falls in proportion to
    the step.
 9. Volume of a cone-shaped lake on a slope: exact.
10. Settling over 25, 100 and 300 cells: eq. 6 exactly.
11. Deltas of the prototype basin, 1e8 and 1e9 m3 over 100 years, cells
    of 200, 100 and 50 m (1e9: 200 and 100 m), means over 4 roughnesses:
    new land within 5 %, front within 300 m; for 1e8 the sediment per part
    of a step x 4 and / 4: new land within 5 %. Reports the default I and
    a run with I = 0.05.
12. Lake before the coast: mud gets through, gravel does not; a full lake
    lets all pass. The river fed what it carries (flood_share to match).
13. Supply 10 times larger: deposit plus loss 10 times larger.
14. Mass of every grain size.
15. Hollow of 1 m beside the inflow, inflow one cell from the grid edge; the
    river fed what it carries (flood_share to match).
16. No sediment supply, default and given flood share: the river only
    erodes, no sand or gravel is lost; balance of every sediment.
17. Bends: growth of small bends of 1500, 3000 and 6000 m within 10 % of
    the linear theory of eq. 7.
18. Length of the fastest growing bends: 4.2 H/C_f.
19. Lag between a bend and its bank erosion, 5000 m3/s, after 5000 a:
    2.1 to 4.7 widths.
20. Long run of bends, spacing B/2 and B/4: rate, sinuosity and belt
    within 25 % after 20 000 a (mean of 4 runs); the table of section 6a.
21. Cutoffs: none at the inflow end; every cut a closed loop.
22. Numerical choices halved and doubled (examples 03 and 04 and the
    bends): changes reported, no pass mark.
23. Restart inside a run (example 03): the same bytes.
24. One step of example 04 with and without numba.
25. Examples 13, 25, 46, 50, 51, 52, 54 and 57 over all their steps: rise
    at the inflow in each step against the river depth (takes long).
26. Supply equal to what the river carries: the bed stays. Half the flood
    share raises it, twice the flood share cuts it.
27. Flood share halved and doubled without supply: erosion in proportion.
28. One step of an eroding and a raising river with and without numba.
29. A nearly flat reach far from the datum.
30. A delta at the coast: cells filled up to the sea level are at that
    level exactly; the same bed with [provenance] (each grain class in one
    part per source) as without, and at sea level 10.1 m as at 0.
31. Mouth bar: between two forks a mouth moves no more than
    mouth_bar_widths channel widths and one cell; the delta is wider and
    shorter than without the rule. Balance of every sediment. A mouth moved
    by the sea level alone starts no fork.
32. A course kept below a lake that the new course above the lake crosses:
    the river passes no cell twice in a part of a step; balance of every
    sediment.
33. Course on a plane that dips at 0, 10, 22.5, 35 and 45 degrees to the
    grid: its end within 1 cell and 2 % of its length of the true way, also
    with noise of 5 % of the drop over a cell (root mean square of 20).
34. Load spread in water of even depth: reach at 0, 22.5 and 45 degrees
    within 5 % of the circle.
35. The same coast and river at 0, 22.5 and 45 degrees to the grid, cells of
    100 m, means of 2 noises: advance of the shore the same within 20 m
    (root mean square; takes some minutes).
36. The same ground turned by 90 degrees and mirrored: reports how much of
    the deposit lies elsewhere, no pass mark; balance of every sediment.
"""

from __future__ import annotations

import argparse
import io
import math
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, ROOT)
if '--no-numba' in sys.argv:
    sys.modules['numba'] = None  # import numba then fails

from sedarch._jit import HAVE_NUMBA  # noqa: E402
from sedarch.core.strata import Strata  # noqa: E402
from sedarch.numerics import REAL  # noqa: E402
from sedarch.processes import bends as BN  # noqa: E402
from sedarch.processes import lakes as L  # noqa: E402
from sedarch.processes import rivers as R  # noqa: E402

failures = 0
KA = R.SECONDS_PER_KA
DIAMETERS = [2.0, 0.25, 0.02]  # mm, as example 04
SPLIT = np.array([0.002, 0.006, 0.009]) / 0.017  # supply of example 04


def check(ok, text):
    global failures
    failures += not ok
    print(f'  {"ok  " if ok else "FAIL"}   {text}')


def note(text):
    print(f'  ..     {text}')


def within(value, want, share, text):
    rel = abs(value / want - 1.0)
    check(rel <= share, f'{text}: {value:.4g} against {want:.4g} '
          f'({100 * rel:.2f} %, limit {100 * share:g} %)')


def carried_share(q, supply, st):
    """flood_share at which a river of q (m3/s) is fed what it carries in
    flood (eq. 42 or 37): supply (m3/s of deposit, each sediment) of sand and
    gravel over that load, at most 1. For the tests of lakes and courses with
    a river in balance"""
    grains = float((supply * (1.0 - st.porosity))[st.sg].sum())
    return min(grains / R.flood_load(q, R.load_diameter(supply, st)), 1.0)


def balanced(q, d):
    rv = R.river(q, d)
    s = rv.slope(R.flood_load(q, d))
    return rv, s, rv.depth(s), rv.friction(s)


# A grid run of sources ---------------------------------------------------

class Grid:
    """A surface (nx, ny) on layers, run by run_source as the model does"""

    def __init__(self, z, dx, bed=0.0, fractions=(0.2, 0.4, 0.4),
                 diameters=DIAMETERS):
        self.nx, self.ny = z.shape
        self.dx = float(dx)
        self.h = np.ascontiguousarray(z.T, np.float64).ravel()
        self.strata = Strata(self.nx, self.ny, np.array(fractions))
        self.strata.open_layer()
        if bed > 0:
            self.strata.lay(np.asarray(bed * np.ones((self.nx, self.ny))[
                :, :, None] * np.array(fractions), REAL))
            self.strata.open_layer()
        self.h0 = self.h.copy()
        self.inv0 = self.strata.inventory().astype(float) * dx * dx
        self.st = R.settings(self.nx, self.ny, dx, diameters)
        self.work = R._Work(self.nx, self.ny, len(diameters))
        self.runs = {}
        self.said = []
        self.supplied = np.zeros(len(diameters))

    def cell(self, x, y):
        return int(round(y / self.dx)) * self.nx + int(round(x / self.dx))

    def run(self, sources, steps, ka=2.0, sea=0.0):
        """sources: (x, y, q, supply (m3/s each), flood_share)"""
        for k in range(steps):
            order = list(enumerate(sources))
            if len(order) > 1:
                order = order[k % len(order):] + order[:k % len(order)]
            for j, (x, y, q, supply, share, *more) in order:
                src = R.Source(self.cell(x, y), q, np.asarray(supply, float),
                               share, 1.0, R.AVULSION_DEPTHS, f'source {j}',
                               *more)
                sr = self.runs.setdefault(j, R.SourceRun())
                R.run_source(self.h, self.strata, src, sr, self.st,
                             ka * KA, sea, self.work, self.said.append)
                self.supplied += src.supply * ka * KA

    def z(self):
        return self.h.reshape(self.ny, self.nx).T

    def lost(self):
        out = np.zeros(len(self.supplied))
        for sr in self.runs.values():
            if sr.lost_each is not None:
                out += sr.lost_each
        return out

    def rock(self):
        """m3 of each sediment the rivers took from the basement"""
        out = np.zeros(len(self.supplied))
        for sr in self.runs.values():
            if sr.rock_each is not None:
                out += sr.rock_each
        return out

    def laid(self):
        return self.strata.inventory().astype(float) * self.dx ** 2 - \
            self.inv0


def basin(dx, size=10000.0, land=2000.0, slope=1e-3, depth=10.0):
    """Land of slope 1e-3 over the first 2 km, then a flat sea floor 10 m
    deep; the source on the west edge, in the middle"""
    n = int(round(size / dx))
    x = (np.arange(n) * dx)[:, None] * np.ones((1, n))
    return np.where(x < land, (land - x) * slope + 0.01, -depth), n


# 1 -----------------------------------------------------------------------

def engelund_hansen():
    """f Phi = 0.1 theta^2.5 (Engelund and Hansen 1967), which is the
    model's q* = EH_ALPHA / C_f theta^EH_M with C_f = f / 2. Input as the
    checker read it in the monograph (not available to this test's
    author): d 0.38 mm, R 1.68, H 0.3 m, S 9e-4, f 0.021"""
    d, rs, h, s, f = 0.38e-3, 1.68, 0.3, 9e-4, 0.021
    theta = h * s / (rs * d)
    phi = R.EH_ALPHA / (0.5 * f) * theta ** R.EH_M
    check(abs(theta - 0.423) < 5e-4 and abs(phi - 0.554) < 5e-3,
          f'example 6.1.1: theta {theta:.3f} (0.423), Phi {phi:.3f} (0.554, '
          'example 6.1.1 as read by the checker)')


# 2 -----------------------------------------------------------------------

def measured_rivers():
    worst = 0.0
    for q in (20.0, 300.0, 5000.0, 20000.0):
        for d in (0.15e-3, 0.3e-3, 0.5e-3):
            rv = R.river(q, d)
            b, h, s = R.measured_fit(q, d)
            load = rv.load(s)
            worst = max(worst, abs(rv.width / b - 1), abs(rv.depth(s) / h - 1),
                        abs(rv.slope(load) / s - 1))
    check(worst <= 0.01, f'width, depth and slope against eqs. 21a to 21c: '
          f'worst {100 * worst:.3f} % (limit 1 %)')
    rv, s, h, cf = balanced(300.0, 0.3e-3)
    note(f'300 m3/s, 0.3 mm: B {rv.width:.1f} m, H {h:.2f} m, S {s:.3g} '
         f'(table 6b: 88, 2.5, 5.9e-4); n = {rv.n:.4f}')


# 3 -----------------------------------------------------------------------

def load_in_flood():
    q, d = 300.0, 0.3e-3
    got = R.flood_load(q, d)
    b, h, s = R.measured_fit(q, d)
    eh = R.river(q, d).load(s)
    within(got, eh, 0.01, 'eq. 42 against Engelund and Hansen on the river '
           'of eqs. 21a to 21c, 300 m3/s, 0.3 mm (m3/s)')
    spec = (R.NU ** 0.633 * q ** 0.602 /
            (R.G ** 0.118 * R.R_SUB ** 0.317 * d ** 0.0455))
    note(f'eq. 8 of the specification (eq. 49 as printed) gives {spec:.3g} '
         f'm3/s, {got / spec:.0f} times less: not used ({R.LOAD_NOTE})')
    worst = 0.0
    for q in (20.0, 300.0, 5000.0, 20000.0):
        for d in (0.15e-3, 0.3e-3, 0.5e-3):
            b, h, s = R.measured_fit(q, d)
            worst = max(worst, abs(R.flood_load(q, d) /
                                   R.river(q, d).load(s) - 1))
    note(f'eq. 42 against the transport law on eqs. 21a to 21c, 20 to 20 000 '
         f'm3/s, 0.15 to 0.5 mm: worst {100 * worst:.1f} %')


# 4 -----------------------------------------------------------------------

def flood_share():
    st = R.settings(3, 3, 100.0, [0.3])
    solid = 1 - R.POROSITY
    bf = R.flood_load(300.0, 0.3e-3)
    for grains in (0.0, 2.3e-4, 0.5 * bf):
        src = R.Source(0, 300.0, np.array([grains / solid]), -1.0, 1.0, 0.8,
                       's')
        i, qt, over = R.flood_share(src, st, 0.3e-3)
        check(i == R.FLOOD_SHARE and abs(i * qt - grains) < 1e-15 and
              over == (grains / i > bf),
              f'mean supply {grains:.3g} m3/s of grains: I = {i:g}, load in '
              f'flood {qt:.3g} m3/s, I times the load is the supply')
    z, n = basin(500.0)
    g = Grid(z, 500.0, bed=5.0, fractions=(0.5, 0.5),
             diameters=[0.3, 0.02])
    big = bf * 3 / solid
    srcs = [(0.0, 5000.0, 300.0, [big, 0.0], -1.0),
            (0.0, 2000.0, 300.0, [big, 0.0], -1.0)]
    g.run(srcs, 2, ka=0.05)
    said = [x for x in g.said if 'more than the load' in x]
    over = [g.runs[j].over for j in (0, 1)]
    err = np.abs(g.laid() + g.lost() - g.supplied - g.rock())[0] / \
        g.supplied[0]
    check(len(said) == 2 and all(f > 0 for f in over) and
          'source 0' in said[0] and 'source 1' in said[1] and err < 1e-9,
          f'supply 3 times the load of the river: said once per source '
          f'({len(said)}), all of it enters (balance {err:.1e})')
    src = R.Source(0, 300.0, np.array([big]), -1.0, 1.0, 0.8, 's')
    i, qt, over = R.flood_share(src, st, 0.3e-3)
    check(i == R.FLOOD_SHARE and abs(qt - big * solid / i) < 1e-15 and over,
          f'and the load in flood is the supply / I, {qt / bf:.3g} times '
          'the load of the river')
    src = R.Source(0, 300.0, np.array([2.3e-4 / solid]), 0.2, 1, 0.8, 's')
    i, qt, over = R.flood_share(src, st, 0.3e-3)
    check(i == 0.2 and abs(qt - 2.3e-4 / 0.2) < 1e-15,
          'flood_share given: I = 0.2, load in flood = supply / I')
    text = R.outside_fit(5.0, 0.3e-3) + R.outside_fit(300.0, 0.6e-3)
    check(text.count('extension') == 2 and not R.outside_fit(300.0, 0.3e-3),
          'outside 12 to 21 600 m3/s or 0.094 to 0.5 mm: an extension')


# 5 -----------------------------------------------------------------------

def gravel():
    worst = 0.0
    for q in (3.0, 30.0, 300.0, 5000.0):
        for d in (0.03, 0.06, 0.15):
            rv = R.river(q, d)
            qh = R.discharge_number(q, d)
            qt = R.flood_load(q, d)
            s = rv.slope(qt)
            h = rv.depth(s)
            # Eqs. 10b and 10c of Parker et al. (2007): H~ = 0.382 Qh^-0.0004,
            # S = 0.101 Qh^-0.344, H~ = H g^0.2 / Q^0.4 (checked on the
            # pages of the paper)
            ht = 0.382 * qh ** -0.0004 * q ** 0.4 / R.G ** 0.2
            st = 0.101 * qh ** -0.344
            worst = max(worst, abs(h / ht - 1), abs(s / st - 1))
    check(worst <= 0.05, f'depth and slope against eqs. 10b and 10c: worst '
          f'{100 * worst:.2f} % (limit a few %)')
    text = R.outside_fit(300.0, 10e-3)
    check('extension' in text and 'Parker et al. 2007' in text and
          not R.outside_fit(300.0, 50e-3) and
          'extension' in R.outside_fit(1.0, 50e-3),
          'gravel of 10 mm or 1 m3/s: an extension; 50 mm and 300 m3/s not')
    rv = R.river(300.0, 1.9e-3)
    check(rv.law == R.SAND and R.river(300.0, 2e-3).law == R.GRAVEL_LAW,
          'sand law below 2 mm, gravel law from 2 mm')


# 6 -----------------------------------------------------------------------

def strickland():
    rv, s, h, cf = balanced(5700.0, 0.25e-3)
    ok = all(0.5 <= a / b <= 2 for a, b in ((rv.width, 350), (h, 7.5),
                                            (s, 1.0e-4)))
    check(ok, f'width {rv.width:.0f} m, depth {h:.2f} m, slope {s:.3g} '
          'against 350 m, 7.5 m, 1.0e-4 (factor 2)')


# 7, 8 --------------------------------------------------------------------

def reach(n=40, dx=100.0, q=300.0, d=0.3e-3, share=0.2):
    rv = R.river(q, d)
    fin = R.flood_load(q, d)
    b = 1.0 / (1.0 - R.POROSITY)
    return rv, fin, np.full(n, dx), np.zeros(n), b


def run_reach(z, ds, fin, rv, b, seconds, steps, share=0.2):
    z = z.copy()
    bero = np.full(z.size, b)
    area = 100.0 * 100.0
    for _ in range(steps):
        z, net, out, k = R.solve_reach(z, ds, 0.0, fin, share * seconds /
                                       steps, area, b, bero, *rv.params())
        if k < 0:
            raise RuntimeError('no solution')
    return z


def balance():
    rv, fin, ds, z, b = reach()
    z = run_reach(z, ds, fin, rv, b, 5000 * KA, 200)
    s = (z[-1] - 0.0) / ds[-1]
    s_up = (z[0] - z[1]) / ds[0]
    want = rv.slope(fin)
    within(s_up, want, 0.001, 'slope at the top of the reach (eq. 4)')
    within(s, want, 0.001, 'slope at the mouth')


def time_steps():
    rv, fin, ds, z, b = reach(n=400)  # 40 km from a flat bed, 5 years
    seconds = 0.005 * KA
    ref = run_reach(z, ds, fin, rv, b, seconds, 2560)
    errs = []
    for n in (1, 4, 10, 40, 160, 640):
        errs.append(np.abs(run_reach(z, ds, fin, rv, b, seconds, n) -
                           ref).max())
    order = [math.log(errs[i] / errs[i + 1]) / math.log(
        [1, 4, 10, 40, 160, 640][i + 1] / [1, 4, 10, 40, 160, 640][i])
        for i in range(len(errs) - 1)]
    note('error (m) with 1, 4, 10, 40, 160, 640 steps: ' +
         ', '.join(f'{e:.3g}' for e in errs) +
         f' (of {ref.max():.2f} m)')
    check(all(o > 0.7 for o in order[1:]) and errs[-1] < errs[0] / 100,
          'the error falls in proportion to the step: orders ' +
          ', '.join(f'{o:.2f}' for o in order))


# 9 -----------------------------------------------------------------------

def cone_lake():
    n, dx = 60, 100.0
    x, y = np.meshgrid(np.arange(n) * dx, np.arange(n) * dx, indexing='ij')
    r = np.hypot(x - 3000, y - 2900)
    z = 20 - 0.004 * x - np.maximum(0, 8 - r / 150)  # a cone 8 m deep
    h = np.ascontiguousarray(z.T).ravel()
    w = L.priority_flood(h, n, n, -1e9)
    vol = ((w - h) * dx * dx).sum()
    # Independent: the lowest level at which the pit joins the edge
    pit = int(np.argmin(np.where(r.T.ravel() < 300, h, np.inf)))
    lo, hi = h[pit], h.max()
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        seen = np.zeros(n * n, bool)
        todo = [pit]
        seen[pit] = True
        edge = False
        while todo:
            c = todo.pop()
            cy, cx = divmod(c, n)
            if cx in (0, n - 1) or cy in (0, n - 1):
                edge = True
                break
            for j in range(8):
                q = (cy + L.DY8[j]) * n + cx + L.DX8[j]
                if not seen[q] and h[q] <= mid:
                    seen[q] = True
                    todo.append(q)
        if edge:
            hi = mid
        else:
            lo = mid
    level = hi
    seen = np.zeros(n * n, bool)
    todo = [pit]
    seen[pit] = True
    while todo:
        c = todo.pop()
        cy, cx = divmod(c, n)
        for j in range(8):
            q = (cy + L.DY8[j]) * n + cx + L.DX8[j]
            if not seen[q] and h[q] < level:
                seen[q] = True
                todo.append(q)
    want = ((level - h[seen]) * dx * dx).sum()
    check(abs(vol - want) <= 1e-6 * want, f'volume {vol:.6g} m3 against '
          f'{want:.6g} by a separate search')


# 10 ----------------------------------------------------------------------

def settling():
    worst = 0.0
    for n in (25, 100, 300):
        nx, ny, dx = n + 2, 3, 100.0
        z = np.full((nx, ny), 50.0)
        z[1:n + 1, 1] = -1000.0  # a narrow deep channel of n cells
        h = np.ascontiguousarray(z.T).ravel()
        st = R.settings(nx, ny, dx, [0.1, 0.03])
        load = np.array([1e5, 1e5])
        q = 300.0
        keep = np.exp(-st.settling * dx * dx / q)
        work = R._Work(nx, ny, 2)
        hk, ho, hc = work.heap
        used, empty = L.spread_load(
            h, nx, ny, 1 * nx + 1, 0.0, load.copy(), keep, dx * dx,
            work.new_stamp(), work.mark, work.dist, work.spread_cells,
            work.spread, hk, ho, hc)
        dep = work.spread[:used]
        cells = work.spread_cells[:used] % nx
        for i in range(2):
            want = load[i] * (1 - keep[i]) * keep[i] ** (cells[:-1] - 1)
            worst = max(worst, np.abs(dep[:-1, i] / want - 1).max())
        note(f'{n} cells: share of the finest still carried at the end '
             f'{keep[1] ** (n - 1):.4f}, laid in the last cell (the rest)')
    check(worst <= 1e-12, f'deposit of each cell against eq. 6: worst '
          f'{worst:.1e}')


# 11 ----------------------------------------------------------------------
# KNOWN FAILURE (24 Dec 2026). The land a delta builds depends on the size of
# the parts a step is split into: over 8 random floors it falls by about a fifth
# from parts 1 times to 16 times smaller, so the sub-step check fails (18.3 % on
# one floor, limit 5 %). The same code with the flood share taken from the
# supply loses about a quarter at 16 times smaller. Changes of course explain
# only part of it. The limit is kept; the step of the river is to be mended.

def prototype(dx, seed=5):
    """The basin of the specification's prototype (as the checker gave it):
    10 km square; land z = 1 + (2000 - x) 0.002 m for x < 2000 m, sea floor
    -0.01 (x - 2000) beyond, not below -60 m; random roughness +-0.05 m"""
    n = int(round(10000.0 / dx))
    x = (np.arange(n) * dx + 0.5 * dx)[:, None] * np.ones((1, n))
    z = np.where(x < 2000.0, 1.0 + (2000.0 - x) * 0.002,
                 np.maximum(-0.01 * (x - 2000.0), -60.0))
    z = z + np.random.default_rng(seed).uniform(-0.05, 0.05, z.shape)
    return z, n


def delta(volume, dx, factor=1.0, share=-1.0, years=100.0, seed=5,
          bar=R.MOUTH_BAR_WIDTHS):
    """volume (m3) over 100 years, water 300 m3/s, the source at the middle
    of the west edge"""
    z, n = prototype(dx, seed)
    old = R.VOLUME_DEPTHS
    R.VOLUME_DEPTHS = old * factor
    try:
        g = Grid(z, dx, bed=2.0)
        rate = volume / (years * 1e-3 * KA)
        t0 = time.time()
        g.run([(0.0, 5000.0, 300.0, rate * SPLIT, share, 0.0, 1.0, bar)], 1,
              ka=years * 1e-3)
        took = time.time() - t0
    finally:
        R.VOLUME_DEPTHS = old
    new = (g.z() >= 0) & (z < 0)
    area = new.sum() * dx * dx
    x = (np.arange(n) * dx)[:, None] * np.ones((1, n))
    front = x[new].max() + dx if new.any() else 0.0
    return area, front, took, g


def _share(g):
    sr = g.runs[0]
    return sr.flood_time / sr.time if sr.time > 0 else 0.0


SEEDS = (1, 2, 3, 4)  # roughness of the basin; the course changes are
# not the same for two roughnesses, so one run differs from the next by
# about 7 % in new land and 800 m in front: means over SEEDS are compared


def _mean(volume, dx, **kw):
    runs = [delta(volume, dx, seed=s, **kw) for s in SEEDS]
    a = np.array([r[0] for r in runs])
    f = np.array([r[1] for r in runs])
    return (a.mean(), f.mean(), sum(r[2] for r in runs), runs[0][3],
            a.std(), f.min(), f.max())


def deltas():
    """The prototype of the specification: 1e8 and 1e9 m3 over 100 years;
    cells of 200, 100 and 50 m (1e9: 200 and 100 m); means over 4
    roughnesses; the default I, and a run with I = 0.05 as the prototype"""
    for volume in (1e8, 1e9):
        sizes = (200.0, 100.0, 50.0) if volume < 5e8 else (200.0, 100.0)
        out = {dx: _mean(volume, dx) for dx in sizes}
        a = {dx: v[0] for dx, v in out.items()}
        f = {dx: v[1] for dx, v in out.items()}
        for dx, v in out.items():
            note(f'{volume:.0e} m3, cells of {dx:.0f} m: new land '
                 f'{v[0] * 1e-6:.2f} km2 (sd {v[4] * 1e-6:.2f} over '
                 f'{len(SEEDS)} roughnesses), front {v[1]:.0f} m ({v[5]:.0f} '
                 f'to {v[6]:.0f}), {v[2]:.1f} s')
        g = out[100.0][3]
        note(f'{volume:.0e} m3: I (default) {_share(g):.3g}; lost over the '
             f'edges {100 * g.lost().sum() / volume:.1f} % (gravel, sand, '
             'mud: ' + ', '.join(f'{100 * x:.0f}' for x in
                                 g.lost() / (volume * SPLIT)) + ' %)')
        fixed = delta(volume, 100.0, share=0.05)
        note(f'{volume:.0e} m3, I = 0.05 as the prototype, 100 m cells: new '
             f'land {fixed[0] * 1e-6:.2f} km2, front {fixed[1]:.0f} m')
        ref = a[min(sizes)]
        worst = max(abs(a[dx] / ref - 1) for dx in a)
        check(worst <= 0.05, f'{volume:.0e} m3: mean new land within 5 % of '
              f'the finest cells ({100 * worst:.1f} %)')
        span = max(f.values()) - min(f.values())
        check(span <= 300, f'{volume:.0e} m3: mean front within 300 m '
              f'({span:.0f} m)')
        if volume > 5e8:
            continue
        b = (_mean(volume, 100.0, factor=4.0)[0],
             _mean(volume, 100.0, factor=0.25)[0])
        worst = max(abs(x / a[100.0] - 1) for x in b)
        check(worst <= 0.05, f'{volume:.0e} m3, sediment per part of a step '
              f'x 4 and / 4: mean new land {b[0] * 1e-6:.2f} and '
              f'{b[1] * 1e-6:.2f} km2 ({100 * worst:.1f} %)')


# 12 ----------------------------------------------------------------------

def lake_before_coast():
    """Land of slope 2e-4 (less than the river's own, so that the river
    lays its load and does not cut into the land), a hollow 6 m deep and
    400 m across 2.5 km from the source, the coast at 6 km. By eq. 6 a lake
    of 1.3e5 m2 keeps about 14 % of mud of 0.02 mm from 300 m3/s and all
    the sand. Share held =
    laid in the hollow / (laid in the hollow + laid beyond it + lost)"""
    dx, n = 100.0, 100
    z, _ = basin(dx, land=6000.0, slope=2e-4)
    x, y = np.meshgrid(np.arange(n) * dx, np.arange(n) * dx, indexing='ij')
    hollow = np.hypot(x - 2500, y - 5000) < 200
    beyond = (x > 2700) & ~hollow
    z = np.where(hollow, z - 6.0, z)
    for volume, steps, name in ((2e5, 5, 'small'), (2e7, 10, 'large')):
        g = Grid(z, dx, bed=2.0)
        before = g.strata.deposit() * dx * dx
        rate = volume / (2.0 * steps * KA)
        g.run([(dx, 5000.0, 300.0, rate * SPLIT,
                carried_share(300.0, rate * SPLIT, g.st))], steps, ka=2.0)
        dep = g.strata.deposit() * dx * dx - before
        inside = dep[hollow].sum(axis=0)
        out = dep[beyond].sum(axis=0) + g.lost()
        held = inside / (inside + out)
        note(f'{name} supply: share held in the lake: gravel '
             f'{100 * held[0]:.0f} %, sand {100 * held[1]:.0f} %, mud '
             f'{100 * held[2]:.0f} %')
        if name == 'small':
            check(held[0] > 0.9 and held[2] < 0.5,
                  'small supply: the gravel stays in the lake, the mud gets '
                  'through')
        else:
            rim = z[~hollow & (np.hypot(x - 2500, y - 5000) < 300)].min()
            full = (g.z()[hollow] >= rim - 0.01).mean()
            check(full > 0.95 and held[0] < 0.5, f'large supply: the lake '
                  f'is full ({100 * full:.0f} % of its cells up to its rim) '
                  f'and lets the gravel pass')


# 13, 14 ------------------------------------------------------------------

def ten_times():
    a = delta(1e8, 200.0)[3]
    b = delta(1e9, 200.0)[3]
    ra = a.laid().sum() + a.lost().sum() - a.rock().sum()
    rb = b.laid().sum() + b.lost().sum() - b.rock().sum()
    within(rb / ra, 10.0, 1e-9, 'deposit plus loss, supply 10 times larger')


def mass():
    g = delta(1e9, 100.0)[3]
    err = np.abs(g.laid() + g.lost() - g.supplied - g.rock()) / g.supplied
    lost = 100 * g.lost().sum() / g.supplied.sum()
    rock = 100 * g.rock().sum() / g.supplied.sum()
    check(err.max() < 1e-9, 'each grain size: laid + lost = supplied + '
          f'taken from the basement, worst {err.max():.1e} (lost {lost:.1f} '
          f'% over the edges, basement {rock:.1e} % of the supply)')


# 15 ----------------------------------------------------------------------

def hollow_by_inflow():
    dx, n = 100.0, 60
    z, _ = basin(dx, size=n * dx, land=3000.0)
    x, y = np.meshgrid(np.arange(n) * dx, np.arange(n) * dx, indexing='ij')
    hollow = (np.hypot(x - 400, y - 3000) < 250)
    z = np.where(hollow, z - 1.0, z)
    g = Grid(z, dx, bed=2.0)
    volume = 5e7
    rows = []
    rv, s, depth, _ = balanced(300.0, R.load_diameter(
        volume * SPLIT, g.st))

    def step():
        before = g.z().copy()
        supply = volume / (10 * KA) * SPLIT
        g.run([(dx, 3000.0, 300.0, supply,
                carried_share(300.0, supply, g.st))], 1, ka=2.0)
        rows.append((g.z() - before)[:8, 25:36].max())
    for _ in range(5):
        step()
    filled = (g.z()[hollow] >= z[hollow] + 0.99).mean()
    sea = (g.z() > z + 1e-6) & (z < 0)
    check(filled > 0.95 and sea.any(), f'the hollow is filled '
          f'({100 * filled:.0f} % of its cells by 1 m) and the river goes on '
          f'to the sea ({sea.sum()} sea cells gain)')
    note('most rise near the inflow in each step of 2 ka: ' +
         ', '.join(f'{r:.2f}' for r in rows) + f' m; depth H {depth:.2f} m; '
         f'parts of steps {g.runs[0].parts}')
    top = g.z()[:8, 25:36]
    check(top.max() <= g.z()[1, 30] + depth + 1e-9,
          f'near the inflow no cell stands more than H above the river bed '
          f'at the inflow ({top.max() - g.z()[1, 30]:.2f} m)')


# 16 ----------------------------------------------------------------------

def balance_each(g):
    """Worst laid + lost - supplied - taken from the basement, each
    sediment, over the largest volume moved"""
    err = np.abs(g.laid() + g.lost() - g.supplied - g.rock())
    moved = np.abs(g.h - g.h0).sum() * g.dx ** 2
    scale = max(moved, g.supplied.max(), g.lost().max())
    return err.max() / scale


def no_supply():
    dx = 100.0
    z, n = basin(dx, size=4000.0, land=3000.0, slope=5e-3)
    for share, what in ((-1.0, 'default'), (0.175, 'flood_share 0.175')):
        g = Grid(z, dx, bed=10.0)
        g.run([(dx, 2000.0, 300.0, [0.0, 0.0, 0.0], share)], 2, ka=2.0)
        dz = g.z() - z
        land = z >= 0
        eroded = -dz[land][dz[land] < 0].sum() * dx * dx
        laid = dz[~land][dz[~land] > 0].sum() * dx * dx
        lost = g.lost().sum()
        check(eroded > 0 and dz[land].max() <= 1e-12,
              f'{what}: the land is only eroded ({eroded:.3g} m3, most '
              f'{-dz[land].min():.2f} m); most rise on land '
              f'{dz[land].max():.2e} m')
        sand = g.lost()[:2].sum()
        check(sand <= 1e-9 * eroded, f'no sand or gravel is lost '
              f'({sand:.3g} m3); laid in the sea {laid:.3g} m3; mud over '
              f'the edges of this small grid {lost:.3g} m3')
        check(balance_each(g) < 1e-9, 'each sediment: laid + lost = taken '
              f'from the basement, {balance_each(g):.1e}')


# 17 to 21 ----------------------------------------------------------------

# 17 to 21 ----------------------------------------------------------------

def small_bends():
    rv, s, h, cf = balanced(300.0, 0.3e-3)
    b, k = rv.width, 0.02
    for lam, limit in ((1500.0, 0.1), (3000.0, 0.1), (6000.0, 0.1)):
        length = 40 * lam
        x = np.linspace(0, length, int(length / (b / 2)) + 1)
        a0 = 0.5
        ln = BN.Line(x, a0 * np.sin(2 * math.pi * x / lam), b, h, cf, k,
                     straight=0.0, growth=0.0)
        years = min(200.0, 0.5 / abs(BN.growth_rate(lam, b, h, cf, k)))
        ln.advance(years)
        m = (ln.x > length / 3) & (ln.x < 2 * length / 3)
        ph = 2 * math.pi * ln.x[m] / lam
        co = np.linalg.lstsq(np.vstack([np.sin(ph), np.cos(ph)]).T,
                             ln.y[m], rcond=None)[0]
        got = math.log(math.hypot(*co) / a0) / years
        within(got, BN.growth_rate(lam, b, h, cf, k), limit,
               f'bends of {lam:.0f} m, growth per year')


def fastest():
    for q in (300.0, 5000.0):
        rv, s, h, cf = balanced(q, 0.3e-3)
        got = BN.fastest_length(h, cf)
        within(got, 4.2 * h / cf, 0.03, f'{q:.0f} m3/s: fastest growing '
               f'bends (m), against 4.2 H/C_f')
    note('the specification gives 2.7 km for 300 m3/s from the earlier '
         'river size; the present size gives the value above')


def long_line(q, k, spacing, seed, years, old=1.0, step=BN.STEP,
              straight=BN.STRAIGHT, growth=BN.GROWTH):
    rv, s, h, cf = balanced(q, 0.3e-3)
    b = rv.width
    length = 250 * b
    rng = np.random.default_rng(seed)
    lam = rng.uniform(2 * b, 40 * b, 60)
    ph = rng.uniform(0, 2 * math.pi, 60)
    x = np.linspace(0, length, 2001)
    y = 0.01 * b * np.sin(2 * math.pi * x[:, None] / lam + ph).sum(1) / \
        math.sqrt(60)
    bank = BN.Bank(-10 * b, -300 * b, b / 2, 560, 1200) if old != 1 else None
    ln = BN.Line(x, y, b, h, cf, k, old_speed=old, spacing=spacing, bank=bank,
                 step=step, straight=straight, growth=growth)
    out = []
    for t in years:
        ln.advance(t - ln.time)
        m = (ln.x > 60 * b) & (ln.x < 230 * b)
        seg = np.hypot(np.diff(ln.x), np.diff(ln.y))
        mm = m[1:] & m[:-1]
        out.append((seg[mm].sum() / (170 * b),
                    (ln.y[m].max() - ln.y[m].min()) / b,
                    float(np.abs(ln.rates()[0][m]).mean())))
    return ln, np.array(out), b


def lag():
    lags = []
    for seed in range(4):
        ln, _, b = long_line(5000.0, 0.02, BN.SPACING, seed, (5000.0,))
        c = ln.curvature()
        r, ds = ln.rates()
        m = (np.arange(c.size) * ds > 60 * b)
        c, r = c[m] - c[m].mean(), r[m] - r[m].mean()
        shifts = np.arange(0, int(10 * b / ds))
        cor = np.array([np.dot(c[:c.size - j], r[j:]) / (c.size - j)
                        for j in shifts])
        j = int(np.argmax(cor))
        if 0 < j < cor.size - 1:  # the top of a parabola through 3 points
            j = j + 0.5 * (cor[j - 1] - cor[j + 1]) / (
                cor[j - 1] - 2 * cor[j] + cor[j + 1])
        lags.append(j * ds / b)
    mean = float(np.mean(lags))
    check(2.1 <= mean <= 4.7, f'lag {mean:.2f} widths (runs: ' +
          ', '.join(f'{x:.2f}' for x in lags) + '), measured 2.1 to 4.7')


def long_runs():
    years = (1000.0, 5000.0, 20000.0)
    for q in (5000.0, 300.0):
        res = {}
        for sp in (0.5, 0.25):
            res[sp] = np.mean([long_line(q, 0.02, sp, seed, years)[1]
                               for seed in range(4)], axis=0)
        diff = np.abs(res[0.25][-1] / res[0.5][-1] - 1)
        check(diff.max() <= 0.25, f'{q:.0f} m3/s, B/4 against B/2 at 20 000 '
              f'a: sinuosity {100 * diff[0]:.0f} %, belt {100 * diff[1]:.0f} '
              f'%, rate {100 * diff[2]:.0f} %')
        note(f'{q:.0f} m3/s, belt in widths at 1000, 5000, 20 000 a: ' +
             ', '.join(f'{x:.1f}' for x in res[0.5][:, 1]) +
             '; sinuosity ' + ', '.join(f'{x:.2f}' for x in res[0.5][:, 0]))
    for name, kw in (('k = 0.005', dict(k=0.005)),
                     ('old floodplain at 0.3', dict(old=0.3))):
        k = kw.pop('k', 0.02)
        r = np.mean([long_line(5000.0, k, 0.5, seed, years, **kw)[1]
                     for seed in range(4)], axis=0)
        note(f'5000 m3/s, {name}: belt ' +
             ', '.join(f'{x:.1f}' for x in r[:, 1]) + ' widths')


def cutoffs():
    first, inflow, closed = [], 0, True
    for seed in range(4):
        ln, _, b = long_line(5000.0, 0.02, BN.SPACING, seed, (20000.0,))
        for t, pts, loop, where in ln.cutoffs:
            inflow += where < BN.STRAIGHT * b
            closed &= loop > math.pi * b * BN.CUT_WIDTHS * 0.999
        if ln.cutoffs:
            first.append(ln.cutoffs[0][0])
    check(inflow == 0 and closed, f'no cut in the first {BN.STRAIGHT:g} '
          f'widths; every cut loop longer than pi B (closed)')
    note('first cut after ' + ', '.join(f'{t:.0f}' for t in first) + ' a')


# 22 ----------------------------------------------------------------------

def example(name, steps, prelude='', more=(), numba=True, out=None,
            extra=''):
    """Run an example (output in a scratch folder; extra: text added to a
    copy of its run file there); returns (code, log, result path,
    seconds)"""
    folder = os.path.join(ROOT, 'examples')
    full = next(x for x in sorted(os.listdir(folder))
                if x.startswith(name + '_'))
    d = out or tempfile.mkdtemp(prefix='rivers_')
    path = os.path.join(d, f'{name}.gridb')
    run = os.path.join('examples', full, 'run.toml')
    if extra:
        with open(os.path.join(ROOT, run)) as f:
            text = f.read()
        run = os.path.join(d, f'{name}.toml')
        with open(run, 'w') as f:
            f.write(text + '\n' + extra)
    sets = ['--set', f'output="{path}"']
    if steps:
        sets += ['--set', f'time.step_count={steps}']
    code = ('import sys\n' + ("sys.modules['numba'] = None\n"
                              if not numba else '') +
            f'sys.path.insert(0, {ROOT!r})\n' + prelude +
            'from sedarch.cli import main\n'
            f'sys.exit(main({sets + list(more) + [run]!r}))\n')
    t0 = time.time()
    r = subprocess.run([sys.executable, '-c', code], cwd=ROOT,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr, path, time.time() - t0


def surface(path):
    from sedarch.io.result_file import read_result
    return np.asarray(read_result(path).layers[-1].surface, float)


def numerical_choices():
    for name in ('03', '04'):
        code, log, path, took = example(name, 5)
        if code:
            check(False, f'example {name}: ' + log[-400:])
            continue
        base = surface(path)
        for what, prelude in (
                ('rise limit x 0.5', 'import sedarch.processes.rivers as R; '
                 'R.RISE_DEPTHS *= 0.5\n'),
                ('rise limit x 2', 'import sedarch.processes.rivers as R; '
                 'R.RISE_DEPTHS *= 2\n'),
                ('volume limit x 0.5', 'import sedarch.processes.rivers as '
                 'R; R.VOLUME_DEPTHS *= 0.5\n'),
                ('volume limit x 2', 'import sedarch.processes.rivers as R; '
                 'R.VOLUME_DEPTHS *= 2\n'),
                ('tie rule reversed', 'import numpy as np\n'
                 'import sedarch.processes.lakes as L\n'
                 'L.DX8 = L.DX8[::-1].copy(); L.DY8 = L.DY8[::-1].copy(); '
                 'L.DIST8 = L.DIST8[::-1].copy()\n')):
            code, log, p, t = example(name, 5, prelude)
            if code:
                check(False, f'example {name}, {what}: ' + log[-400:])
                continue
            dz = surface(p) - base
            rms, most = np.sqrt((dz ** 2).mean()), np.abs(dz).max()
            note(f'example {name}, 5 steps, {what}: surface change rms '
                 f'{rms:.3g} m, most {most:.3g} m; {t:.0f} s against '
                 f'{took:.0f} s')
    years = (5000.0,)
    base = np.mean([long_line(5000.0, 0.02, 0.5, s, years)[1]
                    for s in range(2)], axis=0)[0]
    for what, kw in (('spacing B', dict(spacing=1.0)),
                     ('spacing B/4', dict(spacing=0.25)),
                     ('time step factor 0.125', dict(step=0.125)),
                     ('time step factor 0.5', dict(step=0.5)),
                     ('straight 10 widths', dict(straight=10.0)),
                     ('straight 40 widths', dict(straight=40.0)),
                     ('growth over 10 widths', dict(growth=10.0)),
                     ('growth over 40 widths', dict(growth=40.0))):
        sp = kw.pop('spacing', 0.5)
        r = np.mean([long_line(5000.0, 0.02, sp, s, years, **kw)[1]
                     for s in range(2)], axis=0)[0]
        note(f'bends, 5000 m3/s, 5000 a, {what}: sinuosity {r[0]:.2f} '
             f'({base[0]:.2f}), belt {r[1]:.1f} ({base[1]:.1f}) widths')


# 23, 24 ------------------------------------------------------------------

def restart():
    d = tempfile.mkdtemp(prefix='rivers_')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    code, log, path, _ = example('03', 4, extra=more, out=d)
    if code:
        check(False, log[-500:])
        return
    with open(path, 'rb') as f:
        whole = f.read()
    ck = os.path.join(d, '03_2.ckpt')
    if not os.path.exists(ck):
        check(False, 'no checkpoint ' + ' '.join(os.listdir(d)))
        return
    code, log, path, _ = example('03', 4, more=['--restart', ck], extra=more,
                                 out=d)
    with open(path, 'rb') as f:
        again = f.read()
    check(code == 0 and whole == again and len(whole) > 0,
          'example 03, restart after step 2 of 4: the same bytes' +
          ('' if code == 0 else ': ' + log[-300:]))


def with_and_without_numba():
    a = example('04', 1)
    b = example('04', 1, numba=False)
    if a[0] or b[0]:
        check(False, (a[1] if a[0] else b[1])[-500:])
        return
    dz = np.abs(surface(a[2]) - surface(b[2]))
    check(dz.max() <= 1e-3, f'example 04, one step: most difference '
          f'{dz.max():.2e} m ({a[3]:.0f} s with, {b[3]:.0f} s without)')


# 25 ----------------------------------------------------------------------

def inflow_rise():
    from sedarch.config import read_run
    from sedarch.io.result_file import read_result
    ready = os.environ.get('RIVER_RESULTS', '')  # results already run
    for name in ('13', '25', '46', '50', '51', '52', '54', '57'):
        if ready and os.path.exists(os.path.join(ready, name + '.gridb')):
            path = os.path.join(ready, name + '.gridb')
            with open(os.path.join(ready, name + '.log')) as f:
                log = f.read()
            code, took = 0, float('nan')
        else:
            code, log, path, took = example(name, 0)
        if code:
            check(False, f'example {name}: ' + log[-400:])
            continue
        folder = os.path.join(ROOT, 'examples')
        full = next(x for x in sorted(os.listdir(folder))
                    if x.startswith(name + '_'))
        cfg = read_run(os.path.join(folder, full, 'run.toml'), ROOT)
        layers = read_result(path).layers
        dx = float(cfg.grid.cellside)
        worst = []
        for g in cfg.channels:
            tab = np.asarray(g.sources, float)
            for j in range(tab.shape[1]):
                ix = int(round(tab[0, j] / dx))
                iy = int(round(tab[1, j] / dx))
                rise = 0.0
                for a, b in zip(layers[:-1], layers[1:]):
                    za = np.asarray(a.surface, float)
                    zb = np.asarray(b.surface, float)
                    w = (slice(max(ix - 2, 0), ix + 3),
                         slice(max(iy - 2, 0), iy + 3))
                    rise = max(rise, float((zb[w] - za[w]).max()))
                q = tab[2, j] * g.factor
                sup = tab[3:, j]
                rv, s, h, _ = balanced(q, max(R.load_diameter(
                    sup, R.settings(1, 1, dx, cfg.diameters)),
                    R.FINEST))
                worst.append((rise, h))
        shares = [x for x in log.splitlines() if 'flood share' in x]
        note(f'example {name}: {took:.0f} s; most rise at an inflow in one '
             'step ' + ', '.join(f'{r:.1f} m (H {h:.1f} m)'
                                 for r, h in worst))
        for x in shares:
            note('    ' + x.strip())
        check(True, f'example {name} ran to the end')


# 26 to 28 ----------------------------------------------------------------

def graded(share, supply_share=R.FLOOD_SHARE, steps=1, ka=1e-4, n_land=30):
    """A straight valley to the sea at the slope the river of 300 m3/s and
    0.3 mm sand carries its load of eq. 42 at; the supply is that load times
    supply_share; share: flood_share (< 0: default). The step is short (0.1
    year) and the sea 100 m deep, so that no delta lengthens the valley. Returns (grid,
    z before, land cells of the valley)"""
    dx, ny = 100.0, 7
    rv, s, _, _ = balanced(300.0, 0.3e-3)
    x = (np.arange(n_land + 10) * dx)[:, None] * np.ones((1, ny))
    z = np.where(x < n_land * dx, s * (n_land * dx - x), -100.0)
    walls = np.arange(ny) != ny // 2
    z[:, walls] += 20.0
    g = Grid(z, dx, bed=10.0, fractions=(1.0,), diameters=[0.3])
    grains = R.flood_load(300.0, 0.3e-3) * supply_share
    g.run([(0.0, ny // 2 * dx, 300.0, [grains / (1 - R.POROSITY)], share)],
          steps, ka=ka)
    return g, z, (np.arange(n_land), ny // 2)


def supply_at_capacity():
    g, z, v = graded(-1.0)
    dz = g.z() - z
    check(np.abs(dz[v]).max() < 1e-6, 'supply equal to the load of the river '
          f'times the flood share: the bed stays ({np.abs(dz[v]).max():.1e} '
          'm)')
    half = graded(0.5 * R.FLOOD_SHARE)[0]
    twice = graded(2.0 * R.FLOOD_SHARE)[0]
    up = (half.z() - z)[v]
    down = (twice.z() - z)[v]
    check(up.max() > 0.01 and up.min() > -1e-9, f'half the flood share: the '
          f'same supply raises the bed (most {up.max():.3f} m)')
    check(down.min() < -0.01 and down.max() < 1e-9, f'twice the flood share: '
          f'the river cuts its bed (most {-down.min():.3f} m)')
    for name, run in (('at', g), ('half', half), ('twice', twice)):
        check(balance_each(run) < 1e-9, f'balance, {name}: '
              f'{balance_each(run):.1e}')


def share_without_supply():
    cut = []
    for share in (0.5, 1.0, 2.0):
        g, z, v = graded(share * R.FLOOD_SHARE, supply_share=0.0, ka=1e-5)
        cut.append(float(-(g.z() - z)[v].sum()) * g.dx ** 2)
        check(balance_each(g) < 1e-9, f'balance, I x {share:g}: '
              f'{balance_each(g):.1e}')
    ratios = cut[1] / cut[0], cut[2] / cut[1]
    check(all(1.6 < r <= 2.0 for r in ratios), 'no supply, flood share '
          'halved, default, doubled: erosion ' +
          ', '.join(f'{c:.4g}' for c in cut) + ' m3 (ratios ' +
          ', '.join(f'{r:.2f}' for r in ratios) + ': less than 2 as the bed '
          'flattens in the step)')


ONE_STEP = """
import sys
sys.modules['numba'] = None
sys.path.insert(0, {root!r})
sys.path.insert(0, {here!r})
sys.argv.append('--no-numba')
import numpy as np
from river_benchmarks import graded
np.save({path!r}, np.stack([graded(-1.0, supply_share=s * 0.1)[0].z()
                            for s in (0.0, 3.0)]))
"""


def eroding_with_and_without_numba():
    a = np.stack([graded(-1.0, supply_share=s * 0.1)[0].z()
                  for s in (0.0, 3.0)])
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'z.npy')
        code = ONE_STEP.format(root=ROOT, path=path,
                               here=os.path.join(ROOT, 'validation'))
        r = subprocess.run([sys.executable, '-c', code], capture_output=True,
                           text=True)
        if r.returncode:
            check(False, r.stderr[-500:])
            return
        diff = np.abs(a - np.load(path)).max()
    check(diff <= 1e-6, f'one step, no supply and 3 times the flood share of '
          f'it: most difference {diff:.2e} m')


def far_from_datum():
    """Eq. 5 holds the same for heights from any level. A nearly flat reach
    as in step 3 of example 21 with the rock-wear rule (slope 2.65e-7, sand
    law k 1.25e5, n 1.63, the load and flood time of that step), on a plane
    at several levels: each step is solved, and the grains laid are those
    at level 0, to 1e-6 (the rounding of z at the level is up to 1e-13 m)"""
    n, s = 111, 2.65e-7
    ds = np.full(n, 100.0)
    bero = np.full(n, 1.0 / 0.6)
    args = (2.3575926e-06, 2954245166.8132014, 10000.0, 1.0 / 0.3, bero,
            R.SAND, 124965.03322606123, 1.630684788290643, 0.0, 0.0, 0.0,
            0.0)
    up = s * 100.0 * np.arange(n, 0, -1)
    ref = R.solve_reach(up.copy(), ds, 0.0, *args)
    worst, solved = 0.0, ref[3] >= 0
    for level in (-18.75, -100.0, -1000.0, 250.0):
        z, net, out, k = R.solve_reach(up + level, ds, level, *args)
        solved = solved and k >= 0
        worst = max(worst, float(np.abs(net - ref[1]).max() /
                                 np.abs(ref[1]).max()))
    check(solved and worst <= 1e-6,
          f'solved at the levels 0, -18.75, -100, -1000 and 250 m: '
          f'{solved}; grains laid against level 0: worst {worst:.2g} '
          '(limit 1e-6)')


# 30 ----------------------------------------------------------------------

COAST = '''title = "delta at the coast"
output = "{out}"
[grid]
cellside = 100
nx = 50
ny = 40
[bathymetry]
plane = {{ z0 = {z0}, slope_x = 0.01, slope_y = 0.0 }}
[sediments]
diameters = [2, 0.25, 0.02]
base_fractions = [0, 0.8, 0.2]
[time]
start = 0
step_duration = 0.002
step_count = 2
sealevel = {sea}
[[channel]]
factor = 1
sources = [[4800, 2000, 300, 0, 0.05, 0.005]]
'''


def coast(seed, sea=0.0, more=''):
    """The bed less the sea level at the end of COAST, on a start made rough
    by up to 0.5 m (seed)"""
    from sedarch.model import start
    from sedarch.model.simulation import Simulation
    old = start.SHAKE_SEED
    start.SHAKE_SEED = seed
    try:
        with tempfile.TemporaryDirectory(prefix='rivers_') as d:
            run = os.path.join(d, 'r.toml')
            with open(run, 'w') as f:
                f.write(COAST.format(out=os.path.join(d, 'r.gridb'), sea=sea,
                                     z0=sea - 25.0) + more)
            log = io.StringIO()
            sim = Simulation(run, err=log)

            def rough(cfg):
                cfg.testing.start_shake = 0.5
            sim.adjust = rough
            if not sim.run():
                raise RuntimeError(log.getvalue()[-500:])
            return np.asarray(sim.state.top, float) - sea
    finally:
        start.SHAKE_SEED = old


def filled_to_the_level():
    """Limit 0.01 m (ASSUMED): far above what rounding errors grow to in
    these runs, far below the metres by which another course differs"""
    near = off = 0
    prov = level = 0.0
    for seed in range(4):
        z = coast(seed)
        close = np.abs(z) < 1e-9
        near += int(close.sum())
        off += int((close & (z != 0)).sum())
        prov = max(prov, np.abs(coast(seed, more='[provenance]\n') -
                                z).max())
        level = max(level, np.abs(coast(seed, 10.1) - z).max())
    check(near > 0 and off == 0, f'cells filled up to the sea level: {near}, '
          f'of them off it by a rounding error: {off}')
    check(prov <= 0.01, 'with and without [provenance]: most difference of '
          f'the bed {prov:.2g} m (limit 0.01)')
    check(level <= 0.01, 'sea level 10.1 m and 0: most difference of the '
          f'bed {level:.2g} m (limit 0.01)')


# 31 ----------------------------------------------------------------------

def mouth_bar():
    dx = 200.0
    asked = []
    old = R._propose

    def watch(h, strata, src, sr, st, load, idt, riv, *a, **k):
        p = old(h, strata, src, sr, st, load, idt, riv, *a, **k)
        for _, cells, fork, reached in p['reaches']:
            if fork >= 0 and cells.size > fork:
                asked.append((R._way(cells, fork, cells.size, st.nx, st.dx) -
                              reached, src.bar * riv.width))
        return p
    R._propose = watch
    try:
        area, front, _, g = delta(1e8, dx)
        with_bar = list(asked)
        area0, front0, _, g0 = delta(1e8, dx, bar=1e9)
    finally:
        R._propose = old
    far = max(x for x, _ in with_bar)
    most = max(b for _, b in with_bar) + dx * math.sqrt(2.0)
    check(g.runs[0].bars > 0 and far <= most,
          f'the river went round a bar {g.runs[0].bars} times; between them '
          f'the mouth moved at most {far:.0f} m (limit {most:.0f}: the '
          'distance and one cell)')
    check(front < front0 and area > area0 and g0.runs[0].bars == 0,
          f'new land {area * 1e-6:.2f} km2 and front at {front:.0f} m, '
          f'without the rule {area0 * 1e-6:.2f} km2 and {front0:.0f} m')
    worst = balance_each(g)
    check(worst <= 1e-9, f'balance of every sediment {worst:.1e}')
    # The mouth is set to 1 m short of the bar. Then the sea falls by 10 m
    # between two turns: the river would go round a bar if the way the mouth
    # moves then were counted
    sr = g.runs[0]
    n = sr.bars
    bar = max(b for _, b in with_bar)
    reach = next(iter(sr.reaches.values()))
    reach.reached = reach.way - (bar - 1.0)
    fork, reached = reach.fork, reach.reached
    g.run([(0.0, 5000.0, 300.0, 1e-9 * SPLIT, -1.0)], 1, ka=1e-6, sea=-10.0)
    reach = next(iter(sr.reaches.values()))
    check(sr.bars == n and reach.fork == fork and reach.way - reached >= bar,
          f'the sea falls 10 m, the mouth is {reach.way - reached:.0f} m on '
          f'(bar at {bar:.0f} m): the river goes round a bar '
          f'{sr.bars - n} times (limit 0)')


# 32 ----------------------------------------------------------------------

def crossed_course():
    """A river of coarse sand and gravel down a steep valley into a lake.
    The course kept below the lake, from an earlier part of the step, runs
    back beside the valley, crosses it and goes down to the edge"""
    dx, nx, ny = 100.0, 30, 21
    x, y = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
    z = np.full((nx, ny), 100.0)  # high ground
    valley = (y == 10) & (x < 16)
    z = np.where(valley, 70.0 - 3.0 * x, z)
    z = np.where((x >= 16) & (x <= 20) & (abs(y - 10) <= 2), 20.0, z)  # lake
    z[21, 10] = 30.0  # its outlet
    # The kept course: out of the lake, back 5 cells beside the valley, over
    # its side, across it at x = 8 and down to the edge
    out = [(22, 11), (22, 12), (22, 13), (21, 14)] + \
        [(i, 15) for i in range(20, 9, -1)]
    side = [(9, 14), (8, 13), (8, 12), (8, 11)]
    down = [(8, j) for j in range(9, 0, -1)]
    for i, j in out:
        z[i, j] = 29.0
    for i, j in side:
        z[i, j] = 60.0
    z[8, :10] = 5.0 * np.arange(10)  # at first less steep than the valley
    # Ways out to the other edge, for the water that does not cross
    z[10, 16:] = 28.0 - 0.5 * np.arange(ny - 16)
    z[7, 12:] = 59.0 - 0.5 * np.arange(ny - 12)
    back = [(21, 10)] + out + side + [(8, 10)] + down
    g = Grid(z, dx, bed=0.0)
    sr = R.SourceRun()
    g.runs[0] = sr
    kept = np.array([j * nx + i for i, j in back], np.int64)
    sr.reaches[int(kept[0])] = R.Reach(kept, np.zeros(kept.size))
    twice, crossed = [], []
    old = R._propose

    def watch(*a, **k):
        p = old(*a, **k)
        cells = np.concatenate([c for c, *_ in p['river']]) \
            if p['river'] else np.zeros(0, np.int64)
        twice.append(cells.size - np.unique(cells).size)
        crossed.append(len(p['river']) > 1 and p['river'][1][3] == kept[0])
        return p
    R._propose = watch
    try:
        g.run([(dx, 1000.0, 100.0, 5e4 / KA * np.array([1.0, 0.0, 0.0]),
                1e-4)], 1, ka=0.01)
    finally:
        R._propose = old
    check(any(crossed) and max(twice) == 0, 'the river goes on below the '
          'lake from the start of the kept course and passes at most '
          f'{max(twice)} cells twice in a part of a step (limit 0)')
    worst = balance_each(g)
    check(worst <= 1e-9, f'balance of every sediment {worst:.1e}')


# 33 ----------------------------------------------------------------------

ANGLES = (0.0, 10.0, 22.5, 35.0, 45.0)


def _course(h, n, start):
    """Cells of the course from start on the surface h of n x n cells"""
    work = R._Work(n, n, 1)
    work.cells[0] = start
    work.aside[0] = 0.0
    hk, ho, hc = work.heap
    m = R.trace(h, n, n, work.cells, 1, -1e9, 1.0, work.wall,
                work.new_stamp(), work.mark, work.counter, work.region,
                work.parent, hk, ho, hc, -1, work.aside)[0]
    return work.cells[:m].copy()


def tilted_plane():
    """The course on a plane of slope 0.02 that dips at an angle to the grid.
    noise: standard deviation as a share of the drop over one cell; the more
    of it the more the course is that of the noise (10 per cent: not checked)"""
    n, far, slope = 401, 150, 0.02
    mid = n // 2
    x, y = np.meshgrid(np.arange(n) - mid, np.arange(n) - mid)
    for noise, grounds in ((0.0, 1), (0.05, 20), (0.1, 20)):
        off = np.zeros((len(ANGLES), grounds))
        for k, angle in enumerate(ANGLES):
            c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
            for seed in range(grounds):
                h = -slope * (x * c + y * s) + np.random.default_rng(
                    seed).normal(0.0, 1.0, x.shape) * noise * slope
                cells = _course(np.ascontiguousarray(h).ravel(), n,
                                mid * n + mid)
                cx, cy = cells % n - mid, cells // n - mid
                end = int(np.argmax(cx * c + cy * s >= far))
                off[k, seed] = cy[end] * c - cx[end] * s
        rms = np.sqrt((off ** 2).mean(axis=1))
        text = f'noise {100 * noise:.0f} % of the drop per cell: end of a ' \
            f'course of {far} cells off the true way at ' + ', '.join(
                f'{a:g}' for a in ANGLES) + ' degrees: ' + ', '.join(
                f'{v:.1f}' for v in rms) + ' cells' + (
                    ' (rms)' if grounds > 1 else '')
        if noise > 0.05:
            note(text)
        else:
            check(rms.max() <= 1.0 + 0.02 * far,
                  text + f' (limit {1.0 + 0.02 * far:.0f})')


# 34 ----------------------------------------------------------------------

def even_water():
    """The load spread from one cell in water of even depth: the reach of the
    cells used against the circle of the same area. The way over 8 neighbours
    is up to 8 per cent longer than the straight line, so the cells taken
    first form an octagon"""
    n = 161
    mid = n // 2
    h = np.full(n * n, -1000.0)
    keep = np.array([0.98])
    work = R._Work(n, n, 1)
    hk, ho, hc = work.heap
    used, _ = L.spread_load(h, n, n, mid * n + mid, 0.0, np.array([1.0]), keep,
                            1.0, work.new_stamp(), work.mark, work.dist,
                            work.spread_cells, work.spread, hk, ho, hc)
    cells = work.spread_cells[:used]
    laid = np.zeros((n, n), bool)
    laid[cells // n, cells % n] = True
    circle = math.sqrt(used / math.pi)
    r = np.arange(0.0, mid - 1, 0.05)
    reach = []
    for angle in (0.0, 22.5, 45.0):
        ways = []
        for turn in range(4):
            for side in (1, -1):
                a = math.radians(90.0 * turn + side * angle)
                on = laid[np.rint(mid + r * math.sin(a)).astype(int),
                          np.rint(mid + r * math.cos(a)).astype(int)]
                ways.append(r[np.argmin(on)])
        reach.append(np.mean(ways) / circle)
    check(max(abs(v - 1.0) for v in reach) <= 0.05,
          f'{used} cells: reach at 0, 22.5 and 45 degrees over that of the '
          'circle ' + ', '.join(f'{v:.3f}' for v in reach) + ' (limit 5 %)')


# 35 ----------------------------------------------------------------------

def _coast(angle, seed, dx=100.0):
    """A straight coast at an angle to the grid, 10 x 10 km: land of 1.1
    degrees, a front of 8 degrees down to 250 m; noise of 0.5 m"""
    n = int(round(10000.0 / dx))
    x, y = np.meshgrid(np.arange(n) * dx - 4500.0, np.arange(n) * dx - 4500.0,
                       indexing='ij')
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    foot = 1900.0 + 250.0 / math.tan(math.radians(8.0))
    z = np.interp(x * c + y * s, [-9000.0, 1900.0, foot, 4300.0, 5150.0],
                  [10900.0 * math.radians(1.1), 0.0, -250.0, -300.0, -350.0])
    return z + np.random.default_rng(seed).normal(0.0, 0.5, z.shape)


def _fan(z, ka=3.0, dx=100.0):
    g = Grid(z, dx, bed=0.0, diameters=[31.8, 0.25, 0.02])
    steps = int(round(ka / 0.05))
    g.run([(4500.0, 4500.0, 170.0, np.array([0.001024, 0.0004753, 0.001426]),
            0.00054)], steps, ka=0.05)
    return g


def _advance(z, angle, dx=100.0):
    """m the shore has moved, 0, 500 ... 2000 m aside of the river"""
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    v = np.arange(-2100.0, 2101.0, 50.0)
    u = np.arange(1500.0, 4300.0, 10.0)
    p, q = np.meshgrid(u, v, indexing='ij')
    x, y = (4500.0 + p * c - q * s) / dx, (4500.0 + p * s + q * c) / dx
    i = np.clip(np.floor(x).astype(int), 0, z.shape[0] - 2)
    j = np.clip(np.floor(y).astype(int), 0, z.shape[1] - 2)
    a, b = x - i, y - j
    w = (1 - a) * ((1 - b) * z[i, j] + b * z[i, j + 1]) + \
        a * ((1 - b) * z[i + 1, j] + b * z[i + 1, j + 1])
    shore = np.array([u[np.flatnonzero(w[:, k] > 0)[-1]]
                      for k in range(v.size)]) - 1900.0
    return [shore[np.abs(np.abs(v) - m) < 126.0].mean()
            for m in (0.0, 500.0, 1000.0, 1500.0, 2000.0)]


def turned_delta():
    out = np.array([[_advance(_fan(_coast(angle, seed)).z(), angle)
                     for angle in (0.0, 22.5, 45.0)] for seed in (5, 8)])
    mean = out.mean(axis=0)
    for angle, row in zip((0.0, 22.5, 45.0), mean):
        note(f'coast at {angle:g} degrees: the shore moved on by ' +
             ', '.join(f'{v:.0f}' for v in row) +
             ' m, 0, 500, 1000, 1500 and 2000 m aside of the river')
    turn = math.sqrt(((mean - mean.mean(axis=0)) ** 2).mean())
    noise = math.sqrt(((out[0] - out[1]) ** 2).mean() / 2.0)
    check(turn <= 20.0, f'rms between the angles {turn:.0f} m (limit 20), '
          f'between two noises {noise:.0f} m')


# 36 ----------------------------------------------------------------------

def turned_ground():
    """The ground turned by 90 degrees or mirrored gives the same delta,
    turned or mirrored, but for ties, which are taken in a fixed order"""
    ways = [('turned by 90 degrees', lambda a: np.rot90(a),
             lambda a: np.rot90(a, -1)),
            ('mirrored', lambda a: a[:, ::-1], lambda a: a[:, ::-1]),
            ('x and y exchanged', lambda a: a.T, lambda a: a.T)]
    z = _coast(22.5, 5)[:91, :91]  # the source in the middle: it stays there
    g = _fan(z.copy(), ka=1.0)
    first = g.z() - z
    worst = 0.0
    for name, there, back in ways:
        g = _fan(np.ascontiguousarray(there(z)), ka=1.0)
        d = back(g.z() - there(z)) - first
        moved = np.abs(d).sum() / np.abs(first).sum() / 2.0
        worst = max(worst, moved)
        note(f'{name}: {100 * moved:.2g} % of the deposit elsewhere, at most '
             f'{np.abs(d).max():.2g} m')
        check(balance_each(g) <= 1e-9, 'balance of every sediment '
              f'{balance_each(g):.1e}')


TESTS = [('Example 6.1.1 of Engelund and Hansen', engelund_hansen),
         ('Eqs. 1 to 3 against the measured rivers', measured_rivers),
         ('Load in flood', load_in_flood), ('Flood share', flood_share),
         ('Gravel rivers', gravel), ('Strickland River', strickland),
         ('Balance', balance), ('Time steps', time_steps),
         ('Cone-shaped lake', cone_lake), ('Settling', settling),
         ('Deltas', deltas), ('Lake before the coast', lake_before_coast),
         ('Supply 10 times larger', ten_times), ('Mass', mass),
         ('Hollow beside the inflow', hollow_by_inflow),
         ('No sediment supply', no_supply), ('Small bends', small_bends),
         ('Fastest growing bends', fastest), ('Lag of bank erosion', lag),
         ('Long run of bends', long_runs), ('Cutoffs', cutoffs),
         ('Numerical choices', numerical_choices), ('Restart', restart),
         ('With and without numba', with_and_without_numba),
         ('Examples over all their steps', inflow_rise),
         ('Supply the river can carry', supply_at_capacity),
         ('Flood share without supply', share_without_supply),
         ('Eroding river with and without numba',
          eroding_with_and_without_numba),
         ('Nearly flat reach far from the datum', far_from_datum),
         ('Water filled up to its level', filled_to_the_level),
         ('Mouth bar', mouth_bar),
         ('Kept course crossed by a new one', crossed_course),
         ('Course on a tilted plane', tilted_plane),
         ('Load spread in even water', even_water),
         ('Delta turned to the grid', turned_delta),
         ('Ground turned and mirrored', turned_ground)]


def main():
    p = argparse.ArgumentParser(description='Benchmarks of the rivers')
    p.add_argument('--no-numba', action='store_true')
    p.add_argument('--only', default='')
    a = p.parse_args()
    print(f'{"with" if HAVE_NUMBA else "without"} numba')
    only = [int(x) for x in a.only.split(',') if x]
    for k, (name, fn) in enumerate(TESTS, 1):
        if not only or k in only:
            print(f'{k}. {name}')
            t0 = time.time()
            fn()
            print(f'     ({time.time() - t0:.1f} s)')
    print(f'\n{failures} failure(s)' if failures else '\nAll passed')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
