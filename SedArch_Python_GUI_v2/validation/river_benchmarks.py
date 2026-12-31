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
22. Numerical choices halved and doubled (small river, example 04, the
    bends): changes reported, no pass mark.
23. Restart inside a run (small river): the same bytes.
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
    100 m, means of 16 noises: advance of the shore the same within 20 m
    (root mean square; takes some minutes).
36. The same ground turned by 90 degrees and mirrored: reports how much of
    the deposit lies elsewhere, no pass mark; balance of every sediment.
37. Bends: 100 years in 1 and in 20 parts give the same centre line (0.1
    widths); no line is made anew but after a change of course.
38. Centre line after a change of course: the same upstream of it; courses
    cut to 2 to 11 cells by standing water.
39. Restart with bends, full_width and avulsion_above_plain: same bytes.
40. full_width: cells covered against width x length within 5 %, none twice,
    none on uplands, in water or on the grid edge.
41. full_width: balance of every sediment, bed level across.
42. full_width: one overfed river on cells of 1/4, 1/2, 1 and 4 widths:
    changes of course within 30 %.
43. avulsion_above_plain: height of the plain beside a ridge; when the river
    leaves it; a filled hollow is no change of course.
44. Flood mud beside a straight river that rises evenly: against eq. 14 of
    Karssenberg and Bridge (2008); its volume on cells longer than the length.
45. Flood mud: taken from the load; a short load is used up; mixed classes.
46. Flood mud goes only where the flood can: ridges, lakes, two rivers.
47. Flood mud of a river over cells and steps halved: same profile (5 %).
48. Flood mud: restart, tracking of sources, compaction, balances.
49. belt_to_depth, one river kept in its course on mud: belt as thick as the
    depth plus the rise, as wide as the river; every column as thick as its
    surface says; balances.
50. belt_to_depth with a load too small to fill the belt at once: how it goes
    on; no hole and no sand from nowhere.
51. belt_to_depth: a belt cut by a younger one, a river narrower than a cell,
    rock that does not wear, a fall of the bed: the layers left.
52. belt_to_depth over cells of 1/4 to 4 widths and steps halved: volume of
    the belt (5 %).
53. belt_to_depth: restart, compaction, tracking of sources, balances; the
    layers of the result file against those of the model.
54. old_bank_speed: one bend in ground the river has not worked over moves at
    1, 0.5, 0.3 and 0.1 of the speed (10 %), also with the time step halved
    and on cells of 1/8 to 2 widths; strip passed over in 1000 years (15 %).
55. bank_height: banks of 0.5, 1, 2 and 4 depths, eq. 12 of Limaye and Lamb
    (2013); rock in the bank, their eq. 4b; mirrored; a wall ahead; cells and
    time step; cutoffs.
56. bank_height in a river between high banks: the bank goes into the load,
    none is left standing in the river; balances; turned off as before.
57. Bends with slow banks: restart, tracking of sources, compaction.
58. mud_bank_speed: banks of sand, belt, mud and mixtures, also in
    layers, against a straight line in the logarithm (Wu et al. 2025);
    mirrored; cells and time step; from belt into mud and back.
59. mud_bank_speed in a river on a plain of mud: the belt it lays has the mud
    share the speeds refer to; it takes less of the plain; balances.
60. mud_bank_speed: restart, tracking of sources, compaction; 1 gives the same
    bytes as no key; what is refused.
61. A river that meets its own course: the loop is cut off; a lake only in a
    real hollow, two hollows that drain into each other are one; between
    uplands on flat rough ground it leaves where the water would, against ways
    out grown from the edges; mirrored and turned; jumps of the course.
62. mud_plugs: the part of each cell in the old bed of a loop, less three
    widths beside the river, against points counted; cells of 1/4 to 4 widths;
    mirrored and turned.
63. mud_plugs, one loop cut off: volume, layers, balance; a river short of mud
    fills it later, with a lake until then; mirrored, turned, other cells.
64. mud_plugs: the river back in a plug takes its mud up again.
65. mud_plugs: restart, tracking of sources, compaction; false gives the same
    bytes as no key; what is refused.
66. A change of course of a river over several cells of its width: out of its
    own bed on cells of 1 to 1/16 of the width, mirrored and turned; none
    where the river lies in a cut, and none counted; back in an old bed that
    lies low; every change counted in whole runs leaves the bed; balance.
67. The same: saved between a change of course and the next part, read again;
    tracking of sources; with and without numba.
"""

from __future__ import annotations

import argparse
import io
import math
import os
import re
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
    """Run an example, or 'small', the small river of data/small_river (output
    in a scratch folder; extra: text added to a copy of its run file there);
    returns (code, log, result path, seconds)"""
    d = out or tempfile.mkdtemp(prefix='rivers_')
    path = os.path.join(d, f'{name}.gridb')
    if name == 'small':
        run = os.path.join('validation', 'data', 'small_river', 'run.toml')
    else:
        full = next(x for x in sorted(os.listdir(os.path.join(
            ROOT, 'examples'))) if x.startswith(name + '_'))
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
    for name in ('small', '04'):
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
            note(f'{name}, 5 steps, {what}: surface change rms '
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
    code, log, path, _ = example('small', 4, extra=more, out=d)
    if code:
        check(False, log[-500:])
        return
    with open(path, 'rb') as f:
        whole = f.read()
    ck = os.path.join(d, 'small_2.ckpt')
    if not os.path.exists(ck):
        check(False, 'no checkpoint ' + ' '.join(os.listdir(d)))
        return
    code, log, path, _ = example('small', 4, more=['--restart', ck],
                                 extra=more, out=d)
    with open(path, 'rb') as f:
        again = f.read()
    check(code == 0 and whole == again and len(whole) > 0,
          'small river, restart after step 2 of 4: the same bytes' +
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
                work.parent, work.place, work.hollow, hk, ho, hc, -1,
                work.aside)[0]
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


SEEDS_35 = range(5, 21)  # with two grounds the limit is passed or missed by
# chance in three pairs of ten


def turned_delta():
    out = np.array([[_advance(_fan(_coast(angle, seed)).z(), angle)
                     for angle in (0.0, 22.5, 45.0)] for seed in SEEDS_35])
    mean = out.mean(axis=0)
    for angle, row in zip((0.0, 22.5, 45.0), mean):
        note(f'coast at {angle:g} degrees: the shore moved on by ' +
             ', '.join(f'{v:.0f}' for v in row) +
             ' m, 0, 500, 1000, 1500 and 2000 m aside of the river')
    turn = math.sqrt(((mean - mean.mean(axis=0)) ** 2).mean())
    noise = math.sqrt(out.var(axis=0, ddof=1).mean())
    check(turn <= 20.0, f'rms between the angles {turn:.0f} m (limit 20), '
          f'between grounds {noise:.0f} m')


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


# 37 to 43 ----------------------------------------------------------------

def _valley(dx, length=60000.0, across=16000.0, slope=None, seed=3, q=2000.0,
            rough=0.1):
    """A valley floor at the slope of a river of q (m3/s, 0.3 mm), with
    noise, between uplands 40 m high; (surface, slope, river)"""
    rv, s, h, cf = balanced(q, 0.3e-3)
    s = s if slope is None else slope
    nx, ny = int(round(length / dx)), int(round(across / dx))
    x = np.arange(nx)[:, None] * dx
    z = 100.0 + (length - x) * s * np.ones((1, ny))
    z += np.random.default_rng(seed).normal(0.0, rough, z.shape)
    side = np.minimum(np.arange(ny), ny - 1 - np.arange(ny)) * dx < 1500.0
    z[:, side] += 40.0
    return z, s, rv


def _fed(q, times=1.0, d=0.3e-3):
    """Supply of sand and mud (m3/s of deposit) of a river fed times what it
    carries in flood, for a flood share of 0.1"""
    sand = 0.1 * R.flood_load(q, d) / (1.0 - R.POROSITY) * times
    return [sand, 2.0 * sand]


def _river_grid(dx, k=0.0, wide=False, above=False, times=1.0, **kw):
    z, s, rv = _valley(dx, **kw)
    q = kw.get('q', 2000.0)
    g = Grid(z, dx, bed=30.0, fractions=(0.4, 0.6), diameters=[0.3, 0.02])
    mid = (z.shape[1] // 2) * dx
    src = (dx, mid, q, _fed(q, times), 0.1, k, 1.0, R.MOUTH_BAR_WIDTHS, wide,
           above)
    return g, src, rv, z


def kept_line():
    """The centre line over the parts of a step"""
    made = [0]
    first = BN.Line.__init__

    def init(self, *a, **kw):
        made[0] += 1
        first(self, *a, **kw)
    lines, parts = {}, {}
    try:
        BN.Line.__init__ = init
        for n in (1, 20):
            made[0] = 0
            # no supply to lay: the course changes by its bends alone
            g, src, rv, z = _river_grid(200.0, k=0.05, rough=0.0)
            m = np.arange(z.shape[0])
            g.run([src], 1, ka=0.001)
            ln = g.runs[0].reaches[g.cell(src[0], src[1])].line
            x = np.linspace(200.0, 59000.0, 400)
            ln.x, ln.y = BN.resample(x, src[1] + 0.3 * rv.width * np.sin(
                2 * math.pi * x / (14 * rv.width)), ln.spacing * rv.width)
            r = g.runs[0].reaches[g.cell(src[0], src[1])]
            r.cells, _ = R.raster(ln.x, ln.y, 200.0, g.nx, g.ny, g.h, 0.0,
                                  g.cell(src[0], src[1]))
            r.rise = np.zeros(r.cells.size)
            r.aside = None
            made[0] = 0
            for _ in range(n):
                R._bend(g.h, g.runs[0], g.st, R.Source(
                    g.cell(src[0], src[1]), src[2], np.array(src[3]), 0.1,
                    1.0, 0.8, 's', 0.05), rv, balanced(2000.0, 0.3e-3)[1],
                    0.1 * KA / n, 0.0)
                r = g.runs[0].reaches[g.cell(src[0], src[1])]
                r.cells = r.cells[:-1] if r.cells[-1] % g.nx == g.nx - 1 \
                    else r.cells  # as the river passes them on
                r.rise = r.rise[:r.cells.size]
            lines[n], parts[n] = r.line, made[0]
    finally:
        BN.Line.__init__ = first
    a, b = lines[1], lines[20]
    x = np.linspace(20 * rv.width, 50000.0, 300)
    off = max(np.hypot(b.x - u, b.y - v).min() for u, v in
              zip(a.x[(a.x > x[0]) & (a.x < x[-1])],
                  a.y[(a.x > x[0]) & (a.x < x[-1])])) / rv.width
    grown = np.abs(a.y - src[1]).max() / rv.width
    check(parts == {1: 0, 20: 0}, f'100 years in 1 and in 20 parts: '
          f'{parts[1]} and {parts[20]} lines made anew')
    check(off <= 0.1 and grown > 0.4, f'the two lines lie at most {off:.3f} '
          f'widths apart (limit 0.1; bends of up to {grown:.2f} widths)')
    # in a run: a line for the first course and no other, but where the
    # course is cut to nothing
    made[0] = 0
    try:
        BN.Line.__init__ = init
        g, src, rv, z = _river_grid(200.0, k=0.05, times=1.5)
        g.run([src], 10, ka=0.05)
    finally:
        BN.Line.__init__ = first
    sr = g.runs[0]
    check(made[0] <= 1 + sr.avulsions and sr.parts > 5 * made[0],
          f'500 years, {sr.parts} parts, {sr.avulsions} changes of course: '
          f'{made[0]} line(s) made')
    check(balance_each(g) < 1e-9, f'balance {balance_each(g):.1e}')


def line_after_change():
    """A change of course, and a course cut short by standing water"""
    g, src, rv, z = _river_grid(200.0, k=0.05, rough=0.0)
    g.run([src], 1, ka=0.02)
    start = g.cell(src[0], src[1])
    r = g.runs[0].reaches[start]
    old = r.line.x.copy(), r.line.y.copy()
    n = r.cells.size // 2
    cells = np.concatenate((r.cells[:n], r.cells[n:] + g.nx *
                            np.arange(1, r.cells.size - n + 1).clip(0, 9)))
    ok = R._fit(r.line, cells, g.h, g.st, 0.0, start, rv.width)
    seq, _ = R.raster(r.line.x, r.line.y, 200.0, g.nx, g.ny, g.h, 0.0, start)
    up = r.line.x < (n - 8) * 200.0
    dense = np.linspace(0, old[0].size - 1, 100 * old[0].size)
    way = [np.interp(dense, np.arange(old[0].size), v) for v in old]
    far = max(np.hypot(way[0] - u, way[1] - v).min() for u, v in
              zip(r.line.x[up], r.line.y[up]))
    end = math.hypot(r.line.x[-1] - (cells[-1] % g.nx) * 200.0,
                     r.line.y[-1] - (cells[-1] // g.nx) * 200.0)
    check(ok and far <= 0.02 * rv.width and end < 1.0, 'a course that leaves '
          f'the old one half way: upstream the line moved {far:.2g} m, its '
          f'end lies {end:.2g} m from that of the course')
    bad = []
    for n in range(2, 12):  # the water comes up the river
        ln = BN.Line(old[0], old[1], rv.width, 4.0, 0.003, 0.05)
        r.line, r.cells, r.rise = ln, seq[:n].copy(), np.zeros(n)
        R._bend(g.h, g.runs[0], g.st, R.Source(
            start, src[2], np.array(src[3]), 0.1, 1.0, 0.8, 's', 0.05), rv,
            1e-4, 0.01 * KA, 0.0)
        ln = g.runs[0].reaches[start].line
        if not (np.isfinite(ln.x).all() and ln.x.size >= 2):
            bad.append(n)
        g.runs[0].reaches[start].cells = seq.copy()
    check(not bad, 'courses cut to 2 to 11 cells: a line of two points or '
          'more in each' + (f', not {bad}' if bad else ''))


def bends_restart():
    d = tempfile.mkdtemp(prefix='rivers_')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    sets = ['--set', 'channel[1].bank_migration=0.01', '--set',
            'channel[1].full_width=true', '--set',
            'channel[1].avulsion_above_plain=true', '--set',
            'time.step_duration=0.1']
    code, log, path, _ = example('small', 4, more=sets, extra=more, out=d)
    if code:
        check(False, log[-500:])
        return
    with open(path, 'rb') as f:
        whole = f.read()
    code, log, path, _ = example('small', 4, more=sets + [
        '--restart', os.path.join(d, 'small_2.ckpt')], extra=more, out=d)
    with open(path, 'rb') as f:
        again = f.read()
    check(code == 0 and whole == again and len(whole) > 0,
          'small river with bends, full width and the height above the plain, '
          'restart after step 2 of 4: the same bytes' +
          ('' if code == 0 else ': ' + log[-300:]))


def _line_cells(angle, n, nx, ny):
    """Cells under a straight line through the middle of a grid"""
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    t = np.linspace(-n / 2, n / 2, 20 * n)
    x = np.floor(nx / 2 + t * c + 0.5).astype(np.int64)
    y = np.floor(ny / 2 + t * s + 0.5).astype(np.int64)
    q = y * nx + x
    q = q[np.r_[True, np.diff(q) != 0]]
    keep = [q[0]]  # 8-connected: no corner cells
    for a, b in zip(q[1:], np.r_[q[2:], q[-1]]):
        k = keep[-1]
        if b != a and max(abs(b % nx - k % nx), abs(b // nx - k // nx)) <= 1:
            continue
        keep.append(a)
    return np.array(keep, np.int64)


def strip_width():
    nx = ny = 200
    h = np.zeros(nx * ny)
    worst = 0.0
    for angle in (0.0, 22.5, 45.0, 70.0):
        cells = _line_cells(angle, 120, nx, ny)
        ds = R.link_lengths(cells, cells.size, nx, 1.0)
        for b in (1.3, 2.0, 3.85, 6.0, 9.5):
            taken = np.zeros(nx * ny, bool)
            taken[cells] = True
            first, mem = R.strips(h, nx, ny, cells[:-1], ds, b, 1.0, 5.0,
                                  -1.0, taken)
            got = mem.size / ds.sum()
            worst = max(worst, abs(got / b - 1.0))
            if np.unique(mem).size != mem.size or cells[-1] in mem:
                check(False, f'{angle:g} degrees, {b:g} cells: a cell twice')
    check(worst <= 0.05, 'cells covered against width x length, 1.3 to 9.5 '
          f'cells wide, 4 directions: worst {100 * worst:.1f} % (limit 5 %)')
    # a tight bend, an upland beside it, water and the grid edge
    t = np.linspace(0, math.pi, 200)
    q = (np.round(100 + 5 * np.sin(t)).astype(np.int64)) * nx + \
        np.round(5 - 5 * np.cos(t)).astype(np.int64)
    q = q[np.r_[True, np.diff(q) != 0]]
    h2 = h.copy()
    h2[104 * nx:106 * nx] = 20.0
    h2[q] = 0.0
    h2[98 * nx:100 * nx] = -9.0
    taken = np.zeros(nx * ny, bool)
    taken[q] = True
    first, mem = R.strips(h2, nx, ny, q[:-1], R.link_lengths(q, q.size, nx,
                                                             1.0), 6.0, 1.0,
                          5.0, -1.0, taken)
    side = np.setdiff1d(mem, q)
    check(np.unique(mem).size == mem.size and (h2[side] == 0).all() and
          (side % nx > 0).all(), f'bend of 0.8 widths radius beside an upland,'
          f' water and the grid edge: {side.size} cells beside the course, '
          'none twice and none of those')


def wide_bed():
    """Balance, and the bed level across (nothing above what carries the
    load)"""
    for times, what in ((3.0, 'fed 3 times its load'), (0.0, 'no supply')):
        for k in (0.0, 0.05):
            g, src, rv, z = _river_grid(100.0, k=k, wide=True, times=max(
                times, 1e-9), length=30000.0, across=12000.0)
            seen, first = [], R._apply

            def look(h, strata, p, *a):
                first(h, strata, p, *a)
                for strip in p['strips']:
                    if strip is None:
                        continue
                    f, mem, cut, lay = strip
                    lev = np.array([h[mem[i:j]].max() for i, j in
                                    zip(f[:-1], f[1:])])
                    top = np.repeat(lev, np.diff(f))
                    seen.append((float((top - h[mem]).max()),
                                 mem.size - np.unique(mem).size))
            R._apply = look
            try:
                g.run([src], 1, ka=0.05)
            finally:
                R._apply = first
            err = balance_each(g)
            uneven = np.median([s[0] for s in seen])
            twice = sum(s[1] for s in seen)
            check(err < 1e-9 and twice == 0 and np.isfinite(g.h).all(),
                  f'{what}, k = {k:g}: each sediment laid + lost = supply + '
                  f'taken, {err:.1e}; cells twice {twice}; the bed is level '
                  f'across to {uneven:.2g} m (median of the parts)')


def cells_and_width():
    """One overfed river on cells of 1/4 to 4 widths: how often it changes
    its course, that is, how fast it raises its bed"""
    q, many = 2000.0, {}
    b = R.river(q, 0.3e-3).width
    for wide in (False, True):
        for part in (0.25, 0.5, 1.0, 4.0):
            dx, n = part * b, []
            for seed in (3, 4, 5):
                g, src, rv, z = _river_grid(dx, wide=wide, times=3.0,
                                            seed=seed, rough=0.02,
                                            length=80 * b, across=40 * b)
                g.run([src], 1, ka=0.01)
                n.append(g.runs[0].avulsions)
            many[wide, part] = float(np.mean(n))
        note(('over the width: ' if wide else 'one cell wide: ') +
             'changes of course in 10 years on cells of 1/4, 1/2, 1 and 4 '
             'widths ' + ', '.join(f'{many[wide, p]:.0f}'
                                   for p in (0.25, 0.5, 1.0, 4.0)))
    one = many[True, 1.0]
    check(all(abs(many[True, p] / one - 1.0) <= 0.3 for p in (0.25, 0.5)),
          'over the width, on cells of 1/4 and 1/2 width: within 30 % of '
          'cells of one width')
    check(many[False, 4.0] == many[True, 4.0] and
          many[False, 1.0] == many[True, 1.0], 'a river as wide as a cell or '
          'narrower: the same with and without full_width')


def above_plain():
    nx, ny, dx = 80, 60, 500.0
    z = np.zeros((nx, ny))
    b = 1500.0
    z[:, 27:34] = 5.0  # a ridge 7 cells wide
    z[:, 34:] = 1.0  # the plain is higher on one side
    h = np.ascontiguousarray(z.T).ravel()
    cells = 30 * nx + np.arange(1, 70)
    p = R.plain_beside(h, nx, ny, cells, b, dx, -5.0,
                       np.array(R.PLAIN_WIDTHS), R.PLAIN_CLEAR)
    check(np.allclose(p, 0.0), f'a ridge of 5 m between plains at 0 and 1 m: '
          f'plain at {np.nanmin(p):g} to {np.nanmax(p):g} m')
    p = R.plain_beside(h - 3.0, nx, ny, cells, b, dx, 0.0,
                       np.array(R.PLAIN_WIDTHS), R.PLAIN_CLEAR)
    check(np.allclose(p, 0.0), 'under the sea the water counts, not the '
          'ground')
    st = R.settings(nx, ny, dx, [0.3, 0.02])
    now, high = R._perched(h, st, cells, None, 4.0, b, -5.0)
    old = R.Reach(cells, np.zeros(cells.size), perched=high)
    now2, _ = R._perched(h, st, cells, old, 4.0, b, -5.0)
    low = h.copy()
    low[cells] = 3.0
    _, high = R._perched(low, st, cells, old, 4.0, b, -5.0)
    old = R.Reach(cells, np.zeros(cells.size), perched=high)
    low[cells[40:]] = 4.5
    now3, _ = R._perched(low, st, cells, old, 4.0, b, -5.0)
    at, at2, at3 = (int(v[0]) if v.size else -1 for v in (now, now2, now3))
    check((at, at2, at3) == (-1, -1, 40), 'a course found 5 m above the plain '
          'is kept; one that rises from 3 to 4.5 m (limit 4) is left where '
          f'it did ({at}, {at2}, {at3})')
    # A hollow beside the belt that the river comes into and fills
    out = {}
    for rule in (False, True):
        z = np.zeros((nx, ny)) + 2e-4 * dx * (nx - np.arange(nx))[:, None]
        z[40:43, 28:33] -= 9.0
        g = Grid(z, dx, bed=30.0, fractions=(0.4, 0.6), diameters=[0.3, 0.02])
        src = R.Source(cells[0], 30000.0, np.array([1.0, 10.0]), 0.13, 1.0,
                       0.8, 's', above_plain=rule)
        sr = R.SourceRun()
        R.run_source(g.h, g.strata, src, sr, g.st, 0.02 * KA, -100.0, g.work,
                     g.said.append)
        out[rule] = sr.avulsions
    check(out[False] > 0 and out[True] == 0, 'a hollow of 9 m filled to the '
          f'plain: {out[False]} change(s) of course by the rise of the bed, '
          f'{out[True]} by the height above the plain')


def _straight(dx, b, far, rise=0.1, parts=20, mud=1e12, low=20.0,
              across=30000.0, width=1000.0):
    """A straight river width wide on a flat plain low (m) under it that rises
    by rise (m) in each part; (distances from its bank to the middles of the
    cells, rise of the plain, m3 laid, asked for, load left)"""
    ny = 2 * int(round(across / dx)) + int(round(width / dx))
    nx = 9
    st = R.settings(nx, ny, dx, [0.3, 0.03, 0.01])
    h = np.zeros(nx * ny)
    w = int(round(width / dx))
    a = (ny - w) // 2
    bed = np.arange(a * nx, (a + w) * nx)
    h[bed] = low
    src = R.Source(0, 1.0, np.zeros(3), 0.1, 1.0, 0.8, 's', plain_length=b,
                   plain_share=far)
    load = np.array([5.0, 0.25 * mud, 0.75 * mud])
    work = R._Work(nx, ny, 3)
    laid, asked = np.zeros(3), 0.0
    for _ in range(parts):
        up = np.full(bed.size, rise)
        c, dep, ask = R.flood_mud(h, st, src, load, bed, (up, up), [],
                                  np.zeros(nx * ny, bool), -10.0, 5.0, work)
        h[bed] += rise
        h[c] += dep.sum(axis=1) / dx ** 2
        laid += dep.sum(axis=0)
        asked += ask
    y = (np.arange(a) + 0.5) * dx
    return y, h.reshape(ny, nx)[:a, 4][::-1], laid, asked, load


def flood_mud_profile():
    for b, far in ((2000.0, 0.2), (2550.0, 0.0), (500.0, 0.1)):
        y, up, *_ = _straight(100.0, b, far)
        true = 2.0 * (far + (1.0 - far) * b / 100.0 * (  # means of cells
            np.exp(-(y - 50.0) / b) - np.exp(-(y + 50.0) / b)))
        off = float(np.abs(up - true).max() / 2.0)
        check(off < 1e-9, f'length {b:g} m, far share {far:g}: the plain '
              f'follows eq. 14 to {off:.1e} of the rise of the river')
    for dx in (250.0, 1000.0, 5000.0):
        w = max(dx, 1000.0)
        y, up, *_ = _straight(dx, 600.0, 0.0, across=60000.0, width=w)
        v = float(up.sum()) * dx / (2.0 * 600.0)
        check(abs(v - 1.0) < 1e-9, f'length 600 m on cells of {dx:g} m: '
              f'volume of a side over rise x length {v:.12f}')
    y, up, *_ = _straight(100.0, 2000.0, 1.0, low=-1.05)
    check(abs(up.max() - 0.95) < 1e-12, 'a river that comes up from 1.05 m '
          'under the plain: nothing before it is above it, and never higher '
          f'than it ({up.max():.3f} m, river 0.95 m)')
    own = np.array([0.2, 0.4, 5.0, -3.0, 9.0, 7.0])
    cells, group = np.arange(6), np.array([0, 4, 6])
    was = np.array([0, 1]), np.zeros(2)
    got, owed = R.bed_rise(own, group, cells, 9, was)
    check(np.allclose(got, [0.3] * 4 + [0.0] * 2) and not owed.any(), 'cells '
          'the river has just moved to do not count for its rise')
    got, was = [], (cells, np.zeros(6))
    for d in (1.0, -0.5, 0.2, 0.2, 0.2, 0.4):
        up, owed = R.bed_rise(np.full(6, d), group, cells, 9, was)
        was = cells, owed
        got.append(float(up[0]))
    check(np.allclose(got, [1, 0, 0, 0, 0.1, 0.4]), 'a fall of the bed is '
          'made good before it counts as rising again')
    y, up, *_ = _straight(100.0, 2000.0, 0.2, rise=-0.1)
    check(not up.any(), 'a river that cuts down: no flood mud')


def flood_mud_load():
    y, up, laid, asked, load = _straight(100.0, 2000.0, 0.2)
    err = abs(laid.sum() - asked) / asked
    full = float(up.sum())
    out = abs(load[1:].sum() + laid.sum() - 1e12) / 1e12
    mix = laid[1] / laid.sum()
    check(err < 1e-12 and out < 1e-12 and laid[0] == 0 and load[0] == 5.0,
          f'laid = asked to {err:.1e}, laid + left = load to {out:.1e}; no '
          'sand')
    check(abs(mix - 0.25) < 1e-9, f'classes as in the load ({mix:.4f} of '
          '0.25)')
    have = 0.4 * laid.sum() / 20
    y, up, laid, asked, load = _straight(100.0, 2000.0, 0.2, parts=1,
                                         mud=have)
    whole = _straight(100.0, 2000.0, 0.2, parts=1)[1]
    ratio = up / whole
    check(abs(laid.sum() / have - 1.0) < 1e-12 and load[1:].sum() < 1e-12 *
          have and np.ptp(ratio) < 1e-9 and full > 0,
          f'load of 0.4 of what the plain asks for: all used, '
          f'{abs(laid.sum() / have - 1.0):.1e}, and every rise '
          f'{ratio.mean():.3f} of the full one')


def flood_mud_where():
    nx, ny, dx = 60, 60, 200.0
    st = R.settings(nx, ny, dx, [0.3, 0.02])
    work = R._Work(nx, ny, 2)
    src = R.Source(0, 1.0, np.zeros(2), 0.1, 1.0, 0.8, 's',
                   plain_length=3000.0, plain_share=0.2)
    bed = 20 * nx + np.arange(nx)
    up = np.full(nx, 0.2)

    def lay(h, others=(), wet=None):
        c, dep, _ = R.flood_mud(h.ravel(), st, src, np.array([1.0, 1e9]),
                                bed, (up, up), list(others),
                                np.zeros(nx * ny, bool) if wet is None
                                else wet, -5.0, 4.0, work)
        out = np.zeros(nx * ny)
        out[c] = dep.sum(axis=1) / dx ** 2
        return out.reshape(ny, nx)
    h = np.zeros((ny, nx))
    h[20] = 1.0
    h[30:33] = 30.0  # a range
    g = lay(h)
    check(g[29].min() > 0 and not g[30:].any(), 'behind a range as high as '
          '30 m the lower ground stays dry')
    h[30:33] = 3.0  # lower than the flood, higher than the bed
    g = lay(h)
    check(not g[30:33].any() and g[33].min() > 0, 'an old ridge above the '
          'bed but under the flood gets none, the ground behind it does')
    h[30:33] = 0.0
    h[25:28, 10:20] = -6.0
    g = lay(h)
    check(not g[25:28, 10:20].any() and g[40, 15] > 0, 'none under the sea; '
          'the plain around it gets it')
    h[25:28, 10:20] = -3.0
    wet = np.zeros(nx * ny, bool)
    R.pond(h.ravel(), nx, ny, 26 * nx + 15, -1.0, wet)
    g = lay(h, wet=wet)
    check(wet.sum() == 30 and not g[25:28, 10:20].any(), 'none under a lake')
    other = 40 * nx + np.arange(nx)
    h[25:28, 10:20] = 0.0
    g = lay(h, [(other, dx)])
    check(g[29].min() > 0 and not g[31:].any() and not lay(h, [
        (other, 7 * dx)])[29].any(), 'the plain between two rivers belongs '
          'to the nearer bank')


def flood_mud_steps():
    """An overfed river kept in its course: rise of the plain against the
    rise of the river"""
    out = {}
    q = 2000.0
    b = R.river(q, 0.3e-3).width
    for dx, step in ((b / 2, 2), (b / 4, 2), (b / 2, 4), (b / 4, 1)):
        nx, ny = int(round(60 * b / dx)), int(round(61 * b / dx)) | 1
        s = balanced(q, 0.3e-3)[1]
        z = 50.0 + (60 * b - np.arange(nx) * dx)[:, None] * s * np.ones(ny)
        w = max(int(round(b / dx)) // 2, 1)
        z[:, ny // 2 - w:ny // 2 + w + 1] += 5.0
        g = Grid(z, dx, bed=30.0, fractions=(0.4, 0.6), diameters=[0.3, 0.02])
        src = R.Source((ny // 2) * nx + 1, q, np.array(_fed(q, 3.0)), 0.1,
                       1.0, 1e9, 's', full_width=True, plain_length=8 * b,
                       plain_share=0.1)
        sr = R.SourceRun()
        for _ in range(step):
            R.run_source(g.h, g.strata, src, sr, g.st, 0.02 / step * KA,
                         -100.0, g.work, g.said.append)
        up = (g.h - g.h0).reshape(ny, nx)[:, int(10 * b / dx):int(20 * b /
                                                                 dx)]
        dist = (np.arange(ny) - ny // 2) * dx / b
        mean = up.mean(axis=1)
        out[dx, step] = np.array([np.interp(d, dist, mean)
                                  for d in (3.0, 6.0, 12.0, 24.0)])
        g.supplied = src.supply * 0.02 * KA
        g.runs = {0: sr}
        err = balance_each(g)
        note(f'cells of {dx / b:g} widths, {step} step(s), {sr.parts} parts: '
             'plain at 3, 6, 12 and 24 widths up by ' + ', '.join(
                 f'{v:.3f}' for v in out[dx, step]) + f' m; balance '
             f'{err:.1e}')
        check(err < 1e-9 and sr.plain > 0, 'each sediment laid + lost = '
              'supply + taken')
    base = out[b / 2, 2]
    for (dx, step), v in out.items():
        off = float(np.abs(v / base - 1.0).max())
        check(off <= 0.05, f'cells of {dx / b:g} widths, {step} step(s): '
              f'within 5 % of the first ({100 * off:.1f} %)')


def flood_mud_in_runs():
    mud = ['--set', 'channel[1].flood_mud_length=1500', '--set',
           'channel[1].flood_mud_far_share=0.1']
    for name, what in (('25', 'compaction'), ('53', 'tracking of sources')):
        code, log, path, _ = example(name, 6, more=mud)
        err = re.findall(r'largest error (\S+)', log)
        laid = re.findall(r'flood mud on the plain (\S+) km3', log)
        check(code == 0 and err and max(map(float, err)) < 1e-6 and laid,
              f'example {name} ({what}) with flood mud: largest error '
              f'{max(map(float, err)) if err else log[-300:]}, flood mud '
              f'{laid} km3')
    d = tempfile.mkdtemp(prefix='rivers_')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    sets = mud + ['--set', 'channel[1].full_width=true', '--set',
                  'channel[1].bank_migration=0.01']
    files = []
    for again in ([], ['--restart', os.path.join(d, 'small_2.ckpt')]):
        code, log, path, _ = example('small', 4, more=sets + again, extra=more,
                                     out=d)
        with open(path, 'rb') as f:
            files.append(f.read())
        if code:
            check(False, log[-400:])
            return
    check(files[0] == files[1], 'small river with flood mud, bends and full '
          'width, restart after step 2 of 4: the same bytes')
    # The side the river leaves by stays its base level
    g, src, rv, z = _river_grid(200.0, wide=True, times=3.0, length=30000.0,
                                across=12000.0)
    s = R.Source(g.cell(src[0], src[1]), src[2], np.array(src[3]), 0.1, 1.0,
                 0.8, 's', full_width=True, plain_length=2000.0,
                 plain_share=0.2)
    sr = R.SourceRun()
    R.run_source(g.h, g.strata, s, sr, g.st, 0.1 * KA, -100.0, g.work,
                 g.said.append)
    up = (g.h - g.h0).reshape(g.ny, g.nx)
    check(1 in sr.leaves and up[:, -1].max() < 1e-6 and
          up[10:-10, 1:-1].mean() > 0.1 and sr.avulsions > 2,
          f'{sr.avulsions} changes of course: the side of the grid the river '
          'leaves by is as high as before')
    code, log, _, _ = example('small', 1, more=mud[:2])
    check(code != 0 and 'far_share' in log, 'a length without the far share '
          'is refused')


def _belt_river(part, ka, steps=1, times=1.0, q=2000.0, runs=None):
    """A river in a straight course on 10 per cent sand, cells of part widths;
    (grid, SourceRun, source, depth, width)"""
    b = R.river(q, 0.3e-3).width
    dx = part * b
    nx = int(round(max(40 * b, 12 * dx) / dx))
    ny = int(round(max(12 * b, 8 * dx) / dx)) | 1
    s = balanced(q, 0.3e-3)[1]
    z = 60.0 + (nx - np.arange(nx))[:, None] * dx * s * np.ones(ny)
    y = np.abs(np.arange(ny) - ny // 2) * dx
    z += np.where(y > max(0.5 * b, 0.5 * dx) + 0.5 * dx, 1.0, 0.0)  # banks
    g = Grid(z, dx, bed=40.0, fractions=(0.1, 0.9), diameters=[0.3, 0.02])
    src = R.Source((ny // 2) * nx + 1, q, np.array(_fed(q, times)), 0.1, 1.0,
                   1e9, 's', full_width=True, to_depth=True)
    sr = R.SourceRun()
    rv = R.river(q, 0.3e-3)
    qt = R.flood_share(src, g.st, 0.3e-3)[1]
    depth = rv.depth(rv.slope(max(qt, R.flood_load(q, 0.3e-3))))
    g.base = np.full(g.h.size, np.inf)  # lowest bed since the belt is there,
    first = R._apply  # less the depth

    def look(h, strata, p, *a):
        first(h, strata, p, *a)
        for belt in p['belt']:
            c = belt['cells'][belt['deep'] >= depth * (1 - 1e-5)]
            g.base[c] = np.minimum(g.base[c], h[c] - depth)
    R._apply = look
    try:
        for _ in range(steps):
            R.run_source(g.h, g.strata, src, sr, g.st, ka / steps * KA,
                         -100.0, g.work, g.said.append)
    finally:
        R._apply = first
    g.supplied = src.supply * ka * KA
    g.runs = {0: sr}
    return g, sr, src, depth, b


def _columns_whole(g):
    """Worst difference (m) between the change of a column and that of its
    surface"""
    was = g.inv0.sum() / g.dx ** 2 / g.h.size
    now = g.strata.layers.sum(axis=(1, 2), dtype=np.float64)
    return float(np.abs((now - was) - (g.h - g.h0)).max())


def belt_depth():
    g, sr, src, depth, b = _belt_river(0.25, 0.02, times=1.2)
    cells, deep, age = sr.belt
    ix = cells % g.nx
    mid = (ix > g.nx // 5) & (ix < 4 * g.nx // 5)
    new = g.strata.layers[:, -1].sum(axis=1, dtype=np.float64)
    # (the belt follows a fall of the bed one part of a step later)
    off = new[cells] - (g.h - g.base)[cells]
    low = (g.h0 - g.base)[cells] - depth  # how far the bed fell at first
    wide = np.array([(new.reshape(g.ny, g.nx)[:, x] > 0.5 * depth).sum()
                     for x in np.unique(ix[mid])]) * g.dx
    check(np.isinf(age).all() and np.abs(off[mid]).max() < 0.02 * depth,
          f'belt {np.median(new[cells][mid]):.3f} m thick: depth '
          f'{depth:.3f} m and rise of the bed from its lowest '
          f'{np.median((g.h - g.base)[cells][mid]) - depth:.3f} m (at most '
          f'{np.abs(off[mid]).max():.2g} m off); while the belt filled the '
          f'bed fell by {np.median(low[mid]):.3f} m')
    check(abs(wide.mean() / b - 1.0) < 0.05, f'{wide.mean():.0f} m wide, the '
          f'river {b:.0f} m')
    err = balance_each(g)
    hole = _columns_whole(g)
    check(err < 1e-9 and hole < 1e-9, f'each sediment laid + lost = supply + '
          f'taken, {err:.1e}; columns as thick as their surfaces say to '
          f'{hole:.1e} m')
    sand = g.strata.layers[cells[mid], -1, 0].sum() / new[cells][mid].sum()
    check(abs(sand - 0.5) < 0.01, f'sand in the belt {sand:.4f}: one part of '
          'mud with one of sand (mud_with_sand 1)')


def belt_short():
    done = []
    for ka in (0.0001, 0.0005, 0.002, 0.01):
        g, sr, src, depth, b = _belt_river(0.5, ka)
        cells, deep, age = sr.belt
        done.append(float(np.minimum(deep / depth, 1.0).mean()))
        need = sr.worked_sand / float(g.supplied[0])
        err, hole = balance_each(g), _columns_whole(g)
        note(f'{1000 * ka:g} years: belt down to {100 * done[-1]:.0f} % of '
             f'the depth on average, {100 * need:.0f} % of the sand brought '
             'is in it')
        check(err < 1e-9 and hole < 1e-9 and need <= 1.0 + 1e-9 and
              g.strata.layers.min() >= 0, f'balance {err:.1e}, columns whole '
              f'to {hole:.1e} m, no more sand in the belt than came')
    check(done[0] < 0.5 and np.all(np.diff(done) >= 0) and done[-1] > 0.98,
          'the filling goes on until the belt is there')


def belt_layers():
    solid = np.array([0.6, 0.6])
    w, sg = np.array([0.04, 3e-4]), np.array([True, False])
    area = 100.0

    def one(layers, depth, share=1.0, deep=0.0, cut=0.0, wears=True):
        """(layers after it, thickness worked over, change of all)"""
        store = np.zeros((1, len(layers) + 1, 2))
        store[0, :len(layers)] = layers
        rock = np.array([[0.2, 0.8]])
        n, cell = store.shape[1], np.zeros(1, np.int64)
        start, thick, laid = np.zeros(1), np.zeros(1), np.zeros((1, 2))
        load = np.array([1e6, 1e6])
        was = store.sum() * area + load.sum()
        belt = (np.array([depth]), np.array([deep]), np.zeros(1), depth,
                share, start, thick, laid)
        cuts = np.array([wears])
        R.swap(0, 0, cut, belt, load, w, sg, ~sg, solid, 1.0, store, n, rock,
               area, cuts)
        got = np.zeros(2)
        if cut > 0:
            R.take_column(store[0], n, rock[0], cut, got, wears)
        came = np.zeros(2)
        R.rework(store, n, rock, cuts, cell, start, thick, share, laid, area,
                 came)
        gone = store.sum() * area + load.sum() - was - \
            came.sum()
        # what the cut took is in the load already where swap() is called
        gone += got.sum() * area
        return store[0].sum(axis=1), float(thick[0]), gone / was
    mud, sand = (1.0, 19.0), (5.0, 5.0)
    t, k, err = one([mud, sand, (0.0, 4.0)], 8.0)
    check(np.allclose(t, [20, 6, 0, 8]) and abs(err) < 1e-12, 'an old belt of '
          '10 m under 4 m of mud, cut by a river 8 m deep: 6 m of it left, '
          f'the mud over it gone, 8 m of new belt ({np.round(t, 3)})')
    t, k, err = one([mud, sand, (0.0, 4.0)], 8.0, share=0.25)
    check(np.allclose(t, [20, 9, 3, 2]) and abs(err) < 1e-12, 'the river a '
          f'quarter of a cell wide: a quarter of that ({np.round(t, 3)})')
    t, k, err = one([(0.4, 3.6)], 8.0, wears=False)
    check(np.allclose(t, [0, 4]) and k == 4.0 and abs(err) < 1e-12, '4 m of '
          'ground on rock that does not wear: the belt ends on the rock')
    t, k, err = one([(0.4, 3.6)], 8.0)
    check(np.allclose(t, [0, 8]) and abs(err) < 1e-12, 'on rock that wears it '
          'goes on into it')
    t, k, err = one([mud, sand], 8.0, deep=8.0, cut=3.0)
    check(abs(k - 3.0) < 1e-12 and np.allclose(t, [19, 5, 3]) and
          abs(err) < 1e-12, 'the bed falls by 3 m: only the 3 '
          f'm under the old belt are worked over ({np.round(t, 3)})')


def belt_steps():
    out = {}
    for part, steps in ((0.5, 1), (0.25, 1), (0.5, 2), (0.5, 4), (1.0, 1),
                        (4.0, 1)):
        g, sr, src, depth, b = _belt_river(part, 0.03, steps=steps,
                                           times=1.05)
        new = g.strata.layers[:, -1].sum(axis=1, dtype=np.float64)
        cells = sr.belt[0]
        ix = cells % g.nx
        mid = cells[(ix > g.nx // 5) & (ix < 4 * g.nx // 5)]
        n = np.unique(mid % g.nx).size
        v = float(new[mid].sum()) * g.dx / n
        out[part, steps] = v / (b * float((g.h - g.base)[mid].mean()))
        whole = v / b
        err = balance_each(g)
        # A cell wider than the river rises and falls as a whole, its belt
        # takes the share of the river
        if part > 1.0:
            up = float((g.h - g.base)[mid].mean()) - depth
            out[part, steps] = v / (b * depth + g.dx * up)
        check(err < 1e-9 and abs(out[part, steps] - 1.0) < 0.05, f'cells of '
              f'{part:g} widths, {steps} step(s), {sr.parts} parts: belt '
              f'{whole:.3f} m thick over the width, {out[part, steps]:.3f} of '
              f'depth + rise; balance {err:.1e}')


def belt_in_runs():
    sets = ['--set', 'channel[1].belt_to_depth=true', '--set',
            'channel[1].full_width=true']
    for name, what in (('25', 'compaction'), ('53', 'tracking of sources')):
        code, log, path, _ = example(name, 6, more=sets)
        err = re.findall(r'largest error (\S+)', log)
        done = re.findall(r'(\S+) km3 of ground worked over', log)
        check(code == 0 and err and max(map(float, err)) < 1e-6 and done,
              f'example {name} ({what}) with belts: largest error '
              f'{max(map(float, err)) if err else log[-300:]}, worked over '
              f'{done} km3')
    d = tempfile.mkdtemp(prefix='rivers_')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    mud = ['--set', 'channel[1].flood_mud_length=1500', '--set',
           'channel[1].flood_mud_far_share=0.1']
    files = []
    for again in ([], ['--restart', os.path.join(d, 'small_2.ckpt')]):
        code, log, path, _ = example('small', 4, more=sets + mud + [
            '--set', 'channel[1].bank_migration=0.01'] + again, extra=more,
            out=d)
        if code:
            check(False, log[-400:])
            return
        with open(path, 'rb') as f:
            files.append(f.read())
    check(files[0] == files[1], 'small river with belts, flood mud and bends, '
          'restart after step 2 of 4: the same bytes')
    # The file: sand under the surface, from the horizons as a reader places
    # them, against what the river laid
    from sedarch.io.result_file import read_result
    res = read_result(path)
    top = np.array([la.surface for la in res.layers], float)
    low = top - np.moveaxis(np.array(res.shift, float), 2, 0)
    low = np.minimum.accumulate(low[::-1], axis=0)[::-1]
    flat = np.minimum.accumulate(top[::-1], axis=0)[::-1]
    sand = np.array([la.sed[0] for la in res.layers[1:]])
    a = float((np.diff(low, axis=0) * sand).sum())
    b = float((np.diff(flat, axis=0) * sand).sum())
    check(np.diff(low, axis=0).min() >= 0 and a > b, 'the result file: sand '
          f'of the first class in the layers {a:.0f} m over all nodes, '
          f'without its HORIZON_SHIFT {b:.0f} m')
    code, log, _, _ = example('small', 1, more=sets[:2], extra='[structure]\n'
                              'fold_layers = true\n')
    check(code != 0 and 'belt_to_depth' in log, 'with fold_layers it is '
          'refused')


def _top(ln, flip, y0):
    """Top of the bend, between the points of the line"""
    v = flip * (ln.y - y0)
    i = int(np.argmax(v))
    c2, c1 = 0.5 * (v[i + 1] + v[i - 1]) - v[i], 0.5 * (v[i + 1] - v[i - 1])
    return float(v[i] - c1 * c1 / (4 * c2))


def _one_bend(speed, years, cell=0.25, step=BN.STEP, ground=None, flip=1.0,
              bank=True, made=None, track=None):
    """How far (m) the top of one bend moves; ground: (height of the bank
    (depths), rock (depths above the bed) or None[, distance to the bank (m)]);
    made: what the ground is made of, _made(...); track: a list for (way of the
    top, its speed over that at full speed), one for each step"""
    b, h = 400.0, 5.0
    x = np.arange(0.0, 90 * b, b / 8)
    y = 2 * b * np.exp(-((x - 60 * b) / (4.8 * b)) ** 2)
    size = cell * b
    nx, ny = int(100 * b / size), int(50 * b / size)
    y0 = 25 * b
    bk = BN.Bank(-0.5 * size, -0.5 * size, size, nx, ny) if bank else None
    ln = BN.Line(x, y0 + flip * y, b, h, 0.004, 0.05, old_speed=speed,
                 bank=bk, step=step)
    first = _top(ln, flip, y0)
    land = None
    if ground is not None:
        high = (ground[0] - 1.0) * h
        z = np.zeros((ny, nx)) + high
        if len(ground) > 2:
            away = flip * (np.arange(ny) * size - y0) - first - 0.5 * b
            z[away < ground[2]] = 0.0
        level = np.full(nx * ny, np.nan)
        t = np.linspace(0, 1, 40 * ln.x.size)
        s = np.linspace(0, 1, ln.x.size)
        for px, py in zip(np.interp(t, s, ln.x), np.interp(t, s, ln.y)):
            level[BN._cell(px, py, size, nx, ny)] = 0.0
        rock = None if ground[1] is None else np.full(
            nx * ny, (ground[1] - 1.0) * h)
        land = BN.Ground(z.ravel(), level, size, nx, ny, rock, layers=None if
                         made is None else made(flip * (
                             np.repeat(np.arange(ny), nx) * size - y0)
                             - first - 0.5 * b, h))
    if track is not None:
        while ln.time < years:
            i = int(np.argmax(flip * (ln.y - y0)))
            y1, r = flip * ln.y[i], abs(ln.rates()[0][i])
            dt = 0.2 * ln.largest_step()
            ln.advance(dt, land)
            if ln.x.size > i:
                track.append((_top(ln, flip, y0) - first,
                              (flip * ln.y[i] - y1) / (r * dt)))
    elif land is None:
        ln.advance(years)
    else:
        ln.advance(years, land)
    return _top(ln, flip, y0) - first


def _strip_of_bends(speed, cell, seeds):
    """Width (widths) of the ground a river with bends has passed in 1000
    years, mean over the seeds"""
    out = []
    for seed in range(seeds):
        b = 2000.0
        rng = np.random.default_rng(seed)
        x = np.arange(0.0, 70 * b, b / 4)
        y = np.convolve(rng.standard_normal(x.size), np.ones(9) / 9,
                        'same') * 0.2 * b
        size = cell * b
        bk = BN.Bank(-5 * b, -75 * b, size, int(85 / cell), int(150 / cell))
        seen = BN.Bank(-5 * b, -75 * b, b / 4, 340, 600)
        ln = BN.Line(x, y, b, 8.3, 0.003, 0.06, old_speed=speed, bank=bk)
        ln.advance(1000.0)
        for _ in range(40):
            ln.advance(25.0)
            seen.mark(ln.x, ln.y, b)
        inside = np.array([[seen.slot[iy, ix] >= 0 and seen.dist[
            seen.slot[iy, ix]].min() <= 0 for ix in range(180, 300)]
            for iy in range(600)])
        out.append(inside.sum(0).mean() / 4)
    return float(np.mean(out))


def slow_banks():
    full = _one_bend(1.0, 40.0)
    for speed in (1.0, 0.5, 0.3, 0.1):
        got = {(cell, step): _one_bend(speed, 40.0 / speed, cell, step) / full
               for cell, step in ((0.25, BN.STEP), (0.125, BN.STEP),
                                  (0.5, BN.STEP), (2.0, BN.STEP),
                                  (0.25, BN.STEP / 2))}
        worst = max(abs(v - 1.0) for v in got.values())
        check(worst <= 0.1, f'speed {speed:g} in fresh ground, {full:.0f} m '
              'at full speed: moved in 1/speed times the time ' +
              ', '.join(f'{v:.3f}' for v in got.values()) + ' of that (cells '
              'of 1/4, 1/8, 1/2, 2 widths; step halved)')
    a, c = (_strip_of_bends(0.3, cell, 6) for cell in (0.5, 0.125))
    wide = _strip_of_bends(1.0, 0.25, 6)
    check(abs(a / c - 1.0) <= 0.15 and a < 0.7 * wide, 'strip passed over in '
          f'1000 years at 0.3: {a:.1f} widths on cells of 1/2, {c:.1f} on 1/8 '
          f'width; at full speed {wide:.1f}')


def high_banks():
    for cell in (0.125, 0.25, 2.0):
        full = _one_bend(1.0, 40.0, cell, ground=(1.0, None), bank=False)
        got = [_one_bend(1.0, 40.0 * max(a, 1.0), cell, ground=(a, None),
                         bank=False, step=s, flip=f) / full
               for a, s, f in ((0.5, BN.STEP, 1), (2.0, BN.STEP, 1),
                               (4.0, BN.STEP, 1), (4.0, BN.STEP / 2, 1),
                               (4.0, BN.STEP, -1))]
        check(max(abs(v - 1.0) for v in got) < 0.02, 'banks of 0.5, 2 and 4 '
              'depths (4 also with the step halved and mirrored), 1, 2 and 4 '
              'times the time: the bend moves ' + ', '.join(
                  f'{v:.3f}' for v in got) + ' of its way at 1 depth, cells '
              f'of {cell:g} widths')
    full = _one_bend(1.0, 40.0, ground=(1.0, None), bank=False)
    half = _one_bend(1.0, 80.0, ground=(1.0, 0.5), bank=False) / full
    low = _one_bend(1.0, 40.0, ground=(1.0, -0.5), bank=False) / full
    all_ = _one_bend(1.0, 40.0, ground=(1.0, 1.0), bank=False) / full
    check(abs(half - 1.0) < 0.02 and abs(low - 1.0) < 1e-9 and all_ == 0,
          'rock that does not wear up to half the bank: half the speed '
          f'({half / 2:.3f}); below the bed of the river: {low:.3f}; all of '
          f'the bank: {all_:.0f}')
    # A wall of 4 depths ahead: full speed to it, slow from there on. Where
    # it starts is known to a cell.
    free = _one_bend(1.0, 80.0, ground=(1.0, None), bank=False)
    way = 0.4 * free
    cells = (0.25, 0.125, 0.0625, 0.03125)
    got = [_one_bend(1.0, 80.0, c, ground=(4.0, None, way), bank=False)
           for c in cells]
    check(all(way - c * 400 <= v <= way + 0.4 * (free - way) + c * 400
              for v, c in zip(got, cells)), f'a wall {way:.0f} m ahead: the '
          'bend has moved ' + ', '.join(f'{v:.0f}' for v in got) + ' m (cells '
          f'of 1/4, 1/8, 1/16, 1/32 width), {free:.0f} m without it')
    ln = long_line(5000.0, 0.02, BN.SPACING, 1, (1.0,))[0]
    b = ln.b
    nx, ny = 540, 1200
    z = np.full(nx * ny, 0.5 * ln.h)
    level = np.full(nx * ny, np.nan)
    off = 300 * b
    ln.y = ln.y + off
    for _ in range(200):
        level[:] = np.nan
        for px, py in zip(np.interp(np.arange(0, ln.x.size, 0.1), np.arange(
                ln.x.size), ln.x), np.interp(np.arange(0, ln.x.size, 0.1),
                                             np.arange(ln.x.size), ln.y)):
            level[BN._cell(px, py, b / 2, nx, ny)] = 0.0
        ln.advance(50.0, BN.Ground(z, level, b / 2, nx, ny))
    check(len(ln.cutoffs) > 0 and np.isfinite(ln.x).all(),
          f'{len(ln.cutoffs)} necks cut in 10 000 years between banks of 1.5 '
          'depths')


def _between_walls(slow, dx_of=0.25, years=400.0):
    """A bending river in a slot 3 widths wide between banks 3 depths high"""
    q = 2000.0
    rv, s, depth, _ = balanced(q, 0.3e-3)
    b = rv.width
    dx = dx_of * b
    nx, ny = int(60 / dx_of), int(24 / dx_of) | 1
    y = (np.arange(ny) - ny // 2) * dx
    z = 60.0 + (nx - np.arange(nx))[:, None] * dx * s * np.ones(ny)
    z += np.random.default_rng(1).standard_normal((nx, ny)) * 0.05 * depth
    z += np.where(np.abs(y) > 1.5 * b, 3.0 * depth, 0.0)
    g = Grid(z, dx, bed=60.0, fractions=(0.3, 0.7), diameters=[0.3, 0.02])
    src = R.Source((ny // 2) * nx + 1, q, np.array(_fed(q, 1.0)), 0.1, 1.0,
                   1e9, 's', bend_k=0.08, full_width=True, to_depth=True,
                   bank_height=slow)
    sr = R.SourceRun()
    kept = {}
    first = R._apply

    def look(h, strata, p, *a):  # what stands in the river after a part
        first(h, strata, p, *a)
        if sr.swept is not None and sr.reaches:
            c = np.concatenate([r.cells for r in sr.reaches.values()])
            under = np.flatnonzero(sr.swept)
            ix, iy = under % nx, under // nx
            under = under[(ix > 0) & (ix < nx - 1) & (iy > 0) &
                          (iy < ny - 1)]
            near = c[np.argmin(np.hypot(
                (under % nx)[:, None] - c % nx,
                (under // nx)[:, None] - c // nx), axis=1)]
            kept['most'] = max(kept.get('most', 0.0), float(
                (h[under] - h[near]).max()) / depth)
    R._apply = look
    try:
        R.run_source(g.h, g.strata, src, sr, g.st, years / 1000.0 * KA,
                     -100.0, g.work, g.said.append)
    finally:
        R._apply = first
    g.supplied = src.supply * years / 1000.0 * KA
    g.runs = {0: sr}
    wall = np.abs(np.arange(ny) - ny // 2) * dx > 1.5 * b
    cut = np.maximum(g.h0 - g.h, 0).reshape(ny, nx)
    return g, sr, (cut[wall] > depth).sum() * dx * dx / (nx * dx * b), kept


def bank_into_load():
    # Ground passed over 2, 8 and 20 cells from a course, high ground beside
    # it that was not
    nx = ny = 120
    course = 60 * nx + np.arange(5, 41)
    h = np.zeros(nx * ny)
    h[course[0] + 2 * nx:course[0] + 2 * nx + 30] = 50.0
    swept = np.zeros(nx * ny, bool)
    swept[course] = True
    swept[[62 * nx + 20, 68 * nx + 20, 80 * nx + 20]] = True
    taken = np.zeros(nx * ny, bool)
    taken[course] = True
    _, mem = R.strips(h, nx, ny, course[:-1], np.full(35, 1.0), 4.0, 1.0,
                      5.0, -1.0, taken, swept)
    check(np.unique(mem).size == mem.size == 38 and
          {62 * nx + 20, 68 * nx + 20, 80 * nx + 20} <= set(mem.tolist()),
          'the bed is the ground passed over, however far or high, once each: '
          f'{mem.size} cells of 38')
    wide = {}
    for slow in (True, False):
        g, sr, wide[slow], kept = _between_walls(slow)
        err, hole = balance_each(g), _columns_whole(g)
        check(err < 1e-9 and hole < 1e-9, f'banks of 4 depths, bank_height '
              f'{"on" if slow else "off"}: {wide[slow]:.2f} widths of them '
              f'taken in 400 years; each sediment laid + lost = supply + '
              f'taken, {err:.1e}; columns whole to {hole:.1e} m')
        if slow:
            check(kept['most'] < 0.5, 'nothing left standing in the river: '
                  f'at most {kept["most"]:.2f} depths above its bed')


def slow_banks_in_runs():
    sets = ['--set', 'channel[1].full_width=true', '--set',
            'channel[1].bank_migration=0.02', '--set',
            'channel[1].old_bank_speed=0.3']
    for name, what in (('25', 'compaction'), ('53', 'tracking of sources')):
        code, log, _, _ = example(name, 6, more=sets)
        err = re.findall(r'largest error (\S+)', log)
        check(code == 0 and err and max(map(float, err)) < 1e-6 and
              'slowed by high banks' in log,
              f'example {name} ({what}) with bends and slow banks: largest '
              f'error {max(map(float, err)) if err else log[-300:]}')
    d = tempfile.mkdtemp(prefix='rivers_')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    files = []
    for again in ([], ['--restart', os.path.join(d, 'small_2.ckpt')]):
        code, log, path, _ = example('small', 4, more=sets + again, extra=more,
                                     out=d)
        if code:
            check(False, log[-400:])
            return
        with open(path, 'rb') as f:
            files.append(f.read())
    check(files[0] == files[1], 'small river with bends and slow banks, '
          'restart after step 2 of 4: the same bytes')
    code, log, _, _ = example('small', 1, more=['--set',
                                             'channel[1].bank_height=true'])
    check(code != 0 and 'bank_height' in log, 'bank_height without bends is '
          'refused')


def _made(parts, r, m=1.0, beyond=None):
    """Ground of layers (thickness (depths), share of mud in its volume) from
    the top down. beyond: (distance from the bank (m), other parts, distance
    (m)): made of other parts between the two"""
    def make(away, h):
        store = np.zeros((away.size, len(parts), 2))
        here = np.ones(away.size, bool)
        for some, what in ((here, parts),) if beyond is None else (
                (here, parts), ((away >= beyond[0]) & (away < beyond[2]),
                                beyond[1])):
            for j, (t, f) in enumerate(what[::-1]):
                store[some, j] = t * h * (1 - f), t * h * f
        return BN.Layers(store, len(parts), np.tile([1.0, 0.0], (
            away.size, 1)), np.zeros(0, bool), np.array([False, True]),
            m / (1 + m), r)
    return make


def mud_banks():
    r = 0.2

    def want(f, m):
        fr = m / (1 + m)
        return r ** (max(f - fr, 0) / (1 - fr))
    # name, layers, depths of bank, m, mud in the height of the bank
    cases = [('sand', [(3, 0)], 1, 1, 0), ('belt', [(3, .5)], 1, 1, .5),
             ('mud', [(3, 1)], 1, 1, 1),
             ('half mud, m = 0.25', [(3, .5)], 1, .25, .5),
             ('3/4 mud', [(3, .75)], 1, 1, .75),
             ('mud 3/4 over sand 1/4', [(.75, 1), (3, 0)], 1, 1, .75),
             ('mud 0.4 over belt 0.6', [(.4, 1), (3, .5)], 1, 1, .7),
             ('mud below the river only', [(1, 0), (3, 1)], 1, 1, 0),
             ('mud 1 over sand 1, bank of 2 depths, m = 0.25',
              [(1, 1), (3, 0)], 2, .25, .5)]
    for name, parts, high, m, f in cases:
        v = want(f, m) / high
        out = []
        for cell, step, flip in ((0.25, BN.STEP, 1), (0.125, BN.STEP, 1),
                                 (1.0, BN.STEP, 1), (0.25, BN.STEP / 2, 1),
                                 (0.25, BN.STEP, -1)):
            full = _one_bend(1.0, 40.0, cell, step, (1.0, None), flip, False)
            out.append(_one_bend(1.0, 40.0 / v, cell, step, (high, None),
                                 flip, False, _made(parts, r, m)) / full)
        check(max(abs(q - 1) for q in out) < 0.02, f'bank of {name}: speed '
              f'{v:.4f}; in 1/speed times the time it moves ' + ', '.join(
                  f'{q:.3f}' for q in out) + ' of the way at full speed '
              '(cells of 1/4, 1/8, 1 width; step halved; mirrored)')
    for cell in (0.125, 0.0625):
        size = cell * 400.0
        track = []
        _one_bend(1.0, 900.0, cell, ground=(1.0, None), bank=False,
                  made=_made([(3, .5)], r, beyond=(300.0, [(3, 1)], 500.0)),
                  track=track)
        way, v = np.array(track).T
        a = v[way < 300 - size]
        c = v[(way > 300 + size) & (way < 500 - size)]
        e = v[way > 500 + size]
        check(min(a.size, c.size, e.size) > 3 and all(
            abs(np.median(q) / w - 1) < 0.02 for q, w in (
                (a, 1), (c, r), (e, 1))), 'belt, 200 m of mud, belt again: '
              f'speed {np.median(a):.3f}, {np.median(c):.3f}, '
              f'{np.median(e):.3f} (cells of {cell:g} widths)')


def _on_mud(r, dx_of=0.25, years=300.0, mud=1.0, q=2000.0, seed=1, pores=None):
    """A bending river on a flat plain with this share of mud"""
    rv, s, depth, _ = balanced(q, 0.3e-3)
    b = rv.width
    dx = dx_of * b
    nx, ny = int(60 / dx_of), int(40 / dx_of) | 1
    rng = np.random.default_rng(seed)
    z = 60.0 + (nx - np.arange(nx))[:, None] * dx * s * np.ones(ny)
    z += rng.standard_normal((nx, ny)) * 0.05 * depth
    g = Grid(z, dx, bed=60.0, fractions=(1 - mud, mud), diameters=[0.3, 0.02])
    if pores is not None:
        g.st.porosity[:] = pores
    src = R.Source((ny // 2) * nx + 1, q, np.array(_fed(q, 1.0)), 0.1, 1.0,
                   1e9, 's', bend_k=0.08, full_width=True, to_depth=True,
                   bank_height=True, mud_speed=r)
    sr = R.SourceRun()
    R.run_source(g.h, g.strata, src, sr, g.st, years / 1000.0 * KA, -100.0,
                 g.work, g.said.append)
    g.belt = R.belt_mud(src, g.st)
    g.supplied = src.supply * years / 1000.0 * KA
    g.runs = {0: sr}
    st = g.strata
    f = np.array([BN.mud_share(st.store[c], st.count, st.basement[c], True,
                               0.9 * depth, ~g.st.sg)
                  for c in range(nx * ny)])
    return g, f


def river_on_mud():
    area = {}
    for r, pores in ((1.0, None), (0.2, None), (0.2, (0.4, 0.6))):
        g, f = _on_mud(r, pores=pores)
        belt = f < 0.75
        q = belt.reshape(g.ny, g.nx)
        inner = np.zeros_like(q)
        inner[1:-1, 1:-1] = (q[1:-1, 1:-1] & q[:-2, 1:-1] & q[2:, 1:-1] &
                             q[1:-1, :-2] & q[1:-1, 2:])
        got = float(np.median(f[inner.ravel()]))
        area[r, pores] = took = belt.mean() * 40
        err, hole = balance_each(g), _columns_whole(g)
        check(abs(got - g.belt) < 0.01 and err < 1e-9 and hole < 1e-9,
              f'mud_bank_speed {r:g}, pores {pores or "alike"}: the belt laid '
              f'has {got:.3f} of mud (set: {g.belt:.3f}), {took:.2f} of 40 '
              f'widths of the plain are belt after 300 years; balance {err:.1e}, columns whole to '
              f'{hole:.1e} m')
    check(area[0.2, None] < area[1.0, None], 'less of the plain of mud is '
          'taken at 0.2 than at 1')


def mud_banks_in_runs():
    sets = ['--set', 'channel[1].full_width=true', '--set',
            'channel[1].bank_migration=0.02', '--set',
            'channel[1].belt_to_depth=true']
    slow = ['--set', 'channel[1].mud_bank_speed=0.2']
    for name, what in (('25', 'compaction'), ('53', 'tracking of sources')):
        code, log, _, _ = example(name, 6, more=sets + slow)
        err = re.findall(r'largest error (\S+)', log)
        check(code == 0 and err and max(map(float, err)) < 1e-6 and
              'in mud at 0.2 of the speed' in log,
              f'example {name} ({what}) with banks slowed by mud: largest '
              f'error {max(map(float, err)) if err else log[-300:]}')
    d = tempfile.mkdtemp(prefix='rivers_')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    files = []
    for again in (slow, slow + ['--restart', os.path.join(d, 'small_2.ckpt')],
                  [], ['--set', 'channel[1].mud_bank_speed=1']):
        code, log, path, _ = example('small', 4, more=sets + again, extra=more,
                                     out=d)
        if code:
            check(False, log[-400:])
            return
        with open(path, 'rb') as f:
            files.append(f.read())
    check(files[0] == files[1], 'small river with banks slowed by mud, '
          'restart after step 2 of 4: the same bytes')
    check(files[2] == files[3] and files[0] != files[2], 'mud_bank_speed 1 '
          'and no key give the same bytes, 0.2 others')
    for bad, why in ((['mud_bank_speed=0.2'], 'without bends'),
                     (['mud_bank_speed=1.5', 'bank_migration=0.02'],
                      'above 1'),
                     (['mud_bank_speed=0', 'bank_migration=0.02'], 'zero'),
                     (['mud_bank_speed=0.2', 'bank_migration=0.02',
                       'old_bank_speed=0.5'], 'with old_bank_speed')):
        code, log, _, _ = example('small', 1, more=[
            x for k in bad for x in ('--set', f'channel[1].{k}')])
        check(code != 0 and 'mud_bank_speed' in log, f'{why}: refused')


# 61 ----------------------------------------------------------------------

def _way_out(z, start, deep=9.0, sea=-1e9, given=None, shut=()):
    """trace() on the surface z (nx, ny) from cell start, or on from the cells
    given; shut: sides without a way out (x0, x1, y0, y1). (cells, kind,
    level, kept)"""
    nx, ny = z.shape
    h = np.ascontiguousarray(z.T, float).ravel()
    work = R._Work(nx, ny, 1)
    stamp = work.new_stamp()
    c = np.arange(nx * ny)
    for side, there in (('x0', c % nx == 0), ('x1', c % nx == nx - 1),
                        ('y0', c // nx == 0), ('y1', c // nx == ny - 1)):
        if side in shut:
            work.wall[there] = stamp
    given = np.array([start] if given is None else given)
    work.cells[:given.size] = given
    work.aside[:given.size] = 0.0
    n, kind, level, _, _, kept = R.trace(
        h, nx, ny, work.cells, given.size, sea, deep, work.wall, stamp,
        work.mark, work.counter, work.region, work.parent, work.place,
        work.hollow, *work.heap, -1, work.aside)
    return work.cells[:n].copy(), kind, level, kept


def _sill(z, start, shut):
    """Height of the water at start when it finds its way off the grid: the
    lowest of the highest points of all ways out (ways grown from the edges,
    without the engine)"""
    nx, ny = z.shape
    top = np.full(z.shape, np.inf)
    out = np.zeros(z.shape, bool)
    out[0] |= 'x0' not in shut
    out[-1] |= 'x1' not in shut
    out[:, 0] |= 'y0' not in shut
    out[:, -1] |= 'y1' not in shut
    closed = np.zeros(z.shape, bool)
    closed[0] |= 'x0' in shut
    closed[-1] |= 'x1' in shut
    closed[:, 0] |= 'y0' in shut
    closed[:, -1] |= 'y1' in shut
    top[out & ~closed] = z[out & ~closed]
    while True:
        p = np.pad(top, 1, constant_values=np.inf)
        low = np.min([p[1 + i:nx + 1 + i, 1 + j:ny + 1 + j]
                      for i in (-1, 0, 1) for j in (-1, 0, 1)], axis=0)
        new = np.where(closed, np.inf, np.minimum(top, np.maximum(low, z)))
        if (new == top).all():
            return float(top[start % nx, start // nx])
        top = new


def _turns(z, x, y, shut):
    """The ground, start and closed sides as they are, mirrored, and turned
    by 90 degrees"""
    nx, ny = z.shape
    yield 'as made', z, y * nx + x, shut, lambda c: (c % nx, c // nx)
    swap = {'y0': 'y1', 'y1': 'y0'}
    yield ('mirrored', z[:, ::-1], (ny - 1 - y) * nx + x,
           [swap.get(s, s) for s in shut],
           lambda c: (c % nx, ny - 1 - c // nx))
    turn = {'x0': 'y0', 'x1': 'y1', 'y0': 'x0', 'y1': 'x1'}
    yield ('turned', z.T, x * ny + y, [turn[s] for s in shut],
           lambda c: (c // ny, c % ny))


def boxed_in():
    # A hook of low ground that leads round to the start of its loop: the only
    # way out is over the course itself, through the gap on its other side
    z = np.full((40, 31), 20.0)
    ring = [(x, 15) for x in range(1, 26)] + \
        [(25, y) for y in range(16, 26)] + \
        [(x, 25) for x in range(24, 13, -1)] + \
        [(14, y) for y in range(24, 15, -1)]
    for k, (x, y) in enumerate(ring):
        z[x, y] = 10.0 - 0.01 * k
    for k, y in enumerate(range(14, -1, -1)):
        z[14, y] = 9.95 - 0.01 * k  # leaves the first leg of the loop
    for name, g, start, shut, xy in _turns(z, 1, 15, ['x0']):
        # the river comes down the loop, as after a change of the ground
        at = {xy(c): c for c in range(z.size)}
        c, kind, _, kept = _way_out(g, start, shut=shut,
                                    given=[at[p] for p in ring])
        x, y = xy(c)
        check(kind == 2 and kept in (14, 15) and c.size == kept + 15 and
              len(set(c.tolist())) == c.size and x[-1] == 14 and
              y[-1] == 0, f'a loop that closes on itself, {name}: cut off, '
              f'{len(ring)} cells become {c.size}, {kept} of them kept')
    # Two hollows in one: the ground between them is lower than the sill
    for sill, kind_ in ((14.0, 2), (30.0, 1)):
        z = np.full((60, 31), 40.0)
        z[1:59, 10:21] = 12.0
        z[10:25, 10:21] = 11.0
        z[30:45, 10:21] = 10.5
        z[1:10, 10:21] = 13.0
        z[59, 10:21] = sill
        for name, g, start, shut, xy in _turns(z, 1, 15, ['x0']):
            c, kind, level, _ = _way_out(g, start, shut=shut)
            check(kind == kind_ and level == sill, f'hollow with a sill '
                  f'{sill - 10.5:g} m above its floor, {name}: ' + (
                      'the river goes on over the sill' if kind == 2 else
                      f'a lake up to {level:g} m'))
    # Flat rough ground between uplands: the river leaves where the water
    # would, and never over the uplands
    nx, ny = 140, 60
    most, worst, off = 0.0, 0.0, 0
    for noise in (0.25, 1.0):
        for seed in range(10):
            z = -np.arange(nx)[:, None] * 0.04 + noise * \
                np.random.default_rng(seed).standard_normal((nx, ny))
            z[:, :8] += 20.0
            z[:, -8:] += 20.0
            for _, g, start, shut, xy in _turns(z, 1, 30, ['x0']):
                c, kind, _, _ = _way_out(g, start, shut=shut)
                x, y = xy(c)
                top = float(z[x, y].max())
                worst = max(worst, abs(top - max(_sill(g, start, shut),
                                                 z[1, 30])))
                off += int(kind != 2 or x[-1] != nx - 1 or (y < 8).any() or
                           (y >= ny - 8).any() or
                           len(set(c.tolist())) < c.size)
                most = max(most, np.hypot(np.diff(x), np.diff(y)).sum() / nx)
    check(off == 0 and worst < 1e-9, '20 rough plains between uplands, each '
          'also mirrored and turned: out at the low end every time, highest '
          f'point of the course that of the lowest way out to {worst:.0e} m; '
          f'longest course {most:.2f} times the valley')
    # Jumps of the course
    a = 50 * 100 + np.arange(100)
    b = np.where(np.arange(100) < 50, a, a + 100 * np.minimum(
        np.arange(100) - 49, 20))
    for old, new, sea, want, text in (
            (a, a + 200, False, False, 'moved by 2 cells'),
            (a[:40], a, False, False, 'gone on beyond its end'),
            (a, a[:40], True, False, 'ended sooner in the sea'),
            (a, a[:40], False, True, 'ended sooner in a lake'),
            (a, b, True, True, 'another way over half its length')):
        check(R._jumped(old, new, 100, 5.0, sea) == want,
              f'course {text}: {"a" if want else "no"} jump')


# 62 to 64 ----------------------------------------------------------------

def _keyhole(b, x0, y0, gap, radius=5.0, leg=3.0, end=45.0):
    """Line of a river along x with one loop to its left: two legs gap widths
    apart and most of a circle; lengths in widths b, x0 and y0 (m) its start"""
    a = math.asin(0.5 * gap / radius)
    t = np.linspace(-0.5 * math.pi - a, -2.5 * math.pi + a, 200)
    cy = leg + radius * math.cos(a)
    x = np.concatenate(([0.0], 25.0 + radius * np.cos(t), [end]))
    y = np.concatenate(([0.0], cy + radius * np.sin(t), [0.0]))
    x = np.insert(x, [1, x.size - 1], [25.0 - 0.5 * gap, 25.0 + 0.5 * gap])
    y = np.insert(y, [1, y.size - 1], [0.0, 0.0])
    return x0 + x * b, y0 + y * b


def _old_bed(loop, after, b, dx, nx, ny, fine=0.008):
    """Part of each cell in the old bed that fills, from points on a fine
    grid (without the engine)"""
    def off(px, py, x, y):
        d = np.full(px.shape, np.inf)
        for i in range(x.size - 1):
            u = np.array([x[i + 1] - x[i], y[i + 1] - y[i]])
            t = np.clip(((px - x[i]) * u[0] + (py - y[i]) * u[1]) /
                        max(u @ u, 1e-300), 0.0, 1.0)
            d = np.minimum(d, np.hypot(px - x[i] - t * u[0],
                                       py - y[i] - t * u[1]))
        return d
    m = int(math.ceil(dx / (fine * b)))
    out = np.zeros(nx * ny)
    at = ((np.arange(m) + 0.5) / m - 0.5) * dx
    ax, ay = np.meshgrid(at, at)
    for c in range(nx * ny):
        px, py = c % nx * dx, c // nx * dx
        if px < loop[0].min() - b - dx or px > loop[0].max() + b + dx or \
                py < loop[1].min() - b - dx or py > loop[1].max() + b + dx:
            continue
        near = np.hypot(loop[0] - px, loop[1] - py).min()
        if near > b + 1.5 * dx:
            continue
        out[c] = ((off(px + ax, py + ay, *loop) <= 0.5 * b) & (
            off(px + ax, py + ay, *after) > 3.5 * b)).mean()
    return out


def plug_shape():
    b = 100.0
    x, y = _keyhole(b, 0.0, 1000.0, 0.9)
    line = BN.Line(x, y, b, 5.0, 0.004, 0.05)
    line.keep_loops = True
    line.advance(1e-6)
    check(len(line.loops) == 1 and len(line.cutoffs) == 1, 'one cutoff, one '
          'loop kept')
    loop, after, width, _ = line.loops[0]
    whole = []
    for part in (1.0, 0.5, 0.25, 4.0):
        dx = part * b
        nx, ny = int(4600 / dx) + 1, int(2600 / dx) + 1
        cells, share, along = BN.loop_cover(loop, after, width, dx, nx, ny)
        want = _old_bed(loop, after, b, dx, nx, ny)
        got = np.zeros(nx * ny)
        got[cells] = share
        whole.append(share.sum() * part ** 2)
        check(abs(share.sum() / want.sum() - 1.0) < 0.01 and
              np.abs(got - want).max() < 0.03 and
              (np.diff(along) >= 0).all(),
              f'cells of {part:g} widths: old bed that fills '
              f'{whole[-1]:.2f} width x width, counted from points '
              f'{want.sum() * part ** 2:.2f}; a cell at most '
              f'{np.abs(got - want).max():.3f} off')
        turned, s2, _ = BN.loop_cover(loop[::-1], after[::-1], width, dx, ny,
                                      nx)
        t = np.zeros(nx * ny)
        t[turned] = s2
        top = (ny - 1) * dx
        flat, s3, _ = BN.loop_cover((loop[0], top - loop[1]),
                                    (after[0], top - after[1]), width, dx, nx,
                                    ny)
        f = np.zeros(nx * ny)
        f[flat] = s3
        worst = max(np.abs(t.reshape(nx, ny).T.ravel() - got).max(),
                    np.abs(f.reshape(ny, nx)[::-1].ravel() - got).max())
        check(worst < 1e-9, f'    turned and mirrored: the same to '
              f'{worst:.0e}')
    check(np.ptp(whole) < 0.01 * whole[0], 'the same on all these cells')


def _made_loop(mud=2.0, years=60.0, way='', plugs=True, part=0.25,
               watch=None):
    """A river of 2000 m3/s that cuts off one loop at once, on level ground
    across and the river's own slope along it. mud: parts in the supply for
    each of sand. way: '', 'mirrored' or 'turned'"""
    q = 2000.0
    rv, s, depth, cf = balanced(q, 0.3e-3)
    b = rv.width
    dx = part * b
    nx, ny = int(45 / part), int(26 / part) | 1
    z = 60.0 + (nx - np.arange(nx))[:, None] * dx * s * np.ones(ny)
    iy = int(round(6 / part))
    x, y = _keyhole(b, dx, iy * dx, 0.9)
    if way == 'mirrored':
        y, iy = (ny - 1) * dx - y, ny - 1 - iy
    start = iy * nx + 1
    if way == 'turned':
        z, x, y, start = z.T.copy(), y, x, nx_of(ny, iy)
    g = Grid(z, dx, bed=60.0, fractions=(0.5, 0.5), diameters=[0.3, 0.02])
    sand = _fed(q, 1.0)[0]
    src = R.Source(start, q, np.array([sand, mud * sand]), 0.1, 1.0, 1e9,
                   's', bend_k=0.02, full_width=True, to_depth=True,
                   bank_height=True, mud_speed=0.5, plugs=plugs)
    line = BN.Line(x, y, b, depth, cf, 0.02)
    cells, _ = R.raster(line.x, line.y, dx, g.nx, g.ny, g.h, -100.0, start)
    sr = R.SourceRun(dt=1e5)
    sr.reaches[start] = R.Reach(cells, np.zeros(cells.size), line)
    new, g.expect, g.loops, g.lakes = R._new_loops, 0.0, 0, 0
    g.shape, g.most_open, g.open_parts = None, 0.0, 0

    def look(h, line, *a):
        loop, after, width, _ = line.loops[0]
        if g.shape is None:
            g.shape = _old_bed(loop, after, width, dx, g.nx, g.ny)
        g.loops += len(line.loops)
        new(h, line, *a)
    first = R._apply

    def apply(h, strata, p, sr, *a):
        first(h, strata, p, sr, *a)
        hole = sum(float(lp.want[lp.is_open()].sum()) for lp in sr.loops)
        g.most_open = max(g.most_open, hole * dx * dx)
        g.open_parts += hole > 0
        g.lakes += bool(p['spread'])
        if watch is not None:
            watch(g, sr)
    R._new_loops, R._apply = look, apply
    try:
        R.run_source(g.h, g.strata, src, sr, g.st, years / 1000.0 * KA,
                     -100.0, g.work, g.said.append)
    finally:
        R._new_loops, R._apply = new, first
    g.supplied = src.supply * years / 1000.0 * KA
    g.runs = {0: sr}
    g.src, g.depth, g.b = src, depth, b
    return g, sr


def nx_of(nx, ix):
    """Cell number of column ix in the second row of a grid nx wide"""
    return nx + ix


def _upper(g, share=0.9):
    """Share of mud in the upper part (share of the depth) of every column"""
    st = g.strata
    return np.array([BN.mud_share(st.store[c], st.count, st.basement[c], True,
                                  share * g.depth, ~g.st.sg)
                     for c in range(g.h.size)])


def plugs_fill():
    g, sr = _made_loop()
    dx2 = g.dx ** 2
    want = g.shape.sum() * dx2 * g.depth
    err, hole = balance_each(g), _columns_whole(g)
    check(sr.plugs == 1 and g.loops == 1 and
          abs(sr.plug_mud / want - 1.0) < 0.02 and
          abs(sr.plug_mud / sr.plug_dug - 1.0) < 1e-9,
          f'plug of {sr.plug_mud * 1e-6:.3f} million m3: old bed beyond three '
          f'widths times the depth is {want * 1e-6:.3f}; full after '
          f'{sr.plug_time / 3.15576e7:.2f} years')
    check(err < 1e-9 and hole < 1e-9, f'balance of each sediment {err:.1e}, '
          f'columns whole to {hole:.1e} m')
    f = _upper(g)
    full, off = g.shape > 0.999, g.shape == 0
    without, _ = _made_loop(plugs=False)
    check(f[full].min() > 0.998, f'{full.sum()} cells wholly in the old bed: '
          f'mud share {f[full].min():.4f} at least in the upper 0.9 depth')
    d = np.abs(g.h - without.h)[g.shape > 0].max()
    note(f'surface over the plug against a run without: at most {d:.2g} m')
    f0 = _upper(without)
    note(f'mean mud share there without plugs {f0[full].mean():.2f}; other '
         f'ground changes by {np.abs(f - f0)[off].mean():.2g} in the mean')
    part = (g.shape > 0.05) & (g.shape < 0.95)
    rest = f0[part]
    fit = g.shape[part] + (1.0 - g.shape[part]) * rest
    check(np.abs(f[part] - fit).max() < 0.06, 'cells partly in it: the mud of '
          'their part, mixed with the rest (at most '
          f'{np.abs(f[part] - fit).max():.3f} off)')
    # Too little mud
    short, s2 = _made_loop(mud=0.05, years=400.0)
    err, hole = balance_each(short), _columns_whole(short)
    check(s2.plugs == 1 and abs(s2.plug_mud / sr.plug_mud - 1.0) < 0.01 and
          short.open_parts > 3 and s2.plug_time > 2.0 * sr.plug_time and
          err < 1e-9 and hole < 1e-9,
          f'a fortieth of the mud in the supply: the same plug '
          f'({s2.plug_mud / sr.plug_mud:.4f} of it) after '
          f'{s2.plug_time / 3.15576e7:.1f} years and {short.open_parts} parts '
          f'with a lake, at most {short.most_open / s2.plug_mud:.2f} of it; '
          f'balance {err:.1e}, columns {hole:.1e} m')
    check(short.lakes == 0, 'the open loop never took the river in')
    # Mirrored and turned
    for way in ('mirrored', 'turned'):
        m, s3 = _made_loop(way=way)
        a = _upper(m).reshape(m.ny, m.nx)
        a = a[::-1] if way == 'mirrored' else a.T
        d = np.abs(a.ravel() - f)[g.shape > 0].max()
        check(abs(s3.plug_mud / sr.plug_mud - 1.0) < 1e-3 and d < 0.02,
              f'{way}: plug {s3.plug_mud / sr.plug_mud:.5f} of the first, mud '
              f'share of its cells at most {d:.1e} off')
    # Cells
    vol = [_made_loop(part=p)[1].plug_mud for p in (1.0, 0.5)] + [sr.plug_mud]
    check(np.ptp(vol) < 0.03 * vol[-1], 'cells of 1, 1/2 and 1/4 width: plug '
          + ', '.join(f'{v / vol[-1]:.3f}' for v in vol))


def plug_cut_again():
    g, sr = _made_loop()
    x, y = _keyhole(g.b, g.dx, int(round(6 / 0.25)) * g.dx, 1.6)
    (start, r), = sr.reaches.items()
    line = BN.Line(x, y, g.b, g.depth, r.line.cf, 1e-9)
    cells, _ = R.raster(line.x, line.y, g.dx, g.nx, g.ny, g.h, -100.0, start)
    sr.reaches = {start: R.Reach(cells, np.zeros(cells.size), line)}
    g.src.bend_k = 1e-9
    under = np.zeros(g.h.size, bool)
    under[cells] = g.shape[cells] > 0.999
    before = _upper(g)[under].mean()
    more = 0.3
    R.run_source(g.h, g.strata, g.src, sr, g.st, more * KA, -100.0, g.work,
                 g.said.append)
    g.supplied = g.supplied + g.src.supply * more * KA
    after = _upper(g)[under].mean()
    belt = R.belt_mud(g.src, g.st)
    err = balance_each(g)
    check(before > 0.999 and abs(after - belt) < 0.05 and err < 1e-9 and
          _columns_whole(g) < 1e-9, f'the river back in the old loop: mud in '
          f'its bed {before:.3f} -> {after:.3f} (belt {belt:.3f}), the mud of '
          f'the plug went on with the load, balance {err:.1e}')


def plugs_in_runs():
    # A river small enough to cut loops off in a short run
    sets = ['--set', 'channel[1].full_width=true', '--set',
            'channel[1].bank_migration=0.3', '--set',
            'channel[1].belt_to_depth=true', '--set',
            'channel[1].mud_bank_speed=0.5']
    plug = ['--set', 'channel[1].mud_plugs=true']
    for name, what, extra in (
            ('25', 'compaction', ''), ('small', 'tracking of sources',
             '[provenance]\nbasement = "old"\nchannel = ["river"]\n')):
        code, log, _, _ = example(name, 6, more=sets + plug, extra=extra)
        err = re.findall(r'largest error (\S+)', log)
        full = re.findall(r'(\d+) loop\(s\) cut off filled with (\S+) km3',
                          log)
        check(code == 0 and err and max(map(float, err)) < 1e-6 and full and
              sum(float(v) for _, v in full) > 0,
              f'example {name} ({what}) with mud plugs {full}: largest '
              f'error {max(map(float, err)) if err else log[-300:]}')
    d = tempfile.mkdtemp(prefix='rivers_')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    files = []
    for again in (plug, plug + ['--restart', os.path.join(d, 'small_2.ckpt')],
                  [], ['--set', 'channel[1].mud_plugs=false']):
        code, log, path, _ = example('small', 4, more=sets + again, extra=more,
                                     out=d)
        if code:
            check(False, log[-400:])
            return
        with open(path, 'rb') as f:
            files.append(f.read())
    check(files[0] == files[1], 'small river with mud plugs, restart after '
          'step 2 of 4: the same bytes')
    check(files[2] == files[3] and files[0] != files[2], 'mud_plugs = false '
          'and no key give the same bytes, true others')
    # Loops still open in the state that is saved
    import copy
    import pickle
    for years in (3.0,):
        a, sa = _made_loop(mud=0.0, years=years)
        still = len(sa.loops)
        b = copy.copy(a)
        b.h, b.strata = a.h.copy(), pickle.loads(pickle.dumps(a.strata))
        sb = pickle.loads(pickle.dumps(sa))
        for g, sr in ((a, sa), (b, sb)):
            R.run_source(g.h, g.strata, g.src, sr, g.st, 0.05 * KA, -100.0,
                         R._Work(g.nx, g.ny, 2), g.said.append)
        check(still == 1 and (a.h == b.h).all() and
              (a.strata.layers == b.strata.layers).all(),
              'saved while a loop is open, read again: the same bytes')
    for bad, why in ((['mud_plugs=true', 'belt_to_depth=true'],
                      'without bends'),
                     (['mud_plugs=true', 'bank_migration=0.02'],
                      'without belt_to_depth')):
        code, log, _, _ = example('small', 1, more=[
            x for k in bad for x in ('--set', f'channel[1].{k}')])
        check(code != 0 and 'mud_plugs' in log, f'{why}: refused')


def _over_bank(n, high=5.0, flip=False, turn=False, k=0.0, further=(),
               far=None, only=None, runs=3):
    """A straight river n cells wide on a plain that falls along it and a
    little to one side, its bed high (m) above the plain, which has risen
    enough to be left at 1/6 of its way (and at the shares further). far: the
    bed is so high (m) from half its way on, and the plain falls to the bed
    from both sides; only (share, m): the bed is that
    high between that share of its way and 3 widths on. Returns (course at the
    end, bed, cells from the source to the change, SourceRun, grid), all
    turned back"""
    q = 2000.0
    rv, s, depth, _ = balanced(q, 0.3e-3)
    dx = rv.width / n
    nx, ny = 60 * n, 30 * n | 1
    mid = ny // 2
    x, y = np.arange(nx) * dx, (np.arange(ny) - mid) * dx
    top = np.full(nx, high)
    if far is not None:
        top[nx // 2:] = far
    if only is not None:
        i = int(only[0] * nx)
        top[i:i + 3 * n] = only[1]
    z = 50.0 + (x[-1] - x)[:, None] * s + 0.2 * s * (
        y if far is None else np.abs(y))[None]
    way = [(i, mid) for i in range(1, nx - 1)]

    def turned(i, j):
        j = ny - 1 - j if flip else j
        return (ny - 1 - j, i) if turn else (i, j)
    ii, jj = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
    a, b = turned(ii, jj)
    mx, my = (ny, nx) if turn else (nx, ny)
    cells = np.array([v * mx + u for u, v in (turned(*w) for w in way)])
    # the cells the river takes for its bed on even ground
    course = np.zeros(mx * my, np.bool_)
    course[cells] = True
    _, bed = R.strips(np.zeros(mx * my), mx, my, cells, np.ones(cells.size) *
                      dx, rv.width, dx, depth, -1e4, course)
    own = np.zeros(mx * my, bool)
    own[cells if n == 1 else bed] = True
    own = own.reshape(my, mx).T[a, b]
    own[-2:] = own[-3]  # out to the edge
    z = np.where(own, 50.0 + (x[-1] - x)[:, None] * s + top[:, None], z)
    zt = np.empty((mx, my))
    zt[a, b] = z
    g = Grid(zt, dx, bed=30.0, fractions=(0.5, 0.5), diameters=[0.3, 0.02])
    at = nx // 6
    rise = np.zeros(cells.size)
    for i in (at, *(int(f * nx) for f in further)):
        rise[i] = 0.9 * depth  # over the 0.8 at which it is left
    src = R.Source(int(cells[0]), q, np.array(_fed(q)), 0.1, 1.0,
                   R.AVULSION_DEPTHS, 's', bend_k=k, full_width=True)
    sr = R.SourceRun()
    sr.reaches[int(cells[0])] = R.Reach(cells, rise)
    for _ in range(runs):  # some minutes: the ground stays as it is
        R.run_source(g.h, g.strata, src, sr, g.st, 100.0, -1e4, g.work,
                     g.said.append)
    back = np.empty(g.nx * g.ny, np.int64)  # number of a cell -> x, y before
    back[(b * g.nx + a).ravel()] = (jj * nx + ii).ravel()
    c = back[sr.last[0]]
    return np.stack((c % nx, c // nx), 1), own, at, sr, g


def _left(way, own, at):
    """(cells along from the change to the first cell beyond the bed, cells
    beyond it in all, the side)"""
    out = ~own[way[:, 0], way[:, 1]]
    if not out.any():
        return None, 0, 0
    i = int(np.argmax(out))
    return int(way[i, 0]) - at - 1, int(out.sum()), \
        int(np.sign(way[i, 1] - own.shape[1] // 2))


def leaves_its_bed():
    for k in (0.0, 0.05):
        bad, first = [], {}
        for n in (1, 2, 3, 4, 5, 6, 8, 16):
            for flip in (False, True):
                for turn in (False, True):
                    way, own, at, sr, g = _over_bank(n, 5.0, flip, turn, k)
                    along, out, side = _left(way, own, at)
                    # without bends: taken again from the start
                    if out < 20 * n or side != -1 or sr.avulsions != 1 or (
                            k > 0 and abs(along) > n / 2 + 1):
                        bad.append((n, flip, turn, along, out, side,
                                    sr.avulsions))
                    first.setdefault(n, set()).add(tuple(map(tuple, way)))
        # an even number of cells does not lie the same on both sides
        same = [n for n, w in first.items() if n % 2 and len(w) > 1]
        check(not bad, f'k = {k:g}: a bed 5 m high on cells of 1 to 1/16 of '
              'the width, mirrored and turned: the river leaves it on the '
              'lower side' + (', within half a width and a cell of the place '
                              'that rose' if k else '') +
              ', and is counted once' +
              (f', not {bad}' if bad else ''))
        if k == 0:
            check(not same, 'on 1, 3 and 5 cells the same course, mirrored '
                  'and turned' +
                  (f', not on {same}' if same else ''))
    bad = []
    for n in (2, 4, 8):
        way, own, at, sr, g = _over_bank(n, -3.0)
        r, = sr.reaches.values()
        if _left(way, own, at)[1] or sr.avulsions or r.rise[at] <= 0 or \
                r.cells.size < way.shape[0] - 2:
            bad.append((n, sr.avulsions, r.cells.size))
    check(not bad, 'in a cut 3 m deep, 2, 4 and 8 cells wide: the river '
          'stays, no change is counted, and the rise is kept' +
          (f', not {bad}' if bad else ''))
    bad = []
    for n in (2, 4, 8):
        way, own, at, sr, g = _over_bank(n, -3.0, k=0.05, further=(0.5,),
                                         only=(0.48, 2.0))
        along, out, _ = _left(way, own, 30 * n)
        if not out or abs(along) > n / 2 + 1 or sr.avulsions != 1:
            bad.append((n, along, out, sr.avulsions))
    check(not bad, 'in a cut that ends further down, where the bed has risen '
          'too: it leaves there' + (f', not {bad}' if bad else ''))
    bad, back = [], []
    for n in (2, 4, 8):
        way, own, at, sr, g = _over_bank(n, 5.0, far=-3.0)
        along, out, _ = _left(way, own, at)
        inside = own[way[:, 0], way[:, 1]] & (way[:, 0] > 30 * n)
        back.append(float(inside.sum() / n))
        if not out or not inside.any():
            bad.append((n, along, out))
    check(not bad, 'an old bed 3 m under the plain further down is found '
          'again: ' + ', '.join(f'{v:.0f}' for v in back) + ' widths of the '
          'way in it on 2, 4 and 8 cells')
    # Whole runs: a river that raises its bed
    for k in (0.0, 0.05):
        for part in (0.5, 0.25, 0.125):
            b = R.river(2000.0, 0.3e-3).width
            g, src, rv, z = _river_grid(part * b, k=k, wide=True, times=3.0,
                                        rough=0.02, length=60 * b,
                                        across=40 * b)
            far, held, first = [], [None], R._apply

            def look(h, strata, p, sr, *a):
                now = np.concatenate([q[1] for q in p['reaches']])
                if held[0] is not None:
                    far.append(int((~np.isin(now, held[0])).sum()))
                old = sr.avulsions
                beds = [s[1] for s in p['strips'] if s is not None]
                first(h, strata, p, sr, *a)
                held[0] = np.concatenate(beds) if beds and \
                    sr.avulsions > old else None
            R._apply = look
            try:
                g.run([src], 1, ka=0.02)
            finally:
                R._apply = first
            sr, err = g.runs[0], balance_each(g)
            check(sr.avulsions > 2 and err < 1e-9 and min(far) > 0,
                  f'20 years, k = {k:g}, cells of 1/{1 / part:.0f} width: '
                  f'{sr.avulsions} changes counted, all out of the bed (at '
                  f'least {min(far)} cells of the next course beyond it); '
                  f'balance {err:.1e}')


def leaves_its_bed_saved():
    import copy
    import pickle
    for k in (0.0, 0.05):
        _, _, _, sa, a = _over_bank(4, k=k, runs=1)
        r, = sa.reaches.values()
        b = copy.copy(a)
        b.h, b.strata = a.h.copy(), pickle.loads(pickle.dumps(a.strata))
        sb = pickle.loads(pickle.dumps(sa))
        q = 2000.0
        for g, sr in ((a, sa), (b, sb)):
            src = R.Source(next(iter(sr.reaches)), q, np.array(_fed(q)), 0.1,
                           1.0, R.AVULSION_DEPTHS, 's', bend_k=k,
                           full_width=True)
            R.run_source(g.h, g.strata, src, sr, g.st, 0.001 * KA, -1e4,
                         R._Work(g.nx, g.ny, 2), g.said.append)
        check(r.over is not None and (a.h == b.h).all() and
              (a.strata.layers == b.strata.layers).all(), f'k = {k:g}: saved '
              'after a change of course, before the next part, read again: '
              'the same bytes')
    more = '[checkpoint]\nevery = 2\nkeep = "all"\n'
    for k in (0.0, 0.02):
        d = tempfile.mkdtemp(prefix='rivers_')
        sets = ['--set', 'channel[1].full_width=true', '--set',
                'time.step_duration=0.1', '--set',
                'channel[1].avulsion_depths=0.02']
        if k:
            sets += ['--set', f'channel[1].bank_migration={k}']
        files = {}
        for name, extra, add in (
                ('whole', more, []),
                ('again', more, ['--restart', os.path.join(
                    d, 'small_2.ckpt')]),
                ('tracked', '[provenance]\n', [])):
            code, log, path, _ = example('small', 4, more=sets + add,
                                         extra=extra, out=d)
            if code:
                check(False, log[-300:])
                return
            with open(path, 'rb') as f:
                files[name] = f.read()
            files[name, 'top'] = surface(path)
            m = re.search(r'(\d+) change\(s\) of course', log)
            files[name, 'n'] = int(m.group(1)) if m else 0
        off = np.abs(files['tracked', 'top'] - files['whole', 'top']).max()
        check(files['whole'] == files['again'] and files['whole', 'n'] > 0,
              f'small river, k = {k:g}, {files["whole", "n"]} changes of '
              'course, restart after step 2 of 4: the same bytes')
        check(off <= 0.01, f'with tracking of sources: the bed within '
              f'{off:.2g} m (limit 0.01)')
        code, log, path, _ = example('small', 1, more=sets, numba=False)
        one = surface(path) if code == 0 else np.nan
        code, log, path, _ = example('small', 1, more=sets)
        off = np.abs(surface(path) - one).max()
        check(off <= 1e-6, f'without numba: the bed within {off:.2g} m')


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
         ('Ground turned and mirrored', turned_ground),
         ('Centre line kept', kept_line),
         ('Centre line after a change of course', line_after_change),
         ('Restart with bends', bends_restart),
         ('Cells over the width', strip_width),
         ('Bed over the width', wide_bed),
         ('One river on small and large cells', cells_and_width),
         ('Height above the plain', above_plain),
         ('Flood mud beside a straight river', flood_mud_profile),
         ('Flood mud and the load', flood_mud_load),
         ('Where the flood mud goes', flood_mud_where),
         ('Flood mud on other cells and steps', flood_mud_steps),
         ('Flood mud in whole runs', flood_mud_in_runs),
         ('Belt down to the depth', belt_depth),
         ('Belt with a short load', belt_short),
         ('Belt and the layers under it', belt_layers),
         ('Belt on other cells and steps', belt_steps),
         ('Belt in whole runs', belt_in_runs),
         ('Speed of the bank in fresh ground', slow_banks),
         ('High banks and rock slow the bends', high_banks),
         ('The bank goes into the load', bank_into_load),
         ('Slow banks in whole runs', slow_banks_in_runs),
         ('Banks of sand, belt and mud', mud_banks),
         ('River on a plain of mud', river_on_mud),
         ('Mud banks in whole runs', mud_banks_in_runs),
         ('A course that meets itself', boxed_in),
         ('Which ground a plug takes', plug_shape),
         ('Loops cut off fill with mud', plugs_fill),
         ('A plug cut again', plug_cut_again),
         ('Mud plugs in whole runs', plugs_in_runs),
         ('A wide river leaves its bed', leaves_its_bed),
         ('The same, saved and tracked', leaves_its_bed_saved)]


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
