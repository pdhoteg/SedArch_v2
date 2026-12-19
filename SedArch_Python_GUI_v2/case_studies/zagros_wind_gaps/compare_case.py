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
"""Compare the Zagros wind-gap runs with Collignon et al. (2016).

    python case_studies/zagros_wind_gaps/compare_case.py [RUN ...]

For each run, on the topography at 1 Ma (where the paper reads the
drainage modes) and at the end:
  * the drainage: D8 flow over the pit-filled surface (water leaves only
    at the downstream edge, y = 0), the rivers (area > RIVER_KM2) that
    cross the fold axis along the fold, and the share of the area upstream
    of the fold that crosses it there (the rest goes round the fold ends);
  * the mode: transverse (most of the upstream area crosses the fold),
    parallel (almost none crosses: deflected round the ends) or
    intermediate;
  * the wind gaps: crossings that carried a river at 200 ka and are
    abandoned later (no river through them), as notches on the crest;
  * the basin behind the fold: deposit thickness upstream of the fold
    (most and mean where above 1 m; the paper's basins exceed 50 m);
and prints the regime table qf x R beside the paper's (Fig. 5A):
transverse for qf < 0.8 mm/yr and |log R| small, intermediate up to
2 mm/yr with R > 20, parallel with basins for R > 20 and qf 1-2 mm/yr.
Writes comparison.png per run and comparison_all.png.
"""

from __future__ import annotations

import heapq
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import make_case as mc                      # noqa: E402
import sedarch_check as sc                  # noqa: E402

RIVER_KM2 = 25.0                            # km2: a river
EARLY_KA = 200.0                            # drainage before the fold grew
READ_KA = 1000.0                            # modes read at 1 Ma
ALONG = 30.0                                # km: |x - fold x| on the fold
TRANSVERSE = 0.5                            # area share crossing the fold
PARALLEL = 0.1

# Collignon et al. (2016), Fig. 5A, as read: mode by (qf, R)
PAPER_MODE = {
    (0.4, 1.0): 'transverse', (0.8, 1.0): 'transverse/intermediate',
    (2.0, 1.0): 'intermediate/parallel',
    (0.4, 20.0): 'transverse/intermediate', (1.0, 20.0): 'parallel',
    (2.0, 20.0): 'parallel',
    (0.4, 0.05): 'transverse', (1.0, 0.05): 'intermediate',
    (2.0, 0.05): 'intermediate',
}

NB = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def fill_and_route(z, cs):
    """Priority-flood the pits (outlet: the row y = 0), then D8 receivers
    on the filled surface (ties broken towards the outlet); returns the
    drainage area (km2) and the receiver of each node (-1 outlet)"""
    nx, ny = z.shape
    filled = z.astype(float).copy()
    done = np.zeros((nx, ny), bool)
    order = []
    heap = []
    for i in range(nx):
        heapq.heappush(heap, (filled[i, 0], 0, i, 0))
        done[i, 0] = True
    rec = -np.ones((nx, ny), np.int64)
    eps = 1e-6
    n = 0
    while heap:
        h, _, i, j = heapq.heappop(heap)
        order.append((i, j))
        for di, dj in NB:
            a, b = i + di, j + dj
            if 0 <= a < nx and 0 <= b < ny and not done[a, b]:
                done[a, b] = True
                if filled[a, b] <= h:
                    filled[a, b] = h + eps
                n += 1
                rec[a, b] = i * ny + j
                heapq.heappush(heap, (filled[a, b], n, a, b))
    # D8 steepest descent on the filled surface (keeps the flood tree
    # where the surface is flat)
    for (i, j) in order:
        if j == 0:
            continue
        best, bi = 0.0, -1
        for di, dj in NB:
            a, b = i + di, j + dj
            if 0 <= a < nx and 0 <= b < ny:
                s = (filled[i, j] - filled[a, b]) / math.hypot(di, dj)
                if s > best:
                    best, bi = s, a * ny + b
        if bi >= 0:
            rec[i, j] = bi
    area = np.full(nx * ny, (cs / 1000.0) ** 2)
    for (i, j) in reversed(order):
        r = rec[i, j]
        if r >= 0:
            area[r] += area[i * ny + j]
    return area.reshape(nx, ny), rec.reshape(nx, ny), filled


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.s = mc.SCENARIOS[name]
        self.r = sc.Result(path or os.path.join(HERE, name, 'output',
                                                'result.gridb'))
        r = self.r
        self.cs = r.cellside
        self.xk = np.arange(r.nx) * self.cs / 1000.0
        self.yk = np.arange(r.ny) * self.cs / 1000.0
        self.time = np.asarray(r.time, float)
        self.jaxis = int(round(mc.FOLD['y'] / (self.cs / 1000.0)))

    def k_at(self, t):
        return int(np.argmin(abs(self.time - t)))

    def top(self, k):
        return np.asarray(self.r.abs_top[k], float)  # topography then

    def drainage(self, k):
        z = self.top(k)
        area, rec, filled = fill_and_route(z, self.cs)
        nx, ny = z.shape
        ja = self.jaxis
        along = abs(self.xk - mc.FOLD['x']) <= ALONG
        # crossings: a node north of the axis draining to one at or south
        # of it, on the fold
        cross = np.zeros(nx)
        for i in range(nx):
            for j in (ja + 1, ja + 2):
                r_ = rec[i, j]
                if r_ >= 0 and r_ % ny <= ja:
                    cross[i] = max(cross[i], area[i, j])
        upstream = (self.cs / 1000.0) ** 2 * nx * (ny - ja - 1)
        on = cross * along
        rivers = []
        i = 0
        while i < nx:                       # one river per run of nodes
            if on[i] >= RIVER_KM2:
                i0 = i
                while i + 1 < nx and on[i + 1] >= RIVER_KM2:
                    i += 1
                ib = i0 + int(np.argmax(on[i0:i + 1]))
                rivers.append((self.xk[ib], on[ib]))
            i += 1
        share = on.sum() / upstream
        if share >= TRANSVERSE:
            mode = 'transverse'
        elif share <= PARALLEL:
            mode = 'parallel'
        else:
            mode = 'intermediate'
        return dict(area=area, rivers=rivers, share=share, mode=mode,
                    cross=on)

    def basin(self, k):
        th = self.top(k) - self.top(0) - self.fold_uplift(k)
        up = self.yk > mc.FOLD['y'] + 0.5 * mc.FOLD['wavelength']
        along = (abs(self.xk - mc.FOLD['x']) <= ALONG)[:, None]
        d = th[(along & up[None, :])]
        dep = d[d > 1.0]
        return (d.max() if d.size else 0.0,
                dep.mean() if dep.size else 0.0,
                dep.size * (self.cs / 1000.0) ** 2)

    def fold_uplift(self, k):
        if not hasattr(self, '_fold'):
            self._fold = np.asarray(mc.fold_shape(), float)
        return self._fold * self.s['qf'] * self.time[k]

    def wind_gaps(self, early, late):
        """crest notches: crossings with a river early and none late"""
        gaps = []
        for x, a in early['rivers']:
            i = int(round(x / (self.cs / 1000.0)))
            lo, hi = max(i - 2, 0), min(i + 3, len(late['cross']))
            if late['cross'][lo:hi].max() < RIVER_KM2:
                gaps.append(x)
        return gaps

    def measures(self):
        ke = self.k_at(EARLY_KA)
        k1 = self.k_at(READ_KA)
        kn = len(self.time) - 1
        m = dict(early=self.drainage(ke), at1=self.drainage(k1),
                 end=self.drainage(kn))
        m['gaps1'] = self.wind_gaps(m['early'], m['at1'])
        m['gaps_end'] = self.wind_gaps(m['early'], m['end'])
        m['basin1'] = self.basin(k1)
        m['basin_end'] = self.basin(kn)
        m['t1'], m['tend'] = self.time[k1], self.time[kn]
        return m

    def report(self):
        m = self.measures()
        q, R = self.s['qf'], self.s['R']
        print(f'== {self.name}: {self.s["text"]}')
        for key, lab in (('early', f'{EARLY_KA:g} ka'),
                         ('at1', f'{m["t1"]:g} ka'),
                         ('end', f'{m["tend"]:g} ka')):
            d = m[key]
            rv = ', '.join(f'{x:.1f} km ({a:.0f} km2)' for x, a in d['rivers'])
            print(f'   {lab:>8s}: {d["mode"]:12s} {100 * d["share"]:5.1f} % '
                  f'of the upstream area crosses the fold; rivers '
                  f'{len(d["rivers"])}: {rv}')
        print(f'   wind gaps (rivers at {EARLY_KA:g} ka abandoned): at 1 Ma '
              f'{len(m["gaps1"])} {[round(x, 1) for x in m["gaps1"]]}, at the '
              f'end {len(m["gaps_end"])}')
        b1, be = m['basin1'], m['basin_end']
        print(f'   basin behind the fold: at 1 Ma most {b1[0]:.0f} m, mean '
              f'{b1[1]:.0f} m over {b1[2]:.0f} km2; at the end most '
              f'{be[0]:.0f} m, mean {be[1]:.0f} m over {be[2]:.0f} km2')
        print(f'   paper (Fig. 5A): {PAPER_MODE.get((q, R), "-")}')
        return m

    def draw(self, ax, k=None):
        k = self.k_at(READ_KA) if k is None else k
        z = self.top(k)
        d = self.drainage(k)
        ax.imshow(z.T, origin='lower', cmap='terrain', aspect='equal',
                  extent=[0, self.xk[-1], 0, self.yk[-1]])
        a = np.log10(d['area'])
        riv = np.ma.masked_less(a, math.log10(RIVER_KM2))
        ax.imshow(riv.T, origin='lower', cmap='Blues', aspect='equal',
                  extent=[0, self.xk[-1], 0, self.yk[-1]], alpha=0.9)
        ax.axhline(mc.FOLD['y'], color='r', lw=0.6, ls='--')
        ax.set_title(f'{self.name} at {self.time[k]:g} ka: {d["mode"]} '
                     f'({100 * d["share"]:.0f} %)', fontsize=8)


def main(argv):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = argv or list(mc.SCENARIOS)
    runs, table = [], {}
    for n in names:
        f = os.path.join(HERE, n, 'output', 'result.gridb')
        if not os.path.exists(f):
            print(f'== {n}: no result')
            continue
        r = Run(n)
        m = r.report()
        runs.append(r)
        table[(r.s['qf'], r.s['R'])] = (m['at1']['mode'],
                                         m['basin1'][0])
        fig, (a, b) = plt.subplots(1, 2, figsize=(12, 3.6))
        r.draw(a)
        r.draw(b, len(r.time) - 1)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, n, 'comparison.png'), dpi=110)
        plt.close(fig)
    if table:
        print('\nregime at 1 Ma (model | paper):')
        for (q, R), (mode, b) in sorted(table.items()):
            print(f'   qf {q:3.1f} mm/yr, R {R:5g}: {mode:12s} basin '
                  f'{b:4.0f} m | {PAPER_MODE.get((q, R), "-")}')
    if runs:
        nr = len(runs)
        nc = 3
        fig, axs = plt.subplots(math.ceil(nr / nc), nc,
                                figsize=(15, 2.8 * math.ceil(nr / nc)))
        axs = np.atleast_1d(axs).ravel()
        for a, r in zip(axs, runs):
            r.draw(a)
        for a in axs[nr:]:
            a.axis('off')
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, 'comparison_all.png'), dpi=100)
        plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1:])
