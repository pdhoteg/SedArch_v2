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
"""Compare the trishear growth-fold runs with Ford et al. (1997) and
Ahmadi et al. (2013).

    python case_studies/growth_folds_trishear/compare_case.py [RUN ...]

For each run, along the section across the fold (middle of the strike
extent), and for horizons spaced as in the papers (200 ka for Sant
Llorenc, 500 ka for Gafsa):
  * the steepest forelimb (east-facing) and back-limb (west-facing) dip of
    each horizon, from the oldest pre-growth bed to the surface: Ford et
    al. (Fig. 22c) have the forelimb dips falling from steep in the
    pre-growth beds to flat at the top; Ahmadi et al. (Fig. 14) one
    forelimb dip (about 54-55 deg) through the growth strata, 10-25 deg on
    the back limb;
  * the growth strata off the fold, on each limb and over the crest (they
    thin toward the crest; the crest is free of them when the uplift beats
    the base-level rise);
  * the crest relief above the base level and the horizons cut by the
    surface on each limb (onlap/burial against offlap/emergence; the fall
    line of Fig. 24c);
and writes comparison.png per run and comparison_all.png.
"""

from __future__ import annotations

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

PAPER = {
    'SLM': dict(
        horizon_ka=200.0,
        text='Ford et al. 1997 (Figs 22-24): forelimb dips steep to '
             'overturned in the pre-growth beds, flat at the top when the '
             'base level outpaces the uplift (1.0 m/ka); growth strata thin '
             'toward the crest; base level 0.25 m/ka < uplift 0.34 m/ka: a '
             'fall line, the crest eroded'),
    'GAFSA': dict(
        horizon_ka=500.0,
        text='Ahmadi et al. 2013: back limb 10-25 deg, buried with onlap; '
             'forelimb 50-60 deg (pre-growth 50, growth 54-55 to the top, '
             'one dip: hinge migration), emergent with offlap; growth '
             'strata up to 1000 m'),
}
DIP_BASE = 2                                # cells: slope over 2 cells


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.p = mc.params(name)
        self.r = sc.Result(path or os.path.join(HERE, name, 'output',
                                                'result.gridb'))
        r = self.r
        self.cs = r.cellside
        self.iy = r.ny // 2
        self.xk = np.arange(r.nx) * self.cs / 1000.0
        self.time = np.asarray(r.time, float)
        t1 = self.p['pre']
        step = PAPER[self.p['family']]['horizon_ka']
        want = list(np.arange(0.0, self.time[-1] + 1e-6, step))
        if t1 not in want:
            want.append(t1)
        self.hk = sorted({int(np.argmin(abs(self.time - t))) for t in want})
        self.k1 = int(np.argmin(abs(self.time - t1)))    # fault starts
        self.sea = float(np.interp(self.time[-1],
                                   *zip(*mc.sealevel_rows(self.p))))

    def horizon(self, k):
        return self.r.surf[k][:, self.iy].astype(float)

    def dips(self, k):
        """(forelimb dip, its x km, back-limb dip, its x km) in degrees:
        the steepest east-facing and west-facing slopes of horizon k"""
        z = self.horizon(k)
        d = DIP_BASE
        g = (z[d:] - z[:-d]) / (d * self.cs)              # dz/dx
        xm = 0.5 * (self.xk[d:] + self.xk[:-d])
        ifore = int(np.argmin(g))                         # falls eastward
        iback = int(np.argmax(g))                         # falls westward
        fore = math.degrees(math.atan(max(-g[ifore], 0.0)))
        back = math.degrees(math.atan(max(g[iback], 0.0)))
        return fore, xm[ifore], back, xm[iback]

    def crest_index(self):
        """x index of the crest of the top pre-growth horizon"""
        return int(np.argmax(self.horizon(self.k1)))

    def growth_thickness(self):
        """growth strata (m) along the section: final surface minus the
        top of the pre-growth beds"""
        return self.horizon(-1) - self.horizon(self.k1)

    def measures(self):
        m = {}
        m['horizons'] = []
        for k in self.hk:
            f, xf, b, xb = self.dips(k)
            m['horizons'].append((self.time[k], k <= self.k1, f, xf, b, xb))
        g = self.growth_thickness()
        ic = self.crest_index()
        n = len(g)
        m['growth_crest'] = g[ic]
        m['growth_back'] = g[: max(ic - n // 4, 1)].mean()   # west, off fold
        m['growth_fore'] = g[min(ic + n // 4, n - 1):].mean()  # east
        m['growth_max'] = g.max()
        top = self.horizon(-1)
        m['crest_relief'] = top.max() - self.sea
        m['emergent_km'] = (top > self.sea + 0.5).sum() * self.cs / 1000.0
        # horizons cut by the final surface (within 0.5 m of it) on each
        # side of the crest: truncation/offlap where the fold emerged
        cut_b, cut_f = [], []
        for k in self.hk[1:-1]:
            z = self.horizon(k)
            hit = np.abs(top - z) < 0.5
            if hit[:ic].any():
                cut_b.append(self.time[k])
            if hit[ic + 1:].any():
                cut_f.append(self.time[k])
        m['cut_back'] = cut_b
        m['cut_fore'] = cut_f
        # spread of the forelimb dips through the growth strata
        gd = [h[2] for h in m['horizons'] if not h[1]]
        m['growth_dip_mean'] = float(np.mean(gd)) if gd else float('nan')
        m['growth_dip_range'] = (min(gd), max(gd)) if gd else (0, 0)
        return m

    def report(self):
        m = self.measures()
        p = self.p
        print(f'== {self.name}: {p["text"]}')
        uplift = p['slip'] * math.sin(math.radians(p['dip']))
        print(f'   slip {p["slip"]:g} m/ka on a {p["dip"]:g} deg ramp '
              f'(uplift of the hanging wall {uplift:.2f} m/ka), base level '
              f'{p["rise"]:g} m/ka, P/S {p["ps"]:g} (effective {p["ps_eff"]:.2f}, tip {p["tip"]:.0f} m), apex '
              f'{p["apex"]:g} deg')
        print('   horizon (ka)   unit   forelimb dip (x km)   back-limb dip '
              '(x km)')
        for t, pre, f, xf, b, xb in m['horizons']:
            print(f'   {t:10.0f}   {"pre" if pre else "growth":6s}  '
                  f'{f:6.1f} ({xf:5.2f})        {b:6.1f} ({xb:5.2f})')
        lo, hi = m['growth_dip_range']
        print(f'   forelimb dip through the growth strata: mean '
              f'{m["growth_dip_mean"]:.1f}, range {lo:.1f}-{hi:.1f} deg')
        print(f'   growth strata: back limb {m["growth_back"]:.0f} m, crest '
              f'{m["growth_crest"]:.0f} m, forelimb/foreland '
              f'{m["growth_fore"]:.0f} m, most {m["growth_max"]:.0f} m')
        print(f'   crest {m["crest_relief"]:+.0f} m against the base level; '
              f'{m["emergent_km"]:.2f} km of the section emergent')
        print(f'   horizons cut by the surface: back limb '
              f'{[int(t) for t in m["cut_back"]]}, forelimb '
              f'{[int(t) for t in m["cut_fore"]]}')
        return m

    def draw(self, ax, ax2=None):
        top = self.horizon(-1)
        for k in self.hk:
            z = self.horizon(k)
            pre = k <= self.k1
            ax.plot(self.xk, z, color='0.45' if pre else 'tab:orange',
                    lw=1.4 if k == self.k1 else 0.8)
        ax.plot(self.xk, top, 'k', lw=1.2)
        ax.axhline(self.sea, color='tab:blue', lw=0.6, ls='--')
        ax.set_title(f'{self.name}', fontsize=9)
        ax.set_xlabel('x (km)')
        ax.set_ylabel('z (m)')
        if ax2 is not None:
            m = self.measures()
            t = [h[0] for h in m['horizons']]
            ax2.plot(t, [h[2] for h in m['horizons']], 'o-', ms=3,
                     label='forelimb')
            ax2.plot(t, [h[4] for h in m['horizons']], 's-', ms=3,
                     label='back limb')
            ax2.axvline(self.p['pre'], color='0.5', lw=0.6)
            ax2.set_xlabel('horizon age (ka from start)')
            ax2.set_ylabel('dip (deg)')
            ax2.legend(fontsize=7)


def main(argv):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = argv or list(mc.SCENARIOS)
    runs = []
    for n in names:
        f = os.path.join(HERE, n, 'output', 'result.gridb')
        if not os.path.exists(f):
            print(f'== {n}: no result')
            continue
        r = Run(n)
        r.report()
        runs.append(r)
        fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4),
                                   gridspec_kw=dict(width_ratios=[2, 1]))
        r.draw(a, b)
        fig.suptitle(PAPER[r.p['family']]['text'], fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, n, 'comparison.png'), dpi=120)
        plt.close(fig)
    for fam in PAPER:
        print(f'paper, {fam}: {PAPER[fam]["text"]}')
    if runs:
        fig, axs = plt.subplots(len(runs), 1, figsize=(10, 2.6 * len(runs)))
        for a, r in zip(np.atleast_1d(axs), runs):
            r.draw(a)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, 'comparison_all.png'), dpi=110)
        plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1:])
