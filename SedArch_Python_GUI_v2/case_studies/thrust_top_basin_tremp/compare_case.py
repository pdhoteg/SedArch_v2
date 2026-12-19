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
"""Compare the thrust-sheet-top basin runs with Clevis (2003, chapter 4).

    python case_studies/thrust_top_basin_tremp/compare_case.py [RUN ...]

Prints, for each run:
  * the fill of the thrust-top platform at 1.5 Myr (Sec. 4.3.3: about
    400, 250, 175 and 80 m for exp. 1-4) and its height against the base
    level at the end (exp. 3 and 4: some 50 m above it);
  * the deposition rate on the platform and in the deep marine basin west
    of the lateral ramp in each tectonic phase (Sec. 4.3.4: deep-water
    delta lobes above 0.5 m/kyr while the detachment moves, 0.2-0.5 and
    1.0-1.5 Myr, a condensed section in between, 0.5-1.0 Myr);
  * the axial delta: its shoreline along the basin axis at the end of each
    phase (progradation while the detachment moves, retreat while it is
    quiet; exp. 1: the clinoform break reaches the lateral ramp within the
    second active phase) and the deepest incision of the axis below its
    surroundings (exp. 3: an incised valley, by 1.25 Myr);
  * the carbonate in the syn-tectonic platform fill (exp. 2: thin onlaps;
    exp. 3: none) and the share of sand (it rises with the angle);
  * the volume moved by slope failure (mass flows) over the run;
and writes comparison.png per run and comparison_all.png.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import make_case as mc                      # noqa: E402
import sedarch_check as sc                  # noqa: E402

PAPER_FILL = {'EXP1_2DEG': 400, 'EXP2_4DEG': 250, 'EXP3_6DEG': 175,
              'EXP4_4DEG_EET30': 80}         # m on the platform at 1.5 Myr
PHASES = [(0, 200, 'wedge'), (200, 500, 'detachment'),
          (500, 1000, 'wedge (quiet detachment)'),
          (1000, 1500, 'detachment')]
SAND, CARB = 1, 3                           # sediment indices (0-based)


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.angle, self.sub, self.text = mc.SCENARIOS[name]
        self.dir = os.path.dirname(path) if path else \
            os.path.join(HERE, name, 'output')
        self.r = sc.Result(path or os.path.join(self.dir, 'result.gridb'))
        r = self.r
        self.cs = r.cellside / 1000.0
        self.xk = np.arange(r.nx) * self.cs
        self.yk = np.arange(r.ny) * self.cs
        self.time = np.asarray(r.time, float)
        sl = mc.sealevel_rows()
        self.sea = np.interp(self.time, [a for a, _ in sl],
                             [b for _, b in sl])
        det = mc.detachment_map()
        self.platform = det > 0.99
        x = self.xk[:, None] * np.ones((1, r.ny))
        y = self.yk[None, :] * np.ones((r.nx, 1))
        self.marine = (x < mc.RAMP_X - 2) & (y > mc.FRONTAL_Y) & \
            (y < mc.WEDGE_Y)
        self.jaxis = int(round(mc.INLET_Y / self.cs))

    def k_at(self, t):
        return int(np.argmin(abs(self.time - t)))

    def top(self, k):
        return np.asarray(self.r.abs_top[k], float)

    def deposit(self, k0, k1, mask):
        """mean deposit (m) between steps k0 and k1 over the mask, from
        the horizons as they are at the end (compaction and erosion
        included)"""
        th = self.r.surf[k1] - self.r.surf[k0]
        return float(th[mask].mean())

    def shoreline_x(self, k):
        """westmost... the delta: the first x from the east (the inlet)
        where the axis is below sea level"""
        z = self.top(k)[:, self.jaxis]
        wet = np.where(z < self.sea[k])[0]
        wet = wet[wet < len(z) - 2]
        return self.xk[wet.max()] if wet.size else self.xk[0]

    def incision(self, k):
        """deepest notch along the platform axis: the axis node below the
        mean of the nodes 5 km either side across the axis"""
        z = self.top(k)
        best = 0.0
        for i in range(len(self.xk)):
            if self.xk[i] < mc.RAMP_X + 1:
                continue
            col = z[i]
            lo, hi = self.jaxis - 30, self.jaxis + 31
            seg = col[max(lo, 0):hi]
            jmin = int(np.argmin(seg))
            j = max(lo, 0) + jmin
            side = np.r_[col[max(j - 12, 0):max(j - 8, 0)],
                         col[j + 9:j + 13]]
            if side.size:
                best = max(best, float(side.mean() - col[j]))
        return best

    def fractions_in(self, k0, k1, mask):
        """volume shares of the sediments laid down between k0 and k1 over
        the mask"""
        lay = np.clip(self.r.thickness()[k0:k1], 0, None)
        fr = self.r.frac[k0 + 1:k1 + 1]
        vol = (lay[:, None] * fr).sum(axis=0)          # (nsed, nx, ny)
        v = vol[:, mask].sum(axis=1)
        return v / max(v.sum(), 1e-9)

    def slope_failure(self):
        """(moved km3, carried on by turbidity currents km3) over the run,
        from the log (the budget holds only net changes, and slope failure
        only moves sediment)"""
        f = os.path.join(self.dir, 'run.log')
        if not os.path.exists(f):
            return None
        for line in open(f, errors='replace'):
            if line.strip().startswith('slope failure moved'):
                w = line.split()
                try:
                    return float(w[3]), float(w[-9])
                except (ValueError, IndexError):
                    return None
        return None

    def measures(self):
        m = {}
        kn = len(self.time) - 1
        m['fill'] = self.deposit(0, kn, self.platform)
        m['platform_height'] = float(
            (self.top(kn)[self.platform] - self.sea[kn]).mean())
        m['phases'] = []
        for a, b, lab in PHASES:
            k0, k1 = self.k_at(a), self.k_at(b)
            dt = self.time[k1] - self.time[k0]
            if dt <= 0:
                continue
            plat = self.deposit(k0, k1, self.platform) / dt
            mar = self.deposit(k0, k1, self.marine) / dt
            th = (self.r.surf[k1] - self.r.surf[k0])[self.marine] / dt
            lobe = float((th > 0.5).mean())
            fr = self.fractions_in(k0, k1, self.platform)
            m['phases'].append(dict(a=a, b=b, lab=lab, plat=plat, mar=mar,
                                    lobe=lobe, shore=self.shoreline_x(k1),
                                    inc=self.incision(k1), sand=fr[SAND],
                                    carb=fr[CARB]))
        m['inc_1250'] = self.incision(self.k_at(1250))
        m['slope_failure'] = self.slope_failure()
        return m

    def report(self):
        m = self.measures()
        print(f'== {self.name}: {self.text} (uplift '
              f'{mc.uplift_rate(self.angle):.3f} m/kyr while active, '
              f'subsidence {self.sub:g} m/kyr)')
        print(f'   platform fill at {self.time[-1] / 1000:g} Myr: '
              f'{m["fill"]:.0f} m (paper about '
              f'{PAPER_FILL.get(self.name, "-")} m); platform '
              f'{m["platform_height"]:+.0f} m against the base level at '
              f'the end (exp. 3-4: about +50 m)')
        print('   phase (ka)     tectonics                  platform  marine  '
              'marine>0.5  shoreline  incision  sand  carbonate')
        print('                                             m/kyr     m/kyr   '
              'share       x km       m')
        for p in m['phases']:
            print(f'   {p["a"]:4.0f}-{p["b"]:4.0f}   {p["lab"]:26s} '
                  f'{p["plat"]:6.3f}   {p["mar"]:6.3f}   {p["lobe"]:5.2f}'
                  f'       {p["shore"]:5.1f}     {p["inc"]:5.1f}   '
                  f'{p["sand"]:.2f}  {p["carb"]:.2f}')
        print(f'   incision of the axis at 1.25 Myr: {m["inc_1250"]:.1f} m')
        sf = m['slope_failure']
        if sf:
            print(f'   slope failure moved {sf[0]:.1f} km3, {sf[1]:.1f} km3 '
                  'of it carried on by turbidity currents')
        return m

    def draw(self, axs):
        kn = len(self.time) - 1
        r = self.r
        ax = axs[0]
        th = r.surf[kn] - r.surf[0]
        im = ax.imshow(th.T, origin='lower', cmap='viridis',
                       extent=[0, self.xk[-1], 0, self.yk[-1]])
        ax.axvline(mc.RAMP_X, color='w', lw=0.6, ls='--')
        ax.axhline(mc.FRONTAL_Y, color='w', lw=0.6)
        ax.axhline(mc.WEDGE_Y, color='w', lw=0.6)
        ax.set_title(f'{self.name}: deposit (m)', fontsize=8)
        ax.figure.colorbar(im, ax=ax, shrink=0.8)
        ax = axs[1]                         # section along the basin axis
        j = self.jaxis
        for k in range(0, kn + 1, max(1, kn // 30)):
            ax.plot(self.xk, r.surf[k][:, j], color='0.6', lw=0.4)
        for t in (200, 500, 1000, 1500):
            k = self.k_at(t)
            ax.plot(self.xk, r.surf[k][:, j], 'r', lw=0.8)
        ax.plot(self.xk, r.surf[kn][:, j], 'k', lw=1)
        ax.axvline(mc.RAMP_X, color='b', lw=0.6, ls='--')
        ax.set_title('section along the basin axis (red: phase limits)',
                     fontsize=8)
        ax.set_xlabel('x (km)')
        ax.set_ylabel('m')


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
        fig, axs = plt.subplots(1, 2, figsize=(13, 4.5))
        r.draw(axs)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, n, 'comparison.png'), dpi=110)
        plt.close(fig)
    if runs:
        fig, axs = plt.subplots(len(runs), 2,
                                figsize=(13, 4.2 * len(runs)))
        axs = np.atleast_2d(axs)
        for a, r in zip(axs, runs):
            r.draw(a)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, 'comparison_all.png'), dpi=90)
        plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1:])
