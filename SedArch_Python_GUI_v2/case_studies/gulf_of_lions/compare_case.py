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
"""Compare the Gulf of Lions runs with the LRM18 observations.

    python case_studies/gulf_of_lions/compare_case.py              # all runs
    python case_studies/gulf_of_lions/compare_case.py A_orbital ...

For each scenario with a result it prints the measures and writes
<scenario>/output/comparison.png: the simulated section today (horizons
every 100 ka, coloured by sand content) with the observed Messinian surface,
sea floor and offlap breaks, and the offlap-break trajectory. With several
scenarios it also writes comparison_all.png (trajectories side by side).

Offlap break of a simulated surface: the first point seaward of the
shoreline where the surface steepens to a foreset (slope above 1 % over the
next 1.5 km). Its depth today is the depth on that surface plus the
subsidence after it was formed; observed depths are depth-converted values
from the paper's Fig. 3.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

from sedarch_check import Result  # noqa: E402
import make_case as mc  # noqa: E402

# Dated offlap breaks (age Ma, observed x km): 3.6-3.8 Ma at p7 of
# Rabineau = p6 of Duvail; 2.6 Ma at p7 of Duvail and p11 of Rabineau
# (the two interpretations differ); today's shelf break.
DATED = [(3.7, [mc.sp_to_km(1650)]),
         (2.6, [mc.sp_to_km(2250), mc.sp_to_km(2560)]),
         (0.0, [mc.sp_to_km(3510)])]
FORESET = 0.01        # slope (m/m) that starts a foreset
RUN = 3               # nodes (1.5 km) the foreset must keep that slope


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.r = r = Result(path or os.path.join(HERE, name, 'output',
                                                 'result.gridb'))
        self.x = mc.X0_KM + np.arange(r.nx) * r.cellside / 1000.0
        self.age = mc.AGE0 / 1000.0 - r.time / 1000.0        # Ma
        mid = slice(1, r.ny - 1)                              # off the walls
        self.paleo = np.array([(r.abs_top[k][:, mid]).mean(axis=1) - r.sea[k]
                               for k in range(len(r.time))])
        self.today = -np.array([r.surf[k][:, mid].mean(axis=1)
                                for k in range(len(r.time))])  # depth, trunc.
        self.untrunc = -np.array([(r.abs_top[k] - r.cum[k] + r.cum[-1])
                                  [:, mid].mean(axis=1)
                                  for k in range(len(r.time))])
        self.sand = np.array([r.frac[k][0][:, mid].mean(axis=1)
                              for k in range(len(r.time))])
        self.breaks = [self.offlap(k) for k in range(len(r.time))]

    def offlap(self, k):
        z = self.paleo[k]
        dx = self.x[1] - self.x[0]
        slope = -(z[1:] - z[:-1]) / (dx * 1000.0)
        wet = np.nonzero(z < 0)[0]
        if not len(wet):
            return None
        for i in range(max(wet[0], 1), len(slope) - RUN):
            if z[i] < -400:
                return None                      # no topset: a ramp
            if np.all(slope[i:i + RUN] > FORESET):
                return i
        return None

    def trajectory(self, step=1):
        """[(age Ma, x km, depth today m, paleo depth m)] of offlap breaks"""
        out = []
        for k in range(0, len(self.breaks), step):
            i = self.breaks[k]
            if i is None or k == 0:
                continue
            out.append((self.age[k], self.x[i], self.untrunc[k][i],
                        -self.paleo[k][i]))
        return np.array(out)


def observed():
    rows = [(n, mc.sp_to_km(sp), d, src) for n, sp, d, src in mc.OFFLAP]
    return rows


def measures(run):
    tr = run.trajectory()
    m = {}
    if not len(tr):
        return {'offlap breaks': 'none (no shelf formed)'}
    obs = observed()
    # misfit of the trajectory: for each observed break, the simulated
    # break nearest in position
    errs, early = [], []
    for n, x, d, src in obs:
        j = np.argmin(np.abs(tr[:, 1] - x))
        if abs(tr[j, 1] - x) <= 1.5:
            errs.append(tr[j, 2] - d)
            if x < 15:
                early.append(tr[j, 2] - d)
    m['observed breaks matched (within 1.5 km)'] = f'{len(errs)} of {len(obs)}'
    if errs:
        e = np.array(errs)
        m['break depth misfit, mean / rms (m)'] = \
            f'{e.mean():+.0f} / {np.sqrt((e ** 2).mean()):.0f}'
    if early:
        m['Early Pliocene breaks (x < 15 km), mean misfit (m)'] = \
            f'{np.mean(early):+.0f}'
    for age, xo in DATED:
        k = np.argmin(np.abs(tr[:, 0] - age))
        m[f'break at {age:g} Ma: x (km) sim / obs'] = \
            f'{tr[k, 1]:.1f} / {" to ".join(f"{v:.1f}" for v in xo)}'
    # dated horizons today: mean depth difference where observed (km 0-50)
    xs = np.arange(0.0, 50.01, 0.5)
    for age, rows in ((3.7, mc.H37), (2.6, mc.H26)):
        k = int(np.argmin(np.abs(run.age - age)))
        xo, do = mc.table_km(rows)
        sel = xs <= xo.max()
        diff = np.interp(xs[sel], run.x, run.today[k]) - np.interp(xs[sel],
                                                                     xo, do)
        m[f'{age:g} Ma horizon today, depth sim - obs, mean / rms (m)'] = \
            f'{diff.mean():+.0f} / {np.sqrt((diff ** 2).mean()):.0f}'
    # trajectory before and after 2.6 Ma (today's frame)
    for lab, sel in (('5.3-2.6 Ma', tr[:, 0] >= 2.6),
                     ('2.6-0 Ma', tr[:, 0] < 2.6)):
        t = tr[sel]
        if len(t) > 3:
            span = t[:, 1].max() - t[:, 1].min()
            a, b = np.polyfit(t[:, 1], t[:, 2], 1)
            rate = span / (t[:, 0].max() - t[:, 0].min())
            m[f'{lab}: progradation (km/My), trajectory (m/km)'] = \
                f'{rate:.1f}, {a:+.1f} ({"down" if a > 0 else "up"}ward)'
    # segmentation: the longest time the shelf break advances less than
    # 1 km, and the largest advance in 100 ka (a segmented trajectory has
    # long stalls and big jumps)
    t = tr[np.argsort(-tr[:, 0])]
    longest = 0.0
    for k in range(len(t)):
        far = np.nonzero(t[k:, 1] - t[k, 1] > 1.0)[0]
        end = t[k + far[0] - 1, 0] if len(far) else t[-1, 0]
        longest = max(longest, (t[k, 0] - end) * 1000)
    jump = max(np.interp(a - 0.1, t[::-1, 0], t[::-1, 1]) -
               np.interp(a, t[::-1, 0], t[::-1, 1])
               for a in np.arange(t[0, 0], 0.1, -0.01))
    m['longest shelf-break stall (ka), largest 100-ka jump (km)'] = \
        f'{longest:.0f}, {jump:.1f}'
    po = np.array([(x, d) for n, x, d, s in obs if s == 'R'])
    for lab, sel in (('5.3-2.6 Ma', po[:, 0] <= mc.sp_to_km(2560)),
                     ('2.6-0 Ma', po[:, 0] >= mc.sp_to_km(2560))):
        a, b = np.polyfit(po[sel, 0], po[sel, 1], 1)
        m[f'{lab}: observed trajectory (m/km)'] = \
            f'{a:+.1f} ({"down" if a > 0 else "up"}ward)'
    # sand where the clinoforms roll over vs on the shelf and slope
    sb, sh, sl = [], [], []
    for k, i in enumerate(run.breaks):
        if i is None or k == 0:
            continue
        s = run.sand[k]
        sb.append(s[max(i - 2, 0):i + 3].mean())
        if i > 8:
            sh.append(s[i - 8:i - 3].mean())
        sl.append(s[i + 6:i + 20].mean())
    m['sand fraction: shelf / shelf break / slope'] = \
        f'{np.mean(sh):.2f} / {np.mean(sb):.2f} / {np.mean(sl):.2f}'
    # clinoform height: rollover to the toe on the same surface (where the
    # foreset flattens below 0.3 % or meets the substrate), within 25 km
    hs = []
    r = run.r
    mid = slice(1, r.ny - 1)
    for k, i in enumerate(run.breaks):
        if i is None or k == 0:
            continue
        z = run.paleo[k]
        base = (r.abs_top[0] + r.cum[k])[:, mid].mean(axis=1) - r.sea[k]
        dz = -(z[1:] - z[:-1]) / r.cellside
        end = min(len(dz), i + int(25000 / r.cellside))
        toe = next((j for j in range(i + RUN, end)
                    if dz[j] < 0.003 or z[j] - base[j] < 5.0), None)
        if toe is not None:
            hs.append((run.age[k], z[i] - z[toe]))
    hs = np.array(hs)
    if len(hs):
        for lab, sel in (('Early Pliocene (> 3.6 Ma)', hs[:, 0] > 3.6),
                         ('Late Pliocene (3.6-2.6 Ma)',
                          (hs[:, 0] <= 3.6) & (hs[:, 0] > 2.6)),
                         ('Quaternary (< 2.6 Ma)', hs[:, 0] <= 2.6)):
            if sel.any():
                m[f'clinoform height, {lab} (m)'] = \
                    f'{np.median(hs[sel, 1]):.0f}'
    thick = run.today[0] - run.today[-1]
    m['Plio-Quaternary thickness at km 10 / 30 / 50 (m)'] = ' / '.join(
        f'{np.interp(v, run.x, thick):.0f}' for v in (10, 30, 50))
    xm, dm = mc.table_km(mc.MES_SP)
    xf, df = mc.table_km(mc.SEAFLOOR_SP)
    obs_t = np.interp([10, 30, 50], xf, -df) - np.interp([10, 30, 50], xm, -dm)
    m['observed thickness at km 10 / 30 / 50 (m)'] = ' / '.join(
        f'{v:.0f}' for v in obs_t)
    return m


# ------------------------------------------------------------- figures

def _section(ax, run, title):
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    cmap = plt.get_cmap('YlOrBr')
    norm = Normalize(0, 0.8)
    x = run.x
    n = len(run.today)
    for k in range(1, n):
        top, bot = run.today[k], run.today[k - 1]
        if np.all(bot - top < 0.05):
            continue
        ax.fill_between(x, bot, top, where=bot - top > 0.05,
                        color=cmap(norm(np.nanmean(run.sand[k][bot - top > 0.05]))),
                        lw=0)
    for k in range(10, n, 10):
        ax.plot(x, run.today[k], color='0.35', lw=0.3)
    for age, c in ((3.7, 'tab:orange'), (2.6, 'gold')):
        k = int(np.argmin(np.abs(run.age - age)))
        ax.plot(x, run.today[k], color=c, lw=1.4, label=f'{age:g} Ma (sim)')
    xm, dm = mc.table_km(mc.MES_SP)
    ax.plot(xm, dm, color='red', lw=1.2, label='Messinian surface (obs)')
    for rows, c, lab in ((mc.H37, 'tab:orange', '3.7 Ma (obs)'),
                         (mc.H26, 'gold', '2.6 Ma (obs)')):
        xo, do = mc.table_km(rows)
        ax.plot(xo, do, color=c, lw=1.4, ls=':', label=lab)
    xf, df = mc.table_km(mc.SEAFLOOR_SP)
    ax.plot(xf, df, color='tab:blue', lw=1.2, ls='--', label='sea floor (obs)')
    ax.plot(x, run.today[-1], color='navy', lw=0.8, label='sea floor (sim)')
    tr = run.trajectory(5)
    if len(tr):
        ax.scatter(tr[:, 1], tr[:, 2], s=6, c='k', zorder=4,
                   label='offlap breaks (sim, every 50 ka)')
    obs = observed()
    ax.scatter([o[1] for o in obs], [o[2] for o in obs], s=26,
               facecolors='white', edgecolors='m', lw=1.2, zorder=5,
               label='offlap breaks (obs)')
    ax.set_xlim(0, 75)
    ax.set_ylim(2500, 0)
    ax.set_xlabel('distance from the coast (km)')
    ax.set_ylabel('depth today (m)')
    ax.set_title(title, fontsize=9)
    ax.legend(fontsize=6, loc='lower left')
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = plt.colorbar(sm, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label('sand fraction', fontsize=7)


def _trajectory(ax, runs):
    obs = observed()
    for n, x, d, s in obs:
        ax.scatter(x, d, s=30, facecolors='white',
                   edgecolors='m' if s == 'R' else 'tab:red', lw=1.2, zorder=5)
        if n:
            ax.annotate(n, (x, d), fontsize=6, xytext=(3, -6),
                        textcoords='offset points', color='m')
    for run in runs:
        tr = run.trajectory()
        if len(tr):
            sc = ax.scatter(tr[:, 1], tr[:, 2], c=tr[:, 0], s=5,
                            cmap='viridis_r', vmin=0, vmax=5.32)
            ax.plot(tr[:, 1], tr[:, 2], lw=0.4, color='0.5')
    ax.set_xlim(0, 75)
    ax.set_ylim(800, 0)
    ax.set_xlabel('distance from the coast (km)')
    ax.set_ylabel('offlap-break depth today (m)')
    if runs and len(runs[0].trajectory()):
        import matplotlib.pyplot as plt
        cb = plt.colorbar(sc, ax=ax, fraction=0.025, pad=0.01)
        cb.set_label('age (Ma)', fontsize=7)


def figure(run, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(12, 8.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.5, 1], width_ratios=[1.6, 1])
    _section(fig.add_subplot(gs[0, :]), run, f'{run.name}: section today, '
             'horizons every 100 ka, colour = sand fraction')
    ax = fig.add_subplot(gs[1, 0])
    _trajectory(ax, [run])
    ax.set_title('offlap breaks: simulated (dots, by age) and observed '
                 '(circles: Rabineau 2001, red: Duvail et al. 2005)',
                 fontsize=8)
    ax = fig.add_subplot(gs[1, 1])
    t = mc.AGE0 / 1000 - run.r.time / 1000
    ax.plot(t, run.r.sea, lw=0.6, color='tab:blue')
    ax.set_xlim(5.32, 0)
    ax.set_xlabel('age (Ma)')
    ax.set_ylabel('sea level (m)', color='tab:blue')
    ax2 = ax.twinx()
    ok = [(run.age[k], run.x[i]) for k, i in enumerate(run.breaks)
          if i is not None and k > 0]
    if ok:
        a = np.array(ok)
        ax2.plot(a[:, 0], a[:, 1], '.', ms=2, color='k')
    for age, xo in DATED:
        for v in xo:
            ax2.plot(age, v, 'o', mfc='white', mec='m', ms=6)
    ax2.set_ylabel('offlap break x (km)')
    ax.set_title('sea level and shelf-break position through time', fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def figure_all(runs, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    n = len(runs)
    cols = min(n, 3)
    rows = (n + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(5.2 * cols, 3.6 * rows),
                             squeeze=False)
    for ax, run in zip(axes.flat, runs):
        _trajectory(ax, [run])
        ax.set_title(run.name, fontsize=9)
    for ax in list(axes.flat)[n:]:
        ax.axis('off')
    fig.tight_layout()
    fig.savefig(path, dpi=120)
    plt.close(fig)


def main(argv):
    names = argv or [n for n in mc.SCENARIOS
                     if os.path.exists(os.path.join(HERE, n, 'output',
                                                    'result.gridb'))]
    runs = []
    for name in names:
        res = os.path.join(HERE, name, 'output', 'result.gridb')
        if not os.path.exists(res):
            print(f'{name}: no result yet')
            continue
        run = Run(name)
        runs.append(run)
        print(f'\n{name}: {mc.SCENARIOS[name][2]}')
        for k, v in measures(run).items():
            print(f'  {k:52s} {v}')
        figure(run, os.path.join(HERE, name, 'output', 'comparison.png'))
    if len(runs) > 1:
        figure_all(runs, os.path.join(HERE, 'comparison_all.png'))


if __name__ == '__main__':
    main(sys.argv[1:])
