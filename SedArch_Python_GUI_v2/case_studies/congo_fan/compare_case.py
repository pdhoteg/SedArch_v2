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
"""Compare the Congo fan runs with Laurent et al. (2020).

    python case_studies/congo_fan/compare_case.py               # all runs
    python case_studies/congo_fan/compare_case.py S2_precession ...

For each scenario with a result it prints the measures and writes
<scenario>/output/comparison.png: the fan thickness today, the section down
the axis (horizons every 10 kyr, coloured by sand content) and the distance
of the depocentre of each 1 kyr layer from the canyon mouth through time.
With several scenarios it also writes comparison_all.png.

Measures and published values (decompacted volumes in the paper; here the
supply is exact and the deposits are compacted):
- supply per cycle A-D (km3): 1996, 1097, 3446 and 962;
- main up-fan avulsions about 200 km from the canyon mouth;
- deposits more than 700 km beyond the canyon mouth during the
  progradation of 38-28 ka;
- mud in the terminal lobes: 82 +- 4 % (cores);
- four cycles of progradation and retrogradation: 210-130, 130-85, 85-15
  and 15-0 ka.
The depocentre of a layer is the x of the peak of its sand summed across
the fan (smoothed over 30 km); its lobe front is the x with 90 % of that
sand upstream. The mud spreads to the closed end of the abyssal plain in
every step, so the total thickness would hide both.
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

MOUTH = mc.SOURCE_IX * mc.CS / 1000.0     # km: the canyon mouth (source)
LOBES_X = 1000.0                          # km: terminal lobes beyond this
CYCLE_BOUNDS = [210, 130, 85, 15, 0]      # ka, progradation cycles (paper)
OBS = {'avulsion_km': 200, 'prograde_km': 700, 'lobe_mud': (0.82, 0.04)}


def smooth(v, n=5):
    k = np.ones(n) / n
    return np.convolve(v, k, mode='same')


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.r = r = Result(path or os.path.join(HERE, name, 'output',
                                                 'result.gridb'))
        self.x = np.arange(r.nx) * r.cellside / 1000.0
        self.age = mc.AGE0 - r.time
        self.th = np.maximum(r.thickness(), 0.0)        # (n-1, nx, ny)
        self.cell = (r.cellside / 1000.0) ** 2          # km2
        # the sand of each layer, summed across the fan: its peak is the
        # depocentre, the x with 90 % of it upstream the lobe front (the mud
        # spreads to the closed end of the plain and would hide both)
        prof = (self.th * r.frac[1:, 0]).sum(axis=2)     # (n-1, nx)
        self.dep_x, self.reach = [], []
        for p in prof:
            s = smooth(p)
            if s.max() <= 0:
                self.dep_x.append(np.nan)
                self.reach.append(np.nan)
                continue
            self.dep_x.append(self.x[np.argmax(s)] - MOUTH)
            c = np.cumsum(p)
            self.reach.append(self.x[np.searchsorted(c, 0.9 * c[-1])] -
                              MOUTH)
        self.dep_x = np.array(self.dep_x)
        self.reach = np.array(self.reach)
        self.mid_age = 0.5 * (self.age[1:] + self.age[:-1])

    def volume(self, old, young):
        k = (self.mid_age <= old) & (self.mid_age >= young)
        return self.th[k].sum() * self.cell * 1e-3       # km3 (m x km2)

    def lobe_mud(self):
        sl = self.x > LOBES_X
        th = self.th[:, sl, :]
        mud = self.r.frac[1:, 1][:, sl, :]
        sand = self.r.frac[1:, 0][:, sl, :]
        fine = mud / np.maximum(mud + sand, 1e-12)    # of sand and mud only
        return float((fine * th).sum() / max(th.sum(), 1e-12))


def supply(name):
    qs, sand, _, _ = mc.SCENARIOS[name]
    return [(c, sum(qs(mc.AGE0 - a - 0.5) for a in range(young, old)))
            for c, old, young, _ in mc.CYCLES]


def measures(run):
    m = {}
    m['supply'] = supply(run.name)
    m['deposit'] = [(c, run.volume(old, young))
                    for c, old, young, _ in mc.CYCLES]
    m['total'] = run.volume(210, 0)
    up = run.dep_x[np.isfinite(run.dep_x)]
    m['depocentre_median'] = float(np.median(up))
    k = (run.mid_age <= 38) & (run.mid_age >= 28)
    m['reach_38_28'] = float(np.nanmax(run.reach[k]))
    m['reach_max'] = float(np.nanmax(run.reach))
    m['lobe_mud'] = run.lobe_mud()
    # fan length: farthest x with 5 m of deposit on the axis today
    tot = run.th.sum(axis=0)
    ax = tot[:, int(round(mc.AXIS_Y * 1000 / run.r.cellside))]
    m['length'] = float(run.x[np.nonzero(ax > 5)[0][-1]] - MOUTH) \
        if (ax > 5).any() else 0.0
    w = tot[int(round(900 * 1000 / run.r.cellside))]
    m['width_900'] = float((w > 5).sum() * run.r.cellside / 1000)
    if run.r.toc is not None:
        toc = run.r.toc[1:]
        m['toc_lobes'] = float((toc[:, run.x > LOBES_X] *
                                run.th[:, run.x > LOBES_X]).sum() /
                               max(run.th[:, run.x > LOBES_X].sum(), 1e-12))
    # depocentre advance per published cycle: (mean distance, trend km/kyr)
    m['cycles'] = []
    for old, young in zip(CYCLE_BOUNDS[:-1], CYCLE_BOUNDS[1:]):
        k = (run.mid_age <= old) & (run.mid_age >= young)
        a, d = run.mid_age[k], run.reach[k]
        ok = np.isfinite(d)
        slope = np.polyfit(-a[ok], d[ok], 1)[0] if ok.sum() > 2 else np.nan
        m['cycles'].append((old, young, float(np.nanmean(d)), float(slope)))
    return m


def report(run, m):
    print(f'\n{run.name}: {mc.SCENARIOS[run.name][3]}')
    print('  cycle   published   supplied   deposit today (compacted, km3)')
    for (c, _, _, pub), (_, s), (_, d) in zip(mc.CYCLES, m['supply'],
                                              m['deposit']):
        print(f'  {c:5s} {pub:11.0f} {s:10.0f} {d:12.0f}')
    print(f'  all   {7500:11.0f} {sum(s for _, s in m["supply"]):10.0f} '
          f'{m["total"]:12.0f}')
    print(f'  sand depocentre from the canyon mouth, median: '
          f'{m["depocentre_median"]:.0f} km (main avulsions about '
          f'{OBS["avulsion_km"]} km)')
    print(f'  sand lobe front beyond the mouth 38-28 ka: {m["reach_38_28"]:.0f} km '
          f'(over {OBS["prograde_km"]} km); most: {m["reach_max"]:.0f} km')
    print(f'  fan length (5 m on the axis): {m["length"]:.0f} km; width at '
          f'x = 900 km: {m["width_900"]:.0f} km')
    print(f'  mud in the lobes (x > {LOBES_X:.0f} km): '
          f'{100 * m["lobe_mud"]:.0f} % (cores {100 * OBS["lobe_mud"][0]:.0f}'
          f' +- {100 * OBS["lobe_mud"][1]:.0f} %)')
    if 'toc_lobes' in m:
        print(f'  TOC of the lobe deposits: {m["toc_lobes"]:.2f} wt %')
    print('  cycle (ka)   mean lobe front (km)   advance (km/kyr, + = '
          'progradation)')
    for old, young, d, s in m['cycles']:
        print(f'  {old:3d}-{young:<3d}     {d:10.0f}            {s:+8.2f}')


def _map(ax, run):
    tot = run.th.sum(axis=0)
    y = np.arange(run.r.ny) * run.r.cellside / 1000.0
    im = ax.pcolormesh(run.x, y, tot.T, shading='auto', cmap='viridis',
                       vmax=np.percentile(tot[tot > 0], 99) if
                       (tot > 0).any() else 1)
    ax.contour(run.x, y, run.r.surf[0].T, levels=np.arange(-5000, 0, 500),
               colors='w', linewidths=0.4, alpha=0.6)
    ax.axvline(MOUTH, color='r', lw=0.8, ls='--')
    ax.set_aspect('equal')
    ax.set_xlim(250, run.x[-1])
    ax.set_title(f'{run.name}: deposit thickness today (m)')
    ax.set_xlabel('km down the axis')
    ax.set_ylabel('km')
    return im


def _section(ax, run):
    iy = int(round(mc.AXIS_Y * 1000 / run.r.cellside))
    r = run.r
    n = len(r.time)
    for k in range(1, n):
        sand = r.frac[k][0][:, iy]
        mud = r.frac[k][1][:, iy]
        s = sand / np.maximum(sand + mud, 1e-12)
        ax.fill_between(run.x, r.surf[k - 1][:, iy], r.surf[k][:, iy],
                        color=(0.95, 0.8 - 0.6 * s.mean(), 0.3), lw=0,
                        alpha=0.9)
    for k in range(0, n, 10):
        ax.plot(run.x, r.surf[k][:, iy], 'k', lw=0.3)
    ax.plot(run.x, r.surf[0][:, iy], 'k', lw=1)
    ax.set_xlim(MOUTH - 40, run.x[-1])
    lo = r.surf[0][:, iy][run.x > MOUTH - 40].min()
    ax.set_ylim(lo - 50, r.surf[-1][:, iy][run.x > MOUTH - 40].max() + 50)
    ax.set_title('axis section, horizons every 10 kyr (redder: sandier)')
    ax.set_xlabel('km down the axis')
    ax.set_ylabel('m')


def _depocentre(ax, runs):
    for run in runs:
        ln, = ax.plot(run.mid_age, smooth(run.reach, 5), lw=1.2,
                      label=f'{run.name} lobe front')
        ax.plot(run.mid_age, smooth(run.dep_x, 5), lw=0.6, ls='--',
                color=ln.get_color())
    ax.axhline(OBS['avulsion_km'], color='k', ls=':', lw=0.8)
    ax.axhline(OBS['prograde_km'], color='k', ls='--', lw=0.8)
    for b in CYCLE_BOUNDS[1:-1]:
        ax.axvline(b, color='grey', lw=0.6)
    ax.axvspan(28, 38, color='orange', alpha=0.15)
    ax.set_xlim(210, 0)
    ax.set_xlabel('age (ka)')
    ax.set_ylabel('km beyond the canyon mouth')
    ax.set_title('sand of each 1 kyr layer: lobe front (solid), depocentre '
                 '(dashed); black: 200 km avulsions, 700 km')
    ax.legend(fontsize=7)


def figure(run, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(3, 1, figsize=(11, 12))
    im = _map(axs[0], run)
    fig.colorbar(im, ax=axs[0], shrink=0.8)
    _section(axs[1], run)
    _depocentre(axs[2], [run])
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def figure_all(runs, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(11, 4.5))
    _depocentre(ax, runs)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main(argv):
    names = argv or list(mc.SCENARIOS)
    runs = []
    for name in names:
        p = os.path.join(HERE, name, 'output', 'result.gridb')
        if not os.path.exists(p):
            print(f'{name}: no result')
            continue
        run = Run(name, p)
        report(run, measures(run))
        figure(run, os.path.join(HERE, name, 'output', 'comparison.png'))
        runs.append(run)
    if len(runs) > 1:
        figure_all(runs, os.path.join(HERE, 'comparison_all.png'))


if __name__ == '__main__':
    main(sys.argv[1:])
