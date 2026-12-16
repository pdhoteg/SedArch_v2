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
"""Compare the SW Madagascar reef runs with Boyden et al. (2023).

    python case_studies/madagascar_reef/compare_case.py          # all
    python case_studies/madagascar_reef/compare_case.py Full ...

For each scenario with a result it prints the measures and writes
<scenario>/output/comparison.png: the section across the reef (y = 2.5 km)
with the Last Interglacial (LIG, 130-115 ka) deposits marked, and the sea
level of the scenario. With several scenarios it also writes
comparison_all.png.

Published values (their Dionisos runs; observation: a fossil reef flat at
+2.1 m under 3.1 m of calcarenite):
- LIG reef above present sea level at the reef crest (their Well C): only
  in Full, top at +3.5 m;
- greatest LIG thickness: Baseline 24.5 m, Full 24.1 m, G2A5 13.0 m;
- greatest water depth at their Well B in the LIG: 17, 22 and 18 m.
Here well C is on the crest and well B 0.7 km behind it (the positions of
the paper's wells are not given; see NOTE.md).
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

PAPER = {'Baseline': (24.5, 17, None), 'Full': (24.1, 22, 3.5),
         'G2A5': (13.0, 18, None)}      # LIG thickness, Well B depth, C top
OBS_REEF_FLAT = 2.1                      # m above present sea level
LINE_Y = 2.5                             # km


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.r = r = Result(path or os.path.join(HERE, name, 'output',
                                                 'result.gridb'))
        cs = r.cellside / 1000.0
        self.x = np.arange(r.nx) * cs
        self.age = mc.AGE0 - r.time
        self.iy = int(round(LINE_Y * 1000 / r.cellside))
        old, young = mc.LIG
        self.k0 = int(np.argmin(np.abs(self.age - old)))
        self.k1 = int(np.argmin(np.abs(self.age - young)))

    def node(self, xk):
        return int(round(xk * 1000 / self.r.cellside)), self.iy


def measures(run):
    r = run.r
    m = {}
    lig = r.surf[run.k1] - r.surf[run.k0]               # preserved today
    m['lig_max'] = float(lig.max())
    m['lig_max_x'] = float(run.x[np.unravel_index(lig.argmax(),
                                                   lig.shape)[0]])
    # LIG deposit thickness laid down (before later erosion)
    laid = (r.steps[run.k1]['top'] - r.steps[run.k0]['top'])
    m['lig_laid_max'] = float(laid.max())
    for w, xk in mc.WELLS:
        i, j = run.node(xk)
        m[w] = {
            'lig': float(lig[i, j]),
            'lig_top': float(r.surf[run.k1][i, j]),
            'max_depth': float(max(r.sea[k] - r.steps[k]['top'][i, j]
                                   for k in range(run.k0, run.k1 + 1))),
            'today': float(r.surf[-1][i, j]),
        }
    # highest preserved LIG deposit (top of a LIG layer with 0.5 m or more)
    tops = np.where(lig > 0.5, r.surf[run.k1], -np.inf)
    m['lig_highest'] = float(tops.max())
    return m


def report(run, m):
    pt, pb, pc = PAPER.get(mc.base(run.name), (None, None, None))
    print(f'\n{run.name}: {mc.describe(run.name)}')
    print(f'  greatest LIG thickness today: {m["lig_max"]:.1f} m at x = '
          f'{m["lig_max_x"]:.2f} km (laid down: {m["lig_laid_max"]:.1f} m);'
          f' paper {pt} m')
    c = m['C_reef_crest']
    print(f'  well C (crest): LIG {c["lig"]:.1f} m, its top today '
          f'{c["lig_top"]:+.1f} m ({"above" if c["lig_top"] > 0 else "below"}'
          f' present sea level); paper: '
          f'{"above, +%.1f m" % pc if pc else "below"}')
    b = m['B_back_reef']
    print(f'  well B (back reef): greatest water depth in the LIG '
          f'{b["max_depth"]:.1f} m; paper {pb} m')
    print(f'  highest preserved LIG deposit: {m["lig_highest"]:+.1f} m '
          f'(observed reef flat {OBS_REEF_FLAT:+.1f} m)')


def _section(ax, run):
    r = run.r
    iy = run.iy
    x = run.x
    for k in range(1, len(r.time)):
        lo, hi = r.surf[k - 1][:, iy], r.surf[k][:, iy]
        if run.k0 < k <= run.k1:
            c = '#e65100'
        elif k <= run.k0:
            c = '#bdbdbd'
        else:
            c = '#fff59d'
        ax.fill_between(x, lo, hi, color=c, lw=0)
    ax.plot(x, r.surf[0][:, iy], 'k', lw=1)
    ax.plot(x, r.surf[-1][:, iy], 'k', lw=0.6)
    ax.axhline(0, color='b', lw=0.6)
    ax.axhline(OBS_REEF_FLAT, color='g', lw=0.8, ls='--')
    for w, xk in mc.WELLS:
        ax.axvline(xk, color='k', lw=0.5, ls=':')
        ax.text(xk, 22, w.split('_')[0], fontsize=8, ha='center')
    ax.set_xlim(2, 7)
    ax.set_ylim(-60, 30)
    ax.plot([], [], color='#bdbdbd', lw=6, label='150-130 ka')
    ax.plot([], [], color='#e65100', lw=6, label='LIG 130-115 ka')
    ax.plot([], [], color='#fff59d', lw=6, label='after 115 ka')
    ax.plot([], [], 'g--', label='observed reef flat +2.1 m')
    ax.legend(fontsize=7, loc='upper right')
    ax.set_title(f'{run.name}: section y = {LINE_Y} km')
    ax.set_xlabel('km offshore')
    ax.set_ylabel('m')


def _sealevel(ax, runs):
    for run in runs:
        ax.plot(run.age, run.r.sea, label=run.name)
    ax.set_xlim(140, 110)
    ax.set_ylim(-40, 12)
    ax.axhline(0, color='k', lw=0.5)
    ax.set_xlabel('age (ka)')
    ax.set_ylabel('sea level (m)')
    ax.legend(fontsize=7)


def figure(run, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 1, figsize=(10, 8),
                            gridspec_kw={'height_ratios': [2, 1]})
    _section(axs[0], run)
    _sealevel(axs[1], [run])
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def figure_all(runs, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(runs) + 1, 1, figsize=(10, 3.6 * len(runs)
                                                       + 3))
    for ax, run in zip(axs, runs):
        _section(ax, run)
    _sealevel(axs[-1], runs)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def main(argv):
    names = argv or list(mc.RUNS)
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
