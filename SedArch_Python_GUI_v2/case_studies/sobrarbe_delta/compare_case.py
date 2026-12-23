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
"""Compare the Sobrarbe runs with Rodriguez-Salgado et al. (2015).

    python case_studies/sobrarbe_delta/compare_case.py [RUN ...]

Prints, for each run: the deposit thickness along the dip section through
the Boltana anticline (Fig. 2: about 370 m at the entry, about 850 m in
the Coscollar syncline, none over the anticline crest, about 450 m of
clay at the NW end), the thickest deposit (up to 800 m), the grain-size
belts along the basin axis (Fig. 1) and the strike section 15 km from the
entry (one continuous lens); and writes comparison.png per run and
comparison_all.png.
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

# From the abstract (Figs 1-2), read off the figures
PAPER = {
    'dip_section_m': [(1.5, 370), (12.0, 850), (24.0, 0), (31.0, 450)],
    'max_thickness_m': 800,
    # most of each grain size in the deposit, and where (km from entry)
    'belts': {'coarse_sand': (0.5, 'entry'), 'medium_sand': (0.33, 'proximal'),
              'fine_sand': (0.4, 'delta front'), 'silt': (0.45, 'mid basin'),
              'clay': (1.0, 'distal')},
    'crest_free_km': (17.5, 29.5),          # no deposit on the anticline
}
SECTION_Y = mc.ANTICLINE['y']               # km: dip section (Fig. 2)
STRIKE_X = 15.0                             # km: section B


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.r = sc.Result(path or os.path.join(HERE, name, 'output',
                                                'result.gridb'))
        r = self.r
        self.cs = r.cellside / 1000.0
        self.xk = np.arange(r.nx) * self.cs
        self.yk = np.arange(r.ny) * self.cs
        self.th = r.surf[-1] - r.surf[0]          # deposit (m)
        lay = np.clip(r.thickness(), 0, None)     # (n-1, nx, ny)
        nsed = r.frac.shape[1]
        # deposit of each sediment (m), and its share of the deposit
        self.sed = np.array([(lay * r.frac[1:, i]).sum(axis=0)
                             for i in range(nsed)])
        tot = np.maximum(self.sed.sum(axis=0), 1e-6)
        self.share = self.sed / tot
        self.iy = int(round(SECTION_Y / self.cs))
        self.ix = int(round(STRIKE_X / self.cs))

    def dip_section(self):
        return self.xk, self.th[:, self.iy]

    def strike_section(self):
        return self.yk, self.th[self.ix, :]

    def crest(self):
        """deposit (m) on the anticline crest: mean and most, where the
        initial swell is more than half its height"""
        x = self.xk[:, None] * np.ones((1, len(self.yk)))
        y = self.yk[None, :] * np.ones((len(self.xk), 1))
        m = mc.anticline_shape(x, y) > 0.5
        return float(self.th[m].mean()), float(self.th[m].max())

    def belts(self):
        """for each clastic grain size: its largest share along the dip
        section (in cells with more than 20 m of deposit) and where"""
        x, th = self.dip_section()
        ok = th > 20
        out = {}
        for i, n in enumerate(mc.NAMES):
            s = np.where(ok, self.share[i, :, self.iy], -1)
            k = int(np.argmax(s))
            out[n] = (float(s[k]), float(x[k]))
        k = len(mc.NAMES)
        s = np.where(ok, self.share[k, :, self.iy], -1)
        out['nummulites'] = (float(s.max()), float(x[int(np.argmax(s))]))
        return out


def measures(run):
    x, th = run.dip_section()
    m = {}
    for xk, obs in PAPER['dip_section_m']:
        k = int(round(xk / run.cs))
        m[f'dip {xk:g} km'] = (float(th[k]), obs)
    m['thickest'] = (float(run.th.max()), PAPER['max_thickness_m'])
    m['crest mean/most'] = run.crest()
    y, ts = run.strike_section()
    m['strike lens'] = (float(ts.min()), float(ts.max()))
    return m


def report(run):
    print(f"\n== {run.name}: {mc.SCENARIOS[run.name]['text']}")
    for k, v in measures(run).items():
        if k == 'crest mean/most':
            print(f'  {k:18s} {v[0]:7.0f} {v[1]:7.0f} m   (paper: none)')
        elif k == 'strike lens':
            print(f'  {k:18s} {v[0]:7.0f} to {v[1]:.0f} m at {STRIKE_X:g} '
                  'km (paper: one continuous lens)')
        else:
            print(f'  {k:18s} {v[0]:7.0f} m   (paper about {v[1]:g} m)')
    print('  grain-size belts along the dip section (largest share, where):')
    for n, (s, xk) in run.belts().items():
        p = PAPER['belts'].get(n)
        ps = f'(paper up to {p[0]:g}, {p[1]})' if p else ''
        print(f'    {n:12s} {s:5.2f} at {xk:5.1f} km  {ps}')
    vol = run.th.sum() * run.cs ** 2 / 1e3
    print(f'  deposit volume {vol:.0f} km3')


def figure(run, out=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(13, 8))
    a = ax[0, 0]
    im = a.imshow(run.th.T, origin='lower', cmap='viridis',
                  extent=[0, run.xk[-1], 0, run.yk[-1]])
    a.axhline(SECTION_Y, color='w', lw=0.8)
    a.axvline(STRIKE_X, color='w', lw=0.8, ls='--')
    a.set_title('deposit thickness (m)')
    a.set_xlabel('km from the SE entry (N330)')
    a.set_ylabel('km across')
    fig.colorbar(im, ax=a)
    a = ax[0, 1]
    x, th = run.dip_section()
    a.plot(x, th, 'k', label='model')
    px, pz = zip(*PAPER['dip_section_m'])
    a.plot(px, pz, 'ro', label='Fig. 2 (read off)')
    a.axvspan(*PAPER['crest_free_km'], color='orange', alpha=0.2,
              label='anticline crest')
    a.set_title(f'dip section at {SECTION_Y:g} km across')
    a.set_xlabel('km')
    a.set_ylabel('m')
    a.legend()
    a = ax[1, 0]
    for i, n in enumerate(mc.NAMES + ['nummulites']):
        a.plot(x, run.share[i, :, run.iy], label=n.replace('_', ' '))
    a.set_title('share of each grain size along the dip section')
    a.set_xlabel('km')
    a.legend(fontsize=8)
    a = ax[1, 1]
    y, ts = run.strike_section()
    a.plot(y, ts, 'k')
    a.set_title(f'strike section B, {STRIKE_X:g} km from the entry')
    a.set_xlabel('km across')
    a.set_ylabel('m')
    fig.suptitle(f'Sobrarbe delta, {run.name}')
    fig.tight_layout()
    fig.savefig(out or os.path.join(HERE, run.name, 'comparison.png'),
                dpi=110)
    plt.close(fig)


def figure_all(runs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 5))
    for run in runs:
        x, th = run.dip_section()
        ax.plot(x, th, label=run.name)
    px, pz = zip(*PAPER['dip_section_m'])
    ax.plot(px, pz, 'ko', label='paper')
    ax.axvspan(*PAPER['crest_free_km'], color='orange', alpha=0.2)
    ax.set_xlabel('km from the SE entry')
    ax.set_ylabel('deposit (m)')
    ax.set_title('Sobrarbe dip section through the Boltana anticline')
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, 'comparison_all.png'), dpi=110)
    plt.close(fig)


def main(argv):
    names = argv or [n for n in mc.SCENARIOS if os.path.exists(
        os.path.join(HERE, n, 'output', 'result.gridb'))]
    runs = [Run(n) for n in names]
    for run in runs:
        report(run)
        figure(run)
    if len(runs) > 1:
        figure_all(runs)


if __name__ == '__main__':
    main(sys.argv[1:])
