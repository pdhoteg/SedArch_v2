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
"""Compare the Gulf of Lions 530 ka runs with profile P1046 and PRGL1-4.

    python case_studies/gulf_of_lions_500ka/compare_case.py          # all runs
    python case_studies/gulf_of_lions_500ka/compare_case.py A_250 ...

Sequences: the deposits between two glacial lowstands (sea-level minima of
the stack at 429, 342, 258, 138 and 24 ka), so that each holds the
falling-stage prism PI and the lowstand prism PII of one 100 kyr cycle, as
in Rabineau et al. (2005); S1 starts at 530 ka and S5 runs to the present.
Thicknesses are today's (compacted) thicknesses, converted to ms TWT with
the paper's 1800 m/s for comparison with Fig. 8.

For each scenario with a result it prints the measures and writes
<scenario>/output/comparison.png: the section with the sequences, the
observed sea floor and D30, the PRGL1-4 age-depth curve and the sand
content at the borehole. With several scenarios it also writes
comparison_all.png.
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

BOUNDS = [530] + [s[4] for s in mc.SEQUENCES] + [0]    # ka, old to young
SHELF = (38.0, 70.0)                                     # km of P1046
# lowstand shoreface top today (m): S3 under D50 at km 51, S4 under D60
# at km 63, S5 under the sea floor at km 63 (Fig. 8, paper velocities)
PII_TOP = {'S3': mc.ms_to_m(126, 178), 'S4': mc.ms_to_m(130, 165),
           'S5': mc.ms_to_m(130, 130)}


def load_obs():
    d = os.path.join(HERE, 'data')
    age = np.loadtxt(os.path.join(d, 'prgl1-4_age_model.csv'), delimiter=',',
                     comments='#', skiprows=4)
    sand = np.loadtxt(os.path.join(d, 'prgl1-4_fine_sand.csv'), delimiter=',',
                      comments='#', skiprows=3)
    return age, sand


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.r = r = Result(path or os.path.join(HERE, name, 'output',
                                                 'result.gridb'))
        self.x = np.arange(r.nx) * r.cellside / 1000.0
        self.age = mc.AGE0 - r.time
        mid = slice(1, r.ny - 1)
        self.surf = r.surf[:, :, mid].mean(axis=2)          # today, trunc.
        self.paleo = np.array([r.abs_top[k][:, mid].mean(axis=1) - r.sea[k]
                               for k in range(len(r.time))])
        self.sand = r.frac[:, 0, :, mid].mean(axis=2)       # (n, nx)
        self.k = {a: int(np.argmin(np.abs(self.age - a))) for a in BOUNDS}

    def seq_thickness(self, i):
        """today's thickness (m) of sequence i (0 = S1) along x"""
        a0, a1 = BOUNDS[i], BOUNDS[i + 1]
        return np.maximum(self.surf[self.k[a1]] - self.surf[self.k[a0]], 0)

    def shoreline(self, a):
        k = int(np.argmin(np.abs(self.age - a)))
        wet = np.nonzero(self.paleo[k] < 0)[0]
        return (self.x[wet[0]], k) if len(wet) else (None, k)

    def well(self, xk):
        i = int(round(xk * 1000 / self.r.cellside))
        top = self.surf[-1, i]
        depth = top - self.surf[:, i]                       # m below floor
        return i, depth


def ms(m):
    return m * 2000.0 / mc.V_SED


def measures(run, obs):
    out = {}
    x = run.x
    shelf = (x >= SHELF[0]) & (x <= SHELF[1])
    out['seq'] = []
    for i, (name, mis, xo, mso, low, top) in enumerate(mc.SEQUENCES):
        th = run.seq_thickness(i)
        j = np.argmax(np.where(shelf, th, -1))
        xs, _ = run.shoreline(low)
        out['seq'].append((name, mis, low, th[shelf].mean(), x[j], ms(th[j]),
                           xo, mso, xs))
    # sea floor and D30 on the shelf
    xo, so = np.array(mc.SEAFLOOR_MS, float).T
    sf = -np.interp(xo, x, run.surf[-1])
    out['seafloor'] = (xo, so / 2000 * mc.V_WATER, sf)
    xd, dd = np.array(mc.D30_MS, float).T
    so_d = np.interp(xd, xo, so)
    d30_obs = mc.ms_to_m(so_d, dd) - so_d / 2000 * mc.V_WATER  # below floor
    d30_sim = np.interp(xd, x, run.surf[-1] - run.surf[run.k[429]])
    out['d30'] = (xd, d30_obs, d30_sim)
    # shelf break today: first x beyond km 50 where the floor steepens to 1 %
    z = run.surf[-1]
    g = -(np.diff(z)) / (run.r.cellside)
    sb = next((x[i] for i in range(len(g) - 3)
               if x[i] > 50 and np.all(g[i:i + 3] > 0.01)), None)
    out['shelf_break'] = (sb, -z[np.searchsorted(x, sb)] if sb else None)
    # lowstand shoreface: depth today at the lowstand shoreline
    out['pii'] = {}
    for name, mis, _, _, low, _ in mc.SEQUENCES[2:]:
        xs, k = run.shoreline(low)
        if xs is None:
            continue
        i = np.searchsorted(x, xs)
        out['pii'][name] = (xs, -run.surf[k, i], PII_TOP[name])
    # PRGL1-4
    i, depth = run.well(mc.PRGL_X)
    age_obs, sand_obs = obs
    out['prgl_floor'] = -run.surf[-1, i]
    out['prgl_total'] = depth[0]
    rows = []
    for a in (100, 200, 300, 400, 500):
        k = int(np.argmin(np.abs(run.age - a)))
        rows.append((a, depth[k], np.interp(a, age_obs[:, 1], age_obs[:, 0])))
    out['prgl_age'] = rows
    sand_rows = []
    for lo, hi in ((0, 100), (100, 200), (200, 300), (300, 400), (400, 530)):
        ks = [k for k in range(1, len(run.age)) if lo <= run.age[k] < hi]
        th = np.array([max(run.surf[k, i] - run.surf[k - 1, i], 0)
                       for k in ks])
        s = np.array([run.sand[k, i] for k in ks])
        sim = (th * s).sum() / th.sum() if th.sum() > 0 else np.nan
        m = (sand_obs[:, 1] >= lo) & (sand_obs[:, 1] < hi)
        sand_rows.append((lo, hi, th.sum(), sim, sand_obs[m, 2].mean() / 100,
                          (sand_obs[m, 0].max() - sand_obs[m, 0].min())))
    out['prgl_sand'] = sand_rows
    return out


def report(run, m):
    print(f'\n{run.name}: {mc.SCENARIOS[run.name][3]}')
    print('  sequence  MIS  lowstand  mean thick. km 38-70  thickest: x km, '
          'ms TWT (obs)        lowstand shoreline x (km)')
    for name, mis, low, mean, xj, msj, xo, mso, xs in m['seq']:
        o = f'({xo:g}, {mso:g})' if xo else '(-)'
        print(f'  {name:8s} {mis:4d}  {low:5d} ka  {mean:9.1f} m           '
              f'{xj:5.1f}, {msj:5.0f}  {o:12s}   '
              f'{xs if xs is None else round(xs, 1)}')
    xo, fo, fs = m['seafloor']
    print('  sea floor (m), km ' + ' / '.join(f'{v:g}' for v in xo[::2]))
    print('    observed  ' + ' / '.join(f'{v:.0f}' for v in fo[::2]))
    print('    simulated ' + ' / '.join(f'{v:.0f}' for v in fs[::2]))
    xd, do, ds = m['d30']
    print('  deposits above D30 (429 ka), m, km ' +
          ' / '.join(f'{v:g}' for v in xd[::2]))
    print('    observed  ' + ' / '.join(f'{v:.0f}' for v in do[::2]))
    print('    simulated ' + ' / '.join(f'{v:.0f}' for v in ds[::2]))
    sb, sbd = m['shelf_break']
    print(f'  shelf break today: x {sb} km, {sbd and round(sbd)} m '
          f'(obs {mc.SHELF_BREAK_X} km, 110-120 m; 170-180 m on interfluves)')
    for name, (xs, d, o) in m['pii'].items():
        print(f'  {name} lowstand shoreline: x {xs:.1f} km, depth today '
              f'{d:.0f} m (obs top of PII about {o:.0f} m)')
    print(f'  PRGL1-4 (x {mc.PRGL_X:g} km): sea floor {m["prgl_floor"]:.0f} m '
          f'(obs {mc.PRGL_DEPTH:g}); 530 kyr of deposit {m["prgl_total"]:.0f} m '
          f'(obs {mc.PRGL_LENGTH:g})')
    print('    horizon depth below floor (m), sim / obs: ' + '; '.join(
        f'{a} ka {s:.0f} / {o:.0f}' for a, s, o in m['prgl_age']))
    print('    interval (ka)  thickness sim / obs (m)  sand sim  fine sand obs')
    for lo, hi, th, s, so, tho in m['prgl_sand']:
        print(f'    {lo:3d}-{hi:<3d}        {th:6.1f} / {tho:5.1f}          '
              f'{s:5.2f}     {so:5.3f}')


COLORS = ['#c8b48c', '#8fb3d9', '#e3a857', '#7fbf7f', '#d98880']


def figure(run, m, obs, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(12, 8.5))
    ax = fig.add_axes([0.07, 0.42, 0.9, 0.53])
    x = run.x
    base = run.surf[run.k[530]]
    ax.fill_between(x, base, base - 60, color='0.85', lw=0)
    for i, (name, *_rest) in enumerate(mc.SEQUENCES):
        lo, hi = run.surf[run.k[BOUNDS[i]]], run.surf[run.k[BOUNDS[i + 1]]]
        ax.fill_between(x, lo, hi, color=COLORS[i], lw=0, label=name)
        ax.plot(x, hi, 'k', lw=0.5)
    for k in range(0, len(run.age), 10):
        ax.plot(x, run.surf[k], color='k', lw=0.15, alpha=0.5)
    xo, fo, _ = m['seafloor']
    ax.plot(xo, -fo, 'r--', lw=1.2, label='observed sea floor')
    xd, do, _ = m['d30']
    ax.plot(xd, -(np.interp(xd, xo, fo) + do), 'r:', lw=1.5,
            label='observed D30')
    ax.axvline(mc.PRGL_X, color='b', lw=0.8)
    ax.text(mc.PRGL_X + 0.3, -60, 'PRGL1-4', color='b')
    ax.set_xlim(20, 100)
    ax.set_ylim(-700, 0)
    ax.set_xlabel('km from the coast')
    ax.set_ylabel('m (today)')
    ax.set_title(f'{run.name}: sequences between lowstands (lines every 10 kyr)')
    ax.legend(loc='lower left', fontsize=8, ncol=2)
    # PRGL1-4 age-depth
    ax2 = fig.add_axes([0.07, 0.06, 0.4, 0.28])
    i, depth = run.well(mc.PRGL_X)
    age_obs, sand_obs = obs
    ax2.plot(run.age, depth, label='simulated')
    ax2.plot(age_obs[:, 1], age_obs[:, 0], 'k.', ms=3, label='PRGL1-4')
    ax2.invert_yaxis()
    ax2.set_xlabel('age (ka)')
    ax2.set_ylabel('m below sea floor')
    ax2.legend(fontsize=8)
    ax2.set_title('PRGL1-4 age-depth')
    ax3 = fig.add_axes([0.56, 0.06, 0.41, 0.28])
    ks = range(1, len(run.age))
    ax3.plot([run.age[k] for k in ks], [run.sand[k, i] for k in ks],
             lw=0.8, label='sand fraction (sim)')
    ax3.plot(sand_obs[:, 1], sand_obs[:, 2] / 100, 'k', lw=0.4,
             label='fine sand (obs)')
    ax3b = ax3.twinx()
    ax3b.plot(run.age, run.r.sea, color='0.6', lw=0.6)
    ax3b.set_ylabel('sea level (m)', color='0.5')
    ax3.set_xlim(530, 0)
    ax3.set_xlabel('age (ka)')
    ax3.legend(fontsize=8, loc='upper left')
    ax3.set_title('PRGL1-4 sand')
    fig.savefig(path, dpi=110)
    plt.close(fig)


def figure_all(runs, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(runs), 1, figsize=(11, 2.6 * len(runs)),
                            sharex=True)
    for ax, run in zip(np.atleast_1d(axs), runs):
        for i, (name, *_r) in enumerate(mc.SEQUENCES):
            lo = run.surf[run.k[BOUNDS[i]]]
            hi = run.surf[run.k[BOUNDS[i + 1]]]
            ax.fill_between(run.x, lo, hi, color=COLORS[i], lw=0)
        ax.set_ylim(-600, 0)
        ax.set_xlim(20, 100)
        ax.set_title(run.name, fontsize=9)
        ax.set_ylabel('m')
    np.atleast_1d(axs)[-1].set_xlabel('km from the coast')
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


def main(argv):
    names = argv or list(mc.SCENARIOS)
    obs = load_obs()
    runs = []
    for name in names:
        p = os.path.join(HERE, name, 'output', 'result.gridb')
        if not os.path.exists(p):
            print(f'{name}: no result')
            continue
        run = Run(name, p)
        m = measures(run, obs)
        report(run, m)
        figure(run, m, obs, os.path.join(HERE, name, 'output',
                                         'comparison.png'))
        runs.append(run)
    if len(runs) > 1:
        figure_all(runs, os.path.join(HERE, 'comparison_all.png'))


if __name__ == '__main__':
    main(sys.argv[1:])
