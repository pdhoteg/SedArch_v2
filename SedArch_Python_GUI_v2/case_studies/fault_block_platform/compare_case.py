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
"""Compare the fault-block platform runs with Masiero et al. (2020).

    python case_studies/fault_block_platform/compare_case.py        # all
    python case_studies/fault_block_platform/compare_case.py H1_horst

Masiero et al. compare their CarboCAT runs qualitatively with the
conceptual models of Dorobek (2011) and others. Each statement is turned
into a measure on zones across the faults (all y within 4 km of the fault
centres, where the throw is near its largest):

Horst (run 1)
  H-a reef grows preferentially on the windward (west) footwall crest;
  H-b fine sediment is shed into the leeward (east) basin at highstands;
  H-c the longest hiatuses are on the windward crest;
  H-d the uplifted crests fold the platform strata: the inner platform is
      thicker than the crests ('sagging').
Half-graben (run 2)
  G-a strata thicken basinward, toward the hanging wall of F2;
  G-b reef grows on the windward footwall crest of F1;
  G-c reef build-ups backstep toward the crest as the block rotates;
  G-d the windward basin (west of F1) stays thin, the graben holds most of
      the siliciclastics;
  G-e the longest hiatuses are on the crest.
High transport (run 2b against run 2)
  T-a less platform accumulation and more resedimentation into the basin;
  T-b subdued margin relief.

It prints the measures and writes <scenario>/output/comparison.png (dip
section coloured by facies, chronostratigraphic diagram, zone measures) and
comparison_all.png with several scenarios.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)

from sedarch_check import Result, read_records  # noqa: E402
import make_case as mc  # noqa: E402

FACIES = ['reef', 'platform_interior_1', 'platform_interior_2',
          'siliciclastic', 'pelagic', 'mixed_reworked']
COLOURS = ['#e91e63', '#29b6f6', '#3949ab', '#ffb300', '#9e9e9e',
           '#ab47bc']
ZONES = {
    'horst': [('west basin', 0.4, 4.8), ('west crest', 5.2, 6.6),
              ('inner platform', 6.6, 9.4), ('east crest', 9.4, 10.8),
              ('east basin', 11.2, 15.6)],
    'half_graben': [('windward basin', 0.4, 3.2), ('crest F1', 3.6, 5.6),
                    ('upper dip slope', 5.6, 9.5),
                    ('lower dip slope', 9.5, 13.0), ('graben', 13.0, 15.0)],
}
HALF_WIDTH = 4.0                       # km along strike around the centre


class Run:
    def __init__(self, name, path=None):
        self.name = name
        self.struct = mc.SCENARIOS[name][0]
        path = path or os.path.join(HERE, name, 'output', 'result.gridb')
        self.r = r = Result(path)
        cs = r.cellside / 1000.0
        self.x = np.arange(r.nx) * cs
        self.y = np.arange(r.ny) * cs
        self.ys = np.abs(self.y - mc.YC) <= HALF_WIDTH
        self.th = np.maximum(r.thickness(), 0.0)          # (n-1, nx, ny)
        self.exposure = np.zeros((r.nx, r.ny))
        for k, v in read_records(path):
            if k == 'EXPOSURE_MAP':
                self.exposure += v
        self.fac = np.rint(r.facies[1:]).astype(int) \
            if r.facies is not None else None
        self.top = r.steps[-1]['top'] + r.cum[-1]
        self.mid_t = 0.5 * (r.time[1:] + r.time[:-1])

    def sel(self, x0, x1):
        return (self.x >= x0) & (self.x < x1)

    def zmean(self, a, x0, x1):
        return float(a[self.sel(x0, x1)][:, self.ys].mean())

    def zfac(self, i, x0, x1, tsel=None):
        """part of the deposit of zone made of facies i (1 = first)"""
        th = self.th[:, self.sel(x0, x1)][:, :, self.ys]
        f = self.fac[:, self.sel(x0, x1)][:, :, self.ys]
        if tsel is not None:
            th, f = th[tsel], f[tsel]
        return float(th[f == i].sum() / max(th.sum(), 1e-9))

    def reef_x(self, window=500.0):
        """thickness-weighted mean x of the reef deposits per window (ka),
        within the block (crest to graben)"""
        out = []
        inb = self.x > 3.6 if self.struct == 'half_graben' else \
            np.ones_like(self.x, bool)
        for t0 in np.arange(0, self.r.time[-1], window):
            k = (self.mid_t >= t0) & (self.mid_t < t0 + window)
            th = self.th[k][:, inb][:, :, self.ys]
            reef = (self.fac[k][:, inb][:, :, self.ys] == 1)
            w = (th * reef).sum(axis=(0, 2))
            out.append((t0 + window / 2, float((w * self.x[inb]).sum() /
                                               max(w.sum(), 1e-9))
                        if w.sum() > 0 else np.nan))
        return out


def measures(run):
    tot = run.th.sum(axis=0)
    zs = ZONES[run.struct]
    m = {'zones': {}}
    for z, a, b in zs:
        m['zones'][z] = {
            'deposit': run.zmean(tot, a, b),
            'exposed': run.zmean(run.exposure, a, b),
            'top': run.zmean(run.top, a, b),
            'facies': [run.zfac(i + 1, a, b) for i in range(len(FACIES))],
        }
    m['reef_x'] = run.reef_x()
    # highstand fines: deposit of the steps with the sea above -20 m
    sea = 0.5 * (run.r.sea[1:] + run.r.sea[:-1])
    hs = sea > -20
    m['highstand'] = {z: float(run.th[hs][:, run.sel(a, b)][:, :, run.ys]
                               .sum(axis=0).mean()) for z, a, b in zs}
    return m


def verdict(ok):
    return 'yes' if ok else 'NO'


def report(run, m, ref=None):
    z = m['zones']
    print(f'\n{run.name}: {mc.SCENARIOS[run.name][3]}')
    print('  zone              deposit m  top m  exposed ka  ' +
          '  '.join(f[:8] for f in FACIES))
    for name, d in z.items():
        print(f'  {name:16s} {d["deposit"]:9.0f} {d["top"]:6.0f} '
              f'{d["exposed"]:11.0f}  ' +
              '  '.join(f'{v:8.2f}' for v in d['facies']))
    rx = ', '.join(f'{t / 1000:.2f} My: {x:.1f}' for t, x in m['reef_x']
                   if np.isfinite(x))
    print(f'  mean x of the reef deposits (km): {rx}')
    if run.struct == 'horst':
        a = z['west crest']['facies'][0] > z['east crest']['facies'][0]
        b = m['highstand']['east basin'] > m['highstand']['west basin']
        c = z['west crest']['exposed'] >= max(d['exposed'] for d in
                                              z.values()) - 1e-6
        d = z['inner platform']['deposit'] > max(z['west crest']['deposit'],
                                                 z['east crest']['deposit'])
        print(f'  H-a reef on the windward crest: {verdict(a)} '
              f'(reef part west {z["west crest"]["facies"][0]:.2f}, east '
              f'{z["east crest"]["facies"][0]:.2f})')
        print(f'  H-b highstand shedding to the leeward basin: {verdict(b)} '
              f'(highstand deposit east {m["highstand"]["east basin"]:.0f} m,'
              f' west {m["highstand"]["west basin"]:.0f} m)')
        print(f'  H-c longest hiatus on the windward crest: {verdict(c)}')
        print(f'  H-d inner platform thicker than the crests: {verdict(d)}')
    else:
        a = z['graben']['deposit'] > z['lower dip slope']['deposit'] > \
            z['upper dip slope']['deposit']
        b = z['crest F1']['facies'][0] >= max(d['facies'][0] for d in
                                              z.values()) - 1e-6
        xs = [x for _, x in m['reef_x'] if np.isfinite(x)]
        c = len(xs) > 2 and np.polyfit(np.arange(len(xs)), xs, 1)[0] < 0
        dd = z['windward basin']['deposit'] < z['graben']['deposit'] and \
            z['graben']['facies'][3] >= max(v['facies'][3]
                                             for v in z.values()) - 1e-6
        e = z['crest F1']['exposed'] >= max(v['exposed'] for v in
                                            z.values()) - 1e-6
        print(f'  G-a strata thicken toward the graben: {verdict(a)}')
        print(f'  G-b reef on the windward crest: {verdict(b)}')
        print(f'  G-c reefs backstep toward the crest: {verdict(c)}')
        print(f'  G-d thin windward basin, siliciclastics in the graben: '
              f'{verdict(dd)}')
        print(f'  G-e longest hiatus on the crest: {verdict(e)}')
        if ref is not None:
            r = ref['zones']
            plat = z['crest F1']['deposit'] + z['upper dip slope']['deposit']
            plat0 = r['crest F1']['deposit'] + r['upper dip slope']['deposit']
            fill = z['graben']['facies'][5] + z['graben']['facies'][2]
            fill0 = r['graben']['facies'][5] + r['graben']['facies'][2]
            rel = z['crest F1']['top'] - z['graben']['top']
            rel0 = r['crest F1']['top'] - r['graben']['top']
            print(f'  T-a less platform, more resedimented basin fill than '
                  f'run 2: {verdict(plat < plat0 and fill > fill0)} '
                  f'(platform {plat:.0f} vs {plat0:.0f} m; reworked part of '
                  f'the graben {fill:.2f} vs {fill0:.2f})')
            print(f'  T-b subdued relief crest-graben: {verdict(rel < rel0)}'
                  f' ({rel:.0f} vs {rel0:.0f} m)')


def _section(ax, run):
    r = run.r
    iy = int(round(mc.YC * 1000 / r.cellside))
    for k in range(1, len(r.time)):
        lo, hi = r.surf[k - 1][:, iy], r.surf[k][:, iy]
        f = run.fac[k - 1][:, iy]
        for i in range(r.nx - 1):
            if hi[i] - lo[i] > 0.01 and 1 <= f[i] <= len(FACIES):
                ax.fill_between(run.x[i:i + 2], lo[i:i + 2], hi[i:i + 2],
                                color=COLOURS[f[i] - 1], lw=0)
    for k in range(0, len(r.time), 50):
        ax.plot(run.x, r.surf[k][:, iy], 'k', lw=0.25)
    ax.plot(run.x, r.surf[0][:, iy], 'k', lw=1)
    ax.axhline(r.sea[-1], color='b', lw=0.6)
    for n, c in zip(FACIES, COLOURS):
        ax.plot([], [], color=c, lw=6, label=n)
    ax.legend(fontsize=7, ncol=3, loc='lower left')
    ax.set_title(f'{run.name}: dip line y = {mc.YC:g} km (horizons every '
                 '100 ka)')
    ax.set_xlabel('x (km)')
    ax.set_ylabel('m')


def _wheeler(ax, run):
    iy = int(round(mc.YC * 1000 / run.r.cellside))
    img = np.full((len(run.mid_t), run.r.nx), np.nan)
    for k in range(len(run.mid_t)):
        f = run.fac[k][:, iy].astype(float)
        f[run.th[k][:, iy] < 0.01] = np.nan
        img[k] = f
    from matplotlib.colors import ListedColormap
    ax.imshow(img, origin='lower', aspect='auto', interpolation='nearest',
              cmap=ListedColormap(COLOURS), vmin=0.5, vmax=6.5,
              extent=[run.x[0], run.x[-1], 0, run.r.time[-1] / 1000])
    ax.set_xlabel('x (km)')
    ax.set_ylabel('time (My); white: hiatus')
    ax.set_title('chronostratigraphic diagram on the dip line')


def figure(run, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 1, figsize=(11, 10))
    _section(axs[0], run)
    _wheeler(axs[1], run)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def figure_all(runs, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(len(runs), 2, figsize=(16, 4.5 * len(runs)),
                            squeeze=False)
    for (a, b), run in zip(axs, runs):
        _section(a, run)
        _wheeler(b, run)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def main(argv):
    names = argv or list(mc.SCENARIOS)
    runs, ms = [], {}
    for name in names:
        p = os.path.join(HERE, name, 'output', 'result.gridb')
        if not os.path.exists(p):
            print(f'{name}: no result')
            continue
        run = Run(name, p)
        ms[name] = measures(run)
        runs.append(run)
    for run in runs:
        ref = ms.get('HG2_half_graben') if run.name == \
            'HG2b_high_transport' else None
        report(run, ms[run.name], ref)
        figure(run, os.path.join(HERE, run.name, 'output', 'comparison.png'))
    if len(runs) > 1:
        figure_all(runs, os.path.join(HERE, 'comparison_all.png'))


if __name__ == '__main__':
    main(sys.argv[1:])
