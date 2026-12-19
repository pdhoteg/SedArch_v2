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
"""Compare the Dead Sea Fault runs with Heckenbach et al. (2024).

    python case_studies/dead_sea_pullapart/compare_case.py [RUN ...]

Prints, for each run: where the basin fill came from (restraining bend and
the northern segment along strike, the basin margins), the basement depth
and fill of the pull-apart, the subsidence rate of its floor, its length
and width, and the height of the restraining-bend range; and writes
comparison.png per run and comparison_all.png.
"""

from __future__ import annotations

import os
import sys

import numpy as np
from scipy.ndimage import median_filter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import make_case as mc                      # noqa: E402
import sedarch_check as sc                  # noqa: E402

# From the paper (Sec. 3)
PAPER = {
    'along_strike_share': 0.30,             # of the basin fill
    'basement_with_sed_km': 10.0,           # max basement depth
    'basement_without_sed_km': 4.0,         # 'never exceeds'
    'subsidence_mm_yr': 0.6,                # basin floor, from about 5 Myr
    'border_fault_spacing_km': 10.0,
    'range_height_km': {'HIGH_KF': 2.0, 'NO_SP': 6.0},  # 2 km high Kf, >6 none
}
BASIN = (215.0, 415.0)                      # km along strike: basin area
RANGE = (0.0, 215.0)                        # km: restraining bend side
ALONG = ('restraining_bend', 'northern_segment')
SPIKE = 3000.0                              # m (the trough is steep across: real nodes lie up to 2 km off the median)


def despike(z):
    med = median_filter(z, size=3, mode='nearest')
    return np.where(abs(z - med) > SPIKE, med, z)


class Run:
    def __init__(self, name):
        self.name = name
        self.r = sc.Result(os.path.join(HERE, name, 'output',
                                        'result.gridb'))
        r = self.r
        self.cs = r.cellside / 1000.0
        self.xk = np.arange(r.nx) * self.cs
        self.yk = np.arange(r.ny) * self.cs
        # total fill and basement today (m); a node more than SPIKE m off
        # the 3 x 3 median of its neighbourhood takes that median (REF: one
        # node holds 16.5 km of fill between neighbours of 8-9.5 km)
        self.th_raw = r.surf[-1] - r.surf[0]
        self.th = despike(self.th_raw)
        self.base = despike(r.surf[0])
        self.top = r.abs_top[-1]
        self.inbasin = (self.xk >= BASIN[0]) & (self.xk < BASIN[1])
        self.inrange = (self.xk >= RANGE[0]) & (self.xk < RANGE[1])

    def provenance(self):
        """basin fill (km3) by source"""
        r = self.r
        if r.prov is None:
            return {}
        lay = r.thickness()                        # (n-1, nx, ny)
        area = (r.cellside ** 2) / 1e9
        out = {}
        for i, s in enumerate(r.sources):
            v = (lay * r.prov[1:, i]).sum(axis=0)
            out[s] = float(v[self.inbasin].sum() * area)
        return out

    def basin_floor_rate(self):
        """subsidence (mm/yr) of the basement at the deepest basin node
        from 5 Myr to the end, and the depth through time"""
        r = self.r
        b = np.where(self.inbasin[:, None], self.base, np.inf)
        ix, iy = np.unravel_index(np.argmin(b), b.shape)
        z = np.array([r.steps[0]['top'][ix, iy] + r.cum[k][ix, iy]
                      for k in range(len(r.steps))])
        t = r.time
        k5 = int(np.argmin(np.abs(t - 5000.0)))
        rate = (z[k5] - z[-1]) / (t[-1] - t[k5])   # m/ka = mm/yr
        return rate, (self.xk[ix], self.yk[iy]), t, z

    def basin_shape(self, min_fill=500.0):
        """length and greatest width (km) of the fill thicker than
        min_fill"""
        m = (self.th > min_fill) & self.inbasin[:, None]
        if not m.any():
            return 0.0, 0.0
        cols = np.where(m.any(axis=1))[0]
        length = (cols[-1] - cols[0] + 1) * self.cs
        width = m.sum(axis=1).max() * self.cs
        return length, width

    def range_height(self):
        z = np.where(self.inrange[:, None], self.top, -np.inf)
        return float(z.max())


def measures(run):
    prov = run.provenance()
    tot = sum(prov.values()) or 1.0
    along = sum(prov.get(s, 0.0) for s in ALONG)
    rate, at, _, _ = run.basin_floor_rate()
    length, width = run.basin_shape()
    return dict(prov=prov, along=along / tot, total=tot, rate=rate, at=at,
                base=float(run.base[run.inbasin].min()),
                fill=float(run.th[run.inbasin].max()),
                fill_raw=float(run.th_raw[run.inbasin].max()),
                length=length, width=width, range=run.range_height())


def report(run, m):
    print(f'\n{run.name}: {mc.SCENARIOS[run.name]["text"]}')
    print(f'  basin fill {m["total"]:.0f} km3, from:')
    for s, v in m['prov'].items():
        print(f'    {s:18s} {v:8.0f} km3  {v / m["total"]:5.1%}')
    print(f'  along strike (restraining bend + northern segment) '
          f'{m["along"]:.0%} (paper about 30 %)')
    print(f'  deepest basement {m["base"] / 1000:.1f} km (paper about 10 km '
          f'with sediment, under 4 km without), thickest fill '
          f'{m["fill"] / 1000:.1f} km (spikes removed; raw '
          f'{m["fill_raw"] / 1000:.1f} km)')
    print(f'  basin floor subsidence 5-20 Myr {m["rate"]:.2f} mm/yr at x '
          f'{m["at"][0]:.0f}, y {m["at"][1]:.0f} km (paper about 0.6)')
    print(f'  fill > 500 m: {m["length"]:.0f} km long, {m["width"]:.0f} km '
          f'wide (border faults about 10 km apart in the paper)')
    print(f'  restraining-bend range {m["range"] / 1000:.1f} km high (paper '
          f'2 km at high Kf to > 6 km without surface processes)')


def figure(run, m, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ext = [0, run.xk[-1], 0, run.yk[-1]]
    fig, ax = plt.subplots(3, 1, figsize=(11, 10))
    im = ax[0].imshow(run.top.T, origin='lower', extent=ext, cmap='terrain',
                      aspect='auto')
    plt.colorbar(im, ax=ax[0], label='m')
    tx, ty = zip(*mc.TRACE)
    for a in ax[:2]:
        a.plot(tx, ty, 'k-', lw=0.6)
        a.set_xlim(0, run.xk[-1])
        a.set_ylim(0, run.yk[-1])
    ax[0].set_title(f'{run.name}: surface at 20 Myr')
    im = ax[1].imshow(run.th.T, origin='lower', extent=ext, cmap='viridis',
                      aspect='auto')
    plt.colorbar(im, ax=ax[1], label='m')
    ax[1].set_title('fill thickness')
    rate, at, t, z = run.basin_floor_rate()
    ax[2].plot(t / 1000, z / 1000, 'k-')
    ax[2].set_xlabel('model time (Myr)')
    ax[2].set_ylabel('basement (km)')
    ax[2].set_title(f'basement at the deepest basin node; along-strike '
                    f'share of the fill {m["along"]:.0%} (paper 30 %)')
    plt.tight_layout()
    plt.savefig(path, dpi=90)
    plt.close(fig)


def figure_all(runs, ms, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(14, 4))
    names = [r.name for r in runs]
    ax[0].bar(names, [m['along'] * 100 for m in ms])
    ax[0].axhline(30, color='r', ls='--', label='paper')
    ax[0].set_ylabel('along-strike share of the fill (%)')
    ax[0].legend()
    ax[1].bar(names, [-m['base'] / 1000 for m in ms])
    ax[1].axhline(10, color='r', ls='--')
    ax[1].axhline(4, color='r', ls=':')
    ax[1].set_ylabel('deepest basement (km below sea level)')
    ax[2].bar(names, [m['range'] / 1000 for m in ms])
    ax[2].set_ylabel('restraining-bend range (km)')
    for a in ax:
        a.tick_params(axis='x', rotation=30)
    plt.tight_layout()
    plt.savefig(path, dpi=90)
    plt.close(fig)


def main(argv):
    names = argv or list(mc.SCENARIOS)
    runs, ms = [], []
    for n in names:
        f = os.path.join(HERE, n, 'output', 'result.gridb')
        if not os.path.exists(f):
            print(f'{n}: no result')
            continue
        run = Run(n)
        m = measures(run)
        report(run, m)
        figure(run, m, os.path.join(HERE, n, 'comparison.png'))
        runs.append(run)
        ms.append(m)
    if len(runs) > 1:
        figure_all(runs, ms, os.path.join(HERE, 'comparison_all.png'))


if __name__ == '__main__':
    main(sys.argv[1:])
