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
"""Compare the Ding 2019 margin run with the statements of the paper.

    python case_studies/ding2019_margin/compare_case.py [run_name] [ref_output]

run_name: the run folder (default REF), or the path of any run folder. ref_output: optional folder of the
reference model's own output (tin.time5.hdf5 at 0.5 Myr) for a direct
comparison of the surface after 0.5 Myr.

Measured on five dip sections (y = 40, 70, 100, 130, 160 km; CS3 the
middle one) and on the strike-averaged profile, from the surface of every
step in its own frame (the subsidence after it removed):
- shoreline: going seaward from the source, the first node under at
  least 1 m of water;
- shelf edge: seaward of the shoreline, the first node where the sea floor
  over the next 2 km dips more than 0.5 degrees (the initial shelf dips
  0.18 and the slope 1.1 degrees; the paper's 0.025 degrees is below the
  dip of the initial shelf on this grid);
- trajectory classes every 0.5 Myr: shelf edge descending (seaward and
  down), ascending (seaward and up), transgressive (landward); shoreline
  descending regressive (seaward, down), transgressive (landward, up),
  descending transgressive (landward, down);
- sediment flux: volume laid down per unit width on the section in each
  0.5 Myr (km2/Myr).
Writes comparison.txt and comparison.png in the run's output folder.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)

import sedarch_check as sc  # noqa: E402

SECTIONS_KM = (40, 70, 100, 130, 160)
DEPTH = 1.0  # m
EDGE_SLOPE = math.tan(math.radians(0.5))
WINDOW = 500.0  # ka

# The paper's trajectory classes (Sect. 4.2.1, Fig. 7; automatic picks)
PAPER_SHELF = {
    'descending': [(0, 5.5), (10, 13), (20, 22.5)],
    'ascending': [(5.5, 6.5), (13, 16.5), (22.5, 25.5)],
    'transgressive': [(6.5, 10), (16.5, 20), (25.5, 30)],
}
PAPER_SHORE = {
    'descending regressive': [(0, 4), (10, 13.5), (20, 23)],
    'transgressive': [(5, 10), (15, 20), (25, 30)],
    'descending transgressive': [(4, 5), (13.5, 15), (23, 25)],
}


def read_steps(path):
    """time (ka), sea level, surface in its own frame (n, nx, ny) and the
    river and offshore deposit of each step (n, nx, ny) from a result"""
    t, sea, z, dep = [], [], [], []
    cur = None
    for k, v in sc.read_records(path):
        if k == 'CELLSIDE':
            cs = float(np.atleast_1d(v)[0])
        elif k == 'TIME':
            cur = {}
            t.append(float(np.atleast_1d(v)[0]))
        elif cur is None:
            continue
        elif k == 'SEALEVEL':
            sea.append(float(np.atleast_1d(v)[0]))
        elif k == 'BATHYMETRY' or k.startswith('SURFACE_'):
            cur['top'] = np.asarray(v, float)
        elif k == 'LD_DEPOSITION':
            cur['dep'] = np.asarray(v, float)
        elif k == 'TECTONICS':  # cumulative: the surface in its own frame
            z.append(cur['top'] + np.asarray(v, float))
            dep.append(cur.get('dep', np.zeros_like(cur['top'])))
    return cs, np.array(t), np.array(sea), np.array(z), np.array(dep)


def shoreline(z, sea):
    """Index of the first node, going seaward, under at least DEPTH m of
    water (the sea floor filled to sea level leaves flats a hair below it)"""
    i = 0
    while i < z.size and z[i] > sea - DEPTH:
        i += 1
    return min(i, z.size - 1)


def shelf_edge(z, i0, cs):
    """Index of the first node seaward of the shoreline where the sea floor
    over the next 2 km is steeper than EDGE_SLOPE"""
    n = z.size
    lag = max(1, int(round(2000.0 / cs)))
    for i in range(i0, n - lag):
        if (z[i] - z[i + lag]) / (lag * cs) > EDGE_SLOPE:
            return i
    return n - 1


def classes(times, xs, zs, kind):
    """Class of the trajectory over each window"""
    out = []
    for k in range(1, len(times)):
        dx = xs[k] - xs[k - 1]
        dz = zs[k] - zs[k - 1]
        if kind == 'shelf':
            c = 'transgressive' if dx < 0 else (
                'descending' if dz < 0 else 'ascending')
        else:
            if dx >= 0:
                c = 'descending regressive' if dz <= 0 else \
                    'ascending regressive'
            else:
                c = 'transgressive' if dz > 0 else 'descending transgressive'
        out.append((times[k - 1], times[k], c))
    return out


def agreement(cls, paper):
    """Share of the 0.5 Myr windows whose class matches the paper's"""
    hit = tot = 0
    for t0, t1, c in cls:
        mid = 0.5 * (t0 + t1) / 1000.0
        want = None
        for name, spans in paper.items():
            if any(a <= mid < b for a, b in spans):
                want = name
        if want is None:
            continue
        tot += 1
        hit += c == want
    return hit, tot


def spans(cls):
    """Merge windows of one class into spans (Myr)"""
    out = []
    for t0, t1, c in cls:
        if out and out[-1][2] == c:
            out[-1][1] = t1
        else:
            out.append([t0, t1, c])
    return [(a / 1000.0, b / 1000.0, c) for a, b, c in out]


def main(argv):
    name = argv[0] if argv else 'REF'
    ref = argv[1] if len(argv) > 1 else None
    out = os.path.join(HERE, name, 'output')  # or a run folder's path
    cs, t, sea, z, dep = read_steps(os.path.join(out, 'result.gridb'))
    nx, ny = z.shape[1:]
    xkm = np.arange(nx) * cs / 1000.0
    every = int(round(WINDOW / (t[1] - t[0])))
    ks = list(range(0, len(t), every))
    lines = [f'Ding 2019 margin, run {name}: {len(t) - 1} steps, cell '
             f'{cs:g} m, {nx} x {ny} nodes', '']
    profiles = {f'CS{i + 1} (y {y} km)': z[:, :, int(round(y * 1000 / cs))]
                for i, y in enumerate(SECTIONS_KM)}
    profiles['strike mean'] = z.mean(axis=2)
    res = {}
    for pname, zz in profiles.items():
        xs_sh, zs_sh, xs_se, zs_se = [], [], [], []
        for k in ks:
            i = shoreline(zz[k], sea[k])
            j = shelf_edge(zz[k], i, cs)
            xs_sh.append(i * cs / 1000.0)
            zs_sh.append(zz[k][i] if i < nx else sea[k])
            xs_se.append(j * cs / 1000.0)
            zs_se.append(zz[k][j])
        tk = [t[k] for k in ks]
        csh = classes(tk, xs_se, zs_se, 'shelf')
        csr = classes(tk, xs_sh, zs_sh, 'shore')
        res[pname] = (tk, xs_sh, zs_sh, xs_se, zs_se, csh, csr)
        h1, n1 = agreement(csh, PAPER_SHELF)
        h2, n2 = agreement(csr, PAPER_SHORE)
        lines.append(f'{pname}: shelf-edge class matches the paper in '
                     f'{h1}/{n1} windows, shoreline class in {h2}/{n2}')
    # Detail of CS3 and the strike mean
    for pname in ('CS3 (y 100 km)', 'strike mean'):
        tk, xs_sh, zs_sh, xs_se, zs_se, csh, csr = res[pname]
        lines += ['', f'{pname}: shelf edge x (km) / z (m) and shoreline x '
                  '(km) at 0, 5, 10, ... Myr']
        for m in range(0, 31, 5):
            kk = int(round(m * 1000 / WINDOW))
            if kk < len(tk):
                lines.append(f'  {m:2d} Myr: shelf edge {xs_se[kk]:6.1f} km '
                             f'{zs_se[kk]:8.1f} m; shoreline '
                             f'{xs_sh[kk]:6.1f} km')
        lines.append('  shelf-edge spans (Myr): ' + '; '.join(
            f'{a:g}-{b:g} {c}' for a, b, c in spans(csh)))
        lines.append('  shoreline spans (Myr): ' + '; '.join(
            f'{a:g}-{b:g} {c}' for a, b, c in spans(csr)))
        p10 = [xs_se[int(round(m * 1000 / WINDOW))] for m in (0, 10, 20, 30)
               if int(round(m * 1000 / WINDOW)) < len(tk)]
        lines.append('  shelf edge at 0/10/20/30 Myr: ' +
                     ', '.join(f'{v:.1f}' for v in p10) + ' km (paper: at '
                     'least 10 km of progradation between cycles)')
    # Sediment flux on CS3: area laid down per 0.5 Myr (km2/Myr)
    iy = int(round(100 * 1000 / cs))
    flux = []
    for a, b in zip(ks[:-1], ks[1:]):
        thick = dep[a + 1:b + 1, :, iy].sum(axis=0)  # laid down in it
        area = thick.sum() * cs / 1e6  # km2
        flux.append(area / ((t[b] - t[a]) / 1000.0))
    flux = np.array(flux)
    lines += ['', 'Sediment flux on CS3 (km2/Myr per 0.5 Myr; paper Fig. 5d: '
              '0.7 rising to 2.0 by 6.5 Myr, 1.6 at 10 Myr, up to 2.8 '
              'before 23.5 Myr, then 1.5):']
    for m0 in range(0, 30, 2):
        sl = flux[m0 * 2:(m0 + 2) * 2]
        if sl.size:
            lines.append(f'  {m0:2d}-{m0 + 2:2d} Myr: ' +
                         ' '.join(f'{v:5.2f}' for v in sl))
    if ref:
        lines += ['', compare_reference(ref, z, t, cs)]
    text = '\n'.join(lines)
    with open(os.path.join(out, 'comparison.txt'), 'w') as f:
        f.write(text + '\n')
    print(text)
    plot(res, flux, t, ks, z, sea, xkm, iy, out)


def compare_reference(folder, z, t, cs):
    """The surface after 0.5 Myr against the reference model's output"""
    try:
        import h5py
        from scipy.interpolate import griddata
    except ImportError:
        return 'reference comparison skipped (needs h5py and scipy)'
    with h5py.File(os.path.join(folder, 'tin.time5.hdf5'), 'r') as h:
        xyz = h['coords'][:]
        cum = h['cumdiff'][:, 0]
    k = int(np.argmin(np.abs(t - 500.0)))
    nx, ny = z.shape[1:]
    gx, gy = np.meshgrid(np.arange(nx) * cs, np.arange(ny) * cs,
                         indexing='ij')
    zr = griddata(xyz[:, :2], xyz[:, 2], (gx, gy), method='linear')
    cr = griddata(xyz[:, :2], cum, (gx, gy), method='linear')
    ours = z[k]
    mine = z[k] - z[0]
    ok = np.isfinite(zr)
    lines = [f'Against the reference model at {t[k]:g} ka (strike mean):',
             '   x km   z ref   z SedArch   change ref   change SedArch']
    for x in range(0, nx, max(1, nx // 15)):
        lines.append(f'  {x * cs / 1000:5.0f} {np.nanmean(zr[x]):8.1f} '
                     f'{ours[x].mean():10.1f} {np.nanmean(cr[x]):11.2f} '
                     f'{mine[x].mean():14.2f}')
    rms = float(np.sqrt(np.nanmean((ours[ok] - zr[ok]) ** 2)))
    lines.append(f'  rms surface difference {rms:.2f} m')
    return '\n'.join(lines)


def plot(res, flux, t, ks, z, sea, xkm, iy, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    a = ax[0, 0]
    for k in range(0, len(t), 10):
        a.plot(xkm, z[k][:, iy], lw=0.5,
               color=plt.cm.viridis(k / max(1, len(t) - 1)))
    a.set(title='CS3 (y = 100 km): surface every 1 Myr', xlabel='x (km)',
          ylabel='z (m)')
    tk, xs_sh, zs_sh, xs_se, zs_se, csh, csr = res['CS3 (y 100 km)']
    a = ax[0, 1]
    a.plot(xs_se, zs_se, '.-', ms=3, label='shelf edge')
    a.plot(xs_sh, zs_sh, '.-', ms=3, label='shoreline')
    a.set(title='CS3 trajectories (every 0.5 Myr)', xlabel='x (km)',
          ylabel='z (m)')
    a.legend()
    a = ax[1, 0]
    tm = np.array(tk) / 1000.0
    a.plot(tm, xs_se, label='shelf edge x')
    a.plot(tm, xs_sh, label='shoreline x')
    a2 = a.twinx()
    a2.plot(t / 1000.0, sea, 'k:', lw=0.8)
    a2.set_ylabel('sea level (m)')
    a.set(xlabel='time (Myr)', ylabel='x (km)', title='positions on CS3')
    a.legend(loc='upper left')
    a = ax[1, 1]
    a.step(tm[1:], flux, where='pre')
    a.set(xlabel='time (Myr)', ylabel='km2/Myr',
          title='sediment flux on CS3 per 0.5 Myr')
    fig.tight_layout()
    fig.savefig(os.path.join(out, 'comparison.png'), dpi=110)


if __name__ == '__main__':
    main(sys.argv[1:])
