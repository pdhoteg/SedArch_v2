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
"""Folds, thrusts and erosion of a result along a west-east row.

    python examples/structure_analysis.py 38_trishear_folded_layers
    python examples/structure_analysis.py <result> --row y --x 6 12 --out <prefix>

Prints, along the row (default: the middle of the grid):

- for horizons at the start, a quarter, half and three quarters of the run
  and the final surface: the largest dip (the forelimb), where it is, the
  width over which the dip is above half of it, and the relief
- with HORIZON_SHIFT: the largest shift of a horizon apart from the surface
- with FAULT_THROW: where the largest throw of each step is (which thrust
  slipped), as time intervals
- with EXHUMATION ([maps] erosion = true): the largest eroded thickness
  and its mean along the row in bins of 1 km
- with FAULT_BURIED ([structure] stack_thrusts = true): the strips of
  buried sediment along the row and the buried volume

and writes <prefix>.png: the section with horizons, the exhumation and
buried thickness along the row, and the position of the largest throw
through time. The default prefix is output/structure in the example folder,
or the result file name less its extension followed by _structure.

Options:
    --row y        row (m)
    --x x0 x1      part of the row for the horizon dips (km)
    --out prefix   output file
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from sedarch_check import Result, read_records  # noqa: E402


def locate(arg):
    """Result file and example folder (or None) of an example name, an
    example folder or a result file"""
    for d in (arg, os.path.join(HERE, arg)):
        if os.path.isdir(d):
            return os.path.join(d, 'output', 'result.gridb'), d
    return arg, None


def last_map(recs, key):
    """Maps of key in file order (empty list if none)"""
    return [v for k, v in recs if k == key]


def dips(h, cs):
    """Dip (degrees) between neighbouring nodes of a profile"""
    return np.degrees(np.arctan(np.abs(np.diff(h)) / cs))


def horizon_rows(r, iy, i0, i1):
    n = len(r.surf) - 1
    ks = sorted({1, n // 4, n // 2, 3 * n // 4, n})
    rows = []
    for k in ks:
        h = r.surf[k][i0:i1, iy]
        d = dips(h, r.cellside)
        i = int(np.argmax(d))
        width = float((d > 0.5 * d[i]).sum() * r.cellside) if d[i] > 0 \
            else 0.0
        rows.append((k, float(r.time[k]), float(d[i]),
                     (i0 + i + 0.5) * r.cellside / 1000, width,
                     float(h.max() - h.min())))
    return rows


def strips(v, cs):
    """Runs of nodes with v > 0 along a profile: (x0, x1) km"""
    out, start = [], None
    for i, a in enumerate(list(v) + [0.0]):
        if a > 0 and start is None:
            start = i
        elif a <= 0 and start is not None:
            out.append((start * cs / 1000, i * cs / 1000))
            start = None
    return out


def throw_intervals(throws, times, iy, cs):
    """Time intervals in which the largest throw along the row stays at the
    same place: (t0, t1, x km)"""
    out = []
    for k in range(1, len(throws)):
        t = throws[k][:, iy]
        if not np.any(t > 0):
            continue
        x = round(float(np.argmax(t)) * cs / 1000, 1)
        if out and abs(out[-1][2] - x) <= 0.5 and out[-1][1] == times[k - 1]:
            out[-1] = (out[-1][0], times[k], out[-1][2])
        else:
            out.append((times[k - 1], times[k], x))
    return out


def main(argv):
    args, row, out, xr = [], None, None, None
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == '--row':
            row = float(argv[i + 1]); i += 2
        elif a == '--x':
            xr = [float(v) for v in argv[i + 1:i + 3]]; i += 3
        elif a == '--out':
            out = argv[i + 1]; i += 2
        else:
            args.append(a); i += 1
    if len(args) != 1:
        print(__doc__)
        return 1
    path, folder = locate(args[0])
    if out is None:
        out = (os.path.join(folder, 'output', 'structure') if folder else
               os.path.splitext(path)[0] + '_structure')
    r = Result(path)
    recs = read_records(path)
    cs = r.cellside
    iy = r.ny // 2 if row is None else int(round(row / cs))
    iy = min(max(iy, 0), r.ny - 1)
    print(f'{path}\nrow y = {iy * cs / 1000:g} km')

    i0, i1 = 0, r.nx
    if xr:
        i0 = min(max(int(round(xr[0] * 1000 / cs)), 0), r.nx - 2)
        i1 = min(max(int(round(xr[1] * 1000 / cs)) + 1, i0 + 2), r.nx)
        print(f'horizon dips from x = {i0 * cs / 1000:g} to '
              f'{(i1 - 1) * cs / 1000:g} km')
    print('\nhorizon      time (ka)  max dip (deg)  at x (km)  width (m)  '
          'relief (m)')
    hz = horizon_rows(r, iy, i0, i1)
    for k, t, d, x, w, rel in hz:
        print(f'  {k:5d}  {t:12g}  {d:13.2f}  {x:9.2f}  {w:9.0f}  '
              f'{rel:10.1f}')
    if r.shift is not None:
        print(f'\nlargest horizon shift (m): {np.abs(r.shift).max():.2f}')

    throws = [s.get('throw') for s in r.steps]
    have_throw = all(t is not None for t in throws[1:]) and len(throws) > 1
    if have_throw:
        print('\nlargest throw along the row')
        for t0, t1, x in throw_intervals(throws, r.time, iy, cs):
            print(f'  {t0:g}-{t1:g} ka at x = {x:g} km')

    exh = last_map(recs, 'EXHUMATION')
    if exh:
        e = exh[-1]
        er = e[:, iy]
        print(f'\nexhumation (m): max {e.max():.1f}; mean along the row '
              'in bins of 1 km:')
        step = max(1, int(round(1000 / cs)))
        print('  ' + ' '.join(f'{er[j:j + step].mean():.0f}'
                              for j in range(0, r.nx, step)))

    bur = last_map(recs, 'FAULT_BURIED')
    if bur:
        b = bur[-1]
        br = b[:, iy]
        print(f'\nburied under thrust sheets: {b.sum() * cs * cs / 1e9:.3f} '
              f'km3, up to {b.max():.1f} m')
        for x0, x1 in strips(br, cs):
            seg = br[int(round(x0 * 1000 / cs)):int(round(x1 * 1000 / cs))]
            print(f'  x = {x0:g}-{x1:g} km: {seg.min():.1f}-{seg.max():.1f} '
                  'm')

    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        print('(no matplotlib: no figure)')
        return 0
    x = np.arange(r.nx) * cs / 1000
    npan = 1 + bool(exh or bur) + have_throw
    fig, axes = plt.subplots(npan, 1, figsize=(9, 3 * npan), squeeze=False)
    a = axes[0][0]
    n = len(r.surf) - 1
    every = max(1, n // 20)
    for k in range(0, n + 1, every):
        a.plot(x, r.surf[k][:, iy], lw=0.6, color='0.4')
    a.plot(x, r.surf[n][:, iy], lw=1.2, color='k')
    a.set_title(f'horizons every {every} steps, row y = {iy * cs / 1000:g} '
                'km')
    a.set_ylabel('elevation (m)')
    p = 1
    if exh or bur:
        a = axes[p][0]; p += 1
        if exh:
            a.plot(x, exh[-1][:, iy], label='exhumation')
        if bur:
            a.plot(x, bur[-1][:, iy], label='buried under thrusts')
        a.set_ylabel('m')
        a.legend()
    if have_throw:
        a = axes[p][0]
        th = np.array([t[:, iy] for t in throws[1:]])
        a.imshow(th, aspect='auto', origin='lower', cmap='viridis',
                 extent=[x[0], x[-1], r.time[0], r.time[-1]])
        a.set_ylabel('time (ka)')
        a.set_title('fault throw of each step')
    axes[-1][0].set_xlabel('x (km)')
    fig.tight_layout()
    fig.savefig(out + '.png', dpi=110)
    print(f'\nwrote {out}.png')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
