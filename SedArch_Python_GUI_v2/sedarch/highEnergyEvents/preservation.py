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
"""python3 -m sedarch.highEnergyEvents.preservation <run.toml> [options]

What part of the event sheets would survive on land. Szczucinski (2012,
Nat Hazards 60:115-133) followed the 2004 tsunami deposits of Thailand for
four years: a deposit is kept where it is thicker than the depth to which the
new soil mixes it (about 10 cm, the thickness of the pre-tsunami topsoil)
plus what rain and wind erode from it; thinner deposits become unrecognisable.

The tool reads the run's input and result after the run (it changes neither):
the sheet is the final top minus the initial top on land, and the distance
from the sea is measured over the land as the coastal events measure it
(inundation_distance of [highEnergyEvents]; sea level from [time] sealevel).
For every mixing depth it gives

  limit   the furthest distance from the sea with a sheet at least
          mixing depth + erosion thick (m, and % of inundation_distance)
  area    % of the land the sheet covers (thicker than 0.1 mm) where it is
          at least that thick
  volume  % of the sheet volume in those cells

Options
  --mixing 0.02 0.05 0.10   mixing depths (m), default 0.02 0.05 0.10
  --erosion 0.0             m removed from the top before mixing, default 0
  --row N                   also print the sheet along row N (y index)
  --csv out.csv             write the table as CSV

Run it from the folder the model was run from (the output name in the input
is read relative to it).
"""

from __future__ import annotations

import csv
import sys
from types import SimpleNamespace

import numpy as np

from ..io.result_file import read_result
from ..io.toml import parse_file
from .__main__ import _py
from .coastal import flow_over_land

COVER = 1e-4  # m: thinner is no sheet


def sheet_and_distance(run_toml):
    """Sheet thickness (m), distance from the sea over the land (m, inf
    where not reached), inundation distance (m) and cell size (m)."""
    root = _py(parse_file(run_toml))
    ev = root.get('highEnergyEvents', {})
    if 'inundation_distance' not in ev:
        raise SystemExit(f'{run_toml}: no inundation_distance in '
                         '[highEnergyEvents]')
    r = read_result(root['output'])
    base = np.asarray(r.layers[0].surface, float)
    top = np.asarray(r.layers[-1].surface, float)
    cs = float(root['grid']['cellside'])
    sea = float(root.get('time', {}).get('sealevel', 0.0))
    s = SimpleNamespace(
        shore_flow_depth=float(ev.get('shore_flow_depth', 5.0)),
        inundation_distance=float(ev['inundation_distance']),
        runup_height=float(ev.get('runup_height', 0.0)),
        froude_number=float(ev.get('froude_number', 0.9)))
    dist = flow_over_land(base, sea, s, cs)[0]
    land = base >= sea
    sheet = np.where(land, np.maximum(top - base, 0.0), 0.0)
    return sheet, dist, s.inundation_distance, cs


def preserved(sheet, dist, reach, mixing, erosion=0.0):
    """Rows (mixing depth, limit m, limit %, area %, volume %)."""
    cover = sheet > COVER
    dd = np.where(np.isfinite(dist), dist, 0.0)
    rows = []
    for m in mixing:
        keep = sheet >= m + erosion
        lim = float(dd[keep].max()) if keep.any() else 0.0
        area = 100.0 * keep.sum() / max(cover.sum(), 1)
        vol = 100.0 * sheet[keep].sum() / max(sheet[cover].sum(), 1e-30)
        rows.append((m, lim, 100.0 * lim / reach, area, vol))
    return rows


def _args(argv):
    a = dict(mixing=[0.02, 0.05, 0.10], erosion=0.0, row=None, csv=None)
    if not argv:
        raise SystemExit(__doc__)
    a['toml'] = argv[0]
    i, key = 1, None
    while i < len(argv):
        w = argv[i]
        if w.startswith('--'):
            key = w[2:]
            if key not in a:
                raise SystemExit(f'unknown option {w}')
            if key == 'mixing':
                a['mixing'] = []
            i += 1
            continue
        if key == 'mixing':
            a['mixing'].append(float(w))
        elif key == 'erosion':
            a['erosion'] = float(w)
        elif key == 'row':
            a['row'] = int(w)
        elif key == 'csv':
            a['csv'] = w
        else:
            raise SystemExit(f'unexpected {w}')
        i += 1
    return a


def main(argv):
    a = _args(argv)
    sheet, dist, reach, cs = sheet_and_distance(a['toml'])
    cover = sheet > COVER
    dd = np.where(np.isfinite(dist), dist, 0.0)
    print(f'sheet on land: {cover.sum()} cells, {sheet.sum() * cs * cs:.6g} '
          f'm3, thickest {100 * sheet.max():.1f} cm, reaches '
          f'{dd[cover].max() if cover.any() else 0:.0f} m '
          f'(inundation {reach:g} m); erosion {100 * a["erosion"]:g} cm')
    rows = preserved(sheet, dist, reach, a['mixing'], a['erosion'])
    for m, lim, lp, ar, vo in rows:
        print(f'mixing {100 * m:g} cm: kept to {lim:.0f} m ({lp:.0f}% of '
              f'inundation), on {ar:.0f}% of the sheet area, {vo:.0f}% of '
              'its volume')
    if a['row'] is not None:
        j = a['row']
        for i in np.flatnonzero(cover[:, j]):
            print(f'  {dd[i, j]:7.1f} m  {100 * sheet[i, j]:6.2f} cm')
    if a['csv']:
        with open(a['csv'], 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['mixing_m', 'erosion_m', 'limit_m',
                        'limit_percent_of_inundation', 'area_percent',
                        'volume_percent'])
            for m, lim, lp, ar, vo in rows:
                w.writerow([f'{m:g}', f'{a["erosion"]:g}', f'{lim:.1f}',
                            f'{lp:.1f}', f'{ar:.1f}', f'{vo:.1f}'])


if __name__ == '__main__':
    main(sys.argv[1:])
