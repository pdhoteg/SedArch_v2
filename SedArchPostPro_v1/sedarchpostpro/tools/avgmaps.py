"""Thickness-weighted average of the maps over a range of layers.

Layers m to n (default all; layer k is the one deposited in step k, the
base 0 is never included) are averaged at each node, each weighted by its
preserved thickness. The output map file holds THICKNESS, the total of
the layers, and <map>_AVG for every map of the result; the average is 0
where the layers are thinner than 1 mm.
"""
from __future__ import annotations

import numpy as np

from ..core.gridfile import read_result, write_records
from ..core.result import Result, ToolError

SUMMARY = 'Thickness-weighted average of the maps over a range of layers'


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('output', help='map file (.grid, .gridb)')
    p.add_argument('layers', nargs='*', type=int, metavar='m n',
                   help='first and last layer (default: all)')


def averages(r, first, last):
    thick = Result.layer_thickness(r.surface)[first:last + 1]
    total = thick.sum(axis=0)
    out = {'THICKNESS': total}
    for name, a in r.maps.items():
        if name == 'TECTONICS':
            continue
        v = np.nan_to_num(a[first:last + 1])
        with np.errstate(invalid='ignore', divide='ignore'):
            avg = (v * thick).sum(axis=0) / total
        out[name + '_AVG'] = np.where(total > 0.001, avg, 0.0)
    return out


def run(args):
    r = read_result(args.input)
    top = r.nsteps - 1
    if top < 1:
        raise ToolError('the result has no layer above the base')
    if len(args.layers) not in (0, 2):
        raise ToolError('give the first and the last layer, or nothing')
    first, last = args.layers or (1, top)
    if not 1 <= first <= last:
        raise ToolError('layers: 1 <= m <= n (the base, 0, is not a layer)')
    if first > top:
        raise ToolError(f'the result has layers 1 to {top}')
    last = min(last, top)
    maps = averages(r, first, last)
    g = r.grid
    write_records(args.output, [('CELLSIDE', g.cellside),
                                ('XORIGIN', g.xorigin),
                                ('YORIGIN', g.yorigin),
                                ('ROTATION', g.rotation)] + list(maps.items()))
    print(f'Wrote {args.output}: layers {first} to {last}, '
          f'{", ".join(maps)}')
