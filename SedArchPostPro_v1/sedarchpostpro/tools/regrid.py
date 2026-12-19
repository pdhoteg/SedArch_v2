"""One property of a result on a regular 3D grid of cells.

The grid is refined by an integer multiplicity (new nodes interpolated
bilinearly) and cut into horizontal cells of cell_thickness from the
lowest to the highest surface. A cell takes the value of the layer that
holds its centre, between the eroded surfaces of the layer's step and
the step before; below the base it takes the base value (step 0), above
the top surface empty_value. The surfaces are taken as they lie at the
end of the run (with the TECTONICS of the last step); horizontalize
flattens the base first.

headers: plain   the cell values, one layer of rows after the other
         grid    a map file with the property as a stack of grids
         gslib   GSLIB/SGeMS: title, 1, the name, one value per line,
                 x fastest, then y, then z from the bottom
"""
from __future__ import annotations

import numpy as np

from ..core.gridfile import read_result, write_records, is_binary
from ..core.params import Params
from ..core.result import Result, ToolError

SUMMARY = 'One property of a result on a regular 3D grid of cells'
EXAMPLE = '''\
parameter file:
  property = "SED2"      # map to put on the grid
  multiplicity = 1       # new nodes per old cell side (whole number)
  horizontalize = false  # flatten the base first
  cell_thickness = 10    # m
  empty_value = -1       # value of the cells above the top surface
  headers = "gslib"      # plain, grid or gslib'''


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('params', help='parameter file (.toml)')
    p.add_argument('output', help='output file')


def refine(stack, grid, mult):
    """Grids (n, nx, ny) on nodes mult times closer"""
    fx = np.arange((grid.nx - 1) * mult + 1) / mult
    fy = np.arange((grid.ny - 1) * mult + 1) / mult
    u, v = np.meshgrid(fx, fy, indexing='ij')
    return np.stack([grid.sample(a, u, v) for a in stack])


def regular(surfaces, values, dz, empty):
    """Cells (nx, ny, nz), z from the bottom, and the bottom elevation"""
    bottom, top = surfaces.min(), surfaces.max()
    nz = max(1, int(np.floor((top - bottom) / dz + 0.5)))
    tops = Result.eroded(surfaces)
    n = len(tops)
    cells = np.empty(surfaces.shape[1:] + (nz,))
    for iz in range(nz):
        centre = bottom + (iz + 0.5) * dz
        k = (tops < centre).sum(axis=0)          # layer holding the centre
        picked = np.take_along_axis(values, np.minimum(k, n - 1)[None], 0)[0]
        cells[:, :, iz] = np.where(k < n, picked, empty)
    return cells, bottom


def run(args):
    r = read_result(args.input)
    p = Params(args.params)
    name = p.text('property')
    mult = p.integer('multiplicity', 1, minimum=1)
    flat = p.flag('horizontalize')
    dz = p.number('cell_thickness')
    empty = p.number('empty_value', -999.0)
    headers = p.text('headers', 'grid', ('plain', 'grid', 'gslib'))
    p.check_unknown()
    if dz <= 0:
        raise ToolError(f'{p.where("cell_thickness")} must be above 0')
    if name not in r.maps:
        raise ToolError(f"'{args.input}' has no map {name}; it has: " +
                        ', '.join(r.maps))
    if headers != 'grid' and is_binary(args.output):
        raise ToolError('plain and gslib files are text: do not name them '
                        '.gridb')
    surf = r.with_tectonics()
    if flat:
        surf = surf - surf[0]
    surf = refine(surf, r.grid, mult)
    vals = refine(np.nan_to_num(r.maps[name], nan=empty), r.grid, mult)
    cells, bottom = regular(surf, vals, dz, empty)
    nx, ny, nz = cells.shape
    print(f'{name}: {nx} x {ny} x {nz} cells of {dz:g} m from '
          f'{bottom:.2f} m')
    if headers == 'grid':
        g = r.grid
        write_records(args.output, [('CELLSIDE', g.cellside / mult),
                                    ('XORIGIN', g.xorigin),
                                    ('YORIGIN', g.yorigin),
                                    ('ROTATION', g.rotation),
                                    ('ZORIGIN', bottom),
                                    ('CELL_THICKNESS', dz), (name, cells)])
    else:
        if headers == 'gslib':
            text = (f'{r.title or name}\n1\n{name}\n' +
                    '\n'.join(f'{v:.7g}' for v in cells.ravel(order='F')) +
                    '\n')
        else:
            text = '\n'.join('\n'.join(' '.join(f'{v:.7g}' for v in row)
                                       for row in cells[:, :, k].T) + '\n'
                             for k in range(nz))
        try:
            with open(args.output, 'w', newline='\n') as f:
                f.write(text)
        except OSError as e:
            raise ToolError(f"cannot write '{args.output}': {e.strerror}")
    print(f'Wrote {args.output} ({headers})')
