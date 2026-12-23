"""Virtual vertical wells through a result.

At each well (world x, y) the surfaces and the maps of every step are
interpolated bilinearly from the four nodes around it. The surfaces are
taken as they lie at the end of the run (with the TECTONICS of the last
step); run fitdepth first for present-day depths. All wells go to one
text table: a '#' header line, then one row per well and step, from the
base up, wells separated by a blank line.
"""
from __future__ import annotations

import numpy as np

from ..core.gridfile import read_result
from ..core.params import Params
from ..core.result import ToolError

SUMMARY = 'Virtual vertical wells through a result'
EXAMPLE = '''\
parameter file:
  wells = [[3120, 2480], [4920, 1520]]  # x, y world coordinates (m)'''


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('params', help='parameter file (.toml)')
    p.add_argument('output', help='well table (.xyz)')


def well_logs(r, points):
    """For each well inside the grid: (number, x, y, z (n,), {map: (n,)})"""
    g = r.grid
    fx, fy = g.to_node(points[:, 0], points[:, 1])
    surf = r.with_tectonics()
    names = [m for m in r.maps if m != 'TECTONICS']
    logs = []
    for i, ((x, y), u, v) in enumerate(zip(points, fx, fy), 1):
        if not (0 <= u <= g.nx - 1 and 0 <= v <= g.ny - 1):
            print(f'Well {i} at ({x:g}, {y:g}) is outside the grid: left out')
            continue
        z = np.array([g.sample(s, u, v) for s in surf])
        vals = {m: np.array([g.sample(a, u, v) for a in r.maps[m]])
                for m in names}
        logs.append((i, x, y, z, vals))
    return names, logs


def run(args):
    r = read_result(args.input)
    params = Params(args.params)
    points = params.points('wells')
    params.check_unknown()
    names, logs = well_logs(r, points)
    if not logs:
        raise ToolError('no well inside the grid')
    head = '# well x y step time z ' + ' '.join(names) + '\n'
    blocks = []
    for i, x, y, z, vals in logs:
        rows = []
        for k in range(r.nsteps):
            row = f'{i} {x:.2f} {y:.2f} {k} {r.time[k]:g} {z[k]:.3f}'
            row += ''.join(f' {vals[m][k]:.6g}' for m in names)
            rows.append(row + '\n')
        blocks.append(''.join(rows))
    try:
        with open(args.output, 'w', newline='\n') as f:
            f.write(head + '\n'.join(blocks))
    except OSError as e:
        raise ToolError(f"cannot write '{args.output}': {e.strerror}")
    print(f'Wrote {args.output}: {len(logs)} wells, {r.nsteps} steps, '
          f'{len(names)} maps')
