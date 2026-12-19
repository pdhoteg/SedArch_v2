"""Cut a result to a window of nodes and a range of steps.

Limits are node numbers from 0, both ends included: x from xmin to xmax,
y from ymin to ymax and steps from zmin to zmax (step 0 is the base). The
surfaces are written as they lie at the end of the run (with the
TECTONICS of the last step, which is then dropped); the first step kept
becomes the base of the cut result.
"""
from __future__ import annotations

from ..core.gridfile import read_result, write_result
from ..core.result import ToolError

SUMMARY = 'Cut a result to a window of nodes and a range of steps'


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('output', help='output result file (.grid, .gridb)')
    p.add_argument('limits', nargs='*', type=int,
                   metavar='xmin xmax ymin ymax [zmin zmax]',
                   help='window in node numbers (default: everything)')


def run(args):
    lim = args.limits
    if len(lim) not in (0, 4, 6):
        raise ToolError('give xmin xmax ymin ymax, and optionally zmin zmax')
    r = read_result(args.input)
    full = (0, r.grid.nx - 1, 0, r.grid.ny - 1, 0, r.nsteps - 1)
    lim = list(lim) + list(full[len(lim):])
    for (lo, hi), top, axis in zip((lim[0:2], lim[2:4], lim[4:6]),
                                   full[1::2], ('x', 'y', 'step')):
        if lo < 0 or hi > top:
            raise ToolError(f'{axis} limits must be within 0 to {top}')
        if hi - lo < 1:
            raise ToolError(f'{axis}: the window needs at least 2 '
                            f'{"steps" if axis == "step" else "nodes"}')
    r.surface = r.with_tectonics()
    r.maps.pop('TECTONICS', None)
    out = r.subset(slice(lim[4], lim[5] + 1), slice(lim[0], lim[1] + 1),
                   slice(lim[2], lim[3] + 1))
    write_result(out, args.output)
    print(f'Wrote {args.output}: x {lim[0]}-{lim[1]}, y {lim[2]}-{lim[3]}, '
          f'steps {lim[4]}-{lim[5]} ({out.grid.nx} x {out.grid.ny} nodes, '
          f'{out.nsteps} steps)')
