"""Write a result as an HDF5 file in the GPM layout, with the code of the
viewer's File > Export > GPM HDF5:
- TOP: row t holds the surfaces 0..t as eroded until t.
- SEDk, ERODABILITYk: column j (1..t) the layer deposited in step j,
  column 0 the base; ERODABILITYk is 1 unless the result has such maps.
- EROSION, SEALEVEL, DEPODEPTH, TOP_SLOPE_X/Y/MAG and the other maps:
  one map per step in column 0.
Nodes without a value are written as -1e12. Set SOURCE_DATE_EPOCH for a
file that does not change from run to run (the date in HISTORY)."""
from __future__ import annotations

from ..core.result import ToolError

SUMMARY = 'Write a result as GPM HDF5'


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('output', help='HDF5 file (overwritten)')


def run(args):
    from ..model.exporters import ExportError, export_gpm
    from ..model.grid_parser import GridParseError, GridParser
    try:
        m = GridParser(args.input).parse()
    except (GridParseError, OSError) as e:
        raise ToolError(str(e))
    if m.nsteps == 0:
        raise ToolError(f"'{args.input}' has no time steps")
    ny, nx = m.time_steps[0].top.shape
    print(f'{args.input}: {m.nsteps} steps, {nx} x {ny} nodes, {m.nsed} '
          'sediment types')
    try:
        export_gpm(m, args.output)
    except (ExportError, OSError) as e:
        raise ToolError(str(e))
    print(f'Wrote {args.output}')
