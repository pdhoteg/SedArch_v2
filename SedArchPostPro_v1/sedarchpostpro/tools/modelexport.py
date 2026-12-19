"""Export a result for ParaView or as NetCDF; the type follows the name:
  .pvd  time series: a 3D grid per step (in <name>_vts/) and a sea-level
        plane
  .vts  3D grid of the final state
  .nc   NetCDF of all steps (maps of each step, eroded horizons, final
        thicknesses)
Any result can be exported, also those of rockprops, crop, fitdepth and
mcstats."""
from __future__ import annotations

from ..core.gridfile import read_result
from ..core.result import ToolError
from ..export import export_result, is_export_path

SUMMARY = 'Export a result for ParaView (.pvd, .vts) or as NetCDF (.nc)'


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('outputs', nargs='+', help='.pvd, .vts or .nc files')
    p.add_argument('--every', type=int, default=1, metavar='n',
                   help='with .pvd, every n-th step (and the last)')


def run(args):
    if args.every < 1:
        raise ToolError('--every needs a number of 1 or more')
    for f in args.outputs:
        if not is_export_path(f):
            raise ToolError(f"'{f}': export files end in .pvd, .vts or .nc")
    r = read_result(args.input)
    print(f'{args.input}: {r.nsteps} steps, {r.grid.nx} x {r.grid.ny} nodes, '
          f'{len(r.maps)} maps')
    for f in args.outputs:
        export_result(r, f, args.every)
        print(f'Wrote {f}')
