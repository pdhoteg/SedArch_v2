"""Fault growth along fault traces (see strat_analysis): out_profiles.csv
(each step and trace point), out_summary.csv (each fault and step) and the
figure out.png. Traces come from a run file (.toml, its [[fault]] traces)
or a text file of x y rows (m from the grid origin), one fault per block
of rows, blocks separated by blank lines."""
from __future__ import annotations

import os

from . import strat_analysis as sa
from .strata import load_model
from ..core.result import ToolError

SUMMARY = 'Fault throw, throw rate and growth strata along fault traces'


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('traces', help='run file (.toml) or text file of x y rows')
    p.add_argument('out', help='output name (out.png, out_profiles.csv, '
                   'out_summary.csv)')
    p.add_argument('--offset', type=float, metavar='d',
                   help='distance (m) of the measures on each side of the '
                   'trace (default two cells)')
    p.add_argument('--tectonics', action='store_true',
                   help='throw from TECTONICS instead of FAULT_THROW')
    p.add_argument('--no-figure', action='store_true', help='tables only')


def run(args):
    out = args.out[:-4] if args.out.lower().endswith('.png') else args.out
    if not os.path.exists(args.traces):
        raise ToolError(f"trace file not found: '{args.traces}'")
    try:
        traces = sa.read_traces(args.traces)
    except (OSError, ValueError, IndexError, KeyError) as e:
        raise ToolError(f"cannot read the traces in '{args.traces}': {e}")
    if not traces or any(len(t) < 2 for t in traces):
        raise ToolError(f"no fault traces of 2 points or more in "
                        f"'{args.traces}'")
    m, _ = load_model(args.input)
    if m.throw is None and not args.tectonics:
        print('No FAULT_THROW in the result: throw from TECTONICS')
    profiles = [sa.fault_profiles(m, t, args.offset, args.tectonics)
                for t in traces]
    try:
        sa.write_faults(m, profiles, out)
    except OSError as e:
        raise ToolError(f"cannot write '{out}_profiles.csv': {e.strerror}")
    print(f'Wrote {out}_profiles.csv and {out}_summary.csv')
    for j, p in enumerate(profiles, 1):
        th = p['throw'][-1]
        th = th[th == th]
        big = sa.num(float(th.max()) if th.size else None, 1)
        mean = sa.num(float(th.mean()) if th.size else None, 1)
        print(f'Fault {j}: length {p["s"][-1] / 1000:.2f} km, final throw '
              f'max {big} m, mean {mean} m')
    if not args.no_figure:
        try:
            sa.plot_faults(m, profiles, 'Fault growth', out + '.png')
            print(f'Wrote {out}.png')
        except ImportError:
            print('No figure: matplotlib is not installed')
