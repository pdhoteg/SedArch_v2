"""Wheeler diagram and systems tracts along a section (see
strat_analysis): out_tracts.csv (each step: shoreline, relative sea-level
change, systems tract, key surface), out_cells.csv (each step and point of
the section) and the figure out.png."""
from __future__ import annotations

from . import strat_analysis as sa
from .strata import load_model
from ..core.result import ToolError

SUMMARY = 'Wheeler diagram and systems tracts along a section'


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('out', help='output name (out.png, out_tracts.csv, '
                   'out_cells.csv)')
    p.add_argument('section', nargs='*', type=float, metavar='x0 y0 x1 y1',
                   help='ends of the section in m from the grid origin '
                   '(default: west to east through the middle)')
    p.add_argument('--min-thickness', type=float, default=0.01, metavar='t',
                   help='thinner changes are a hiatus (m, default 0.01)')
    p.add_argument('--smooth', type=int, default=1, metavar='n',
                   help='running mean of the shoreline over n steps')
    p.add_argument('--no-figure', action='store_true', help='tables only')


def run(args):
    if len(args.section) not in (0, 4):
        raise ToolError('give the section as x0 y0 x1 y1, or nothing')
    out = args.out[:-4] if args.out.lower().endswith('.png') else args.out
    m, _ = load_model(args.input)
    s = sa.Section(m, *args.section)
    print(f'Section from ({s.ends[0]:g}, {s.ends[1]:g}) to ({s.ends[2]:g}, '
          f'{s.ends[3]:g}) m, {len(s.dist)} points; land at the '
          f'{"end" if s.reversed else "start"}')
    cls, net, kept, dom = sa.wheeler(m, s, args.min_thickness)
    st = sa.systems_tracts(m, s, args.smooth)
    try:
        sa.write_wheeler(m, s, cls, net, kept, dom, st, out)
    except OSError as e:
        raise ToolError(f"cannot write '{out}_tracts.csv': {e.strerror}")
    print(f'Wrote {out}_tracts.csv and {out}_cells.csv')
    print('Steps per tract: ' + ', '.join(
        f'{t} {st["tract"].count(t)}' for t in sa.TRACTS))
    for k in range(1, m.n):
        if st['surface'][k]:
            print(f'  {st["surface"][k]} at {m.time[k - 1]:g} ka')
    if not args.no_figure:
        try:
            sa.plot_wheeler(m, s, cls, st, 'Wheeler diagram and systems '
                            'tracts', out + '.png')
            print(f'Wrote {out}.png')
        except ImportError:
            print('No figure: matplotlib is not installed')
