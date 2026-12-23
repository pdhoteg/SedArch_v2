"""Fit the layers of a result to present-day surfaces.

Two of present_top, present_base and present_isopach set where the model
must end up; with one, the model keeps its own value of the other. Each
node is stretched vertically: with B0 the lowest surface of the model, T0
its thickness, B the target base and I the target isopach,

    S' = B + (S - B0) * I / T0

so every layer keeps its share of the thickness; where the model has no
thickness the target isopach goes into the layer of the last step. The surfaces
are taken as they lie at the end of the run (TECTONICS of the last step
applied, then dropped). An overburden (overburden_top: elevation of its top, or
overburden_thickness) is added as one more step.
"""
from __future__ import annotations

import numpy as np

from ..core.gridfile import read_result, write_result
from ..core.params import Params
from ..core.result import ToolError

SUMMARY = 'Fit the thickness and depth of a result to a top, base or isopach'
EXAMPLE = '''\
parameter file:
  present_top = "top.grid"          # map file, or { values = [[...], ...] }
  present_isopach = "isopach.grid"  # (or present_base)
  overburden_top = 100              # or overburden_thickness (optional)'''


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('files', nargs='+', metavar='params.toml',
                   help='one or two parameter files, then the output file')


def targets(params, nx, ny):
    """(top, base, isopach) maps given in the parameter files, None where
    not given"""
    found = {}
    for key in ('present_top', 'present_base', 'present_isopach'):
        for p in params:
            if p.has(key):
                if key in found:
                    raise ToolError(f'{key} is given twice')
                found[key] = p.grid(key, nx, ny)
    if not found:
        raise ToolError('give two of present_top, present_base and '
                        'present_isopach (or one of them)')
    if len(found) == 3:
        raise ToolError('give only two of present_top, present_base and '
                        'present_isopach')
    return (found.get('present_top'), found.get('present_base'),
            found.get('present_isopach'))


def fit(surfaces, top=None, base=None, isopach=None):
    """Surfaces (n, nx, ny) moved and stretched to the targets"""
    b0 = surfaces.min(axis=0)
    t0 = surfaces[-1] - b0
    if base is None:
        if isopach is None:
            isopach = t0
        base = top - isopach if top is not None else b0
    elif isopach is None:
        isopach = top - base if top is not None else t0
    if np.any(isopach < 0):
        raise ToolError('the present top lies below the present base at '
                        f'{int((isopach < 0).sum())} nodes')
    with np.errstate(invalid='ignore', divide='ignore'):
        stretched = base + (surfaces - b0) * (isopach / t0)
    # where the model left no deposit the present thickness goes into the
    # layer of the last step
    empty = np.broadcast_to(base, surfaces.shape).copy()
    empty[-1] = base + isopach
    return np.where(t0 > 0, stretched, empty), t0, isopach


def run(args):
    if len(args.files) not in (2, 3):
        raise ToolError('give one or two parameter files and the output file')
    *pfiles, out = args.files
    r = read_result(args.input)
    params = [Params(f) for f in pfiles]
    top, base, iso = targets(params, r.grid.nx, r.grid.ny)
    over_top = over_thick = None
    for p in params:
        if p.has('overburden_top'):
            over_top = p.number('overburden_top')
        if p.has('overburden_thickness'):
            over_thick = p.number('overburden_thickness', minimum=0)
    for p in params:
        p.check_unknown(('present_top', 'present_base', 'present_isopach'))
    if over_top is not None and over_thick is not None:
        raise ToolError('give overburden_top or overburden_thickness, not '
                        'both')

    if 'TECTONICS' in r.maps:
        print('Surfaces moved by the TECTONICS of the last step')
    r.surface, t0, iso = fit(r.with_tectonics(), top, base, iso)
    r.maps.pop('TECTONICS', None)

    if over_top is not None or over_thick is not None:
        last = r.surface[-1]
        cover = last + over_thick if over_thick is not None else \
            np.maximum(last, over_top)
        add_overburden(r, cover)
        print(f'Overburden added: {float(np.mean(cover - last)):.1f} m '
              'thick on average')

    write_result(r, out)
    mean_target = float(iso.mean())
    diff = t0 - iso
    if mean_target > 0:
        print(f'Thickness of the model against the target: '
              f'{100 * diff.mean() / mean_target:+.2f} % on average '
              f'(positive: the model is thicker),')
        print(f'  spread of the difference {100 * diff.std() / mean_target:.2f}'
              ' % of the mean target thickness')
    print(f'Wrote {out}: {r.nsteps} steps')


def add_overburden(r, cover):
    """One more step with the surface cover, made of equal parts of each
    sediment type"""
    n = r.nsteps
    dt = r.time[-1] - r.time[-2] if n > 1 else 1.0
    r.time = np.append(r.time, r.time[-1] + dt)
    r.sealevel = np.append(r.sealevel, r.sealevel[-1])
    r.surface = np.concatenate([r.surface, cover[None]])
    nsed = r.nsed
    seds = set(r.sed_names)
    for name, a in r.maps.items():
        layer = np.full(a.shape[1:], 1.0 / nsed if name in seds else np.nan)
        r.maps[name] = np.concatenate([a, layer[None]])
    for name, v in r.step_values.items():
        r.step_values[name] = np.append(v, np.nan)
