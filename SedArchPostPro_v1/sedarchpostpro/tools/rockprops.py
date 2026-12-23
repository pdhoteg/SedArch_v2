"""Rock properties of every layer of a result.

For each step k (k = 0 is the base) the tool adds the maps
  THICKNESS   preserved thickness of the layer (m)
  DEPO_LEVEL  water depth at deposition: SEALEVEL - surface - TECTONICS
  BURIAL      sediment above the middle of the layer at the end (m)
  POR         porosity after burial (fraction)
  PERMH       horizontal permeability (mD)
  PERMV       vertical permeability (mD)

Porosity of a mixture: grains are packed from the coarsest to the finest;
the pore space of the coarser grains takes part of the finer ones (half of
the room between their sizes), the rest adds its own volume. Compaction is
exponential: POR = por_mix * exp(-BURIAL / L), with L = sum f_i L_i and
L_i = 1000 / ln(porosity_0 / porosity_1000), the compaction length of each
sediment type. Permeability follows a power law of porosity through the
mixture values at deposition and at 1000 m: k = k0 * (POR / por0)^x; the
vertical permeability uses harmonic means and perm_1000 / perm_ratio.
"""
from __future__ import annotations

import numpy as np

from ..core.gridfile import read_result, write_result
from ..core.params import Params
from ..core.result import Result, ToolError

SUMMARY = ('Thickness, depth of deposition, burial, porosity and '
           'permeability of every layer')
EXAMPLE = '''\
parameter file, one [[sediment]] table per sediment type (SED1, SED2, ...):
  [[sediment]]
  porosity_0 = 0.40     # porosity (fraction) at deposition
  porosity_1000 = 0.15  # porosity (fraction) at 1000 m of burial
  perm_0 = 1000         # horizontal permeability (mD) at deposition
  perm_1000 = 100       # horizontal permeability (mD) at 1000 m
  perm_ratio = 10       # horizontal / vertical permeability after burial'''

KEYS = ('porosity_0', 'porosity_1000', 'perm_0', 'perm_1000', 'perm_ratio')


def arguments(p):
    p.add_argument('input', help='result file (.grid, .gridb)')
    p.add_argument('params', help='parameter file (.toml)')
    p.add_argument('output', help='output result file (.grid, .gridb)')


def sediment_table(params, nsed):
    """Array (5, nsed) of the KEYS of each sediment type"""
    tables = params.tables('sediment')
    params.check_unknown()
    if len(tables) != nsed:
        raise ToolError(f'{params.path}: {len(tables)} [[sediment]] tables '
                        f'for {nsed} sediment types in the result')
    rows = []
    for i, t in enumerate(tables, 1):
        extra = set(t) - set(KEYS)
        if extra:
            raise ToolError(f"{params.path}: sediment {i}: unknown key "
                            f"'{sorted(extra)[0]}'")
        row = []
        for key in KEYS:
            v = t.get(key, 1.0 if key == 'perm_ratio' else None)
            if isinstance(v, bool) or not isinstance(v, (int, float)) or \
                    v <= 0:
                raise ToolError(f'{params.path}: sediment {i}: {key} must be '
                                'a number above 0')
            row.append(float(v))
        if row[0] <= row[1]:
            raise ToolError(f'{params.path}: sediment {i}: porosity_0 must '
                            'be above porosity_1000')
        if row[0] >= 1:
            raise ToolError(f'{params.path}: sediment {i}: porosities are '
                            'fractions below 1')
        rows.append(row)
    return np.array(rows).T


def mixed_porosity(por, frac, diam, share=0.5):
    """Porosity of mixtures. por, diam (nsed,); frac (nsed, ...)"""
    order = np.argsort(-np.asarray(diam), kind='stable')
    void = lambda p: p / (1 - p)  # noqa: E731  pore volume per grain volume
    pore = frac[order[0]] * void(por[order[0]])
    for prev, i in zip(order[:-1], order[1:]):
        f = frac[i]
        room = pore * (1 - diam[i] / diam[prev]) * share
        added = f + f * void(por[i])          # grains and their own pores
        with np.errstate(invalid='ignore', divide='ignore'):
            spill = np.where(added > 0, (added - room) / added, 0)
        filled = np.where(added > room,
                          pore - f * (1 - spill) + f * void(por[i]) * spill,
                          pore - f)
        pore = np.where(f > 0, filled, pore)
    return pore / (1 + pore)


def power_law(por, por0, por1, k0, k1):
    """k(por) through (por0, k0) and (por1, k1) in log-log; 0 where
    undefined"""
    ok = (por0 > 0) & (por1 > 0) & (k0 > 0) & (k1 > 0) & (por0 != por1) & \
        (por > 0)
    with np.errstate(invalid='ignore', divide='ignore'):
        x = np.log(k0 / k1) / np.log(por0 / por1)
        k = k0 * (por / por0) ** x
    return np.where(ok, k, 0.0)


def properties(r: Result, table):
    """The maps of the result's layers, name -> (n, nx, ny)"""
    por0, por1, k0, k1, ratio = table
    surf = r.surface
    tect = np.nan_to_num(r.maps['TECTONICS']) if 'TECTONICS' in r.maps else 0
    thick = Result.layer_thickness(surf)
    above = np.cumsum(thick[::-1], axis=0)[::-1] - thick   # layers above
    burial = above + thick / 2
    f = r.fractions()                                      # (nsed, n, nx, ny)
    diam = r.diameters[:r.nsed] if r.diameters.size >= r.nsed else \
        np.ones(r.nsed)
    w = lambda v: np.tensordot(v, f, axes=1)  # noqa: E731  weighted mean
    length = w(1000 / np.log(por0 / por1))
    with np.errstate(invalid='ignore', divide='ignore'):
        por = mixed_porosity(por0, f, diam) * np.where(
            length > 0, np.exp(-burial / length), 1.0)
        harmonic = lambda v: np.where(  # noqa: E731
            f.sum(axis=0) > 0, 1 / w(1 / v), 0.0)
        permv = power_law(por, w(por0), w(por1), harmonic(k0),
                          harmonic(k1 / ratio))
    return {
        'THICKNESS': thick,
        'DEPO_LEVEL': r.sealevel[:, None, None] - surf - tect,
        'BURIAL': burial,
        'POR': por,
        'PERMH': power_law(por, w(por0), w(por1), w(k0), w(k1)),
        'PERMV': permv,
    }


def run(args):
    r = read_result(args.input)
    if r.nsed == 0:
        raise ToolError(f"'{args.input}' holds no sediment fractions (SED1, "
                        '...)')
    table = sediment_table(Params(args.params), r.nsed)
    if r.diameters.size < r.nsed:
        print('No SED_DIAMETERS in the result: grains of one size')
    print('Sediment  porosity_0  porosity_1000  perm_0  perm_1000  '
          'perm_ratio')
    for i, row in enumerate(table.T, 1):
        print(f'SED{i:<6d}' + ''.join(f'{v:>{w}.4g}' for v, w in
                                      zip(row, (12, 15, 8, 11, 12))))
    props = properties(r, table)
    r.maps.update(props)
    write_result(r, args.output)
    last = props['POR'][-1]
    print(f'Porosity of the last layer: {last.min():.3f} to {last.max():.3f}')
    print(f'Wrote {args.output}: {", ".join(props)} for {r.nsteps} steps')
