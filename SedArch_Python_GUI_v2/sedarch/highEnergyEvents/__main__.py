# SedArch - stratigraphic forward modelling
# Copyright (C) 2026 Prashant Dhote (pdhoteg@gmail.com)
#
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version. This program is distributed in the hope that it will be
# useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
# Public License for more details. You should have received a copy of the
# GNU General Public License along with this program (the LICENSE file);
# if not, see <https://www.gnu.org/licenses/>.
"""python3 -m sedarch.highEnergyEvents <input.toml> [<output.csv>]

The input holds any of these tables (SI units, diameters in mm, densities in
kg/m3, slope in degrees); the results are printed and, with an output name,
written as CSV.

  [boulder_coefficients]          all optional
  water_density = 1020.0
  drag = 1.95
  lift = 0.178
  friction = 0.7
  froude_numbers = [0.5, 1.0, 2.0]     flow depths are given for these
  lift_range = [0.178, 1.5, 4.0]       speeds for these lift coefficients
  friction_range = [0.7, 1.02]         speeds for these friction coefficients
  case_table = false                   true: also write <output>_cases.csv,
                                       one row per boulder and coefficient
                                       case (the base case, then each lift
                                       and friction of the ranges): sliding,
                                       rolling, lifting, moved, mode, the
                                       rolling speed of the block once free
                                       (joint bounded) and Nott (2003)

  [[boulder]]
  name = "B1"
  axes = [6.3, 5.8, 2.9]               a, b, c (m)
  density = 2700.0
  setting = "submerged"                or "subaerial", "joint_bounded"
  slope = 0.0
  drag = 1.35                          optional: this boulder's drag
                                       coefficient (else the common one)

  [sand_sheet]                         settings, all optional
  water_density = 1000.0
  grain_density = 2650.0
  resuspension_coefficient = 1.4e-4
  bed_concentration = 0.65
  eddy_profile = "laboratory"          or "linear"
  settling = "dietrich"                or "ferguson_church"

  [[sheet]]                            a sheet to invert
  name = "S1"
  thickness = 0.10                     m
  flow_depth = 5.0                     m (or flow_depths = [...] for several)
  diameters = [0.15]                   mm
  shares = [1.0]

  [[advection]]                        Moore et al. 2007
  name = "A1"
  largest_grain = 15.0                 mm, intermediate axis
  grain_density = 2770.0
  critical_shields = [0.045, 0.06]
  d84 = 20.0                           mm
  fine_grain = 0.1                     mm (or settling_velocity = m/s)
  reach = 190.0                        m

  [[channel]]                          a flood section, Manning equation
  name = "C1"
  slope = 0.059                        m/m
  roughness = 0.04                     Manning n (s/m^(1/3))
  hydraulic_radius = 7.8               m, with area = 517.9 (m2, optional)
                                       for the discharge; or
  discharge = 5340.0                   m3/s, with width = 65.9 (m,
                                       rectangular): depth and speed

A channel row of the output gives the speed, then the discharge (with
hydraulic_radius) or the depth (with discharge), and the Froude number of
the depth (area / width with hydraulic_radius: left empty if no width).
"""

from __future__ import annotations

import os
import sys

from ..io.toml import ARRAY, BOOL, NUMBER, STRING, parse_file
import math

from . import advection, boulders, floods, sandsheet
from .physics import dietrich_settling


def _py(v):
    if v.kind == NUMBER:
        return float(v.text)
    if v.kind == STRING:
        return v.text
    if v.kind == BOOL:
        return v.text == 'true'
    if v.kind == ARRAY:
        return [_py(x) for x in v.items]
    return {k: _py(x) for k, x in v.fields}


def _tables(root, name):
    v = root.get(name)
    if v is None:
        return []
    return v if isinstance(v, list) else [v]


def _check_keys(where, t, known):
    bad = sorted(set(t) - set(known))
    if bad:
        raise SystemExit(f'{where}: unknown key(s): {", ".join(bad)}')


def run(path, out=None):
    root = _py(parse_file(path))
    _check_keys(path, root, ('boulder_coefficients', 'boulder', 'sand_sheet',
                             'sheet', 'advection', 'channel'))
    rows = []
    kc = root.get('boulder_coefficients', {})
    _check_keys('boulder_coefficients', kc,
                ('water_density', 'drag', 'lift', 'friction',
                 'froude_numbers', 'lift_range', 'friction_range',
                 'case_table'))
    k = boulders.BoulderCoefficients(**{x: kc[x] for x in kc if x in (
        'water_density', 'drag', 'lift', 'friction')})
    frs = kc.get('froude_numbers', [0.5, 1.0, 2.0])
    lifts = kc.get('lift_range', [])
    frics = kc.get('friction_range', [])
    cases = []
    for b in _tables(root, 'boulder'):
        _check_keys('boulder', b, ('name', 'axes', 'density', 'setting',
                                   'slope', 'drag'))
        bd = boulders.Boulder(b.get('name', ''), *b['axes'], b['density'],
                              b.get('setting', 'submerged'),
                              b.get('slope', 0.0))
        kb = k if 'drag' not in b else boulders.BoulderCoefficients(
            **{**k.__dict__, 'drag': b['drag']})
        t = boulders.threshold(bd, kb)
        print(f'boulder {bd.name}: moved at {t.moved:.2f} m/s by {t.mode} '
              f'(sliding {t.sliding:.2f}, rolling {t.rolling:.2f}, lifting '
              f'{t.lifting:.2f}; Nott 2003 {t.nott:.2f})')
        hs = boulders.flow_depths(t.moved, frs)
        print('  flow depth ' + ', '.join(f'{h:.2f} m at Froude {f:g}'
                                          for f, h in zip(frs, hs)))
        for cl in lifts:
            print(f'  lift coefficient {cl:g}: '
                  f'{boulders.speed_for_lift(bd, kb, cl):.2f} m/s')
        for mu in frics:
            print(f'  friction coefficient {mu:g}: '
                  f'{boulders.speed_for_friction(bd, kb, mu):.2f} m/s')
        cases += boulders.case_rows(bd, kb, lifts, frics)
        rows.append(('boulder', bd.name, t.moved, t.mode, ''))
    sc = root.get('sand_sheet', {})
    _check_keys('sand_sheet', sc, sandsheet.SheetSettings.__dataclass_fields__)
    s = sandsheet.SheetSettings(**sc)
    for sh in _tables(root, 'sheet'):
        _check_keys('sheet', sh, ('name', 'thickness', 'flow_depth',
                                  'flow_depths', 'diameters', 'shares'))
        d = [x * 1e-3 for x in sh['diameters']]
        for h in sh.get('flow_depths', [sh.get('flow_depth')]):
            r = sandsheet.invert_sheet(sh['thickness'], h, d, sh['shares'], s)
            print(f"sheet {sh.get('name', '')} depth {h:g} m: speed "
                  f'{r.speed:.2f} m/s, shear velocity {r.shear_velocity:.3f} '
                  f'm/s, Froude {r.froude:.2f}'
                  + ('' if r.converged else ' (shares not matched)'))
            rows.append(('sheet', sh.get('name', ''), r.speed, h, r.froude))
    for a in _tables(root, 'advection'):
        _check_keys('advection', a, ('name', 'largest_grain', 'grain_density',
                                     'critical_shields', 'd84', 'fine_grain',
                                     'settling_velocity', 'reach'))
        rho = a.get('grain_density', 2650.0)
        ws = a.get('settling_velocity')
        if ws is None:
            ws = float(dietrich_settling(a['fine_grain'] * 1e-3, rho))
        th = a.get('critical_shields', [0.045, 0.06])
        for t in (th if isinstance(th, list) else [th]):
            us = advection.largest_grain_shear_velocity(
                a['largest_grain'] * 1e-3, t, rho, 1000.0)
            r = advection.depth_and_speed(us, a['d84'] * 1e-3 / 30.0, ws,
                                          a['reach'])
            print(f"advection {a.get('name', '')} Shields {t:g}: shear "
                  f'velocity {us:.3f} m/s, depth {r.depth:.2f} m, speed '
                  f'{r.speed:.2f} m/s, Froude {r.froude:.2f}')
            rows.append(('advection', a.get('name', ''), r.speed, r.depth,
                         r.froude))
    for c in _tables(root, 'channel'):
        _check_keys('channel', c, ('name', 'slope', 'roughness',
                                   'hydraulic_radius', 'area', 'discharge',
                                   'width'))
        name, sl, n = c.get('name', ''), c['slope'], c['roughness']
        if 'hydraulic_radius' in c:
            u = c['hydraulic_radius'] ** (2.0 / 3.0) * math.sqrt(sl) / n
            q = u * c['area'] if 'area' in c else math.nan
            fr = (u / math.sqrt(9.81 * c['area'] / c['width'])
                  if 'area' in c and 'width' in c else '')
            print(f'channel {name}: speed {u:.2f} m/s'
                  + (f', discharge {q:.0f} m3/s' if 'area' in c else ''))
            rows.append(('channel', name, u, q, fr))
        else:
            h, u = floods.manning_depth(c['discharge'], c['width'], sl, n)
            fr = u / math.sqrt(9.81 * h)
            print(f'channel {name}: depth {h:.2f} m, speed {u:.2f} m/s, '
                  f'Froude {fr:.2f}')
            rows.append(('channel', name, float(u), float(h), float(fr)))
    if out:
        with open(out, 'w') as f:
            f.write('kind,name,speed,mode_or_depth,froude\n')
            for r in rows:
                f.write(','.join(f'{x:.4g}' if isinstance(x, float) else str(x)
                                 for x in r) + '\n')
        if kc.get('case_table') and cases:
            with open(os.path.splitext(out)[0] + '_cases.csv', 'w') as f:
                f.write(boulders.CASE_HEADER + '\n')
                for r in cases:
                    f.write(','.join(f'{x:.2f}' if isinstance(x, float)
                                     else f'"{x}"' if ',' in str(x) else str(x)
                                     for x in r) + '\n')


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] in ('-h', '--help'):
        print(__doc__)
        return 0
    run(argv[0], argv[1] if len(argv) > 1 else None)
    return 0


if __name__ == '__main__':
    sys.exit(main())
