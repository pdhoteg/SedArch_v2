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
"""Build the trishear growth-fold cases: Sant Llorenc de Morunys (Ford et
al. 1997) and the Gafsa basin folds (Ahmadi et al. 2013).

    python case_studies/growth_folds_trishear/make_case.py

References:
  Ford M., Williams E.A., Artoni A., Verges J., Hardy S. (1997).
  Progressive evolution of a fault-related fold pair from growth strata
  geometries, Sant Llorenc de Morunys, SE Pyrenees. Journal of Structural
  Geology 19, 413-441.
  Ahmadi R., Mercier E., Ouali J. (2013). Growth-strata geometry in
  fault-propagation folds: a case study from the Gafsa basin, southern
  Tunisian Atlas. Swiss Journal of Geosciences 106, 91-107.

Both are 2.5-D sections: x across the fold (the hanging wall on the west,
the forelimb on the east), y along strike (no taper: the fold is
cylindrical). A blind thrust folds the cover by trishear (profile
"trishear", the tip rising by P/S x slip along the dip) and the buried
layers fold at their own depth ([structure] fold_layers).

Sedimentation is a base level that rises at a set rate and is filled with
sediment up to it ([[growth]] below the base level, as in the models of
Ford et al.: "always filled to the top"), plus diffusion of the relief
above it ([hillslope]); the base level is the sea-level curve. A
pre-growth unit is laid down before the fault starts; the growth unit is
a separate sediment class, so pre-growth and growth strata can be told
apart in the result.

Sant Llorenc (Ford et al. 1997, Figs 22-24): ramp 20 deg from a flat
detachment, slip 1.0 m/ka for 1 Ma, apical angle 5 deg, P/S 2, diffusion
0.1 m2/a; base-level rise 1.0 m/ka (always filled: flat top, Fig. 22),
0.4 m/ka (slightly above the maximum uplift 0.34 m/ka, Fig. 23c) and
0.25 m/ka (below it: a fall line, erosion of the crest, Fig. 24c).

Gafsa (Ahmadi et al. 2013): endorheic basin, so accommodation is set by
the tectonics alone; growth strata up to 1000 m (Segui 150-600 m); the
back limb (10-25 deg N) is buried with onlap (sedimentation > uplift) and
the forelimb (50-60 deg S) emerges with offlap (uplift > sedimentation)
and keeps one dip through the growth strata (hinge migration). The
section is mirrored here (forelimb east). Ramp 45 deg (the paper's ramps
are 20 to over 50 deg), slip 0.4 m/ka for 4.5 Ma (1.8 km, about one
fold's share of the 8.8 km of the section), uplift 0.28 m/ka at the crest
fading over 1.5 km of back limb (10-25 deg), base level 0.15 m/ka: below
the crest uplift, above that of the outer back limb. A 25 deg ramp and a
0.5 m/ka base level bury the fold (Ahmadi et al. Fig. 17).
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/growth_folds_trishear'

NAMES = ['pre_growth', 'growth', 'substrate']
DIAMETERS = [0.1, 0.25, 100000]             # mm; the substrate never moves

# Model families: grid, timing and fault
FAMILY = {
    'SLM': dict(                            # Sant Llorenc de Morunys
        cs=50.0, nx=161, ny=11,             # 8 x 0.5 km
        dt=5.0, pre=200.0, run=1000.0,      # ka
        trace_x=4500.0, dip=20.0, slip=1.0, apex=5.0, ps=2.0,
        hw_decay=4000.0,                    # m: back-limb width (default)
        diffusivity=100.0,                  # m2/ka (0.1 m2/a)
        pre_rate=1.0),                      # m/ka before the fault
    'GAFSA': dict(                          # Gafsa basin folds
        cs=100.0, nx=161, ny=11,            # 16 x 1 km
        dt=25.0, pre=500.0, run=4500.0,
        trace_x=9000.0, dip=45.0, slip=0.4, apex=30.0, ps=1.5,
        hw_decay=1500.0,                    # m: back limb 10-25 deg
        diffusivity=100.0,
        pre_rate=0.2),
}

# name: (family, base-level rise during folding m/ka, overrides, text)
SCENARIOS = {
    'SLM_BL10': ('SLM', 1.0, {}, 'base level 1.0 m/ka, always filled '
                 '(Ford et al. Fig. 22c)'),
    'SLM_BL04': ('SLM', 0.4, {}, 'base level 0.4 m/ka, slightly above '
                 'the uplift (Fig. 23c)'),
    'SLM_BL025': ('SLM', 0.25, {}, 'base level 0.25 m/ka, below the '
                  'uplift: fall line (Fig. 24c)'),
    'GAFSA_REF': ('GAFSA', 0.15, {}, 'ramp 45 deg, base level 0.15 m/ka: '
                  'crest and forelimb emergent, outer back limb buried'),
    'GAFSA_RAMP25': ('GAFSA', 0.15, {'dip': 25.0}, 'ramp 25 deg: crest '
                     'uplift too slow, the fold is buried'),
    'GAFSA_HIGHSED': ('GAFSA', 0.5, {}, 'ramp 45 deg, base level 0.5 m/ka: '
                      'the fold is buried'),
}


def params(name):
    fam, rise, over, text = SCENARIOS[name]
    p = dict(FAMILY[fam])
    p.update(over)
    p.update(family=fam, rise=rise, text=text)
    p.update(tip_setting(p))
    return p


def tip_setting(p):
    """The papers' tip moves through the rock: it rises P/S x slip x
    sin(dip) per ka and starts that far below the top of the pre-growth
    beds, so that it reaches them at the end of the run. SedArch's tip
    depth is counted from the surface, which rises with the base level, so
    the tip is set with the effective P/S = P/S - rise / (slip sin dip);
    where the base level outruns the tip (effective P/S below 0) the tip
    keeps the mean of its depth below the surface over the run."""
    sind = np.sin(np.radians(p['dip']))
    climb = p['ps'] * p['slip'] * sind      # m/ka through the rock
    d0 = climb * p['run']                   # m below the pre-growth top
    ps_eff = p['ps'] - p['rise'] / (p['slip'] * sind)
    if ps_eff >= 0:
        return dict(tip=d0, ps_eff=ps_eff)
    return dict(tip=d0 + 0.5 * (p['rise'] - climb) * p['run'], ps_eff=0.0)


def write_grid(path, name, z, p):
    z = np.asarray(z, float)
    with open(path, 'w') as f:
        f.write(f'NX = {p["nx"]}\nNY = {p["ny"]}\nCELLSIDE = '
                f'{p["cs"]:g}\n{name} =\n')
        for iy in range(p['ny']):
            f.write(' '.join(f'{v:.3f}' for v in z[:, iy]) + '\n')


def sealevel_rows(p):
    """Base level: pre-growth rise, then the rise during folding"""
    t1 = p['pre']
    t2 = p['pre'] + p['run']
    z1 = p['pre_rate'] * t1
    z2 = z1 + p['rise'] * p['run']
    return [[0, 0], [t1, z1], [t2, z2]]


def run_toml(rel, name):
    p = params(name)
    fam = p['family']
    nstep = int(round((p['pre'] + p['run']) / p['dt']))
    t1 = p['pre']
    t2 = p['pre'] + p['run']
    ext = p['ny'] * p['cs']
    sl = ', '.join(f'[{t:g}, {z:g}]' for t, z in sealevel_rows(p))
    fill = 4.0 * max(p['pre_rate'], p['rise'])  # m/ka: fills to the level
    return f'''# Trishear growth fold, {name}: {p['text']}
# Run from the SedArch_Python_GUI_v2 folder:
#   python -m sedarch {rel}/{name}/run.toml

title = "Growth fold {name}: {p['text']}"
output = "{rel}/{name}/output/result.gridb"

[grid]
cellside = {p['cs']:g}  # m

[bathymetry]
file = "{rel}/maps/{fam}_initial.grid"

[sediments]
diameters = {DIAMETERS!r}  # mm: {', '.join(NAMES)}
base_fractions = [0, 0, 1]  # the substrate does not move

[time]
start = 0
step_duration = {p['dt']:g}  # ka
step_count = {nstep}  # {t2 / 1000:g} Myr
sealevel = 0  # m: the base level
sealevel_curve = [{sl}]

[[growth]]  # pre-growth fill up to the base level
factor = {fill:g}  # m/ka
sed_id = 1
level_curve = [[-100000, 1], [-0.5, 1], [0, 0], [100000, 0]]
time_curve = [[0, 1], [{t1:g}, 1], [{t1 + 0.001:g}, 0], [{t2 + 1:g}, 0]]

[[growth]]  # growth strata: fill up to the base level
factor = {fill:g}  # m/ka
sed_id = 2
level_curve = [[-100000, 1], [-0.5, 1], [0, 0], [100000, 0]]
time_curve = [[0, 0], [{t1:g}, 0], [{t1 + 0.001:g}, 1], [{t2 + 1:g}, 1]]

[hillslope]  # diffusion of the relief above the base level
diffusivity = {p['diffusivity']:g}  # m2/ka

[[fault]]  # blind thrust
factor = {p['slip']:g}  # m/ka
type = "reverse"
dip = {p['dip']:g}
hw_side = 1  # hanging wall west of the trace
fw_ratio = -1  # foreland not uplifted
hw_decay = {p['hw_decay']:g}  # m: the uplift fades over the back limb
taper = "none"  # cylindrical fold
profile = "trishear"
tip_depth = {p['tip']:.4g}  # m below the surface at the start
trishear_angle = {p['apex']:g}
propagation = {p['ps_eff']:.4g}  # effective P/S (P/S {p['ps']:g} through the rock)
time_curve = [[0, 0], [{t1:g}, 0], [{t1 + 0.001:g}, 1], [{t2 + 1:g}, 1]]
trace = [
  [{p['trace_x']:g}, {ext + 5 * p['cs']:g}],
  [{p['trace_x']:g}, {-5 * p['cs']:g}],
]

[structure]
fold_layers = true  # buried layers fold at their own depth
fold_depth_step = {max(5.0, p['cs'] / 10):g}  # m

[stability]
on_limit = "warn"
'''


def build(out=HERE, rel=REL):
    os.makedirs(os.path.join(out, 'maps'), exist_ok=True)
    for fam, p in FAMILY.items():
        z = np.zeros((p['nx'], p['ny'])) - 0.5   # just below the base level
        write_grid(os.path.join(out, 'maps', f'{fam}_initial.grid'),
                   'BATHYMETRY', z, p)
    for name in SCENARIOS:
        d = os.path.join(out, name)
        os.makedirs(os.path.join(d, 'output'), exist_ok=True)
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(rel, name))
    print(f'built {len(SCENARIOS)} runs in {out}')


if __name__ == '__main__':
    build(*(sys.argv[1:3]))
