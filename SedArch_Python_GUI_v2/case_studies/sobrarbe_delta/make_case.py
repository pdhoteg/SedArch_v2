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
"""Build the Sobrarbe Deltaic Complex case (Ainsa basin, south Pyrenees),
42.35-41.5 Ma, with the Boltana anticline growing in the basin.

    python case_studies/sobrarbe_delta/make_case.py

Reference: Rodriguez-Salgado P., Frascati A., Falivene O., Arbues P.,
Lopez-Blanco M., Poppelreiter M. (2015). Stratigraphic forward modelling
of the Sobrarbe Deltaic Complex (Eocene, Ainsa Basin, Spain). Abstract,
31st IAS Meeting of Sedimentology, Krakow/Trondheim 2015 (DIONISOS 4.98).
Setting: Dreyer T., Corregidor J., Arbues P., Puigdefabregas C. (1999).
Architecture of the tectonically influenced Sobrarbe deltaic complex in
the Ainsa Basin, northern Spain. Sedimentary Geology 127, 127-169.

From the abstract: a 16 x 32 km model with its long axis N150, parallel
to the NW-directed transport; 42.35-41.5 Ma (chron C19r, Mochales et al.
2012), 170 steps of 5 kyr; a delta complex up to 800 m thick, regressive,
NW-prograding, from coarse sand in the upper delta plain to clay and marl
in the prodelta, with nummulite banks; eustasy from Miller et al. (2005)
modified to astronomical cycles; subsidence from backstripped isochores
including the growth of the Boltana anticline, whose crest receives no
sediment (Fig. 1); the thickest fill in the Coscollar syncline (Fig. 2).

Not published in the abstract, so chosen here (see NOTE.md): the supply
(from the deposit volume), its grain split (from the mean of Fig. 1), the
initial depths, the subsidence rates, the sea-level cycles and the
transport. The anticline is not part of the subsidence map but a
kinematic detachment fold ([[fault]] profile "detachment_fold"), which
rises through the run.

Model x is the distance from the SE entry point along N330 (km), y across
(from the SW side); time 0 is 42.35 Ma.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/sobrarbe_delta'         # from SedArch_Python_GUI_v2

# ------------------------------------------------------------------ grid
CS = 250.0                                  # m
NX = 129                                    # 0-32 km along N330
NY = 65                                     # 0-16 km across
XK = np.arange(NX) * CS / 1000.0
YK = np.arange(NY) * CS / 1000.0
AGE0 = 42.35                                # Ma
DT = 5.0                                    # ka
NSTEP = 170                                 # 0.85 Myr

# ------------------------------------------------- structure (from Figs)
ANTICLINE = dict(x=23.5, y=6.5, half_length=9.0, azimuth=20.0)
#   centre (km), half length (km), axis turned (degrees) from the model
#   axis: the no-deposit ellipse of Fig. 1 (about 18 x 6 km, NW half)
FOLD_WIDTH = 3000.0          # m, half width of the fold
DETACHMENT = 2000.0          # m
SYNCLINE_X = 13.0            # km from the entry: Coscollar syncline axis

# --------------------------------------------------------------- supply
VOLUME = 300.0               # km3/Myr of grains and pores: about 255 km3
#                              over 0.85 Myr (240 km3/Myr left the sections
#                              about 30 % thin with the wide spreading; NOTE.md)
NAMES = ['coarse_sand', 'medium_sand', 'fine_sand', 'silt', 'clay']
DIAMETERS = [1.0, 0.375, 0.15, 0.03, 0.004]          # mm
FRACTIONS = [0.05, 0.12, 0.18, 0.25, 0.40]           # supply split
NUMMULITE_D = 0.5            # mm: nummulite banks (grow in place)
SOURCE_Y, SOURCE_SIGMA = 8.0, 3.0           # km: entry across the SE side

SCENARIOS = {
    'REF': dict(cycles=True, fold=True, supply=1.0,
                text='astronomical sea-level cycles, growing anticline'),
    'NO_FOLD': dict(cycles=True, fold=False, supply=1.0,
                    text='no anticline growth (the anticline of the '
                         'initial surface only)'),
    'FLAT_SL': dict(cycles=False, fold=True, supply=1.0,
                    text='constant sea level'),
    'HIGH_SUPPLY': dict(cycles=True, fold=True, supply=1.5,
                        text='supply x 1.5'),
}


def initial_surface():
    """shelf at the SE entry, slope into the syncline, the anticline as a
    low swell (it had begun to grow) and the basin beyond it"""
    x = XK[:, None] * np.ones((1, NY))
    y = YK[None, :] * np.ones((NX, 1))
    z = np.interp(XK, [0, 2, 6, SYNCLINE_X, 20, 32],
                  [-20, -40, -200, -450, -450, -500])[:, None] * \
        np.ones((1, NY))
    z += 250.0 * anticline_shape(x, y)        # crest at about -200 m
    return z


def anticline_shape(x, y):
    a = math.radians(ANTICLINE['azimuth'])
    u = (x - ANTICLINE['x']) * math.cos(a) + (y - ANTICLINE['y']) * \
        math.sin(a)
    v = -(x - ANTICLINE['x']) * math.sin(a) + (y - ANTICLINE['y']) * \
        math.cos(a)
    along = np.clip(1 - (u / ANTICLINE['half_length']) ** 2, 0, 1)
    return along * np.exp(-0.5 * (v / (FOLD_WIDTH / 1000.0)) ** 2)


def subsidence_map():
    """subsidence rate (m/ka) without the anticline: rising from the
    entry to the Coscollar syncline, then a little less beyond it"""
    r = np.interp(XK, [0, SYNCLINE_X, 20, 32], [0.30, 0.55, 0.45, 0.40])
    return r[:, None] * np.ones((1, NY))


def fold_trace():
    a = math.radians(ANTICLINE['azimuth'])
    h = ANTICLINE['half_length']
    cx, cy = ANTICLINE['x'], ANTICLINE['y']
    return [((cx - h * math.cos(a)) * 1000, (cy - h * math.sin(a)) * 1000),
            ((cx + h * math.cos(a)) * 1000, (cy + h * math.sin(a)) * 1000)]


def source_map():
    w = np.exp(-0.5 * ((YK - SOURCE_Y) / SOURCE_SIGMA) ** 2)
    m = np.zeros((NX, NY))
    m[:4, :] = w[None, :]                     # the first km
    return m


def source_area_km2():
    return source_map().sum() * (CS / 1000.0) ** 2


def sealevel_rows(cycles):
    """eccentricity cycles of 405 and 100 kyr (the abstract's 'astronomical
    cyclicity' on the Miller et al. 2005 curve, nearly flat over this
    interval): amplitudes 12 and 6 m"""
    t = np.arange(0.0, NSTEP * DT + 1, 5.0)
    if not cycles:
        return [(0.0, 0.0), (NSTEP * DT, 0.0)]
    z = 12.0 * np.sin(2 * np.pi * t / 405.0) + \
        6.0 * np.sin(2 * np.pi * t / 100.0)
    return [(float(a), round(float(b), 2)) for a, b in zip(t, z)]


def fmt_rows(rows, indent='  '):
    return ',\n'.join(indent + '[' + ', '.join(f'{v:g}' for v in r) + ']'
                      for r in rows)


def write_curve(path, rows, comment):
    with open(path, 'w') as f:
        f.write(f'# {comment}\ncurve = [\n{fmt_rows(rows)},\n]\n')


def write_grid(path, name, z):
    z = np.asarray(z, float)
    with open(path, 'w') as f:
        f.write(f'NX = {NX}\nNY = {NY}\nCELLSIDE = {CS:g}\n{name} =\n')
        for iy in range(NY):
            f.write(' '.join(f'{v:.3f}' for v in z[:, iy]) + '\n')


DISP_LEVEL = [[-1000, 0.2], [-300, 0.3], [-100, 0.5], [-40, 0.8],
              [-10, 1.0], [0, 1.0], [5, 1.5], [1000, 1.5]]


def run_toml(rel, name):
    s = SCENARIOS[name]
    area = source_area_km2()
    growth = []
    for i, (n, f) in enumerate(zip(NAMES, FRACTIONS)):
        rate = VOLUME * s['supply'] * f / area
        growth.append(f'''[[growth]]  # supply at the SE entry: {n.replace('_', ' ')}
factor = {rate:.5g}  # m/ka ({VOLUME * s['supply']:g} km3/Myr x {f:g} over {area:.1f} km2)
sed_id = {i + 1}
level_curve = [[-10000, 1], [10000, 1]]  # at any depth
map = "{rel}/maps/source.grid"
''')
    growth = '\n'.join(growth)
    sl = 'sealevel_cycles' if s['cycles'] else 'sealevel_flat'
    fold = ''
    if s['fold']:
        trace = fmt_rows(fold_trace())
        fold = f'''
[[fault]]  # Boltana anticline: detachment fold over the Eocene marls
factor = 0.5  # m/ka of shortening
type = "reverse"
hw_side = 1
taper = "elliptical"  # the fold plunges at both ends
profile = "detachment_fold"
detachment_depth = {DETACHMENT:g}  # m
fold_width = {FOLD_WIDTH:g}  # m: half width
trace = [
{trace},
]
'''
    nsed = len(NAMES) + 2
    sub = len(NAMES) + 2
    return f'''# Sobrarbe Deltaic Complex, Ainsa basin, 42.35-41.5 Ma: {s['text']}
# Rodriguez-Salgado et al. (2015), IAS meeting abstract (DIONISOS model);
# Dreyer et al. (1999), Sediment. Geol. 127. Run from the
# SedArch_Python_GUI_v2 folder:
#   python -m sedarch {rel}/{name}/run.toml

title = "Sobrarbe delta, {name}: {s['text']}"
output = "{rel}/{name}/output/result.gridb"

[grid]
cellside = {CS:g}  # m

[bathymetry]
file = "{rel}/maps/initial.grid"

[sediments]
diameters = [{', '.join(f'{d:g}' for d in DIAMETERS)}, {NUMMULITE_D:g}, 100000]  # mm: {', '.join(NAMES)}, nummulites, substrate
base_fractions = [{', '.join('0' for _ in range(nsed - 1))}, 1]

[time]
start = 0  # ka after 42.35 Ma
step_duration = {DT:g}  # ka, as in the DIONISOS model
step_count = {NSTEP}
sealevel = 0  # m
sealevel_curve = {{ include = "{rel}/curves/{sl}.toml" }}

[[dispersion]]  # rivers, waves and slope transport (diffusive, as DIONISOS)
factor = 40  # m2/ka
level_curve = {{ include = "{rel}/curves/disp_level.toml" }}

{growth}
[[growth]]  # nummulite banks: shallow, clear water
factor = 0.4  # m/ka
sed_id = {len(NAMES) + 1}
level_curve = [[-80, 0], [-50, 0.5], [-30, 1], [-8, 1], [-2, 0.2], [0, 0]]
clarity_curve = [[0, 1], [0.05, 0.5], [0.2, 0]]  # shut down by clastic input (m/ka)

[[tectonics]]  # regional subsidence, m/ka x map (Coscollar syncline)
factor = -1
map = "{rel}/maps/subsidence.grid"
{fold}
[compaction]
porosity = [0.40, 0.42, 0.45, 0.55, 0.65, 0.45, 0.05]
decay_length = [2500, 2500, 2000, 1500, 1000, 2000, 1000]  # m

[[facies]]  # upper delta plain and proximal delta front
name = "proximal_sand"
sediments = [1, 2]
fraction = [0.35, 1]
net = true

[[facies]]  # distal delta front
name = "fine_sand_front"
sediments = [1, 2, 3]
fraction = [0.4, 1]
net = true

[[facies]]  # nummulite banks
name = "nummulite_bank"
sediments = [6]
fraction = [0.4, 1]

[[facies]]  # prodelta muds and marls
name = "prodelta"

[sequence]
file = "{rel}/{name}/output/sequence.csv"

[budget]
file = "{rel}/{name}/output/budget.csv"

[stability]
on_limit = "warn"
'''


def build(out=HERE, rel=REL):
    os.makedirs(os.path.join(out, 'maps'), exist_ok=True)
    os.makedirs(os.path.join(out, 'curves'), exist_ok=True)
    write_grid(os.path.join(out, 'maps', 'initial.grid'), 'BATHYMETRY',
               initial_surface())
    write_grid(os.path.join(out, 'maps', 'subsidence.grid'), 'TECTONICS',
               subsidence_map())
    write_grid(os.path.join(out, 'maps', 'source.grid'), 'GROWTH',
               source_map())
    write_curve(os.path.join(out, 'curves', 'sealevel_cycles.toml'),
                sealevel_rows(True), 'sea level (m): 405 and 100 kyr '
                'eccentricity cycles, 12 and 6 m')
    write_curve(os.path.join(out, 'curves', 'sealevel_flat.toml'),
                sealevel_rows(False), 'constant sea level (m)')
    write_curve(os.path.join(out, 'curves', 'disp_level.toml'), DISP_LEVEL,
                'dispersion multiplier vs elevation above sea level (m)')
    for name in SCENARIOS:
        d = os.path.join(out, name)
        os.makedirs(os.path.join(d, 'output'), exist_ok=True)
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(rel, name))
    print(f'built {len(SCENARIOS)} runs in {out}')


if __name__ == '__main__':
    build(*(sys.argv[1:3]))
