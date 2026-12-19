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
"""Build the Zagros wind-gap case (Collignon et al. 2016): an antecedent
drainage crossing a growing anticline, with a 100 m layer over rock of
another erodibility.

    python case_studies/zagros_wind_gaps/make_case.py

Reference: Collignon M., Yamato P., Castelltort S., Kaus B.J.P. (2016).
Modeling of wind gap formation and development of sedimentary basins
during fold growth: application to the Zagros Fold Belt, Iran. Earth
Surface Processes and Landforms 41, 1521-1535, doi:10.1002/esp.3921.

Set-up from the paper (Sec. 2, Tables 1-2): 100 x 50 km, the surface
falling from 400 m upstream (y = 50 km) to 0 at the downstream edge
(y = 0), 5 m of roughness; rain 0.3 m/yr; one anticline at (50, 25) km,
15 km wavelength, 80 km long, rising at qf = 0.4-2 mm/yr; a 100 m upper
layer over a layer of infinite thickness, the incision ratio R = c_upper /
c_lower, with c = 1 for the resistant and 2-50 for the soft rock; 2 Myr,
drainage modes read at 1 Ma. The upstream and downstream edges keep their
height; water and sediment leave only at the downstream edge.

The river law here is SedArch's stream power (m = 0.5, n = 1) instead of
the paper's sediment-flux law (m = 2), so the rock erodibility is not the
paper's c: it is set (K_RESISTANT) so that a river of the resistant rock
just keeps pace with 0.8 mm/yr of uplift, the transverse-to-intermediate
limit of the paper for R near 1 (Fig. 5A); see NOTE.md.

Model x along the fold axis (0-100 km), y up the regional slope.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/zagros_wind_gaps'

CS = 500.0
NX, NY = 201, 101                           # 100 x 50 km
XK = np.arange(NX) * CS / 1000.0
YK = np.arange(NY) * CS / 1000.0
DT = 10.0
DURATION = 2000.0                           # ka
HMAX = 400.0
FOLD = dict(x=50.0, y=25.0, wavelength=15.0, length=80.0)
LAYER = 100.0                               # m: upper layer
K_RESISTANT = 60.0                          # m/ka per (m3/s)^0.5
K_SOFT_FOR = 20.0                           # c of the soft rock (R 20/0.05)
SEA_ROWS = 4                                # outlet sea along y = 0

# name: (qf mm/yr, R)
GRID = {
    'Q04_R1': (0.4, 1.0), 'Q08_R1': (0.8, 1.0), 'Q20_R1': (2.0, 1.0),
    'Q04_R20': (0.4, 20.0), 'Q10_R20': (1.0, 20.0), 'Q20_R20': (2.0, 20.0),
    'Q04_R005': (0.4, 0.05), 'Q10_R005': (1.0, 0.05),
    'Q20_R005': (2.0, 0.05),
}
SCENARIOS = {k: dict(qf=q, R=r, text=f'qf {q:g} mm/yr, R = {r:g}')
             for k, (q, r) in GRID.items()}


def erodibilities(R):
    """(lower rock, upper-layer multiplier): c = 1 is the resistant rock,
    the soft rock c = R (R > 1) or 1/R (R < 1)"""
    if R >= 1:
        return K_RESISTANT, R               # resistant below, soft above
    return K_RESISTANT / R, R               # soft below, resistant above


def initial_surface():
    rng = np.random.default_rng(11)
    y = YK[None, :] * np.ones((NX, 1))
    y0 = SEA_ROWS * CS / 1000.0             # shore 2 km from the edge
    z = HMAX * (y - y0) / (YK[-1] - y0)
    z = z + rng.uniform(-5, 5, z.shape)     # 5 m roughness
    sea = y < y0
    z[sea] = np.minimum(z[sea], -5.0)       # the outlet: a shallow sea
    return z


def fold_shape():
    """1 on the crest, Gaussian across (wavelength 15 km: sigma 15/6),
    tapering to 0 at the tips (length 80 km)"""
    x = XK[:, None] * np.ones((1, NY))
    y = YK[None, :] * np.ones((NX, 1))
    s = FOLD['wavelength'] / 6.0
    across = np.exp(-0.5 * ((y - FOLD['y']) / s) ** 2)
    u = (x - FOLD['x']) / (FOLD['length'] / 2)
    along = np.clip(1 - u ** 2, 0, 1) ** 0.5
    return across * along


def layer_base():
    """base of the upper layer: 100 m below the initial surface"""
    z = initial_surface() - LAYER
    z[:, :SEA_ROWS] = 50000.0               # no layer under the sea
    return z


def write_grid(path, name, z):
    z = np.asarray(z, float)
    with open(path, 'w') as f:
        f.write(f'NX = {NX}\nNY = {NY}\nCELLSIDE = {CS:g}\n{name} =\n')
        for iy in range(NY):
            f.write(' '.join(f'{v:.3f}' for v in z[:, iy]) + '\n')


def run_toml(rel, name):
    s = SCENARIOS[name]
    klow, mult = erodibilities(s['R'])
    nstep = int(round(DURATION / DT))
    return f'''# Zagros fold and antecedent rivers: {s['text']}
# Collignon et al. (2016), Earth Surf. Process. Landforms 41. Run from the
# SedArch_Python_GUI_v1 folder:
#   python -m sedarch {rel}/{name}/run.toml

title = "Zagros wind gaps, {name}: {s['text']}"
output = "{rel}/{name}/output/result.gridb"

[grid]
cellside = {CS:g}  # m

[bathymetry]
file = "{rel}/maps/initial.grid"

[sediments]
diameters = [2, 0.25, 0.02]  # mm
base_fractions = [0.2, 0.4, 0.4]  # what the rock sheds

[time]
start = 0
step_duration = {DT:g}  # ka
step_count = {nstep}  # {DURATION / 1000:g} Myr
sealevel = 0  # m
sealevel_curve = [[0, 0]]

[[dispersion]]  # spreads what reaches the outlet sea
factor = 0.5
level_curve = [[-2000, 1], [0, 1], [1, 0], [5000, 0]]

[[tectonics]]  # the anticline, {s['qf']:g} mm/yr on the crest
factor = {s['qf']:g}  # m/ka
map = "{rel}/maps/fold.grid"

[stream_power]  # rivers; rain 0.3 m/yr
erodibility = {klow:g}  # m/ka per (m3/s)^m: the lower rock
m = 0.5
n = 1
runoff = 0.3  # m/a
transport = 1e+09  # m3 per m3/s, unit slope and ka: rivers carry what they cut (1e7 dams them, see NOTE.md)
sediment_erodibility = 1
plume_length = 1000  # m

[hillslope]
diffusivity = 3  # m2/ka (1e-10 m2/s is 3e-3 m2/ka; raised for the 500 m cells)

[[bedrock_unit]]  # the upper {LAYER:g} m: R = {s['R']:g} times as erodible
base = "{rel}/maps/layer_base.grid"
erodibility = {mult:g}
fractions = [0.2, 0.4, 0.4]

[provenance]
basement = "lower_rock"
bedrock_unit = ["upper_layer"]

[maps]
erosion = true
'''


def build(out=HERE, rel=REL):
    os.makedirs(os.path.join(out, 'maps'), exist_ok=True)
    write_grid(os.path.join(out, 'maps', 'initial.grid'), 'BATHYMETRY',
               initial_surface())
    write_grid(os.path.join(out, 'maps', 'fold.grid'), 'TECTONICS',
               fold_shape())
    write_grid(os.path.join(out, 'maps', 'layer_base.grid'), 'BASE',
               layer_base())
    for name in SCENARIOS:
        d = os.path.join(out, name)
        os.makedirs(os.path.join(d, 'output'), exist_ok=True)
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(rel, name))
    print(f'built {len(SCENARIOS)} runs in {out}')


if __name__ == '__main__':
    build(*(sys.argv[1:3]))
