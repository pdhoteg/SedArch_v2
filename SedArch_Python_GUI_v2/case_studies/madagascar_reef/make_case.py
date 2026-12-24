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
"""Build the Last Interglacial fringing-reef case of SW Madagascar.

    python case_studies/madagascar_reef/make_case.py

Reference: Boyden P., Stocchi P., Rovere A. (2023). Refining patterns of
melt with forward stratigraphic models of stable Pleistocene coastlines.
Earth Surface Dynamics 11, 917-931. doi:10.5194/esurf-11-917-2023
(model inputs: doi:10.5281/zenodo.7565917, not used here).

From the paper: an 18 km x 5 km domain in 50 m cells across a tectonically
stable coast; land rising to about 30 m (an Eocene escarpment), the reef
crest about 1.5 km offshore and the slope down to -2000 m within about
15 km; 400 ka to the present in two parts (10 kyr steps to 150 ka, then
finer steps), the sea-level scenarios restarting from the Baseline run at
150 ka; five carbonate classes with their production against depth
(Fig. 2: corals 2500, encrusting 1500 and tabular 2000 m/Myr, sand and mud
1000 m/Myr); a basement of 20 m of coral classes; mean waves from 30 deg,
2.15 m high (wave base 6 m) and storm waves 6.82 m high (wave base 19 m)
10 % of the time; subaerial weathering and marine erosion of 100 m/Myr; no
tectonics (sea level relative, with the glacial isostatic adjustment).

Three Last Interglacial (LIG) sea-level scenarios: Baseline (peak 2.11 m at
126 ka), Full (8.33 m by 125 ka, then a slow fall) and G2A5 (3.55 m from 126
to 124 ka, stable, then a rise from 118 ka to 6.43 m). Observed: a fossil
reef flat at +2.1 m under 3.1 m of calcarenite.

Not published, so built here (see NOTE.md): the starting surface (a
schematic profile from the paper's description), the sea-level curve
before 150 ka and outside the LIG (a schematic of the paper's Fig. 3a), the
grain sizes, the transformation of reef to sand and mud (not modelled).
Model x runs offshore from the escarpment, y along the coast; model time
t (ka) counts from 400 ka: age (ka) = 400 - t.
"""

from __future__ import annotations

import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/madagascar_reef'        # from SedArch_Python_GUI_v2

CS = 50.0                                   # m, as in the paper
NX = 361                                    # 0 to 18 km offshore
NY = 101                                    # 0 to 5 km along the coast
XK = np.arange(NX) * CS / 1000.0
YK = np.arange(NY) * CS / 1000.0
AGE0 = 400.0
SPLIT = 150.0                               # ka, restart of the scenarios
COAST_X = 3.0                               # km
CREST_X = 4.5                               # km: reef crest 1.5 km offshore
# schematic profile (km, m)
PROFILE = [(0, 30), (2.5, 4), (COAST_X, 0), (CREST_X, -8), (5.2, -20),
           (7, -150), (10, -700), (14, -1500), (18, -2000)]
WELLS = [('B_back_reef', 3.9), ('C_reef_crest', 4.6)]    # km offshore

# production against depth (Fig. 2): (name, sed, m/ka, [(elevation, f)])
GROWTH = [
    ('corals', 1, 2.5, [(-30, 0), (-20, 0.32), (-10, 1), (-8, 1), (0, 0)]),
    ('encrusting', 2, 1.5, [(-64, 0), (-60, 0.333), (-50, 0.667), (-30, 1),
                            (0, 1), (0.1, 0)]),
    ('tabular', 3, 2.0, [(-64, 0), (-55, 0.55), (-35, 1), (0, 1), (0.1, 0)]),
    ('sand', 4, 1.0, [(-30, 0), (-20, 0.55), (-10, 1), (0, 1), (0.1, 0)]),
    ('mud', 5, 1.0, [(-100, 0), (-80, 0.25), (-60, 0.55), (-40, 0.8),
                     (0, 1), (0.1, 0)]),
]

# Sea level (age ka, m). Before 150 ka and outside the LIG: a schematic of
# Fig. 3a (MIS 11 to MIS 6, MIS 5e-a to 1).
SL_OLD = [(400, 2), (390, -10), (360, -80), (345, -115), (335, -40),
          (325, -5), (310, -40), (290, -80), (275, -100), (255, -40),
          (243, -5), (230, -60), (218, -25), (200, -20), (185, -60),
          (170, -80), (150, -100)]
SL_DEGLACIATION = [(150, -100), (140, -125), (135, -100), (130, -40)]
SL_AFTER = [(112, -30), (105, -40), (100, -25), (92, -45), (82, -20),
            (75, -60), (65, -80), (55, -60), (45, -65), (35, -70),
            (25, -110), (21, -125), (16, -110), (11, -55), (8, -15),
            (6, -2), (0, 0)]
SCENARIOS = {
    'Baseline': ([(127, -2), (126, 2.11), (124, 1.0), (120, -3),
                  (116, -15)], 'peak 2.11 m at 126 ka'),
    'Full': ([(127, 2), (125, 8.33), (122, 7.5), (119, 6.5), (117, 4),
              (115, -12)], 'Full melt, 8.33 m by 125 ka, slow fall'),
    'G2A5': ([(127, 0), (126, 3.55), (124, 3.55), (118, 3.6), (117, 6.43),
              (116, 4), (114.5, -15)], '3.55 m 126-124 ka, rise to 6.43 m '
             'after 118 ka'),
}
LIG = (130.0, 115.0)                        # ka, window of the LIG deposits
KARST = 0.1                                 # m/ka, the paper's 100 m/Myr
# Weathering sensitivity (part 2 only): the paper keeps the Full reef flat
# at +3.5 m, about 5 m below its +8.5 m highstand flat, after some 115 kyr
# of exposure, so an effective rate near 0.04 m/ka.
KARST_LOW = 0.04
SENSITIVITY = {f'{n}_k40': n for n in SCENARIOS}
RUNS = list(SCENARIOS) + list(SENSITIVITY)


def base(name):
    """The sea-level scenario of a run."""
    return SENSITIVITY.get(name, name)


def describe(name):
    d = SCENARIOS[base(name)][1]
    if name in SENSITIVITY:
        d += f'; weathering {KARST_LOW:g} m/ka'
    return d


def axis_profile():
    p = np.array(PROFILE, float)
    return np.interp(XK, p[:, 0], p[:, 1])


def bathymetry():
    z = axis_profile()[:, None] + 0.0 * YK[None, :]
    # gentle along-coast relief so the reef is not perfectly straight
    z = z + 1.5 * np.sin(2 * np.pi * YK[None, :] / 2.5) * \
        np.exp(-((XK[:, None] - CREST_X) / 1.0) ** 2)
    return z


def fmt_rows(rows, indent='  '):
    return '[\n' + ''.join(f'{indent}[{a:g}, {b:.6g}],\n' for a, b in rows) + ']'


def write_curve(path, rows, comment):
    with open(path, 'w') as f:
        f.write(f'# {comment}\ncurve = {fmt_rows(rows)}\n')


def write_grid(path, name, z):
    z = np.asarray(z, float)
    with open(path, 'w') as f:
        f.write(f'NX = {NX}\nNY = {NY}\nCELLSIDE = {CS:g}\n{name} =\n')
        for iy in range(NY):
            f.write(' '.join(f'{v:.2f}' for v in z[:, iy]) + '\n')


def sealevel_rows(name=None):
    rows = list(SL_OLD)
    if name is not None:
        rows = [r for r in rows if r[0] > SPLIT] + SL_DEGLACIATION + \
            SCENARIOS[name][0] + SL_AFTER
    return [(AGE0 - a, v) for a, v in rows]


def common(rel, karst=KARST):
    c = f'{rel}/curves'
    g = ''
    for name, sed, rate, _ in GROWTH:
        g += f"""
[[growth]]  # {name} (Fig. 2)
factor = {rate:g}  # m/ka
sed_id = {sed}
level_curve = {{ include = "{c}/growth_{name}.toml" }}
"""
    return f"""[[dispersion]]  # gravity transport on the slope
factor = 0.5  # m2/ka
level_curve = {{ include = "{c}/disp_level.toml" }}

[[wave]]  # mean waves (Table 3), from 30 deg off the coast normal
factor = 0.9  # 90 % of the time
sed_factor = 0.2  # waves move sediment
sources = [[120, 1.075, 8]]  # azimuth (deg), amplitude (m), period (s)

[[wave]]  # storm waves, 10 % of the time
factor = 0.1
sed_factor = 0.5
sources = [[120, 3.41, 12]]
{g}
[karst]  # subaerial weathering (the paper: 100 m/Myr)
rate = {karst:g}  # m/ka above the sea
soluble = [1, 2, 3, 4, 5]
cover = 0.5

[[facies]]  # reef framework
name = "reef_framework"
sediments = [1, 2, 3]
fraction = [0.5, 1]
net = true

[[facies]]  # carbonate sand
name = "reef_sand"
sediments = [4]
fraction = [0.4, 1]
net = true

[[facies]]  # everything else
name = "carbonate_mud"
"""


def first_toml(rel):
    p = f'{rel}/Baseline_400_150'
    return f"""# SW Madagascar fringing reef, part 1: 400 to 150 ka, 10 kyr steps
# Boyden, Stocchi and Rovere 2023, ESurf 11, 917 (see NOTE.md)
# Run from the SedArch_Python_GUI_v2 folder:
#   python -m sedarch {p}/run.toml

title = "SW Madagascar reef, 400 to 150 ka"
output = "{p}/output/result.gridb"

[grid]
cellside = {CS:g}  # m, as in the paper

[bathymetry]
file = "{rel}/maps/bathymetry.grid"

[sediments]
# mm: corals, encrusting, tabular, carbonate sand, carbonate mud
diameters = [30, 50, 40, 0.4, 0.004]
base_fractions = [0.334, 0.333, 0.333, 0, 0]  # 20 m of coral classes

[time]
start = 0  # ka after 400 ka
step_duration = 10  # ka, as in the paper
step_count = {int((AGE0 - SPLIT) / 10)}
sealevel = {SL_OLD[0][1]}  # m
sealevel_curve = {{ include = "{rel}/curves/sealevel_400_150.toml" }}

{common(rel)}"""


def scenario_toml(name, rel):
    p = f'{rel}/{name}'
    first = f'{rel}/Baseline_400_150/output/result.gridb'
    wells = ''.join(f'\n[[well]]\nname = "{w}"\nx = {xk * 1000:.0f}\n'
                    f'y = 2500\n' for w, xk in WELLS)
    return f"""# SW Madagascar fringing reef, part 2: 150 ka to present, {name}
# ({describe(name)}); restarts from part 1 as in the paper
# Boyden, Stocchi and Rovere 2023, ESurf 11, 917 (see NOTE.md)
# Run from the SedArch_Python_GUI_v2 folder, after part 1:
#   python -m sedarch {p}/run.toml

title = "SW Madagascar reef, 150 ka to present: {name}"
output = "{p}/output/result.gridb"
continue_from = "{first}"

[time]
step_duration = 1  # ka (the paper: 1 kyr to 80 ka, then 5 kyr)
step_count = {int(SPLIT)}
sealevel = {SL_DEGLACIATION[0][1]}  # m
sealevel_curve = {{ include = "{p}/sealevel.toml" }}

{common(rel, KARST_LOW if name in SENSITIVITY else KARST)}
[sequence]
file = "{p}/output/sequence.csv"

[synthetic]  # after the run: wells through the reef
matrix_velocity = [6000, 6000, 6000, 5500, 4500]  # m/s
grain_density = [2710, 2710, 2710, 2710, 2700]  # kg/m3
porosity = [0.4, 0.4, 0.4, 0.45, 0.6]  # young carbonates
decay_length = [2000, 2000, 2000, 2000, 1000]  # m
fluid_velocity = 1500
fluid_density = 1030
basement_velocity = 4000  # m/s
basement_density = 2400
frequency = 200  # Hz
sample_interval = 0.1  # ms
well_step = 0.1  # m
{wells}"""


def build(out=HERE, rel=REL):
    for d in ('maps', 'curves', 'Baseline_400_150'):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    write_grid(os.path.join(out, 'maps', 'bathymetry.grid'), 'BATHYMETRY',
               bathymetry())
    for name, _, _, rows in GROWTH:
        write_curve(os.path.join(out, 'curves', f'growth_{name}.toml'), rows,
                    f'{name} production factor vs elevation (m), Fig. 2')
    write_curve(os.path.join(out, 'curves', 'disp_level.toml'),
                [(-2000, 1), (-50, 1), (-10, 3), (0, 3), (1, 0.3),
                 (50, 0.3)], 'dispersion multiplier vs elevation (m)')
    write_curve(os.path.join(out, 'curves', 'sealevel_400_150.toml'),
                sealevel_rows(), 'sea level (model ka, m), schematic Fig. 3a;'
                ' age = 400 - t')
    with open(os.path.join(out, 'Baseline_400_150', 'run.toml'), 'w') as f:
        f.write(first_toml(rel))
    for name in RUNS:
        d = os.path.join(out, name)
        os.makedirs(d, exist_ok=True)
        write_curve(os.path.join(d, 'sealevel.toml'),
                    sealevel_rows(base(name)),
                    f'sea level (model ka, m): {SCENARIOS[base(name)][1]}; '
                    'age = 400 - t')
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(scenario_toml(name, rel))


if __name__ == '__main__':
    build()
    print('built', HERE)
