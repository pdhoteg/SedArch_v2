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
"""Build the Gulf of Lions outer-shelf case, 530 ka to the present.

    python case_studies/gulf_of_lions_500ka/make_case.py

Reference: Rabineau M., Berne S., Aslanian D., Olivet J.-L., Joseph P.,
Guillocheau F., Bourillet J.-F., Ledrezen E., Granjeon D. (2005).
Sedimentary sequences in the Gulf of Lion: a record of 100,000 years
climatic cycles. Marine and Petroleum Geology 22, 775-804.
doi:10.1016/j.marpetgeo.2005.03.010

From the paper (Table 6, test 6, Fig. 16): a dip profile of the western
Gulf of Lion shelf; an initial surface sloping 0.5 m/km; subsidence as a
tilt reaching 250 m/Myr at 70 km from the coast, constant through time;
1 kyr steps; maximum erosion 2500 m/Myr; a shelf supply of 6 km3/Myr; an
isotope-derived sea-level curve (SPECMAP, 335 ka). Tests 3-5 used
525 m/Myr. Observed (Fig. 8, profile P1046, km 38-70): five sequences
S1-S5 of paired prisms (PI prodelta, PII lowstand shoreface) separated by
erosion surfaces; S3, S4 and S5 are MIS 8, 6 and 2.

Borehole PRGL1-4 (PROMESS1) on the upper slope, 298.5 m water depth,
about 86 km from the coast along this profile, dates the last 530 kyr
(data/: age model and fine sand, Frigola 2020, PANGAEA).

Sea level: the global stack of Spratt and Lisiecki (2016), long PC1,
1 kyr resolution (data/sealevel_spratt2016.csv), set to 0 m for the last
5 kyr (the stack is +2 to +9 m there).

Not published, so built here (see NOTE.md): the slope beyond the shelf
break and the initial depth at the borehole, the supply into the 5 km
strip (from the section volumes), the grain classes and the transport.

Model x is the distance from the present coast (km), y along the coast;
model time t (ka) counts from 530 ka: age (ka) = 530 - t. Paths in the
run files are relative to the SedArch_Python_GUI_v2 folder.
"""

from __future__ import annotations

import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/gulf_of_lions_500ka'    # from SedArch_Python_GUI_v2

# ------------------------------------------------------------------ grid
CS = 500.0                                  # m
NX = 201                                    # km 0-100 from the coast
NY = 11                                     # 5 km wide strip
XK = np.arange(NX) * CS / 1000.0
WIDTH_KM = (NY - 1) * CS / 1000.0
AGE0 = 530.0                                # ka, base of PRGL1-4
DT = 1.0                                    # ka, as in the paper

# --------------------------------------------------------- observations
PRGL_X = 86.0          # km: PRGL1-4 projected on the profile (17.6 km
#                        seaward of core C12 at km 69)
PRGL_DEPTH = 298.5     # m water depth
PRGL_LENGTH = 301.0    # m below the sea floor at 529 ka (fine-sand series)
SHELF_BREAK_X = 69.5   # km, profile P1046 (Fig. 8)
# Sequences on P1046 (Fig. 8): thickest point (x km, thickness ms TWT),
# glacial stage of the lowstand prism PII, the sea-level minimum that
# ends it (ka, Spratt and Lisiecki 2016) and the erosion surface on top.
SEQUENCES = [  # name, MIS, x km, ms, lowstand ka, top surface
    ('S1', 12, None, None, 429, 'D30'),
    ('S2', 10, 43.0, 21, 342, 'D40'),
    ('S3', 8, 51.0, 39, 258, 'D50'),
    ('S4', 6, 63.0, 62, 138, 'D60'),
    ('S5', 2, 67.0, 58, 24, 'D70'),
]
V_SED = 1800.0         # m/s, the paper's depth conversion in sediments
V_WATER = 1500.0
# Sea floor and D30 on P1046 (km, ms TWT below sea level), digitised
SEAFLOOR_MS = [(38, 128), (43, 126), (48, 126), (53, 124), (58, 128),
               (63, 130), (68, 133), (69.5, 140), (70, 175)]
D30_MS = [(38, 200), (43, 212), (48, 214), (53, 220), (58, 226),
          (63, 238), (66, 250), (68.5, 262)]
LOWSTAND_TOE = (115, 140)   # m, toes of the PII clinoforms (Fig. 12)
LGM_SHORELINE_X = 70.0      # km


def ms_to_m(ms_seafloor, ms):
    """Depth (m) of a reflector at ms (TWT) below a sea floor at
    ms_seafloor, with the paper's velocities"""
    return ms_seafloor / 2000 * V_WATER + (ms - ms_seafloor) / 2000 * V_SED


# --------------------------------------------------------- subsidence
HINGE_KM = -13.0       # rotation point 13 km landward (Leroux et al. 2014)
REF_KM = 70.0
SUBSIDENCE = {'250': 250.0, '525': 525.0}     # m/Myr at 70 km


def tilt_shape():
    return (XK - HINGE_KM) / (REF_KM - HINGE_KM)


def subsided(xk, rate=250.0):
    """subsidence (m) at x (km) over the run at rate (m/Myr at 70 km)"""
    return rate / 1000.0 * AGE0 * (xk - HINGE_KM) / (REF_KM - HINGE_KM)


# Initial surface at 530 ka (m), restored from the observations: depth
# today plus the deposits since 530 ka less the subsidence at 250 m/Myr.
# At km 68: sea floor 100 m + about 120 m of deposits (106 m above D30,
# Fig. 8, and S1) - 129 m of subsidence = -92 m. The shelf keeps the
# paper's 0.5 m/km landward to km 20; the inner shelf rises to the coast.
# At PRGL1-4: 298.5 m + 301 m - subsidence.
INNER = [(0.0, -5.0), (20.0, None)]          # None: on the 0.5 m/km shelf
OUTER_KM, OUTER_Z = 68.0, -92.0


def initial_surface():
    """inner shelf, 0.5 m/km outer shelf (the paper's initial slope) to the
    shelf break, then a slope to the depth PRGL1-4 had at 530 ka"""
    zs = lambda xk: OUTER_Z + 0.5 * (OUTER_KM - xk)        # noqa: E731
    zp = -(PRGL_DEPTH + PRGL_LENGTH) + subsided(PRGL_X)
    xb = SHELF_BREAK_X - 1.5
    z = np.where(XK <= INNER[1][0],
                 np.interp(XK, [INNER[0][0], INNER[1][0]],
                           [INNER[0][1], zs(INNER[1][0])]),
                 zs(XK))
    z = np.where(XK <= xb, z, zs(xb) - (zs(xb) - zp) / (PRGL_X - xb)
                 * (XK - xb))
    rng = np.random.default_rng(11)
    return z[:, None] + rng.normal(0.0, 0.2, (NX, NY))


# -------------------------------------------------------- sea level
def spratt():
    a = np.loadtxt(os.path.join(HERE, 'data', 'sealevel_spratt2016.csv'),
                   delimiter=',', comments='#', skiprows=5)
    age, z = a[:, 0], a[:, 1].copy()
    z[age <= 5] = 0.0
    return age, z


def sealevel_rows():
    age, z = spratt()
    m = age <= AGE0
    return [[round(AGE0 - t, 3), round(float(v), 2)]
            for t, v in sorted(zip(age[m], z[m]), key=lambda r: -r[0])]


# ------------------------------------------------------------- supply
# Supply into the 5 km strip (km3/Myr), uncompacted:
# - shelf km 38-70 above D30 (Fig. 8): about 90 m over 32 km in 430 kyr,
# - inner shelf km 0-38: highstand prisms, about 40 m (assumed),
# - slope km 70-100: PRGL1-4, 301 m in 530 kyr, thinning seaward
#   (taken as 200 m on average),
# all multiplied by 1.4 for compaction (porosity 0.55 to about 0.35).
SECTION_KM2 = (0.090 * 32 / 430 + 0.040 * 38 / 530 + 0.200 * 30 / 530) * 1000
SUPPLY_SECTION = round(SECTION_KM2 * WIDTH_KM * 1.4)          # km3/Myr
# The paper's 6 km3/Myr is for its 2D model (unit width not given); taken
# here per km of strike.
SUPPLY_PAPER = 6.0 * WIDTH_KM
FRACTIONS = [0.25, 0.35, 0.40]        # sand, silt, clay
DIAMETERS = [0.25, 0.03, 0.004, 1e5]  # mm; the last is the substrate
POROSITY = [0.45, 0.55, 0.65, 0.05]
DECAY = [2000, 1500, 1000, 1000]      # m
SOURCE_KM = (0.0, 0.5)
GLACIAL_RATIO = 3.0                   # supply at -125 m / at 0 m (paper:
#                                       three to five times in glacials)


def supply_glacial_rows():
    """Supply multiplier vs model time: 1 + (r - 1) * (-sea level / 125),
    scaled to a mean of 1 over the run."""
    rows = sealevel_rows()
    t = np.array([r[0] for r in rows])
    f = 1 + (GLACIAL_RATIO - 1) * np.clip(-np.array([r[1] for r in rows])
                                          / 125.0, 0, 1)
    f = f / np.trapezoid(f, t) * (t[-1] - t[0])
    return [[float(a), round(float(b), 4)] for a, b in zip(t, f)]


# ------------------------------------------------------------ processes
DISP_FACTOR = 150.0                   # m2/ka (Leroux et al. 2014 case)
# storms rework the shelf down to about -130 m (calibrated on PRGL1-4:
# floor 304 m against 298.5, deposit 295 m against 301; see NOTE.md)
DISP_LEVEL = [[-3000, 0.004], [-400, 0.006], [-250, 0.03], [-170, 0.2],
              [-130, 0.6], [-90, 1.0], [0, 1.0], [10, 1.0], [50, 0.5]]

SCENARIOS = {  # name: (subsidence, supply km3/Myr, glacial supply, note)
    'A_250': ('250', SUPPLY_SECTION, False,
              f'250 m/Myr, {SUPPLY_SECTION} km3/Myr constant'),
    'A_250_glacial': ('250', SUPPLY_SECTION, True,
                      f'250 m/Myr, {SUPPLY_SECTION} km3/Myr mean, '
                      f'{GLACIAL_RATIO:g}x in glacials'),
    'A_250_paperflux': ('250', SUPPLY_PAPER, False,
                        f'250 m/Myr, the paper\'s 6 km3/Myr per km '
                        f'({SUPPLY_PAPER:g} km3/Myr)'),
    'B_525': ('525', SUPPLY_SECTION, False,
              f'525 m/Myr (tests 3-5), {SUPPLY_SECTION} km3/Myr'),
}
# wave base of [[dispersion]] (m below sea level, m/ka, m): Rabineau et al.
# 2005: storm wave base about 50 m (fair weather about 20 m, Table 5),
# maximum erosion 2500 m/Myr (test 6); the base is reached about 5 km from
# the shoreline (Table 5 slopes: beach 0-5 m at 1-3 m/km, shoreface 5-40 m
# at 20-30 m/km, lower offshore 40-60 m at 5-10 m/km)
WAVE_BASE = {'A_250_wavebase': (50.0, 2.5, 5000.0),
             'A_250_wavebase20': (20.0, 2.5, 5000.0)}
# with the 20 m wave base the level curve is recalibrated (12 candidates,
# misfit on the shelf depth, the deposits above D30, PRGL1-4 and the shelf
# break; see NOTE.md): full strength down to -50 m
DISP_LEVEL_WB20 = [[-3000, 0.004], [-400, 0.006], [-250, 0.03],
                   [-170, 0.05], [-130, 0.2], [-90, 0.5], [-50, 1.0],
                   [0, 1.0], [10, 1.0], [50, 0.5]]
LEVEL_FILE = {'A_250_wavebase20': 'disp_level_wavebase20.toml'}
SCENARIOS.update({
    'A_250_wavebase': ('250', SUPPLY_SECTION, False,
                       f'250 m/Myr, {SUPPLY_SECTION} km3/Myr, storm wave '
                       'base 50 m'),
    'A_250_wavebase20': ('250', SUPPLY_SECTION, False,
                         f'250 m/Myr, {SUPPLY_SECTION} km3/Myr, wave base '
                         '20 m'),
})
WELLS = [('VK20', 39.5), ('C12', 69.0), ('PRGL1-4', PRGL_X)]


# ---------------------------------------------------------------- writers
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
            f.write(' '.join(f'{v:.2f}' for v in z[:, iy]) + '\n')


def source_map():
    m = ((XK >= SOURCE_KM[0] - 1e-6) & (XK <= SOURCE_KM[1] + 1e-6))
    return m.astype(float)[:, None] * np.ones((1, NY))


def run_toml(rel, name):
    sub, flux, glacial, note = SCENARIOS[name]
    p = f'{rel}/{name}'
    nodes = source_map().sum()
    per_km3 = 1e9 / 1e3 / (nodes * CS * CS)      # m/ka for 1 km3/Myr
    tc = (f'\ntime_curve = {{ include = "{rel}/curves/supply_glacial.toml" }}'
          if glacial else '')
    growth = ''
    for k, (frac, label) in enumerate(zip(FRACTIONS, ['sand', 'silt', 'clay'])):
        growth += f"""
[[growth]]  # supply at the coast: {label}
factor = {per_km3 * frac * flux:.6g}  # m/ka ({flux:g} km3/Myr x {frac:g})
sed_id = {k + 1}
level_curve = [[-10000, 1], [10000, 1]]  # at any depth
map = "{rel}/maps/source.grid"{tc}
"""
    wave = ''
    level = LEVEL_FILE.get(name, 'disp_level.toml')
    if name in WAVE_BASE:
        wb, rate, sl = WAVE_BASE[name]
        wave = (f'\nwave_base = {wb:g}  # m below sea level'
                f'\nwave_erosion_rate = {rate:g}  # m/ka'
                f'\nshoreface_length = {sl:g}  # m')
    wells = ''.join(f'\n[[well]]\nname = "{w}"\nx = {xk * 1000:.0f}\n'
                    f'y = {WIDTH_KM * 500:.0f}\n' for w, xk in WELLS)
    return f"""# Gulf of Lions outer shelf, 530 ka to present: {note}
# Rabineau et al. 2005, Mar. Pet. Geol. 22, 775-804; borehole PRGL1-4
# (see NOTE.md). Run from the SedArch_Python_GUI_v2 folder:
#   python -m sedarch {p}/run.toml

title = "Gulf of Lions 530 ka: {note}"
output = "{p}/output/result.gridb"

[grid]
cellside = {CS:g}  # m

[bathymetry]
file = "{rel}/maps/initial.grid"  # 0.5 m/km shelf and upper slope

[sediments]
diameters = [{', '.join(f'{v:g}' for v in DIAMETERS)}]  # mm: sand, silt, clay, substrate
base_fractions = [0, 0, 0, 1]

[time]
start = 0  # ka after 530 ka
step_duration = {DT:g}  # ka, as in the paper
step_count = {int(AGE0 / DT)}
sealevel = {sealevel_rows()[0][1]:g}  # m
sealevel_curve = {{ include = "{rel}/curves/sealevel.toml" }}

[[dispersion]]  # waves and storms on the shelf, gravity on the slope
factor = {DISP_FACTOR:g}  # m2/ka
level_curve = {{ include = "{rel}/curves/{level}" }}{wave}
{growth}
[[tectonics]]  # tilt: m/ka at 70 km x map (1 at 70 km, 0 at the hinge)
factor = {SUBSIDENCE[sub] / 1000:g}
map = "{rel}/maps/tilt.grid"

[compaction]
porosity = [{', '.join(f'{v:g}' for v in POROSITY)}]
decay_length = [{', '.join(f'{v:g}' for v in DECAY)}]  # m

[[facies]]  # lowstand shoreface sands (prism PII)
name = "shoreface_sand"
sediments = [1]
fraction = [0.4, 1]
net = true

[[facies]]  # prodelta and offshore silts (prism PI, PII')
name = "prodelta_silt"
sediments = [1, 2]
fraction = [0.45, 1]

[[facies]]  # slope and outer-shelf muds
name = "offshore_mud"

[sequence]  # shoreline and systems tracts through time
file = "{p}/output/sequence.csv"

[budget]
file = "{p}/output/budget.csv"

[stability]
on_limit = "warn"

[synthetic]  # after the run: a dip line like P1046 and three wells
matrix_velocity = [5500, 4500, 3500, 6000]  # m/s
grain_density = [2650, 2680, 2700, 2700]  # kg/m3
fluid_velocity = 1500
fluid_density = 1030
basement_velocity = 2400
basement_density = 2200
frequency = 500  # Hz, sparker band
sample_interval = 0.25  # ms
well_step = 0.5  # m

[[seismic]]
file = "dip_line.sgy"
y = {WIDTH_KM * 500:.0f}
{wells}"""


def build(out=HERE, rel=REL):
    for d in ('maps', 'curves'):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    write_grid(os.path.join(out, 'maps', 'initial.grid'), 'BATHYMETRY',
               initial_surface())
    write_grid(os.path.join(out, 'maps', 'tilt.grid'), 'TECTONICS',
               -tilt_shape()[:, None] * np.ones((1, NY)))
    write_grid(os.path.join(out, 'maps', 'source.grid'), 'GROWTH',
               source_map())
    write_curve(os.path.join(out, 'curves', 'sealevel.toml'), sealevel_rows(),
                'sea level (model ka, m): Spratt and Lisiecki 2016, long PC1;'
                ' age = 530 - t')
    write_curve(os.path.join(out, 'curves', 'disp_level.toml'), DISP_LEVEL,
                'dispersion multiplier vs elevation above sea level (m)')
    write_curve(os.path.join(out, 'curves', 'disp_level_wavebase20.toml'),
                DISP_LEVEL_WB20, 'dispersion multiplier vs elevation above '
                'sea level (m), recalibrated with the 20 m wave base')
    write_curve(os.path.join(out, 'curves', 'supply_glacial.toml'),
                supply_glacial_rows(), f'supply multiplier (mean 1): '
                f'{GLACIAL_RATIO:g}x at -125 m, 1x at 0 m')
    for name in SCENARIOS:
        d = os.path.join(out, name)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(rel, name))


if __name__ == '__main__':
    build()
    print('built', ', '.join(SCENARIOS), f'(section supply {SUPPLY_SECTION} '
          'km3/Myr)')
