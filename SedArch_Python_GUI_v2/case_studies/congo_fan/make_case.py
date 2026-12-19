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
"""Build the Late Quaternary Congo deep-sea fan case (Axial Fan, 210 ka-0).

    python case_studies/congo_fan/make_case.py

Reference: Laurent D., Picot M., Marsset T., Droz L., Rabouille C., Granjeon D.,
Ferry J.-N., Babonneau N. (2020). Stratigraphic forward modelling of the
Late Quaternary Congo deep-sea fan: role of climate in the architecture of
deep-marine turbidite systems. Marine Geology 429, 106334.
doi:10.1016/j.margeo.2020.106334

From the paper (section 3.3): a 1383 km x 468 km domain from Brazzaville to
the deep sea in 6 km cells, closed boundaries, 5 kyr steps from 210 ka to
the present, sand (0.2 mm) and mud (0.004 mm), slope-driven diffusion
1e-2 km2/kyr in the sea and 1e-3 km2/kyr on land, Qw 41,000 m3/s, mean Qs
37 km3/kyr (7,500 km3 in 210 kyr), 24 % sand in humid (interglacial) and
30 % in arid (glacial) periods, no tectonic subsidence, flexure.

Not published, so built here (see NOTE.md): the starting surface (the
paper used the base of the Axial Fan picked on seismic), the sea-level
curve (Spratt and Lisiecki 2016 in the paper; here a schematic curve of
the last two glacial cycles), the flexural rigidity and the hemipelagic
and organic settings.

Model x runs west-south-west from Brazzaville (x = 0) down the fan axis,
y across it; model time t (ka) counts from 210 ka: age (ka) = 210 - t.
Paths in the run files are relative to the SedArch_Python_GUI_v1 folder.
"""

from __future__ import annotations

import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/congo_fan'               # from SedArch_Python_GUI_v1

# ------------------------------------------------------------------ grid
CS = 6000.0                                  # m, as in the paper
NX = 231                                     # 0 to 1380 km down the axis
NY = 79                                      # 0 to 468 km across it
XK = np.arange(NX) * CS / 1000.0             # km
YK = np.arange(NY) * CS / 1000.0
AXIS_Y = 234.0                               # km, fan axis
AGE0 = 210.0                                 # ka at model time 0
DT = 5.0                                     # ka, the paper's step (runs use 1 ka)
NSTEP = 42

# ------------------------------------------------------- margin geometry
COAST_X = 300.0          # km: river mouth (Brazzaville to the coast)
CANYON_HEAD_X = 270.0    # km: the canyon head cuts 30 km into the estuary
CANYON_MOUTH_X = 560.0   # km: reference point of the avulsion distances
# Sea-floor profile along the axis (km, m), schematic: narrow shelf, steep
# slope, continental rise down to the canyon mouth, gentle fan and plain
PROFILE = [(0, 280), (COAST_X, 2), (COAST_X + 1, -20), (360, -120),
           (460, -2500), (CANYON_MOUTH_X, -4000), (900, -4700),
           (1250, -5100), (1380, -5120)]   # abyssal plain beyond the fan


def axis_profile(xk):
    p = np.array(PROFILE, float)
    return np.interp(xk, p[:, 0], p[:, 1])


def bathymetry():
    """Schematic starting surface (m): the axis profile, the canyon, and the
    older Northern and Southern fans as broad highs on either side of the
    axial corridor that the Axial Fan filled."""
    x = XK[:, None]
    y = YK[None, :]
    z = axis_profile(XK)[:, None] + 0.0 * y
    # canyon: up to 800 m deep below the shelf break, closing at its mouth
    depth = np.interp(XK, [CANYON_HEAD_X, 300, 380, CANYON_MOUTH_X],
                      [0, 300, 800, 0])[:, None]
    z = z - depth * np.exp(-((y - AXIS_Y) / 8.0) ** 2)
    # older fans (relief above the plain, m)
    for xc, yc, sx, sy, h in [(800, 340, 260, 70, 300),   # Northern Fan
                              (760, 120, 220, 60, 220)]:  # Southern Fan
        bump = h * np.exp(-((x - xc) / sx) ** 2 - ((y - yc) / sy) ** 2)
        z = z + np.where(x > CANYON_MOUTH_X - 80, bump, 0.0)
    return z


# ------------------------------------------------------------ sea level
# Schematic eustatic curve of the last 210 kyr (age ka, m): MIS 7 to 1.
# The paper used Spratt and Lisiecki (2016); replace these rows with that
# stack for a closer run (the canyon stays connected to the river at any
# sea level, so the fan is not sensitive to it).
SEALEVEL_AGE = [(210, -15), (200, -20), (190, -50), (180, -85), (165, -95),
                (150, -105), (140, -125), (132, -60), (125, 5), (118, -20),
                (110, -50), (100, -25), (90, -50), (80, -25), (70, -70),
                (62, -85), (55, -65), (45, -70), (35, -75), (28, -90),
                (21, -125), (16, -110), (11, -55), (7, -12), (0, 0)]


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


def sealevel_rows():
    return [(AGE0 - a, v) for a, v in SEALEVEL_AGE]


# ------------------------------------------------------------ supply
SOURCE_IX, SOURCE_IY = 93, 39                # canyon mouth, x = 558 km
SOURCE_CELLS = 9                             # 3 x 3 cells
# growth factor (m/ka) that lays down 1 km3/kyr over the source cells, so
# the supply time curves read in km3/kyr
KM3 = 1e9 / (SOURCE_CELLS * CS * CS)
QS_MEAN = 37.0                               # km3/kyr (7,500 km3 in 210 kyr)
SAND_HUMID, SAND_ARID = 0.24, 0.30           # sand part of the supply
DISPERSION = 5000.0                          # m2/ka, calibrated (NOTE.md)
# decompacted cycle volumes (km3) and their ages (ka), Laurent et al. 2020
CYCLES = [('A', 210, 130, 1996), ('B', 130, 75, 1097),
          ('C', 75, 11, 3446), ('D', 11, 0, 962)]
PRECESSION = 23.0                            # kyr
QW_AMPLITUDE = 0.25                          # Qw = 1 +- 0.25 (41,000 m3/s)
QS_AMPLITUDE = 0.5                           # Qs = 37 x (0.5 to 1.5)
QS_SHIFT = 5.0                               # kyr, Qs lags Qw (scenario 4c)


def sealevel_at(t):
    rows = sealevel_rows()
    return float(np.interp(t, [r[0] for r in rows], [r[1] for r in rows]))


def sand_fraction(t):
    """24 % sand at the present sea level (humid), 30 % at the glacial
    lowstand (arid), linear in between."""
    s = min(max(-sealevel_at(t) / 125.0, 0.0), 1.0)
    return SAND_HUMID + (SAND_ARID - SAND_HUMID) * s


def qs_constant(t):
    return QS_MEAN


def qs_cycles(t):
    age = AGE0 - t
    for _, old, young, vol in CYCLES:
        if young <= age <= old:
            return vol / (old - young)
    return QS_MEAN


def qw_precession(t):
    return 1.0 + QW_AMPLITUDE * math.sin(2 * math.pi * t / PRECESSION)


def qs_precession(t):
    """Sawtooth: a slow rise over the precession cycle, then a drop; it
    starts QS_SHIFT kyr after the Qw cycle (Laurent et al. scenario 4c)."""
    ph = ((t - QS_SHIFT) / PRECESSION) % 1.0
    return QS_MEAN * (1.0 - QS_AMPLITUDE + 2 * QS_AMPLITUDE * ph)


# name: (Qs(t) km3/kyr, sand part(t), Qw factor(t) or None, comment)
SCENARIOS = {
    'S1_constant': (qs_constant, lambda t: 0.27, None,
                    'constant Qs 37 km3/kyr, 27 % sand, constant Qw'),
    'S2_precession': (qs_precession, sand_fraction, qw_precession,
                      'precession: Qw sinusoid (23 kyr), Qs sawtooth 5 kyr '
                      'behind it, sand 24-30 % with sea level'),
    'S3_cycles': (qs_cycles, sand_fraction, None,
                  'Qs of the four published cycles (A-D), sand 24-30 % '
                  'with sea level, constant Qw'),
}
EXPORT = {'S2_precession': ['model.nc']}

# synthetic seismic and wells
WELLS = [('W1_canyon_mouth', 570), ('W2_upper_fan', 700),
         ('W3_middle_fan', 900), ('W4_lobes', 1150)]   # km on the axis


def series(fn, dt=1.0):
    n = int(round(NSTEP * DT / dt))
    return [(i * dt, round(fn(i * dt), 6)) for i in range(n + 1)]


def source_map():
    z = np.zeros((NX, NY))
    z[SOURCE_IX - 1:SOURCE_IX + 2, SOURCE_IY - 1:SOURCE_IY + 2] = 1.0
    return z


def run_toml(name, rel, comment, has_qw):
    p = f'{rel}/{name}'
    c = f'{rel}/curves'
    exports = EXPORT.get(name, [])
    ex = ''
    if exports:
        ex = 'export = [  # after the run\n' + ''.join(
            f'  "{p}/output/{e}",\n' for e in exports) + ']\n'
    qw = (f'time_curve = {{ include = "{p}/qw.toml" }}  # Qw factor\n'
          if has_qw else '')
    wells = ''.join(
        f'\n[[well]]\nname = "{w}"\nx = {xk * 1000:.0f}\ny = {AXIS_Y * 1000:.0f}\n'
        for w, xk in WELLS)
    return f"""# Congo deep-sea fan, Axial Fan 210 ka to present: {comment}
# Laurent et al. 2020, Marine Geology 429, 106334 (see NOTE.md)
# Run from the SedArch_Python_GUI_v1 folder:
#   python -m sedarch {p}/run.toml

title = "Congo Axial Fan: {comment}"
output = "{p}/output/result.gridb"
{ex}
[grid]
cellside = {CS:g}  # m, as in the paper

[bathymetry]
file = "{rel}/maps/bathymetry.grid"  # schematic base of the Axial Fan

[sediments]
diameters = [0.2, 0.004, 1e7]  # mm: sand, mud, older substrate (immobile)
base_fractions = [0, 0, 1]

[time]
start = 0  # ka after 210 ka
step_duration = 1  # ka (the paper: 5 ka, see NOTE.md)
step_count = {int(NSTEP * DT)}
sealevel = {SEALEVEL_AGE[0][1]}  # m
sealevel_curve = {{ include = "{c}/sealevel.toml" }}

[[dispersion]]  # turbidity-current spreading, calibrated (NOTE.md)
factor = {DISPERSION:g}  # m2/ka
level_curve = [[-1, 1], [1, 0.1]]  # 10 x slower on land, as in the paper
{qw}
[[growth]]  # Congo supply at the canyon mouth: sand
factor = {KM3:.6g}  # m/ka for 1 km3/kyr
sed_id = 1
level_curve = [[-10000, 1], [10000, 1]]  # at any depth
time_curve = {{ include = "{p}/qs_sand.toml" }}  # km3/kyr
map = "{rel}/maps/source.grid"

[[growth]]  # Congo supply at the canyon mouth: mud
factor = {KM3:.6g}  # m/ka for 1 km3/kyr
sed_id = 2
level_curve = [[-10000, 1], [10000, 1]]  # at any depth
time_curve = {{ include = "{p}/qs_mud.toml" }}  # km3/kyr
map = "{rel}/maps/source.grid"

[pelagic]  # hemipelagic mud from the river plume and the water column
rate = 0.002  # m/ka in the open ocean (kept small, NOTE.md)
composition = [0, 1, 0]
hemipelagic = 0.05  # m/ka at the shore
hemipelagic_composition = [0, 1, 0]
shore_length = 30000  # m, decay away from the shore
min_depth = 20  # m
full_depth = 100  # m

[organic]  # organic carbon of the deposits (TOC)
productivity = 300  # gC/m2/a, Congo plume and upwelling
omz_top = 200  # m of water
omz_bottom = 600

[compaction]
porosity = [0.45, 0.7, 0.05]  # at the surface, per sediment
decay_length = [2000, 1000, 1000]  # m

[flexure]  # passive-margin plate under the fan load
elastic_thickness = 15000  # m
mantle_density = 3300  # kg/m3
sediment_density = 2000  # deposits
water_density = 1030

[slope_failure]  # collapse of over-steepened lobe and levee fronts
critical_angle = [3, 1.5, 89]  # degrees, per sediment
runout_angle = 0.3  # degrees: debris flows stop on gentler ground
fine_diameter = 0.05  # mm: finer grains run on as turbidity currents
turbidite_angle = 0.05  # degrees

[[facies]]  # sandy channel fill and lobes
name = "channel_lobe_sand"
sediments = [1]
fraction = [0.35, 1]  # part of the deposit made of them
net = true  # reservoir facies

[[facies]]  # thin-bedded sand and mud: levees and lobe fringes
name = "levee_lobe_fringe"
sediments = [1]
fraction = [0.15, 1]

[[facies]]  # everything else
name = "hemipelagic_mud"

[sequence]  # depocentre and shoreline through time
file = "{p}/output/sequence.csv"

[budget]  # per step, per process and grain class
file = "{p}/output/budget.csv"

[checkpoint]  # full state for a restart
every = 70  # steps: 140, 70 and 0 ka
keep = "last"

[stability]
on_limit = "warn"

[synthetic]  # after the run: synthetic seismic and wells
matrix_velocity = [5500, 3500, 4500]  # m/s, per sediment
grain_density = [2650, 2700, 2650]  # kg/m3
fluid_velocity = 1500  # m/s
fluid_density = 1030  # kg/m3
basement_velocity = 2200  # m/s, older fans
basement_density = 2050  # kg/m3
frequency = 40  # Hz, Ricker peak
sample_interval = 1  # ms
well_step = 0.5  # m

[[seismic]]  # dip line down the fan axis
file = "axis_dip.sgy"
y = {AXIS_Y * 1000:.0f}

[[seismic]]  # strike line across the middle fan
file = "middle_fan_strike.sgy"
x = 900000
{wells}"""


def build(out=HERE, rel=REL):
    for d in ('maps', 'curves'):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    write_grid(os.path.join(out, 'maps', 'bathymetry.grid'), 'BATHYMETRY',
               bathymetry())
    write_grid(os.path.join(out, 'maps', 'source.grid'), 'SOURCE',
               source_map())
    write_curve(os.path.join(out, 'curves', 'sealevel.toml'),
                sealevel_rows(),
                'sea level (model time ka, m), schematic; age = 210 - t')
    for name, (qs, sand, qw, comment) in SCENARIOS.items():
        d = os.path.join(out, name)
        os.makedirs(d, exist_ok=True)
        write_curve(os.path.join(d, 'qs_sand.toml'),
                    series(lambda t: qs(t) * sand(t)),
                    'sand supply (model time ka, km3/kyr)')
        write_curve(os.path.join(d, 'qs_mud.toml'),
                    series(lambda t: qs(t) * (1 - sand(t))),
                    'mud supply (model time ka, km3/kyr)')
        if qw:
            write_curve(os.path.join(d, 'qw.toml'), series(qw),
                        'water discharge factor (model time ka, x 41,000 m3/s)')
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(name, rel, comment, qw is not None))


if __name__ == '__main__':
    build()
    print('built', HERE)
