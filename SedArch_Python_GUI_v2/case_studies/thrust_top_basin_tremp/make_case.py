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
"""Build the thrust-sheet-top basin case of Clevis (2003, chapter 4): the
Eocene Tremp basin carried over a shallow detachment, its axial delta
spilling over a lateral ramp into a marine basin.

    python case_studies/thrust_top_basin_tremp/make_case.py

Reference: Clevis Q. (2003). Three-dimensional modelling of thrust-
controlled foreland basin stratigraphy. PhD thesis, Utrecht University,
Geologica Ultraiectina 226, chapter 4 (Stratigraphic signatures of
translation of thrust-sheet top basins over low-angle detachment faults).
Field analog: the Montanyana Group of the Tremp-Graus basin passing into
the Hecho Group turbidites of the Ainsa basin (Nijman 1998).

Set-up from the thesis (Sec. 4.2, Fig. 4.1, Table 4.1): 75 x 75 km, 500 m
cells, a flat initial surface at base level. A strike-slip fault (the
lateral ramp of the Cotiella-Montsec thrust sheet) divides the grid: the
marine basin on the west has only regional flexural subsidence; the east
domain holds the orogenic wedge (north), the thrust-sheet-top basin and
the frontal thrust (south, j ~ 15). The wedge thrust is active 0-0.2 and
0.5-1.0 Myr, the frontal thrust with the detachment under the basin
0.2-0.5 and 1.0-1.5 Myr, both at 5 m/kyr. Moving over a detachment of
2/4/6 degrees lifts the basin by 5 tan(angle) m/kyr while the frontal
thrust moves; regional flexural subsidence about 0.35 m/kyr (EET 15 km;
0.18 m/kyr for EET 30 km, exp. 4). An axial river enters from the east;
the west edge is open. 100 kyr eustatic cycles of 7.5 m. Delta-front
collapse below 15 m of water feeds mass flows to the marine basin.

Taken from chapter 3 of the thesis (same model): the axial river (4000
km3/kyr of water, 0.4 km3/kyr of sediment, 10 % sand), rain 1 m/yr on the
wedge, the 20 degree wedge ramp, carbonate where no clastics arrive.

Not modelled as in the thesis (see NOTE.md): the horizontal translation
of the basin fill (5 m/kyr moves it 1.5 km per active phase, three cells;
here the basin is lifted in place), the 3-D flexure of the loads
(replaced by the regional subsidence rates of Table 4.1), the collapse law
(SedArch's slope failure by critical angle).

Model x runs east (0-75 km), y north (0-75 km); time 0 is the start.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/thrust_top_basin_tremp'

# ------------------------------------------------------------------ grid
CS = 500.0
NX = NY = 151                                # 0-75 km
XK = np.arange(NX) * CS / 1000.0
YK = np.arange(NY) * CS / 1000.0
DT = 10.0                                    # ka
DURATION = 1500.0                            # ka
RAMP_X = 20.0                                # km: lateral ramp (strike-slip)
FRONTAL_Y = 7.5                              # km: frontal thrust (j ~ 15)
WEDGE_Y = 62.5                               # km: wedge thrust (j ~ 125)
INLET_Y = 35.0                               # km: axial river, east edge
SLIP = 5.0                                   # m/ka while active
WEDGE_DIP = 20.0
WEDGE_DETACHMENT = 5000.0                    # m
FRONTAL_DIP = 30.0
WEDGE_ON = [(0, 200), (500, 1000)]           # ka
FRONTAL_ON = [(200, 500), (1000, 1500)]

# axial river (chapter 3): water 4000 km3/kyr, sediment 0.4 km3/kyr
SEC_PER_KA = 1000 * 365.25 * 86400
WATER = 4000e9 / SEC_PER_KA                  # m3/s
SED_PER_KA = 0.4e9                           # m3/ka
CHANNEL_SECONDS = 3.1e10 * 0.01 * 0.01       # a [[channel]] source adds
#   its sediment rate (m3/s) times 3.1e6 s to the river profile each step,
#   whatever the step length, so the rate entered is the volume of one step
#   divided by that

NAMES = ['gravel', 'sand', 'clay', 'carbonate', 'substrate']
DIAMETERS = [4.0, 0.25, 0.004, 0.5, 100000]  # mm
WEDGE_FRACTIONS = [0.3, 0.2, 0.5, 0.0, 0.0]

# name: (detachment angle deg, regional subsidence m/ka, text)
SCENARIOS = {
    'EXP1_2DEG': (2.0, 0.35, 'detachment 2 deg, EET 15 km'),
    'EXP2_4DEG': (4.0, 0.35, 'detachment 4 deg, EET 15 km'),
    'EXP3_6DEG': (6.0, 0.35, 'detachment 6 deg, EET 15 km'),
    'EXP4_4DEG_EET30': (4.0, 0.18, 'detachment 4 deg, EET 30 km'),
}

DISP_LEVEL = [[-200, 0.05], [-50, 0.2], [-15, 1.0], [0, 1.0], [2, 0.05],
              [100, 0.05]]
DISP_FACTOR = 100
ERODIBILITY = 20.0                           # m/ka per (m3/s)^0.5


def uplift_rate(angle):
    """m/ka: the basin lifted by moving 5 m/ka over the detachment"""
    return SLIP * math.tan(math.radians(angle))


def activity(intervals, duration=DURATION):
    """1 inside the intervals, 0 outside (ka)"""
    rows = [(0.0, 0.0)]
    for a, b in intervals:
        rows += [(a, 0.0), (a + 0.01, 1.0), (b - 0.01, 1.0), (b, 0.0)]
    rows.append((duration + 1, 0.0))
    out = []
    for t, v in rows:                        # drop repeated times
        if out and abs(out[-1][0] - t) < 1e-9:
            out[-1] = (t, v)
        else:
            out.append((t, v))
    return out


def sealevel_rows(period=100.0, amp=7.5):
    t = np.arange(0.0, DURATION + 1, 5.0)
    z = amp * np.sin(2 * np.pi * t / period)
    return [(float(a), round(float(b), 3)) for a, b in zip(t, z)]


def smooth_step(u, width):
    """0 below -width/2, 1 above +width/2 (cosine ramp)"""
    v = np.clip(u / width + 0.5, 0.0, 1.0)
    return 0.5 - 0.5 * np.cos(np.pi * v)


def initial_surface():
    """flat at base level; the wedge 5 m up; 0.2 m of noise"""
    y = YK[None, :] * np.ones((NX, 1))
    x = XK[:, None] * np.ones((1, NY))
    z = np.where((y >= WEDGE_Y) & (x >= RAMP_X), 5.0, -1.0)
    rng = np.random.default_rng(5)
    return z + rng.normal(0, 0.2, z.shape)


def subsidence_map():
    """regional flexural subsidence, relative: 0.8 at the south edge to
    1.2 at the wedge thrust (mean 1 over the basin), 1.2 under the wedge"""
    r = np.interp(YK, [0, WEDGE_Y], [0.8, 1.2])
    return np.ones((NX, 1)) * r[None, :]


def detachment_map():
    """the thrust-sheet-top basin carried by the detachment: east of the
    lateral ramp, between the frontal thrust and the wedge (1 km edges)"""
    x = XK[:, None] * np.ones((1, NY))
    y = YK[None, :] * np.ones((NX, 1))
    return (smooth_step(x - RAMP_X, 1.0) * smooth_step(y - FRONTAL_Y, 1.0)
            * (1 - smooth_step(y - WEDGE_Y, 1.0)))


def wedge_base():
    """base of the wedge rock unit: deep under the wedge, above the
    surface elsewhere (the basin floor is immobile substrate)"""
    y = YK[None, :] * np.ones((NX, 1))
    x = XK[:, None] * np.ones((1, NY))
    return np.where((y >= WEDGE_Y - 0.25) & (x >= RAMP_X - 0.25), -50000.0,
                    50000.0)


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


def run_toml(rel, name):
    angle, sub, text = SCENARIOS[name]
    up = uplift_rate(angle)
    nstep = int(round(DURATION / DT))
    rate = SED_PER_KA * DT / CHANNEL_SECONDS
    sand, fine = 0.1 * rate, 0.9 * rate
    xr = RAMP_X * 1000
    return f'''# Thrust-sheet-top basin (Tremp): {text}
# Clevis (2003), PhD thesis Utrecht, chapter 4. Run from the
# SedArch_Python_GUI_v1 folder:
#   python -m sedarch {rel}/{name}/run.toml

title = "Thrust-top basin, {name}: {text}"
output = "{rel}/{name}/output/result.gridb"

[grid]
cellside = {CS:g}  # m

[bathymetry]
file = "{rel}/maps/initial.grid"

[sediments]
diameters = [{', '.join(f'{d:g}' for d in DIAMETERS)}]  # mm: {', '.join(NAMES)}
base_fractions = [0, 0, 0, 0, 1]  # immobile substrate under the basins

[time]
start = 0
step_duration = {DT:g}  # ka
step_count = {nstep}  # {DURATION / 1000:g} Myr
sealevel = 0  # m
sealevel_curve = {{ include = "{rel}/curves/sealevel.toml" }}

[[dispersion]]  # marine diffusion, largest above wave base
factor = {DISP_FACTOR:g}
level_curve = {{ include = "{rel}/curves/disp_level.toml" }}

[[channel]]  # axial river: 4000 km3/kyr of water, 0.4 km3/kyr of sediment
# (the sediment rates are the volume of one step / 3.1e6 s, see make_case)
factor = 1
rework_factor = 0.1
sources = [  # x (m), y (m), water (m3/s), sediment of each type (m3/s)
  [{XK[-1] * 1000 - CS:g}, {INLET_Y * 1000:g}, {WATER:.4g}, 0, {sand:.5g}, {fine:.5g}, 0, 0],
]

[[fault]]  # wedge thrust: 20 degree ramp, 5 m/kyr, 0-0.2 and 0.5-1.0 Myr
factor = {SLIP:g}  # m/ka
type = "reverse"
dip = {WEDGE_DIP:g}
hw_side = 1  # hanging wall (the wedge) north of the trace
taper = "none"
profile = "fault_bend"
detachment_depth = {WEDGE_DETACHMENT:g}  # m
time_curve = {{ include = "{rel}/curves/wedge_on.toml" }}
trace = [
  [{(XK[-1] + 5) * 1000:g}, {WEDGE_Y * 1000:g}],
  [{xr:g}, {WEDGE_Y * 1000:g}],
]

[[fault]]  # frontal thrust: emerges in the foreland, 0.2-0.5 and 1.0-1.5 Myr
factor = {SLIP:g}  # m/ka
type = "reverse"
dip = {FRONTAL_DIP:g}
hw_side = 1  # hanging wall (the thrust-top basin) north of the trace
taper = "none"
profile = "fault_bend"
detachment_depth = 1500  # m: the sole thrust under the basin
time_curve = {{ include = "{rel}/curves/frontal_on.toml" }}
trace = [
  [{(XK[-1] + 5) * 1000:g}, {FRONTAL_Y * 1000:g}],
  [{xr:g}, {FRONTAL_Y * 1000:g}],
]

[[tectonics]]  # regional flexural subsidence ({sub:g} m/kyr), m/ka x map
factor = {-sub:g}
map = "{rel}/maps/subsidence.grid"

[[tectonics]]  # the basin carried up the {angle:g} degree detachment: 5 tan({angle:g}) = {up:.3f} m/kyr
factor = {up:.4g}
map = "{rel}/maps/detachment.grid"
time_curve = {{ include = "{rel}/curves/frontal_on.toml" }}

[stream_power]  # wedge rivers and the alluvial fans they build
erodibility = {ERODIBILITY:g}  # m/ka per (m3/s)^m at unit slope
m = 0.5
n = 1
runoff = 1  # m/a: rain of 1 m/yr
transport = 1e+07  # m3 per m3/s, unit slope and ka
sediment_erodibility = 1
plume_length = 2000  # m

[[bedrock_unit]]  # rock of the orogenic wedge
base = "{rel}/maps/wedge_base.grid"
erodibility = 1
fractions = [{', '.join(f'{f:g}' for f in WEDGE_FRACTIONS)}]

[hillslope]  # creep and landsliding near the critical slope
diffusivity = 20  # m2/ka
critical_slope = 0.6

[slope_failure]  # delta-front collapse into the marine basin
critical_angle = [30, 20, 8, 30, 89]  # degrees, per sediment
runout_angle = 2  # degrees: debris flows stop on gentler ground
fine_diameter = 0.05  # mm: finer grains run on as turbidity currents
turbidite_angle = 0.3  # degrees: where they stop

[[growth]]  # carbonate where no clastics arrive (0.1 m/kyr at most)
factor = 0.1  # m/ka
sed_id = 4
level_curve = [[-60, 0.05], [-30, 0.3], [-10, 0.8], [-1, 1], [0, 0]]
clarity_curve = [[0, 1], [0.01, 0.3], [0.05, 0]]

[provenance]  # where each grain came from
bedrock_unit = ["wedge"]  # rock eroded from the orogenic wedge (fans)
channel = ["axial"]  # the axial river

[[facies]]  # alluvial fan gravel
name = "fan_gravel"
sediments = [1]
fraction = [0.3, 1]
net = true

[[facies]]  # axial channel and delta-top sand
name = "axial_sand"
sediments = [2]
fraction = [0.4, 1]
net = true

[[facies]]  # carbonate
name = "carbonate"
sediments = [4]
fraction = [0.4, 1]

[[facies]]  # marine and delta-plain clay
name = "clay"

[sequence]
file = "{rel}/{name}/output/sequence.csv"

[budget]
file = "{rel}/{name}/output/budget.csv"

[stability]
on_limit = "warn"
'''


def build(out=HERE, rel=REL):
    for d in ('maps', 'curves'):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    write_grid(os.path.join(out, 'maps', 'initial.grid'), 'BATHYMETRY',
               initial_surface())
    write_grid(os.path.join(out, 'maps', 'subsidence.grid'), 'TECTONICS',
               subsidence_map())
    write_grid(os.path.join(out, 'maps', 'detachment.grid'), 'TECTONICS',
               detachment_map())
    write_grid(os.path.join(out, 'maps', 'wedge_base.grid'), 'BASE',
               wedge_base())
    write_curve(os.path.join(out, 'curves', 'disp_level.toml'), DISP_LEVEL,
                'dispersion multiplier vs elevation above sea level (m)')
    write_curve(os.path.join(out, 'curves', 'sealevel.toml'),
                sealevel_rows(), 'eustatic sea level (m): 100 kyr, 7.5 m')
    write_curve(os.path.join(out, 'curves', 'wedge_on.toml'),
                activity(WEDGE_ON), 'wedge thrust (1 active) vs time (ka)')
    write_curve(os.path.join(out, 'curves', 'frontal_on.toml'),
                activity(FRONTAL_ON),
                'frontal thrust and detachment (1 active) vs time (ka)')
    for name in SCENARIOS:
        d = os.path.join(out, name)
        os.makedirs(os.path.join(d, 'output'), exist_ok=True)
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(rel, name))
    print(f'built {len(SCENARIOS)} runs in {out}')


if __name__ == '__main__':
    build(*(sys.argv[1:3]))
