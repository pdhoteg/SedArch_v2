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
"""Build the proximal foreland basin case of Clevis (2003, chapter 3;
Clevis, de Boer & Nijman 2004): transverse alluvial fans and an axial
delta filling a basin in front of a pulsed thrust, with eustasy.

    python case_studies/foreland_fans_axial_delta/make_case.py

Reference: Clevis Q. (2003). Three-dimensional modelling of thrust-
controlled foreland basin stratigraphy. PhD thesis, Utrecht University,
Geologica Ultraiectina 226, chapter 3 (published as Clevis Q., de Boer
P.L., Nijman W. (2004), Differentiating the effect of episodic tectonism
and eustatic sea-level fluctuations in foreland basins filled by alluvial
fans and axial deltaic systems: insights from a three-dimensional
stratigraphic forward model. Sedimentology 51, 809-835).

Set-up from the thesis (Sec. 3.2, Fig. 3.2): 75 x 75 km, 500 m cells; a
hinterland-dipping thrust (20 degree ramp) 50 km from the south edge with
the orogenic wedge north of it, slip 5 m/kyr in 250 kyr pulses (active
from 0); flexural subsidence about 0.23 m/kyr at the front and 0.15 m/kyr
at the far side while the thrust moves; rain 1 m/yr on the wedge; an
axial river entering the east edge 25 km from the south edge with 4000
km3/kyr of water and 0.4 km3/kyr of sediment (10 % sand, 90 % finer);
the west edge open; 100 kyr eustatic cycles of 7.5 m; carbonate of at
most 0.1 m/kyr where no clastics arrive; marine diffusion largest above
wave base (15 m); about 2 Myr.

Model x runs east (0-75 km), y north (0-75 km); time 0 is the start of
the first thrust pulse.

Not taken from the thesis, so chosen here (see NOTE.md): the rock
erodibility of the stream-power law (calibrated so the wedge keeps about
1-1.5 km of relief, Fig. 3.8), the grain sizes, the initial depths of the
embayment, the diffusion factor and the fractions of the eroded wedge.
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/foreland_fans_axial_delta'

# ------------------------------------------------------------------ grid
CS = 500.0
NX = NY = 151                                # 0-75 km
XK = np.arange(NX) * CS / 1000.0
YK = np.arange(NY) * CS / 1000.0
DT = 10.0                                    # ka
FRONT_Y = 50.0                               # km: thrust front
INLET = (75.0, 25.0)                         # km: axial river
RAMP_DIP = 20.0
DETACHMENT = 5000.0                          # m: ramp base
SLIP = 5.0                                   # m/ka while active
SUB_FRONT, SUB_FAR = 0.23, 0.15              # m/ka while active

# axial river (Sec. 3.2.2): water 4000 km3/kyr, sediment 0.4 km3/kyr
SEC_PER_KA = 1000 * 365.25 * 86400
WATER = 4000e9 / SEC_PER_KA                  # m3/s
SED_PER_KA = 0.4e9                           # m3/ka
# A [[channel]] source's sediment is its long-term mean rate (m3/s,
# SED_PER_KA / SEC_PER_KA). Until 22 Dec 2026 the rate was the volume of
# one step / 3.1e6 s, for the old river code.

NAMES = ['gravel', 'sand', 'clay', 'carbonate', 'substrate']
DIAMETERS = [4.0, 0.25, 0.004, 0.5, 100000]  # mm
WEDGE_FRACTIONS = [0.3, 0.2, 0.5, 0.0, 0.0]  # eroded wedge (Sec. 3.2.3.2,
#                                              3.2.3.4: incision 50/50,
#                                              regolith 10/90)

SCENARIOS = {
    'REF': dict(pulse=250, sl_period=100, sl_amp=7.5, duration=2000,
                text='250 kyr thrust pulses, 100 kyr eustasy (7.5 m)'),
    'NO_EUSTASY': dict(pulse=250, sl_period=100, sl_amp=0.0,
                       duration=2000,
                       text='250 kyr thrust pulses, constant sea level'),
    'STEADY_THRUST': dict(pulse=0, sl_period=100, sl_amp=7.5,
                          duration=2000,
                          text='steady thrusting at half the rate (same '
                               'total slip), 100 kyr eustasy'),
    'PULSE400_SL40': dict(pulse=400, sl_period=40, sl_amp=7.5,
                          duration=2500,
                          text='400 kyr thrust pulses, 40 kyr eustasy '
                               '(Sec. 3.3.5, channel belts)'),
}


def pulse_curve(pulse, duration):
    """multiplier of the thrust slip and of its subsidence: 1 while active,
    0 while quiet, alternating every pulse ka from active; 0.5 throughout
    for steady thrusting"""
    if not pulse:
        return [(0, 0.5), (duration, 0.5)]
    rows, t, on = [], 0.0, 1
    while t < duration:
        if t + pulse > duration:  # the run ends within this phase
            return rows + [(t, on), (duration, on)]
        rows += [(t, on), (t + pulse - 0.001, on)]
        t += pulse
        on = 1 - on
    rows.append((duration, on))
    return rows


def sealevel_rows(period, amp, duration):
    t = np.arange(0.0, duration + 1, 5.0)
    z = amp * np.sin(2 * np.pi * t / period)
    return [(float(a), round(float(b), 3)) for a, b in zip(t, z)]


def initial_surface():
    """wedge north of the front: low land rising 0.0005 northward; basin:
    a delta plain at the inlet (0.0005 to the west), a delta front (0.0025)
    and a flat embayment (0.0001) toward the open west edge (Fig. 3.2)"""
    xs = [0, 34, 50, 75]
    zx = [-51.0, -47.5, -7.5, 5.0]
    z = np.interp(XK, xs, zx)[:, None] * np.ones((1, NY))
    y = YK[None, :] * np.ones((NX, 1))
    wedge = y >= FRONT_Y
    z = np.where(wedge, 20.0 + 0.5 * (y - FRONT_Y), z)
    rng = np.random.default_rng(3)
    return z + rng.normal(0, 1.0, z.shape)


def subsidence_map():
    """flexural subsidence (m/ka while the thrust moves): 0.23 at the
    front, 0.15 at the south edge; under the wedge as at the front"""
    r = np.interp(YK, [0, FRONT_Y], [SUB_FAR, SUB_FRONT])
    r = np.where(YK > FRONT_Y, SUB_FRONT, r)
    return np.ones((NX, 1)) * r[None, :]


def wedge_base():
    """base of the wedge rock unit: deep under the wedge, above the
    surface elsewhere (the basin floor is immobile substrate)"""
    y = YK[None, :] * np.ones((NX, 1))
    return np.where(y >= FRONT_Y - 0.25, -50000.0, 50000.0)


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


# marine diffusion: largest above wave base (15 m), less below (Fig. 3.3)
DISP_LEVEL = [[-200, 0.05], [-50, 0.2], [-15, 1.0], [0, 1.0], [2, 0.05],
              [100, 0.05]]
DISP_FACTOR = 100
ERODIBILITY = 20.0                           # m/ka per (m3/s)^0.5
# the axial river carries its load by diffusion along its profile, with a
# diffusivity that grows with the flow^1.2; at the thesis's 127 m3/s it
# built a cone 2 km high at the inlet and a plain sloping 0.08; 100 times
# the flow (the sediment unchanged) gives about 0.01 (NOTE.md)
CHANNEL_FACTOR = 100


def run_toml(rel, name):
    s = SCENARIOS[name]
    nstep = int(round(s['duration'] / DT))
    x0, y0 = INLET
    rate = SED_PER_KA / SEC_PER_KA  # m3/s, long-term mean
    sand, fine = 0.1 * rate, 0.9 * rate
    return f'''# Proximal foreland basin with alluvial fans and an axial delta: {s['text']}
# Clevis (2003), PhD thesis Utrecht, chapter 3; Clevis, de Boer & Nijman
# (2004), Sedimentology 51. Run from the SedArch_Python_GUI_v1 folder:
#   python -m sedarch {rel}/{name}/run.toml

title = "Foreland fans and axial delta, {name}: {s['text']}"
output = "{rel}/{name}/output/result.gridb"

[grid]
cellside = {CS:g}  # m

[bathymetry]
file = "{rel}/maps/initial.grid"

[sediments]
diameters = [{', '.join(f'{d:g}' for d in DIAMETERS)}]  # mm: {', '.join(NAMES)}
base_fractions = [0, 0, 0, 0, 1]  # immobile substrate under the basin

[time]
start = 0
step_duration = {DT:g}  # ka
step_count = {nstep}  # {s['duration'] / 1000:g} Myr
sealevel = 0  # m
sealevel_curve = {{ include = "{rel}/curves/sealevel_{name}.toml" }}

[[dispersion]]  # marine diffusion, largest above wave base
factor = {DISP_FACTOR:g}
level_curve = {{ include = "{rel}/curves/disp_level.toml" }}

[[channel]]  # axial river: 4000 km3/kyr of water, 0.4 km3/kyr of sediment
factor = {CHANNEL_FACTOR:g}  # x the water only: spreads the load (NOTE.md)
rework_factor = 0.1
# sediment: long-term mean rate (converted 22 Dec 2026 from the old per-step rule: × 3.1e6 s / step)
sources = [  # x (m), y (m), water (m3/s), sediment of each type (m3/s)
  [{x0 * 1000 - CS:g}, {y0 * 1000:g}, {WATER:.4g}, 0, {sand:.6g}, {fine:.6g}, 0, 0],
]

[[fault]]  # hinterland-dipping thrust: 20 degree ramp, 5 m/kyr while active
factor = {SLIP:g}  # m/ka
type = "reverse"
dip = {RAMP_DIP:g}
hw_side = 1  # hanging wall (the wedge) north of the trace
taper = "none"
profile = "fault_bend"
detachment_depth = {DETACHMENT:g}  # m
time_curve = {{ include = "{rel}/curves/pulses_{name}.toml" }}
trace = [
  [{(XK[-1] + 5) * 1000:g}, {FRONT_Y * 1000:g}],
  [-5000, {FRONT_Y * 1000:g}],
]

[[tectonics]]  # flexural subsidence while the thrust moves, m/ka x map
factor = -1
map = "{rel}/maps/subsidence.grid"
time_curve = {{ include = "{rel}/curves/pulses_{name}.toml" }}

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

[[facies]]  # carbonate onlaps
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
    write_grid(os.path.join(out, 'maps', 'wedge_base.grid'), 'BASE',
               wedge_base())
    write_curve(os.path.join(out, 'curves', 'disp_level.toml'), DISP_LEVEL,
                'dispersion multiplier vs elevation above sea level (m)')
    for name, s in SCENARIOS.items():
        write_curve(os.path.join(out, 'curves', f'pulses_{name}.toml'),
                    pulse_curve(s['pulse'], s['duration']),
                    'thrust activity (1 active, 0 quiet) vs time (ka)')
        write_curve(os.path.join(out, 'curves', f'sealevel_{name}.toml'),
                    sealevel_rows(s['sl_period'], s['sl_amp'],
                                  s['duration']),
                    f"eustatic sea level (m): {s['sl_period']} kyr period, "
                    f"{s['sl_amp']:g} m amplitude")
        d = os.path.join(out, name)
        os.makedirs(os.path.join(d, 'output'), exist_ok=True)
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(rel, name))
    print(f'built {len(SCENARIOS)} runs in {out}')


if __name__ == '__main__':
    build(*(sys.argv[1:3]))
