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
"""Build the Dead Sea Fault case: a releasing and a restraining bend on one
sinistral transform, 20 Myr.

    python case_studies/dead_sea_pullapart/make_case.py

Reference: Heckenbach E.L., Brune S., Glerum A.C., Granot R., Hamiel Y.,
Sobolev S.V., Neuharth D. (2024). 3D interaction of tectonics and surface
processes explains fault network evolution of the Dead Sea Fault.
Tektonika 2(2), 33-52. doi:10.55575/tektonika2024.2.2.75

From the paper (Sec. 2.2): a transform of two 300 km segments that link
in a restraining bend (x = 150 km) and a releasing bend (x = 450 km),
initial strike-perpendicular offset 20 km, border faults about 10 km
apart at the releasing bend; 5 mm/yr of slip for 20 Myr (100 km);
FastScape on a 500 m mesh, Kf = 0.5e-5 m^0.2/yr (reference; 1e-5 high,
0.25e-5 low, 1e-40 none), hillslope diffusion 1e-2 m2/yr, a local base
level 500 m below the regional one. Results (Sec. 3): localization at
about 2 Myr, basin subsidence from about 5 Myr at about 0.6 mm/yr,
basement down to about 10 km with sediment and less than 4 km without;
mountains of 2 km (high Kf) to more than 6 km (no surface processes) at
the restraining bend; only 30 % of the basin fill arrives along strike
from the restraining bend, 70 % from the areas bordering the basin.

The paper's model is a 3D visco-plastic lithosphere (ASPECT) whose faults
form by themselves. Here the faults are kinematic: one sinistral trace
with a restraining step and a releasing step, at the paper's slip rate,
starting at 2 Myr (the localization phase). The sediment load deepens the
basin by local isostasy ([flexure], Te = 0). The rock is split into named
bedrock units by area ([provenance]) so that the fill can be traced to
the restraining bend, the basin margins and the southern segment.

Model x runs along the transform (east = the paper's north), y across
it; time 0 is the start of the transform (20 Ma).
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/dead_sea_pullapart'     # from SedArch_Python_GUI_v1

# ------------------------------------------------------------------ grid
CS = 2000.0                                 # m
NX = 241                                    # 0-480 km along strike
NY = 61                                     # 0-120 km across
XK = np.arange(NX) * CS / 1000.0
YK = np.arange(NY) * CS / 1000.0
DT = 100.0                                  # ka, as the paper's ASPECT step
NSTEP = 200                                 # 20 Myr

# ----------------------------------------------------------- the fault
SLIP = 5.0                 # m/ka = mm/yr, total along the transform
OFFSET = 20.0              # km, strike-perpendicular step of the segments
Y_NORTH, Y_SOUTH = 70.0, 50.0               # km: the two strands
RESTRAINING = (30.0, 150.0)                 # km, x of the restraining step
RELEASING = (240.0, 390.0)                  # km, x of the releasing step
DIP = 33     # degrees: an effective dip. The throw at the steps is the
#              opening times tan(dip): 33 degrees gives about 0.22 mm/yr of
#              tectonic subsidence (under 4 km in 18 Myr, the paper's basin
#              without surface processes); the sediment load (local
#              isostasy, x 2.7) brings it to the paper's 0.6 mm/yr and 10 km.
#              60 degrees gave 0.55 mm/yr before loading and 27 km with it.
CENTRE = 0.5 * (RELEASING[0] + RELEASING[1])  # km, middle of the basin
LOCALIZE = 20.0                             # ka steps: faults start at 2 Myr
# trace from the west (paper's south): southern strand at y 70, the
# restraining step south to y 50, the middle strand, the releasing step
# north (a left step for sinistral motion opens) back to y 70.
TRACE = [(-20.0, Y_NORTH), (RESTRAINING[0], Y_NORTH),
         (RESTRAINING[1], Y_SOUTH), (RELEASING[0], Y_SOUTH),
         (RELEASING[1], Y_NORTH), (500.0, Y_NORTH)]

# -------------------------------------------------------- surface laws
KF = {'ref': 0.5e-5, 'high': 1.0e-5, 'low': 0.25e-5}   # m^0.2/yr, m = 0.4
M = 0.4
RUNOFF = 0.1                # m/a: arid (a choice, Kf is per drainage area)
DIFFUSIVITY = 10.0          # m2/ka = the paper's 1e-2 m2/yr
PLATEAU = 300.0             # m, initial land
BASE_LEVEL = -500.0         # m: local base level, 500 m below the regional


def erodibility(kf):
    """SedArch erodibility (m/ka per (m3/s)^m) giving E = Kf A^m S for a
    runoff of RUNOFF: k Q^m = Kf A^m with Q = runoff * A"""
    q = RUNOFF / (365.25 * 86400.0)            # m/s
    return kf / q ** M * 1000.0                # m/yr -> m/ka


SCENARIOS = {
    'REF': dict(kf='ref', load=True,
                text='Kf 0.5e-5 m^0.2/yr (the paper\'s reference), '
                     'sediment load'),
    'HIGH_KF': dict(kf='high', load=True, text='Kf 1e-5, sediment load'),
    'LOW_KF': dict(kf='low', load=True, text='Kf 0.25e-5, sediment load'),
    'NO_LOAD': dict(kf='ref', load=False,
                    text='Kf 0.5e-5, no isostatic response to the fill'),
    'NO_SP': dict(kf=None, load=False,
                  text='no surface processes (the paper\'s Kf 1e-40); no '
                       'load: the empty basin carries no water, as in the '
                       '3-D model'),
}

# provenance areas (km along strike)
AREAS = [('restraining_bend', -1e9, 215.0),   # the bend and the segment
         ('basin_margins', 215.0, 415.0),     # shoulders of the basin
         ('northern_segment', 415.0, 1e9)]


def initial_surface(seed=7):
    rng = np.random.default_rng(seed)
    z = np.full((NX, NY), PLATEAU)
    z += rng.normal(0.0, 2.0, z.shape)        # noise to start drainage
    # gentle slopes down to the transform valley (paper: an initial low
    # over the thinned lithosphere) and along it to the releasing bend, so
    # that the land drains to the basin, as the Jordan and Arava valleys
    # drain to the Dead Sea today
    yv = YK[None, :]
    z += 0.5 * np.minimum(np.abs(yv - Y_NORTH), np.abs(yv - Y_SOUTH))
    z += 0.5 * np.abs(XK[:, None] - CENTRE)
    return z


def unit_base(lo, hi):
    """base of a bedrock unit inside its area, high above the ground
    outside it (so it is absent there)"""
    inside = (XK >= lo) & (XK < hi)
    return np.where(inside[:, None], -50000.0, 50000.0) * np.ones((1, NY))


def fmt_rows(rows, indent='  '):
    return ',\n'.join(indent + '[' + ', '.join(f'{v:g}' for v in r) + ']'
                      for r in rows)


def write_grid(path, name, z):
    z = np.asarray(z, float)
    with open(path, 'w') as f:
        f.write(f'NX = {NX}\nNY = {NY}\nCELLSIDE = {CS:g}\n{name} =\n')
        for iy in range(NY):
            f.write(' '.join(f'{v:.2f}' for v in z[:, iy]) + '\n')


def run_toml(rel, name):
    s = SCENARIOS[name]
    trace = fmt_rows([(x * 1000, y * 1000) for x, y in TRACE])
    flex = ('\n[flexure]  # the fill loads the crust: local isostasy\n'
            'elastic_thickness = 0\nsediment_density = 2300\n'
            'mantle_density = 3300\n') if s['load'] else ''
    t0 = LOCALIZE * DT
    surface = surface_tables(rel, s['kf'])
    # no surface processes at all in NO_SP: the lake-floor spreading would
    # still creep the basement off the fault scarps below the base level
    disp = '' if s['kf'] is None else f'''[[dispersion]]  # lake-floor spreading
factor = 2  # m2/ka
level_curve = {{ include = "{rel}/curves/disp_level.toml" }}

'''
    return f'''# Dead Sea Fault: restraining and releasing bend, {s['text']}
# Heckenbach et al. (2024), Tektonika 2(2), doi:10.55575/tektonika2024.2.2.75
# Run from the SedArch_Python_GUI_v1 folder:
#   python -m sedarch {rel}/{name}/run.toml

title = "Dead Sea Fault bends, {name}: {s['text']}"
output = "{rel}/{name}/output/result.gridb"

[grid]
cellside = {CS:g}  # m

[bathymetry]
file = "{rel}/maps/initial.grid"

[sediments]
diameters = [1, 0.125, 0.01]  # mm: gravel-sand, fine sand, mud
base_fractions = [0.2, 0.4, 0.4]

[time]
start = 0
step_duration = {DT:g}  # ka
step_count = {NSTEP}  # 20 Myr
sealevel = {BASE_LEVEL:g}  # m: the local base level (lake)
sealevel_curve = [[0, {BASE_LEVEL:g}]]

{disp}[[fault]]  # the transform: sinistral, a restraining and a releasing step
factor = {SLIP:g}  # m/ka = mm/yr
type = "sinistral"
dip = {DIP}
strike = 90  # strands run along x
hw_decay = 5000
fw_decay = 5000
taper = "none"  # continues off the grid
time_curve = [[0, 0], [{t0 - 1:g}, 0], [{t0:g}, 1], [{NSTEP * DT:g}, 1]]
trace = [  # x (m), y (m)
{trace},
]

{surface}{flex}
[maps]
erosion = true
'''


def surface_tables(rel, kf):
    """stream power, hillslope, bedrock units and provenance (none for
    the run without surface processes)"""
    if kf is None:
        return ''
    k = erodibility(KF[kf])
    units = '\n'.join(
        f'[[bedrock_unit]]  # {a}\nbase = "{rel}/maps/unit_{a}.grid"\n'
        f'erodibility = 1\nfractions = [0.2, 0.4, 0.4]\n'
        for a, _, _ in AREAS)
    names = ', '.join(f'"{a}"' for a, _, _ in AREAS)
    return f'''[stream_power]  # FastScape-like river incision, m = {M}, n = 1
erodibility = {k:.4g}  # m/ka per (m3/s)^m = Kf {KF[kf]:g} m^0.2/yr at {RUNOFF} m/a runoff
m = {M}
n = 1
runoff = {RUNOFF}  # m/a
transport = 1e+10  # rivers carry what they cut, as in FastScape (1e8 capped the erosion and hid Kf, see NOTE.md)
sediment_erodibility = 1
plume_length = 4000  # m

[hillslope]
diffusivity = {DIFFUSIVITY:g}  # m2/ka = 1e-2 m2/yr

{units}
[provenance]  # the rock of each area is a named source
basement = "basement"
bedrock_unit = [{names}]
'''


def build(out=HERE, rel=REL):
    os.makedirs(os.path.join(out, 'maps'), exist_ok=True)
    os.makedirs(os.path.join(out, 'curves'), exist_ok=True)
    write_grid(os.path.join(out, 'maps', 'initial.grid'), 'BATHYMETRY',
               initial_surface())
    for a, lo, hi in AREAS:
        write_grid(os.path.join(out, 'maps', f'unit_{a}.grid'), 'SURFACE',
                   unit_base(lo, hi))
    with open(os.path.join(out, 'curves', 'disp_level.toml'), 'w') as f:
        f.write('# dispersion multiplier vs height above the lake (m): '
                'lake floor only, rivers and creep shape the land\n'
                'curve = [\n  [-3000, 1],\n  [-5, 1],\n  [0, 0.5],\n'
                '  [5, 0.01],\n  [8000, 0.01],\n]\n')
    for name in SCENARIOS:
        d = os.path.join(out, name)
        os.makedirs(os.path.join(d, 'output'), exist_ok=True)
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(rel, name))
    print(f'built {len(SCENARIOS)} runs in {out}')


if __name__ == '__main__':
    build(*(sys.argv[1:3]))
