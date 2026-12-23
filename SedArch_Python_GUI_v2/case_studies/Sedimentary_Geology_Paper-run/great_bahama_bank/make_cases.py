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
"""Write the run files and start surfaces of the Great Bahama Bank cases.

    python case_studies/Sedimentary_Geology_Paper-run/great_bahama_bank/make_cases.py

60 cases: subsidence 40, 60 or 80 m/My; margin factory 0, 3, 10, 20 or 30 m/ka; flat or rising
floor; flows 2 or 6.67 m thick; 10 ka steps. Nine of them again at 5 ka and one at 2.5 ka.
Distances are km from the west end of the strip; the modern bank edge is at 70."""
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPEATS = [('5', c) for c in ('s40_m3_rising_H2', 's40_m10_rising_H2', 's40_m30_flat_H2', 's60_m3_flat_H2', 's40_m10_flat_H6.67',
                              's60_m3_flat_H6.67', 's60_m3_rising_H6.67', 's60_m10_flat_H6.67', 's60_m10_rising_H6.67')]
REPEATS += [('2.5', 's60_m3_rising_H6.67')]
SEA_LEVEL_START = 2.7   # m, first value of sealevel.toml
RUN = '''# Great Bahama Bank, western margin, case @CASE@
# Run from the SedArch_Python_GUI_v2 folder:
#   python -m sedarch case_studies/Sedimentary_Geology_Paper-run/great_bahama_bank/cases/@CASE@/run.toml

title = "Great Bahama Bank western margin"
output = "case_studies/Sedimentary_Geology_Paper-run/great_bahama_bank/cases/@CASE@/output/result.gridb"
[grid]
cellside = 250
[bathymetry]
file = "case_studies/Sedimentary_Geology_Paper-run/great_bahama_bank/maps/start_@FLOOR@_@SUB@.grid"
[sediments]
diameters = [0.1, 0.1, 0.03]  # mm: bank sand-silt (Clino 80 % fine sand to silt), carried, periplatform ooze
base_fractions = [0, 0, 0]
[time]
start = 0
step_duration = @STEP@
step_count = @COUNT@
sealevel = 0
sealevel_curve = { include = "case_studies/Sedimentary_Geology_Paper-run/great_bahama_bank/sealevel.toml" }
[pelagic]  # slope sedimentation < 2 cm/ka outside highstands (IR ch.2 p.13)
rate = 0.02
composition = [0, 0, 1]
min_depth = 0
full_depth = 50
[slope_failure]
critical_angle = [20, 20, 20]  # fine carbonate 20 (Kenter 1990); higher = cemented upper slope, ASSUMED
[carbonatePlatform]
insolation = 2000
edges = ["mirror", "wrap"]
random_seed = 1
cross_platform_transport = true
gravity_flow_thickness = @FLOW@  # m; 2 and 6.67 bracket the 0.28 m mean bed of Site 1003 (Bernet et al. 2000)
gravity_deposit_porosity = 0.5
shed_excess = true  # Broecker and Takahashi 1966: the full bank sheds what it makes
current_azimuth = 270  # to the west: leeward off-bank flow (easterly trades)
current_depth_limit = 60
flow_stress = 2.6  # Pa, ASSUMED (no measured bank-top stress)
flow_stress_depth = 1000
[[carbonatePlatform.factory]]
name = "bank"
sediment = 1
transported_sediment = 2
max_rate = 0.37  # m/ka: 50 mg/cm2/yr aragonite (Broecker and Takahashi 1966) at 50 % porosity
extinction = 0.05
saturation = 60
cellular = false
profile = "table"
depth_table = [[0, 1], [10, 1], [10.1, 0]]  # bank top only
transport_fraction = 0.35  # export 40-80 % of what stays (Wilber et al. 1990): 0.29-0.44
grain_size = 0.0001
repose_angle = 30
@MARGIN@[[tectonics]]
factor = @RATE@  # m/ka: @SUB@ m/My, ASSUMED
'''
MARGIN = '''[[carbonatePlatform.factory]]
name = "margin"  # reef and skeletal sand of the margin and upper slope (Clino: skeletal + peloidal sand)
sediment = 1
transported_sediment = 2
max_rate = @MARGINRATE@  # m/ka, ASSUMED (no measured rate for this margin)
extinction = 0.05
saturation = 60
cellular = false
profile = "table"
depth_table = [[0, 0], [10, 0], [10.1, 1], [20, 1], [60, 0.3], [100, 0], [101, 0]]  # ASSUMED shape
transport_fraction = 0.35
grain_size = 0.00025
repose_angle = 30
'''

def start_surface(subsidence, floor):
    # sequence boundary I at Sites 1006, 1007, 1003 and 1005 (m below present sea level), subsidence since 10.7 Ma removed
    x = np.arange(640) * 0.25
    xs = 70.0 - np.array([20.0, 12.06, 4.30, 1.15]); zs = -(np.array([1228, 1138, 1006, 901]) - subsidence * 10.7)
    edge, foot = 97.0, 95.0              # margin at 10.7 Ma, 27 km behind the modern edge; scarp 2 km wide (ASSUMED)
    z = np.interp(x, xs, zs); zf = zs[-1]
    if floor == 'rising':                # ASSUMED: rises from Site 1005 to half its depth at the foot of the scarp
        zf = zs[-1] / 2; m = (x > xs[-1]) & (x < foot)
        z[m] = zs[-1] + (zf - zs[-1]) * (x[m] - xs[-1]) / (foot - xs[-1])
    m = (x >= foot) & (x < edge); z[m] = zf * (edge - x[m]) / (edge - foot)
    z[x >= edge] = SEA_LEVEL_START     # bank top at the sea level of 10.7 Ma
    return z

def write_case(case, step='10'):
    s, m, floor, h = case.split('_'); s, m, h = s[1:], m[1:], h[1:]
    name = case if step == '10' else f'{step}ka_{case}'
    t = RUN.replace('@MARGIN@', '' if m == '0' else MARGIN.replace('@MARGINRATE@', m))
    for a, b in (('CASE', name), ('FLOOR', floor), ('SUB', s), ('STEP', step), ('COUNT', f'{10700 / float(step):.0f}'), ('FLOW', h), ('RATE', f'{-float(s) / 1000:g}')):
        t = t.replace(f'@{a}@', b)
    d = os.path.join(HERE, 'cases', name); os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'run.toml'), 'w') as f: f.write(t)

if __name__ == '__main__':
    os.makedirs(os.path.join(HERE, 'maps'), exist_ok=True)
    for s in (40, 60, 80):
        for floor in ('flat', 'rising'):
            line = ' '.join(f'{v:.2f}' for v in start_surface(s, floor))
            with open(os.path.join(HERE, 'maps', f'start_{floor}_{s}.grid'), 'w') as f:
                f.write('NX = 640\nNY = 4\nCELLSIDE = 250\nBATHYMETRY =\n' + (line + '\n') * 4)
            for m in (0, 3, 10, 20, 30):
                for h in ('2', '6.67'): write_case(f's{s}_m{m}_{floor}_H{h}')
    for step, case in REPEATS: write_case(case, step)
