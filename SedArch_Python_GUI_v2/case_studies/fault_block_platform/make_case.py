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
"""Build the fault-block carbonate platform case (horst and half-graben).

    python case_studies/fault_block_platform/make_case.py

Reference: Masiero I., Kozlowski E., Antonatos G., Xi H., Burgess P.
(2020). Numerical stratigraphic forward models as conceptual knowledge
repositories and experimental tools: an example using a new enhanced
version of CarboCAT. Computers & Geosciences 138, 104453.
doi:10.1016/j.cageo.2020.104453

The paper runs a carbonate platform on an isolated horst (run 1) and on a
half-graben (run 2), each with low and high sediment transport (runs 1b,
2b), and compares them with the conceptual models of Dorobek (2011),
Cross and Bosence (2008) and Leeder and Gawthorpe (1987).

From the paper (Tables 1-4, Fig. 7): 3 My; 200 m cells over 16 x 16.2 km;
regional subsidence 180 m/My; fault slip 0.4 mm/y (horst) and 0.6 mm/y
(half-graben), final fault lengths 20 and 25 km, footwall uplift 10 % of
the hanging-wall subsidence (0.1 and 0.15 km against 1 and 1.5 km); an
early-extension starting surface 20-70 m deep; a 120 m eustatic cycle,
slow fall and fast rise; siliciclastic pulses of up to 2.3e7 m3 in the
lowstands of the half-graben runs, entering on one side; factories reef
(4500 m/My, wave energy above 4e4 J/m2, 0.5 mm), platform interior 1 and
2 (2500 m/My, below 4e4 J/m2, 0.1 and 0.05 mm) and pelagic (80 m/My, no
wave energy); wind 18 m/s, waves of 8 s, wave base 80 m; the acoustic
properties of each facies (Table 4) and a 30 Hz Ricker wavelet.

Built here (see NOTE.md): the period of the sea-level cycle (read from
Fig. 7c: about 222 kyr, 212 kyr of fall and 10 kyr of rise, -115 to +5 m),
the siliciclastic pulses (read from Fig. 7d), the depth window of the
factories (the tropical factory of SedArch; the paper's light curve is
not listed), the energy threshold (scaled to the wave energy of SedArch),
the sharing of a cell by the two interior factories (each half the rate:
CarboCAT gives a cell one facies at a time), and the two transport
regimes (dispersion and wave transport x 5 for the high-transport run).
x runs across the faults (west to east, the wind blows from the west),
y along them; t (ka) counts from the start of the run.
Paths in the run files are relative to the SedArch_Python_GUI_v1 folder.
"""

from __future__ import annotations

import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/fault_block_platform'   # from SedArch_Python_GUI_v1

CS = 200.0                                  # m (Table 1)
NX = 81                                     # 16 km across the faults
NY = 82                                     # 16.2 km along them
XK = np.arange(NX) * CS / 1000.0
YK = np.arange(NY) * CS / 1000.0
YC = YK[-1] / 2                             # fault centres
DT = 2.0                                    # ka (the paper: 1 ka)
NSTEP = 1500                                # 3 My
REGIONAL = 0.18                             # m/ka (180 m/My)
START_DEPTH = -25.0                         # m, early-extension surface

# sea level, Fig. 7c: (period, rise, low, high), first rise at t = 0
SL_PERIOD, SL_RISE, SL_LOW, SL_HIGH = 222.2, 10.0, -115.0, 5.0
# siliciclastic pulse of each cycle (1e7 m3 per ka of lowstand, Fig. 7d)
PULSES = [2.0, 2.3, 2.3, 1.4, 0.1, 1.2, 2.3, 1.4, 0.3, 1.2, 2.2, 2.3,
          0.7, 1.2]
LOWSTAND = -60.0                            # m: pulses below this level
ENTRY_X = [2.5, 5.5, 8.5, 11.5, 14.0]       # km, along the north edge

E_REEF = 4.0e4      # J/m2 in the paper; scaled to SedArch, see NOTE.md
E_SCALE = 1e-3      # SedArch energy per J/m2 of the paper: 4e4 -> 40, the
                    # energy reaching the windward crest edge (NOTE.md)

# faults: (name, x km, hanging wall 'west'/'east')
STRUCT = {
    'horst': dict(slip=0.4, length=20.0, throw0=45.0, hw_decay=4000,
                  fw_decay=2500,
                  faults=[('F1', 5.0, 'west'), ('F2', 11.0, 'east')]),
    'half_graben': dict(slip=0.6, length=25.0, throw0=35.0, hw_decay=5000,
                        fw_decay=3000,
                        faults=[('F1', 3.4, 'west'), ('F2', 15.2, 'west')]),
}
DIP = 60.0          # degrees: vertical throw = 0.87 slip (HW 1.0, 1.6 km)
FW_RATIO = 0.10     # footwall uplift / hanging-wall subsidence

# name: (structure, transport factor, siliciclastics, comment)
SCENARIOS = {
    'H1_horst': ('horst', 1.0, False, 'isolated horst, low transport '
                 '(run 1)'),
    'HG2_half_graben': ('half_graben', 1.0, True, 'half-graben, low '
                        'transport (run 2)'),
    'HG2b_high_transport': ('half_graben', 5.0, True, 'half-graben, high '
                            'transport (run 2b)'),
}
DISPERSION = 0.05    # m2/ka, low-transport runs
WAVE_SED = 0.05      # wave transport, low-transport runs


def sealevel(t):
    if t < SL_RISE:
        return SL_LOW + (SL_HIGH - SL_LOW) * t / SL_RISE
    ph = (t - SL_RISE) % SL_PERIOD                 # 0 at the high
    if ph > SL_PERIOD - SL_RISE:                   # rise
        f = (ph - (SL_PERIOD - SL_RISE)) / SL_RISE
        return SL_LOW + (SL_HIGH - SL_LOW) * f
    return SL_HIGH - (SL_HIGH - SL_LOW) * ph / (SL_PERIOD - SL_RISE)


def sealevel_rows():
    rows, t = [(0.0, SL_LOW)], SL_RISE
    end = NSTEP * DT + SL_PERIOD
    while t <= end:
        rows += [(t, SL_HIGH), (t + SL_PERIOD - SL_RISE, SL_LOW)]
        t += SL_PERIOD
    return [(round(a, 3), b) for a, b in rows]


def cycle(t):
    return int((t - SL_RISE) // SL_PERIOD) + 1 if t >= SL_RISE else 0


def pulse_rows():
    """Siliciclastic supply (1e7 m3/ka) through time: the pulse of the
    cycle while the sea is below LOWSTAND, else 0."""
    rows = [(float(t), PULSES[cycle(t) % len(PULSES)]
             if sealevel(t) < LOWSTAND else 0.0)
            for t in np.arange(0, NSTEP * DT + 1, 1.0)]
    out = [rows[0]]
    for a, b in zip(rows[1:-1], rows[2:]):
        if a[1] != out[-1][1] or b[1] != a[1]:
            out.append(a)
    out.append(rows[-1])
    return out


def fault_trace(xk, hw, length):
    """South to north puts the hanging wall east (hw_side = 1)"""
    y0, y1 = (YC - length / 2) * 1000, (YC + length / 2) * 1000
    pts = [(xk * 1000, y0), (xk * 1000, y1)]
    return pts if hw == 'east' else pts[::-1]


def initial_surface(struct):
    """START_DEPTH plus an early throw of throw0 m on each fault (the same
    decay and taper as in the run)."""
    s = STRUCT[struct]
    z = np.full((NX, NY), START_DEPTH)
    taper = np.sqrt(np.clip(1 - (2 * (YK - YC) / s['length']) ** 2, 0, 1))
    for _, xf, hw in s['faults']:
        d = XK - xf
        side = d < 0 if hw == 'west' else d > 0
        dist = np.abs(d) * 1000
        hwm = np.where(side, -np.exp(-dist / s['hw_decay']), 0.0)
        fwm = np.where(~side, FW_RATIO * np.exp(-dist / s['fw_decay']), 0.0)
        z = z + s['throw0'] * (hwm + fwm)[:, None] * taper[None, :]
    return z


def entry_map():
    z = np.zeros((NX, NY))
    for xk in ENTRY_X:
        i = int(round(xk * 1000 / CS))
        z[i - 1:i + 2, NY - 3:NY] = 1.0
    return z


ENTRY_AREA = len(ENTRY_X) * 9 * CS * CS                 # m2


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


def write_interpretation(path):
    """F2 of the half-graben as an interpreted fault polygon (x, y, z)."""
    s = STRUCT['half_graben']
    _, xf, hw = s['faults'][1]
    (xa, ya), (xb, yb) = fault_trace(xf, hw, s['length'])
    with open(path, 'w') as f:
        f.write('Fault,X,Y,Z\n')
        for k in range(11):
            f.write(f'F2,{xa + (xb - xa) * k / 10:.1f},'
                    f'{ya + (yb - ya) * k / 10:.1f},0.00\n')


def energy_rows(reef):
    e = E_REEF * E_SCALE
    return [(0, 0), (0.9 * e, 0), (e, 1), (100 * e, 1)] if reef else \
        [(0, 1), (0.9 * e, 1), (e, 0), (100 * e, 0)]


def run_toml(name, rel):
    struct, tr, clastic, comment = SCENARIOS[name]
    s = STRUCT[struct]
    p = f'{rel}/{name}'
    c = f'{rel}/curves'
    faults = ''
    for fname, xf, hw in s['faults']:
        if struct == 'half_graben' and fname == 'F2':
            trace = (f'{{ file = "{rel}/interpretation/faults.csv", '
                     f'name = "F2" }}  # interpreted polygon')
        else:
            pts = fault_trace(xf, hw, s['length'])
            trace = '[\n' + ''.join(f'  [{a:.0f}, {b:.0f}],\n'
                                    for a, b in pts) + ']'
        faults += f"""
[[fault]]  # {fname}: hanging wall {hw}
factor = {s['slip']:g}  # m/ka of slip (Table 1)
type = "normal"
dip = {DIP:g}
hw_side = 1
hw_decay = {s['hw_decay']}  # m
fw_decay = {s['fw_decay']}
fw_ratio = {FW_RATIO:g}  # footwall uplift 10 % (Table 1)
taper = "elliptical"  # {s['length']:g} km long, centred on the grid
trace = {trace}
"""
    clastics = ''
    if clastic:
        clastics = f"""
[[growth]]  # siliciclastic pulses in the lowstands (Fig. 7d)
factor = {1e7 / ENTRY_AREA:.6g}  # m/ka for 1e7 m3/ka
sed_id = 5
level_curve = [[-10000, 1], [10000, 1]]
time_curve = {{ include = "{c}/clastic_pulses.toml" }}  # 1e7 m3/ka
map = "{rel}/maps/entry.grid"
"""
    wx = (1500, 4000, 13500) if struct == 'half_graben' else \
        (2500, 8000, 13500)
    return f"""# Fault-block carbonate platform: {comment}
# Masiero et al. 2020, Computers & Geosciences 138, 104453 (see NOTE.md)
# Run from the SedArch_Python_GUI_v1 folder:
#   python -m sedarch {p}/run.toml

title = "Fault-block carbonate platform: {comment}"
output = "{p}/output/result.gridb"
export = [  # after the run: reservoir grid and layer table
  "{p}/output/model.grdecl",
  "{p}/output/model.csv",
]

[grid]
cellside = {CS:g}  # m (Table 1)

[bathymetry]
file = "{rel}/maps/{struct}.grid"  # early extension (Fig. 7a-b)

[sediments]
# mm: 1 reef, 2 platform interior 1, 3 platform interior 2, 4 pelagic,
# 5 siliciclastic, 6 basement
diameters = [0.5, 0.1, 0.05, 0.01, 0.2, 1e7]
base_fractions = [0, 0, 0, 0, 0, 1]

[time]
start = 0  # ka
step_duration = {DT:g}  # ka (the paper: 1 ka)
step_count = {NSTEP}  # 3 My
sealevel = {SL_LOW:g}  # m
sealevel_curve = {{ include = "{c}/sealevel.toml" }}  # Fig. 7c

[structure]
order = "start"  # faults move before transport

[[tectonics]]  # regional subsidence, 180 m/My (Table 1)
factor = {-REGIONAL:g}  # m/ka
map = "{rel}/maps/ones.grid"
{faults}
[[wave]]  # wind 18 m/s from the west, 8 s waves (Table 3)
factor = 1
sed_factor = {WAVE_SED * tr:g}  # waves move sediment
sources = [[270, 1, 8]]  # azimuth (deg), height (m), period (s)

[[dispersion]]  # down-slope and cross-platform transport
factor = {DISPERSION * tr:g}  # m2/ka
level_curve = {{ include = "{c}/disp_level.toml" }}

[[growth]]  # reef: 4500 m/My where the waves are strong (Table 2)
factor = 4.5  # m/ka
sed_id = 1
factory = "tropical"  # light window
energy_curve = {{ include = "{c}/energy_reef.toml" }}

[[growth]]  # platform interior 1: 2500 m/My in quiet water
factor = 1.25  # m/ka: half, the cell is shared with interior 2
sed_id = 2
factory = "tropical"
energy_curve = {{ include = "{c}/energy_interior.toml" }}

[[growth]]  # platform interior 2
factor = 1.25  # m/ka
sed_id = 3
factory = "tropical"
energy_curve = {{ include = "{c}/energy_interior.toml" }}
{clastics}
[pelagic]  # pelagic factory, 80 m/My below the wave base (Table 2)
rate = 0.08  # m/ka
composition = [0, 0, 0, 1, 0, 0]
min_depth = 60  # m
full_depth = 80  # m: wave base

[slope_failure]  # gravity-flow deposits off the fault scarps
critical_angle = [35, 30, 25, 20, 30, 89]  # degrees, per sediment
runout_angle = 3  # degrees
fine_diameter = 0.06  # mm: finer grains run on as turbidity currents
turbidite_angle = 0.5  # degrees

[karst]  # exposure of the platform tops (hiatuses)
rate = 0.02  # m/ka above the sea
soluble = [1, 2, 3, 4]
cover = 0.5

[[facies]]
name = "reef"
sediments = [1]
fraction = [0.5, 1]
net = true

[[facies]]
name = "platform_interior_1"
sediments = [2]
fraction = [0.4, 1]
net = true

[[facies]]
name = "platform_interior_2"
sediments = [3]
fraction = [0.4, 1]

[[facies]]
name = "siliciclastic"
sediments = [5]
fraction = [0.5, 1]

[[facies]]
name = "pelagic"
sediments = [4]
fraction = [0.5, 1]

[[facies]]  # everything else: mixed and reworked
name = "mixed_reworked"

[sequence]
file = "{p}/output/sequence.csv"

[budget]
file = "{p}/output/budget.csv"

[checkpoint]
every = 500  # steps
keep = "last"

[synthetic]  # after the run: Table 4 and a 30 Hz Ricker wavelet
matrix_velocity = [4688, 5996, 6000, 6283, 3000, 5500]  # m/s
grain_density = [2530, 2740, 2780, 2800, 2400, 2900]  # kg/m3
porosity = [0.01, 0.01, 0.01, 0.01, 0.01, 0.01]  # Table 4 values are
decay_length = [5000, 5000, 5000, 5000, 5000, 5000]  # bulk: no pores
fluid_velocity = 1500
fluid_density = 1030
basement_velocity = 5500
basement_density = 2900
frequency = 30  # Hz
sample_interval = 1  # ms
well_step = 0.5  # m

[[seismic]]  # dip line across the faults (A-B of Fig. 9)
file = "dip_line.sgy"
y = {YC * 1000:.0f}

[[well]]
name = "W_west"
x = {wx[0]}
y = {YC * 1000:.0f}

[[well]]
name = "W_crest"
x = {wx[1]}
y = {YC * 1000:.0f}

[[well]]
name = "W_east"
x = {wx[2]}
y = {YC * 1000:.0f}
"""


def build(out=HERE, rel=REL):
    for d in ('maps', 'curves', 'interpretation'):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    for struct in STRUCT:
        write_grid(os.path.join(out, 'maps', f'{struct}.grid'), 'BATHYMETRY',
                   initial_surface(struct))
    write_grid(os.path.join(out, 'maps', 'ones.grid'), 'SUBSIDENCE',
               np.ones((NX, NY)))
    write_grid(os.path.join(out, 'maps', 'entry.grid'), 'ENTRY',
               entry_map())
    write_interpretation(os.path.join(out, 'interpretation', 'faults.csv'))
    write_curve(os.path.join(out, 'curves', 'sealevel.toml'),
                sealevel_rows(), 'sea level (ka, m), read from Fig. 7c')
    write_curve(os.path.join(out, 'curves', 'clastic_pulses.toml'),
                pulse_rows(), 'siliciclastic input (ka, 1e7 m3/ka), read '
                'from Fig. 7d, only below -60 m')
    write_curve(os.path.join(out, 'curves', 'energy_reef.toml'),
                energy_rows(True), 'reef growth vs wave energy')
    write_curve(os.path.join(out, 'curves', 'energy_interior.toml'),
                energy_rows(False), 'platform-interior growth vs wave energy')
    write_curve(os.path.join(out, 'curves', 'disp_level.toml'),
                [(-500, 0.3), (-80, 1), (-20, 2), (-5, 4), (0, 4), (5, 1),
                 (100, 1)], 'dispersion multiplier vs elevation (m)')
    for name in SCENARIOS:
        d = os.path.join(out, name)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, 'run.toml'), 'w') as f:
            f.write(run_toml(name, rel))


if __name__ == '__main__':
    build()
    print('built', HERE)
