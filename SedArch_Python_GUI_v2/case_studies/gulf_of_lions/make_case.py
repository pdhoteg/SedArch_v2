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
"""Build the Gulf of Lions Plio-Quaternary shelf case (seismic profile LRM18).

    python case_studies/gulf_of_lions/make_case.py

Reference: Leroux E., Rabineau M., Aslanian D., Granjeon D., Droz L. and
Gorini C. (2014). Stratigraphic simulations of the shelf of the Gulf of
Lions: testing subsidence rates and sea-level curves during the
Pliocene and Quaternary. Terra Nova 26, 230-238. doi:10.1111/ter.12091

The model is a dip strip along the profile: x is the distance from the
present coastline (km 0 of the paper's profile, shot point 300), 20 m per
shot point. The strip runs from km 0 (river entry, as in the reference
model) to km 100 and is 5 km wide. Model time t (ka) counts from the base of the
Pliocene: age (Ma) = 5.32 - t / 1000.

The Rhone supply enters at the river mouth (the landward end of the strip)
as in-situ growth of sand, silt and clay at the rates of the paper's Fig. 6,
and dispersion spreads it. Run a scenario with

    python -m sedarch case_studies/gulf_of_lions/<scenario>/run.toml

or every scenario with run_case.py. Paths in the run files are relative to
the SedArch_Python_GUI_v2 folder.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/gulf_of_lions'          # from SedArch_Python_GUI_v2

# ------------------------------------------------------------------ grid
CS = 500.0                                  # m
X0_KM = 0.0                                 # model x = 0 is km 0
X1_KM = 100.0
NX = int(round((X1_KM - X0_KM) * 1000 / CS)) + 1
NY = 11                                     # 5 km wide strip
XK = X0_KM + np.arange(NX) * CS / 1000.0    # km from the present coastline
AGE0 = 5320.0                               # ka, base of the Pliocene
DT = 10.0                                   # ka per step, as in the paper

# ------------------------------------------------- observations (Fig. 3)
# Messinian Erosional Surface, present depth (m) vs shot point, smoothed
# over the narrow Messinian canyons (they cross the profile obliquely and
# would be closed pits in a strip model).
MES_SP = [[300, 450], [400, 560], [600, 640], [800, 900], [1000, 1150],
          [1200, 1300], [1350, 1380], [1500, 1150], [1700, 1150],
          [1900, 1300], [2100, 1600], [2300, 1450], [2500, 1520],
          [2700, 1650], [3000, 1640], [3300, 1580], [3450, 1900],
          [3550, 2250], [3700, 2300]]
# Present sea floor (m) vs shot point
SEAFLOOR_SP = [[300, 55], [800, 75], [1500, 100], [2500, 115],
               [3000, 130], [3450, 175], [3510, 195], [3700, 260]]
# Offlap breaks: (name, shot point, present depth m, source)
# R = Rabineau (2001), D = Duvail et al. (2005)
OFFLAP = [('p1', 380, 240, 'R'), ('p2', 570, 320, 'R'), ('p3', 830, 440, 'R'),
          ('p4', 1000, 440, 'R'), ('', 1120, 420, 'R'), ('', 1390, 490, 'R'),
          ('p7', 1650, 500, 'R'), ('', 1810, 550, 'R'),
          ('', 2180, 615, 'R'), ('', 2320, 585, 'R'), ('p11', 2560, 615, 'R'),
          ('', 2830, 545, 'R'), ('', 2950, 520, 'R'), ('', 3030, 495, 'R'),
          ('q10', 3280, 415, 'R'), ('q5', 3430, 290, 'R'),
          ('seafloor', 3510, 195, 'R'),
          ('p3', 600, 370, 'D'), ('p4', 720, 370, 'D'), ('p5', 1190, 440, 'D'),
          ('p6', 1680, 490, 'D'), ('p7', 2250, 540, 'D')]


def sp_to_km(sp):
    return (np.asarray(sp, float) - 300.0) * 0.02


def table_km(rows):
    a = np.array(rows, float)
    return sp_to_km(a[:, 0]), a[:, 1]


# --------------------------------------------------------- subsidence
HINGE_KM = -13.0                    # rotation point, 13 km landward
REF_KM = 70.0                       # rate quoted at 70 km from the coast


def tilt_shape():
    """Subsidence per unit rate: 1 at 70 km, 0 at the hinge (uplift
    landward of it), linear (a rigid tilt)."""
    return (XK - HINGE_KM) / (REF_KM - HINGE_KM)


# Rate at 70 km (m/My) through time: rows (age from, age to, rate)
SUBSIDENCE = {
    'A':  [(5.32, 0.0, 250)],                                  # constant
    'B1': [(5.32, 2.6, 200), (2.6, 0.0, 300)],
    'B2': [(5.32, 2.6, 100), (2.6, 0.0, 400)],
    'B3': [(5.32, 2.6, 0), (2.6, 1.5, 300), (1.5, 0.0, 665)],
}


def total_subsidence(rows):
    return sum((a - b) * r for a, b, r in rows)           # m at 70 km


def time_curve(rows):
    """Tectonics time multiplier (rate / 250) vs model time (ka)"""
    pts = []
    for a, b, r in rows:
        t0, t1 = (5.32 - a) * 1000, (5.32 - b) * 1000
        pts += [[t0, r / 250.0], [t1 - 0.01, r / 250.0]]
    return pts


# -------------------------------------------------------- sea level
def age_rows(rows):
    """[(age Ma, level m)] -> [[model ka, level]] in time order"""
    out = [[round((5.32 - a) * 1000, 2), float(z)] for a, z in rows]
    return sorted(out)


# Third-order curve after Haq et al. (1987): schematic, highstands and
# lowstands at the ages marked in the paper's Fig. 5A, a falling second-
# order trend. Not a digitised copy of the published chart.
HAQ = [(5.32, 0), (4.50, 70), (3.70, -10), (3.30, 55), (2.95, -20),
       (2.70, 40), (2.25, -40), (1.85, 30), (1.50, -50), (1.20, 20),
       (0.30, -70), (0.0, 0)]


def orbital_curve(dt=2.0):
    """Glacio-eustatic curve of delta-18-O type (schematic): 41-ka cycles
    growing from +-10 m (warm Early Pliocene) to +-30-40 m after the onset
    of Northern Hemisphere glaciation (2.7-2.6 Ma), 100-ka saw-tooth cycles
    to -120 m after 0.9 Ma. Built from these periods and amplitudes, not
    from the LR04 stack itself."""
    ages = np.arange(5320.0, -dt / 2, -dt)            # ka
    z = np.zeros_like(ages)
    for i, a in enumerate(ages):
        if a > 900:
            amp = np.interp(a, [900, 2600, 2750, 3300, 5320],
                            [40, 30, 22, 10, 10])
            mean = np.interp(a, [900, 2600, 3000, 3300, 5320],
                             [-45, -30, -5, 10, 10])
            ph = 2 * np.pi * (a / 41.0)
            z[i] = mean + amp * (np.sin(ph) + 0.25 * np.sin(2 * np.pi *
                                                            a / 23.0))
        else:                                       # 100-ka saw-tooth
            d = (a - 20.0) % 100.0                  # ka older than a maximum
            if d <= 90:
                z[i] = -120.0 * (1 - d / 90.0)
            else:
                z[i] = -120.0 * (d - 90.0) / 10.0
    z[ages < 10] = 0.0                          # Holocene highstand
    return [[round(AGE0 - a, 2), round(float(v), 2)] for a, v in zip(ages, z)]


# ------------------------------------------------------------- supply
# Sediment flux (km3/My) into the 5 km strip by period (Ma).
# 'section': the Plio-Quaternary volume of the LRM18 section (km 0-68)
#   between the Messinian surface, the 3.7 Ma and 2.6 Ma horizons and the
#   sea floor (digitised from Fig. 3, H37 and H26 below), per 5 km of
#   strike and per My. Not decompacted.
# 'paper': the fluxes the reference model needed with the delta-18-O
#   curve (Leroux et al. 2014, Fig. 6). The reference model's width is not
#   given, so these are taken as the flux into the 5 km strip.
# The river water discharge (100 then 300 m3/s) is not used: the supply
# enters at the river mouth and is spread by dispersion.
SUPPLY = {
    'section': [(5.32, 3.7, 74), (3.7, 2.6, 53), (2.6, 0.0, 95)],
    'paper':   [(5.32, 4.5, 18), (4.5, 3.8, 28), (3.8, 0.0, 95)],
}
# Dated horizons (shot point, present depth m), Fig. 3: the 3.6-3.8 Ma
# clinoform through the offlap break p6 of Duvail (p7 of Rabineau) and the
# 2.6 Ma clinoform through p7 of Duvail; topsets followed landward, foresets
# down to the Messinian surface.
H37 = [[300, 180], [840, 330], [1677, 493], [1867, 716], [2064, 1016],
       [2239, 1112], [2282, 1166]]
H26 = [[300, 154], [840, 287], [1677, 470], [2245, 538], [2391, 844],
       [2479, 1016], [2600, 1200], [2800, 1400], [3100, 1500], [3350, 1560]]
FRACTIONS = [0.2, 0.4, 0.4]           # sand, silt, clay of the supply
# sand, silt, clay and the consolidated Messinian substrate (a coarse
# class that hardly moves: the substrate is rock, not loose sediment)
DIAMETERS = [0.25, 0.03, 0.004, 1e5]  # mm
SOURCE_KM = (X0_KM, X0_KM + 0.5)      # river mouth: first two node columns
SUPPLY_SCALE = 1.0                    # strip flux / paper flux

# ------------------------------------------------------------ processes
DISP_FACTOR = 150.0
# dispersion multiplier vs elevation above sea level (m): waves and storms
# sweep the shelf down to about 50-90 m (the topset), gravity moves sediment
# down the slope a hundred times more slowly (the foreset)
DISP_LEVEL = [[-3000, 0.004], [-400, 0.006], [-250, 0.012], [-170, 0.05],
              [-130, 0.2], [-90, 0.6], [-50, 1.0], [0, 1.0], [10, 1.0],
              [50, 0.5]]

SCENARIOS = {   # name: (subsidence, sea level, supply, note)
    'A_orbital': ('A', 'orbital', 'section',
                  'constant 250 m/My, orbital sea level'),
    'A_haq': ('A', 'haq', 'section', 'constant 250 m/My, Haq-type sea level'),
    'A_orbital_paperflux': ('A', 'orbital', 'paper',
                            'constant 250 m/My, orbital sea level, '
                            'reference-model fluxes'),
    'B1_orbital': ('B1', 'orbital', 'section',
                   '200 then 300 m/My from 2.6 Ma'),
    'B2_orbital': ('B2', 'orbital', 'section',
                   '100 then 400 m/My from 2.6 Ma'),
    'B3_orbital': ('B3', 'orbital', 'section',
                   'none, then 300 m/My from 2.6 Ma, 665 from 1.5 Ma'),
}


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


def decreasing_fit(z):
    """Least-squares fit of z by a sequence that never rises seaward
    (pool-adjacent-violators)."""
    vals, wts, lens = [], [], []
    for v in z:
        vals.append(float(v)); wts.append(1.0); lens.append(1)
        while len(vals) > 1 and vals[-2] < vals[-1]:
            w = wts[-2] + wts[-1]
            v2 = (vals[-2] * wts[-2] + vals[-1] * wts[-1]) / w
            n = lens[-2] + lens[-1]
            del vals[-1], wts[-1], lens[-1]
            vals[-1], wts[-1], lens[-1] = v2, w, n
    return np.repeat(vals, lens)


def initial_surface(sub_rows):
    """Messinian surface restored to 5.32 Ma: present depth minus the
    subsidence since then (no compaction, as in the reference model).
    The Messinian canyons cross the profile obliquely; in a strip they
    would be closed pits, so the restored profile is replaced by its best
    fit that deepens seaward everywhere."""
    xs, d = table_km(MES_SP)
    # beyond the profile: slope continues to the basin (schematic)
    xs = np.r_[xs, 80.0, 100.0]
    d = np.r_[d, 2700.0, 3600.0]
    mes = -np.interp(XK, xs, d)
    z = mes + total_subsidence(sub_rows) * np.clip(tilt_shape(), 0, None)
    z = decreasing_fit(z)
    rng = np.random.default_rng(7)
    return z[:, None] + rng.normal(0.0, 0.3, (NX, NY))


def build(out=HERE, rel=REL):
    os.makedirs(os.path.join(out, 'maps'), exist_ok=True)
    os.makedirs(os.path.join(out, 'curves'), exist_ok=True)
    write_grid(os.path.join(out, 'maps', 'tilt.grid'), 'TECTONICS',
               -tilt_shape()[:, None] * np.ones((1, NY)))
    write_curve(os.path.join(out, 'curves', 'sealevel_haq.toml'),
                age_rows(HAQ), 'sea level (model ka, m): third-order cycles '
                'after Haq et al. 1987, schematic')
    write_curve(os.path.join(out, 'curves', 'sealevel_orbital.toml'),
                orbital_curve(), 'sea level (model ka, m): orbital cycles of '
                'delta-18-O type, schematic')
    write_curve(os.path.join(out, 'curves', 'disp_level.toml'), DISP_LEVEL,
                'dispersion multiplier vs elevation above sea level (m)')
    write_grid(os.path.join(out, 'maps', 'source.grid'), 'GROWTH',
               source_map())
    for sup, rows in SUPPLY.items():
        write_curve(os.path.join(out, 'curves', f'supply_{sup}.toml'),
                    supply_curve(rows), 'sediment supply (km3/My) vs model '
                    f'time (ka): {sup} (see make_case.py)')
    for sub in SUBSIDENCE:
        write_grid(os.path.join(out, 'maps', f'mes_{sub}.grid'), 'BATHYMETRY',
                   initial_surface(SUBSIDENCE[sub]))
    for name, (sub, sea, sup, note) in SCENARIOS.items():
        write_scenario(out, rel, name, sub, sea, sup, note)


def source_map():
    m = ((XK >= SOURCE_KM[0] - 1e-6) & (XK <= SOURCE_KM[1] + 1e-6)).astype(float)
    return m[:, None] * np.ones((1, NY))


def supply_curve(rows):
    """Supply multiplier (km3/My) vs model time (ka), a step function"""
    pts = []
    for a, b, km3 in rows:
        t0, t1 = (5.32 - a) * 1000, (5.32 - b) * 1000
        pts += [[round(t0, 2), km3], [round(t1 - 0.01, 2), km3]]
    return pts


def write_scenario(out, rel, name, sub, sea, sup, note):
    d = os.path.join(out, name)
    os.makedirs(d, exist_ok=True)
    # growth (m/ka) at the source nodes for 1 km3/My
    nodes = source_map().sum()
    per_km3 = SUPPLY_SCALE * 1e9 / 1e3 / (nodes * CS * CS)
    n = int(round(AGE0 / DT))
    lines = [f'# Gulf of Lions shelf (profile LRM18): {note}',
             '# Leroux et al. 2014, Terra Nova 26, 230-238 (see NOTE.md)',
             '# Run from the SedArch_Python_GUI_v2 folder:',
             f'#   python -m sedarch {rel}/{name}/run.toml', '',
             f'title = "Gulf of Lions LRM18: {note}"',
             f'output = "{rel}/{name}/output/result.gridb"', '',
             '[grid]', f'cellside = {CS:g}  # m', '',
             '[bathymetry]', f'file = "{rel}/maps/mes_{sub}.grid"'
             '  # Messinian surface restored to 5.32 Ma', '',
             '[sediments]',
             f'diameters = [{", ".join(f"{v:g}" for v in DIAMETERS)}]'
             '  # mm: sand, silt, clay, substrate',
             'base_fractions = [0, 0, 0, 1]  # Messinian substrate', '',
             '[time]', 'start = 0  # ka after 5.32 Ma',
             f'step_duration = {DT:g}  # ka',
             f'step_count = {n}  # 5.32 Ma to present',
             'sealevel = 0  # m',
             f'sealevel_curve = {{ include = "{rel}/curves/sealevel_{sea}.toml" }}',
             '', '[[dispersion]]', f'factor = {DISP_FACTOR:g}  # m2/ka',
             f'level_curve = {{ include = "{rel}/curves/disp_level.toml" }}']
    for k, (frac, label) in enumerate(zip(FRACTIONS, ['sand', 'silt', 'clay'])):
        lines += ['', f'[[growth]]  # Rhone supply at the river mouth: {label}',
                  f'factor = {per_km3 * frac:.6g}  # m/ka for 1 km3/My',
                  f'sed_id = {k + 1}',
                  'level_curve = [[-10000, 1], [10000, 1]]  # at any depth',
                  f'time_curve = {{ include = "{rel}/curves/supply_{sup}.toml" }}',
                  f'map = "{rel}/maps/source.grid"']
    lines += ['', '[[tectonics]]',
              '# m/ka at 70 km from the coast x map (1 at 70 km, 0 at the hinge)',
              'factor = 0.25', f'map = "{rel}/maps/tilt.grid"']
    if sub != 'A':
        lines += ['time_curve = [  # rate / 250 m/My (model ka)',
                  fmt_rows(time_curve(SUBSIDENCE[sub])) + ',', ']']
    with open(os.path.join(d, 'run.toml'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    build()
    print('built', ', '.join(SCENARIOS))
