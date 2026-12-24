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
"""Build the Ding et al. (2019) synthetic source-to-sink margin with
landformDynamics.

    python case_studies/ding2019_margin/make_case.py [data_folder] [cellside]

Reference: Ding X., Salles T., Flament N., Rey P. (2019). Quantitative
stratigraphic analysis in a source-to-sink numerical framework.
Geoscientific Model Development 12, 2571-2585, doi:10.5194/gmd-12-2571-2019.

The published forcing files (supplement of the paper) are read from
data_folder: the initial surface (x y z, 300 x 200 km at 500 m), the
sea-level curve (time in a, m) and the total subsidence map (m, one value
per node, applied at a steady rate over the 30 Myr). They are resampled to
the cell side of the run (default 1000 m). The surface does not change
along y; 0.5 m of random roughness (fixed seed) is added on land so that
the drainage is not a set of parallel straight rivers on the regular grid.

Settings (the paper's values in SedArch units): rain 2 m/a; incision
erodibility 2e-7 with exponents 0.5 and 1; floodplain deposition below a
slope of 0.001, a quarter of the load; lakes fill at most 50 m per step;
offshore spreading in 5 passes with share 0.4 passed on, spreading
diffusivity 10 m2/a; creep 0.01 m2/a on land, 0.05 m2/a under the sea.
"""

from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REL = 'case_studies/ding2019_margin'
DURATION = 30000.0  # ka
DT = 100.0          # ka per step
SUBSTEPS = 10


def write_grid(path, name, z, cs):
    nx, ny = z.shape
    with open(path, 'w') as f:
        f.write(f'NX = {nx}\nNY = {ny}\nCELLSIDE = {cs:g}\n{name} =\n')
        for iy in range(ny):
            f.write(' '.join(f'{v:.4f}' for v in z[:, iy]) + '\n')


def build(data, cs=1000.0, name='REF', extra=''):
    xyz = np.loadtxt(os.path.join(data, 'node.csv'))
    sub = np.loadtxt(os.path.join(data, 'thermsub.csv'))
    sl = np.loadtxt(os.path.join(data, 'sealevel.csv'))
    xs = np.unique(xyz[:, 0])
    ys = np.unique(xyz[:, 1])
    z0 = xyz[:, 2].reshape(len(ys), len(xs)).T      # (nx, ny)
    s0 = sub.reshape(len(ys), len(xs)).T
    step = int(round(cs / (xs[1] - xs[0])))
    z = z0[::step, ::step].copy()
    s = s0[::step, ::step].copy()
    rng = np.random.default_rng(2019)
    z += np.where(z > 0, rng.uniform(0.0, 0.5, z.shape), 0.0)
    os.makedirs(os.path.join(HERE, 'maps'), exist_ok=True)
    tag = f'{int(cs)}m'
    write_grid(os.path.join(HERE, 'maps', f'bathymetry_{tag}.grid'),
               'BATHYMETRY', z, cs)
    write_grid(os.path.join(HERE, 'maps', f'subsidence_{tag}.grid'),
               'SUBSIDENCE', s / DURATION, cs)   # m/ka
    curve = ',\n  '.join(f'[{t / 1000:g}, {v:.4f}]' for t, v in sl)
    os.makedirs(os.path.join(HERE, name, 'output'), exist_ok=True)
    nsteps = int(DURATION / DT)
    text = f'''# Ding et al. (2019) synthetic margin, landformDynamics ({name})
# Run from the SedArch_Python_GUI_v2 folder:
#   python -m sedarch {REL}/{name}/run.toml

title = "Ding 2019 source-to-sink margin ({name})"
output = "{REL}/{name}/output/result.gridb"

[grid]
cellside = {cs:g}  # m

[bathymetry]
file = "{REL}/maps/bathymetry_{tag}.grid"

[sediments]
diameters = [0.1]  # mm: one class, as in the reference model
base_fractions = [1]

[time]
start = 0
step_duration = {DT:g}  # ka
step_count = {nsteps}  # 30 Myr
sealevel = 0
sealevel_curve = [
  {curve}
]

[[tectonics]]  # thermal subsidence at a steady rate (total / 30 Myr)
factor = 1
map = "{REL}/maps/subsidence_{tag}.grid"

[landformDynamics]
edge = "closed"  # nothing leaves: a margin uniform along strike, no flank losses
rain = 2  # m/a
substeps = {SUBSTEPS}

[landformDynamics.rivers]
erodibility = 2e-7  # per a, discharge in m3/a
area_exponent = 0.5
slope_exponent = 1
floodplain_slope = 0.001
floodplain_share = 0.25
lake_fill_limit = 50  # m per step

[landformDynamics.offshore]
passes = 5
pass_share = 0.4
spreading_diffusivity = 10000  # m2/ka (10 m2/a)

[landformDynamics.creep]
land_diffusivity = 10  # m2/ka (0.01 m2/a)
seafloor_diffusivity = 50  # m2/ka (0.05 m2/a)

[budget]
file = "{REL}/{name}/output/budget.csv"

[sequence]
file = "{REL}/{name}/output/sequence.csv"
sections = [  # m: the dip sections CS1-CS5 of Ding et al. (2019)
  [0, 40000, 300000, 40000], [0, 70000, 300000, 70000],
  [0, 100000, 300000, 100000], [0, 130000, 300000, 130000],
  [0, 160000, 300000, 160000],
]
points = [[180000, 100000], [200000, 100000], [220000, 100000]]  # m: on CS3
section_file = "{REL}/{name}/output/sections.csv"
point_file = "{REL}/{name}/output/points.csv"
{extra}'''
    with open(os.path.join(HERE, name, 'run.toml'), 'w') as f:
        f.write(text)


if __name__ == '__main__':
    data = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'data')
    cs = float(sys.argv[2]) if len(sys.argv) > 2 else 1000.0
    build(data, cs)
