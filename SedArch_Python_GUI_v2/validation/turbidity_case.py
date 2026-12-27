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
"""A small run with turbidity currents for the benchmarks: a canyon on a slope
from 48 m of water, 160 x 100 cells of 100 m, 200 events. All its values are
ASSUMED; it stands for no real place."""

from __future__ import annotations

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

TEXT = '''title = "Turbidity currents from a canyon"
output = "result.gridb"

[grid]
cellside = 100  # m

[bathymetry]
file = "{maps}/slope.grid"

[sediments]
diameters = [2, 0.25, 0.02]  # mm
base_fractions = [0, 0.3, 0.7]

[time]
start = 0
step_duration = 2  # ka
step_count = 50  # 100 ka in all
sealevel = 0  # m
sealevel_curve = [[0, 0]]  # constant

[[dispersion]]
factor = 0.02  # m2/ka
level_curve = [
  [-200, 0.5],
  [-60, 1],
  [-30, 2],
  [-15, 4],
  [-5, 8],
  [0, 10],
  [5, 2],
  [20, 1],
  [100, 1.5],
  [400, 3],
]

[[channel]]  # turbidity currents
factor = 1
event_period = 0.5  # ka
event_duration = 86400  # s
source_width = 300  # m
source_thickness = 10  # m
sources = [
  [4000, 5000, 3000, 0, 6, 3],
]
'''


def canyon_run(folder):
    """The run file as text; its map is written to folder"""
    sys.path.insert(0, os.path.join(ROOT, 'examples'))
    try:
        import make_examples as M
    finally:
        sys.path.pop(0)
    z = M._slope(13) + M.valley(5.0, 30, 0.4, 2.0, 7.2, 1.0)
    M.write_grid(os.path.join(folder, 'slope.grid'), 'BATHYMETRY', z)
    return TEXT.replace('{maps}', folder)
