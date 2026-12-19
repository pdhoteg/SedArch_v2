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
"""Vertical tectonics."""

from __future__ import annotations

from ..core.grid_ops import add_multiply, interpolate_value
from ..numerics import REAL


def update_tectonics(tectonics, timebeg, timeend, groups):
    """Add the uplift of this step of the tectonics groups
    (config.TectonicsGroup) to tectonics (in place)"""
    timebeg = REAL(timebeg)
    timeend = REAL(timeend)
    time = (timebeg + timeend) / REAL(2.0)
    timeinc = timeend - timebeg
    for g in groups:
        factor = REAL(g.factor) * timeinc * \
            interpolate_value(g.time_curve, time, 1.0)
        if factor == 0:
            continue
        if g.map is not None:
            add_multiply(tectonics, g.map, factor)
        else:
            tectonics += factor
