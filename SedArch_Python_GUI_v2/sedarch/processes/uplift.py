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
"""Vertical uplift and subsidence ([[tectonics]], stage 6).

The movement of a group over a (sub-)step from t1 to t2 is the exact
integral of its time curve (STAGE6_SPECIFICATION eq. 5):

    dz = factor x map x integral from t1 to t2 of f(t) dt

f is piecewise linear between its points (flat beyond its ends, a jump
where two points share a time; 1 without points), so the integral is exact
piece by piece: the step is cut at the points of the curve inside it and
each piece is its length times the value at its middle. A pulse that starts
inside a step and sub-steps of [structure] give the same total as one step.
"""

from __future__ import annotations

import numpy as np

from ..numerics import REAL


def curve_integral(curve, t1, t2):
    """Exact integral of a time curve (1 without points) from t1 to t2"""
    t1, t2 = float(t1), float(t2)
    if t2 <= t1:
        return 0.0
    if not len(curve):
        return t2 - t1
    x = np.asarray(curve.x, np.float64)
    cuts = np.unique(np.concatenate(([t1, t2], x[(x > t1) & (x < t2)])))
    mid = 0.5 * (cuts[:-1] + cuts[1:])
    return float((np.diff(cuts) * curve.evaluate(mid)).sum())


def uplift(shape, t1, t2, groups):
    """Movement (m, double) of the surface over (t1, t2) from the groups"""
    dz = np.zeros(shape)
    for g in groups:
        f = float(g.factor) * curve_integral(g.time_curve, t1, t2)
        if f == 0:
            continue
        if g.map is not None and np.asarray(g.map).size:
            m = np.asarray(g.map, np.float64)
            dz += f * (m if m.ndim == 2 else m[:, :, 0])
        else:
            dz += f
    return dz


def add_uplift(tectonics, t1, t2, groups):
    """Add the movement over (t1, t2) to the tectonics map, in place"""
    if not groups:
        return
    dz = uplift(tectonics.shape, t1, t2, groups)
    tectonics[...] = (np.asarray(tectonics, np.float64) + dz).astype(REAL)


__all__ = ['curve_integral', 'uplift', 'add_uplift']
