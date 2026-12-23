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
"""Curves: tables of points (x, y) read by linear interpolation.

A curve gives a factor or a level against time, elevation, wave energy and
so on. Between two points y is linear in x; before the first point and after
the last one it keeps their y. Where points share the same x the curve
jumps, and at that x it has the y of the last of them. The same call serves
one position and a whole map:

    sea = sealevel_curve(time)            # one number
    factor = level_curve(top - sea, 1)    # a map; 1 if the curve is empty

The points are checked once, when the curve is made. Evaluation is in double
precision; the result has the precision of the run (numerics.REAL).
"""

from __future__ import annotations

import numpy as np

from ..numerics import COMPLEX, REAL


class CurveError(ValueError):
    """Points that do not make a curve"""


class Curve:
    """Points with x never decreasing; Curve() has no points"""

    def __init__(self, x=(), y=()):
        # Rounded to the precision of the run first, as the positions are
        # that the curve is read at, so that a jump is met at its own x
        self.x = np.array(x, REAL).astype(np.float64)
        self.y = np.array(y, REAL).astype(np.float64)
        if self.x.ndim != 1 or self.x.shape != self.y.shape:
            raise CurveError('a curve needs one y for each x')
        for name, v in (('x', self.x), ('y', self.y)):
            bad = np.flatnonzero(~np.isfinite(v))
            if bad.size:
                raise CurveError(f'{name} of point {bad[0] + 1} is not a '
                                 'finite number')
        back = np.flatnonzero(np.diff(self.x) < 0)
        if back.size:
            i = back[0]
            raise CurveError(
                f'x must not decrease: point {i + 2} (x = {self.x[i + 1]:g}) '
                f'comes after x = {self.x[i]:g}')

    @classmethod
    def from_points(cls, points) -> Curve:
        """The curve of (x, y) pairs"""
        points = list(points)
        return cls([p[0] for p in points], [p[1] for p in points])

    def __len__(self):
        return len(self.x)

    def __repr__(self):
        return f'Curve({self.x.tolist()}, {self.y.tolist()})'

    def evaluate(self, at, empty=0.0):
        """y at the position or positions at, in double precision and the
        shape of at; empty where the curve has no points. A position that
        is not a number gives not a number."""
        at = np.asarray(at, np.float64)
        n = len(self.x)
        if n == 0:
            return np.full(at.shape, empty, np.float64)
        # Points at or before each position: the last of them starts the
        # segment, so equal x give the later point
        before = np.searchsorted(self.x, at, side='right')
        left = np.maximum(before - 1, 0)
        right = np.minimum(before, n - 1)
        x0, y0 = self.x[left], self.y[left]
        run = self.x[right] - x0
        # Beyond the ends left and right are the same point
        offset = np.clip(at, self.x[0], self.x[-1]) - x0
        return y0 + offset * (self.y[right] - y0) / np.where(run > 0, run, 1)

    def __call__(self, at, empty=0.0):
        """evaluate() in the precision of the run"""
        y = self.evaluate(at, empty).astype(REAL)
        return y if y.ndim else y[()]

    def largest(self, empty=0.0):
        """The largest y (empty without points)"""
        return REAL(self.y.max() if len(self.y) else empty)

    @property
    def points(self) -> np.ndarray:
        """The points as a complex array x + iy, for the process modules
        that still take curves in that form"""
        out = np.empty(len(self.x), COMPLEX)
        out.real = self.x
        out.imag = self.y
        return out
