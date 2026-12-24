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
"""Number types and elementary functions of the engine.

The engine computes in double precision (64-bit floats; points
complex128, x + iy) and uses numpy's vectorised functions. Result and grid
files store 32-bit floats (FILE_FLOAT), so values are rounded when written.
"""

from __future__ import annotations

import math

import numpy as np

REAL = np.float64
COMPLEX = np.complex128

# Values as stored in result and grid files
FILE_FLOAT = np.float32
FILE_COMPLEX = np.complex64

# Largest float32: "no value yet" for minima and maxima. It can be written
# to a result file.
HUGE = REAL(3.4028234663852886e38)


def _f64(fn):
    def apply(*args):
        return fn(*(np.asarray(a, np.float64) for a in args))
    apply.__doc__ = f'numpy.{fn.__name__} of every element (float64)'
    return apply


sin = _f64(np.sin)
cos = _f64(np.cos)
exp = _f64(np.exp)
tanh = _f64(np.tanh)
atan2 = _f64(np.arctan2)


def round_half_away(x):
    """x rounded to a whole number, halves away from zero"""
    x = float(x)
    r = math.floor(abs(x) + 0.5)
    return REAL(-r if x < 0 else r)


def floor_real(x):
    return REAL(math.floor(float(x)))


def ceil_real(x):
    return REAL(math.ceil(float(x)))
