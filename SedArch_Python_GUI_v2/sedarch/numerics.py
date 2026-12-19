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

The engine computes in double precision (64-bit floats; points and curves
complex128, x + iy) and uses numpy's vectorised functions. Result and grid
files store 32-bit floats (FILE_FLOAT), so values are rounded when written.

Single precision: with the environment variable SEDARCH_PRECISION=32 (set
before sedarch is imported) every grid, column and curve is float32 instead,
and sin, exp, ... are computed one element at a time in double precision by
the math module and rounded to float32. In that mode a run gives the same
result bit for bit on every machine, with or without the numba kernels,
and the samples in output/ are reproduced exactly (validation/compare.py).
"""

from __future__ import annotations

import math
import os

import numpy as np

PRECISION = 32 if os.environ.get('SEDARCH_PRECISION', '').strip() == '32' \
    else 64
SINGLE = PRECISION == 32

REAL = np.float32 if SINGLE else np.float64
COMPLEX = np.complex64 if SINGLE else np.complex128

# Values as stored in result and grid files
FILE_FLOAT = np.float32
FILE_COMPLEX = np.complex64

# Largest float32: "no value yet" for minima and maxima. It can be written
# to a result file in both precisions.
HUGE = REAL(3.4028234663852886e38)


def _per_element(fn, nargs=1):
    vf = np.frompyfunc(fn, nargs, 1)

    def apply(*args):
        return np.asarray(vf(*(np.asarray(a, np.float64) for a in args)),
                          np.float64)
    apply.__doc__ = f'math.{fn.__name__} of every element (float64 array)'
    return apply


if SINGLE:
    sin = _per_element(math.sin)
    cos = _per_element(math.cos)
    exp = _per_element(math.exp)
    tanh = _per_element(math.tanh)
    atan2 = _per_element(math.atan2, 2)
else:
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
