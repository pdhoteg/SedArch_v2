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
"""Compilation of the loop kernels.

`njit` compiles a function with numba when numba is installed; without it
the function runs as plain Python (slower, same results). Kernels written
for it keep every float in the engine's type: numerics.REAL(...) around
literals and integers, as numba turns int * float32 into float64.
"""

from __future__ import annotations

try:
    import numba as _numba
except ImportError:  # pragma: no cover
    _numba = None

HAVE_NUMBA = _numba is not None


def njit(fn):
    if _numba is None:
        return fn
    return _numba.njit(cache=True)(fn)
