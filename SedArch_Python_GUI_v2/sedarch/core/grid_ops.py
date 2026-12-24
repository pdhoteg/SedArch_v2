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
"""Grid and curve utilities.

Grids are arrays of engine floats (numerics.REAL) indexed (ix, iy); curves
are complex arrays of (x + iy) points.
"""

from __future__ import annotations

import math

import numpy as np
from ..numerics import REAL

_ONE = REAL(1.0)
_ZERO = REAL(0.0)


# Curves

def interpolate_value(curve, xpos, default=0.0):
    """Linear interpolation of a curve sorted by x; the end values outside
    it; default if the curve is empty"""
    if curve is None or len(curve) == 0:
        return REAL(default)
    xs = curve.real.astype(REAL)
    ys = curve.imag.astype(REAL)
    x = REAL(xpos)
    n = len(xs)
    i = 0
    while i < n:
        if xs[i] > x:
            break
        i += 1
    if i == 0:
        return ys[0]
    if i == n:
        return ys[-1]
    return ys[i - 1] + (ys[i] - ys[i - 1]) / (xs[i] - xs[i - 1]) * \
        (x - xs[i - 1])


# Grids

def interpolate_grid(matrix, xpos, ypos, default=0.0, isangle=False):
    """Bilinear interpolation, position clamped to the grid"""
    nx, ny = matrix.shape
    if nx <= 0 or ny <= 0:
        return REAL(default)
    xpos = REAL(xpos)
    ypos = REAL(ypos)
    if xpos < 0:
        xpos = _ZERO
    elif xpos > REAL(nx - 1):
        xpos = REAL(nx - 1)
    if ypos < 0:
        ypos = _ZERO
    elif ypos > REAL(ny - 1):
        ypos = REAL(ny - 1)
    ix = min(int(math.floor(xpos)), nx - 1)
    xr = xpos - REAL(ix)
    iy = min(int(math.floor(ypos)), ny - 1)
    yr = ypos - REAL(iy)
    val = matrix[ix, iy] * (_ONE - xr) * (_ONE - yr)
    if ix < nx - 1:
        val = val + matrix[ix + 1, iy] * xr * (_ONE - yr)
    if iy < ny - 1:
        val = val + matrix[ix, iy + 1] * (_ONE - xr) * yr
    if ix < nx - 1 and iy < ny - 1:
        val = val + matrix[ix + 1, iy + 1] * xr * yr
    return val


def get_adjacent4(matrix, icol, irow):
    """Neighbours left, bottom, right, top (the node itself at the edges)"""
    nx, ny = matrix.shape
    c = matrix[icol, irow]
    return [matrix[icol - 1, irow] if icol > 0 else c,
            matrix[icol, irow - 1] if irow > 0 else c,
            matrix[icol + 1, irow] if icol < nx - 1 else c,
            matrix[icol, irow + 1] if irow < ny - 1 else c]


def neighbour_differences(matrix, icol, irow):
    """Neighbour - centre, left, bottom, right, top (0 at the edges)"""
    nx, ny = matrix.shape
    c = matrix[icol, irow]
    return [_ZERO if icol == 0 else matrix[icol - 1, irow] - c,
            _ZERO if irow == 0 else matrix[icol, irow - 1] - c,
            _ZERO if icol == nx - 1 else matrix[icol + 1, irow] - c,
            _ZERO if irow == ny - 1 else matrix[icol, irow + 1] - c]


def count_in_out_flows(matrix, icol, irow):
    """(inflows, outflows) of a node; equal levels not counted"""
    numin = numou = 0
    for d in neighbour_differences(matrix, icol, irow):
        if d < 0:
            numou += 1
        elif d > 0:
            numin += 1
    return numin, numou


def get_adjacent8(matrix, icol, irow):
    """left, bottom, right, top, lowleft, lowright, upright, upleft"""
    nx, ny = matrix.shape
    f = get_adjacent4(matrix, icol, irow)
    c = matrix[icol, irow]
    f.append(c if irow == 0 or icol == 0 else matrix[icol - 1, irow - 1])
    f.append(c if irow == 0 or icol == nx - 1 else matrix[icol + 1, irow - 1])
    f.append(c if irow == ny - 1 or icol == nx - 1
             else matrix[icol + 1, irow + 1])
    f.append(c if irow == ny - 1 or icol == 0 else matrix[icol - 1, irow + 1])
    return f


def get_adjacent_nodes4(node):
    """Adjacent nodes counterclockwise from W (no bounds checking)"""
    ix, iy = node
    return [(ix - 1, iy), (ix, iy - 1), (ix + 1, iy), (ix, iy + 1)]


def get_cell_corners4(matrix, x, y):
    """Corners counterclockwise from SW and residual position (dx, dy)"""
    numcols, numrows = matrix.shape
    x = REAL(x)
    y = REAL(y)
    icell = int(math.floor(x))
    jcell = int(math.floor(y))
    dx = x - REAL(icell)
    dy = y - REAL(jcell)
    if icell < 0:
        icell = 0
        dx = _ZERO
    elif icell > numcols - 2:
        icell = numcols - 2
        dx = _ONE
    if jcell < 0:
        jcell = 0
        dy = _ZERO
    elif jcell > numrows - 2:
        jcell = numrows - 2
        dy = _ONE
    return ([matrix[icell, jcell], matrix[icell + 1, jcell],
             matrix[icell + 1, jcell + 1], matrix[icell, jcell + 1]], dx, dy)


def value_in_cell(matrix, x, y):
    z, dx, dy = get_cell_corners4(matrix, x, y)
    return (z[0] * (_ONE - dx) + z[1] * dx) * (_ONE - dy) + \
        (z[3] * (_ONE - dx) + z[2] * dx) * dy


def slope_in_cell(matrix, x, y):
    z, dx, dy = get_cell_corners4(matrix, x, y)
    sx = (z[0] - z[1]) * (_ONE - dy) + (z[3] - z[2]) * dy
    sy = (z[0] - z[3]) * (_ONE - dx) + (z[1] - z[2]) * dx
    return sx, sy


def slope_in_cell_center(matrix, icell, jcell):
    return slope_in_cell(matrix, REAL(icell) + REAL(0.5), REAL(jcell) + REAL(0.5))


def limit_bottom(matrix, base, frac=0.0):
    base = REAL(base)
    frac = REAL(frac)
    np.maximum(matrix, base - (base - matrix) * frac, out=matrix)


def slopes(matrix):
    """(sx, sy): negative gradient without dividing by the cell side; last
    column of sx and last row of sy are 0"""
    nx, ny = matrix.shape
    sx = np.zeros_like(matrix)
    sy = np.zeros_like(matrix)
    sx[:nx - 1, :] = matrix[:nx - 1, :] - matrix[1:, :]
    sy[:, :ny - 1] = matrix[:, :ny - 1] - matrix[:, 1:]
    return sx, sy


def smooth5(a):
    """Five-point smoothing, (w + e + s + n + 4 c) / 8, edge values
    repeated beyond the edges"""
    a = np.asarray(a)
    nx, ny = a.shape
    ix = np.arange(nx)
    iy = np.arange(ny)
    w = a[np.maximum(ix - 1, 0), :]
    e = a[np.minimum(ix + 1, nx - 1), :]
    s = a[:, np.maximum(iy - 1, 0)]
    n = a[:, np.minimum(iy + 1, ny - 1)]
    return ((w + e + s + n + a.dtype.type(4.0) * a) /
            a.dtype.type(8.0)).astype(a.dtype)
