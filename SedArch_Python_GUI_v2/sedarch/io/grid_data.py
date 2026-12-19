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
"""Rank and conversion of raw grid-file values.

Types of values:
  Vec       1-D float32 array
  Grid      2-D float32 array (n_rows = nx, n_cols = ny), value (ix, iy)
  Volume    3-D float32 array (nx, ny, nz)
  GridData  list of Volume
  Curve     1-D complex64 array
  CurveList list of Curve
  TableList list of Grid
"""

from __future__ import annotations

import sys

import numpy as np
from ..numerics import FILE_COMPLEX, FILE_FLOAT



def empty_vec():
    return np.zeros(0, FILE_FLOAT)


def empty_grid():
    return np.zeros((0, 0), FILE_FLOAT)


def empty_volume():
    return np.zeros((0, 0, 0), FILE_FLOAT)


def empty_curve():
    return np.zeros(0, FILE_COMPLEX)


def resize(a: np.ndarray, shape) -> np.ndarray:
    """Resized copy: keep the elements that fit, new elements are 0"""
    shape = tuple(int(s) for s in shape)
    if a.shape == shape:
        return a
    out = np.zeros(shape, a.dtype)
    if a.ndim == len(shape) and a.size and out.size:
        sl = tuple(slice(0, min(s, t)) for s, t in zip(a.shape, shape))
        out[sl] = a[sl]
    return out


def set_size(a: np.ndarray, shape) -> np.ndarray:
    """New size: the same number of elements keeps the memory (the
    values in column-major order), otherwise new (here: zero) values"""
    shape = tuple(int(s) for s in shape)
    if a.shape == shape:
        return a
    if a.size == int(np.prod(shape)):
        return a.reshape(-1, order='F').reshape(shape, order='F').copy()
    return np.zeros(shape, a.dtype)


def rank_used_data(mod):
    """(rank, nx, ny, nz, nw) of a GridData"""
    nw = len(mod)
    nx = ny = nz = 0
    if nw > 0:
        nx, ny, nz = mod[0].shape
    if nx * ny * nz * nw <= 0:
        return 0, nx, ny, nz, nw
    if nw > 1:
        r = 4
    elif nz > 1:
        r = 3
    elif ny > 1:
        r = 2
    elif nx > 1:
        r = 1
    else:
        r = 0
    return r, nx, ny, nz, nw


def convert_value(mod):
    if not mod:
        return None
    if rank_used_data(mod)[0] > 0:
        return None
    return FILE_FLOAT(mod[0][0, 0, 0])


def convert_vec(mod):
    if not mod:
        return None
    r, nx, ny, nz, nw = rank_used_data(mod)
    if r <= 1:
        return mod[0][:, 0, 0].copy()
    return None


def convert_grid(mod):
    if not mod:
        return None
    r, nx, ny, nz, nw = rank_used_data(mod)
    if r <= 2:
        return mod[0][:, :, 0].copy()
    if nz == 1 and ny == 1:
        lay = np.zeros((nx, nw), FILE_FLOAT)
        for i in range(nw):
            lay[:, i] = mod[i][:, 0, 0]
        return lay
    return None


def convert_volume(mod):
    if not mod:
        return None
    r, nx, ny, nz, nw = rank_used_data(mod)
    if r <= 3:
        return mod[0].copy()
    if nz == 1:
        vol = np.zeros((nx, ny, nw), FILE_FLOAT)
        for i in range(nw):
            vol[:, :, i] = mod[i][:, :, 0]
        return vol
    return None


def convert_curve(mod):
    if not mod:
        return None
    r, nx, ny, nz, nw = rank_used_data(mod)
    if r > 2 or nx != 2:
        return None
    s = mod[0][:, :, 0]
    cur = np.zeros(ny, FILE_COMPLEX)
    cur.real = s[0, :]
    cur.imag = s[1, :]
    return cur


def convert_curve_list(mod):
    if not mod:
        return None
    r, nx, ny, nz, nw = rank_used_data(mod)
    if r != 2 or nx != 2:
        return None
    out = []
    for _ in range(nz):
        s = mod[0][:, :, 0]
        cur = np.zeros(ny, FILE_COMPLEX)
        cur.real = s[0, :]
        cur.imag = s[1, :]
        out.append(cur)
    return out


def convert_table_list(mod):
    if not mod:
        return None
    r, nx, ny, nz, nw = rank_used_data(mod)
    if r > 3:
        return None
    if nx < 3:
        return None  # Tables must have 3 or more columns
    return [mod[0][:, :, iz].copy() for iz in range(nz)]


def append_data(mod, modtoapp) -> bool:
    if not modtoapp:
        return True
    if not mod:
        mod.extend(modtoapp)
        return True
    if mod[0].size != modtoapp[0].size:
        print('ERROR: Attempting to append unequal models', file=sys.stderr)
        print('       Probably repeated parameter with different dimensions',
              file=sys.stderr)
        return False
    mod.extend(modtoapp)
    return True
