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
"""Writing grid (keyword = value) files, text (.grid) or binary (.gridb).

Numbers are written with the %g format (6 digits; 9 digits from 1e6 on); a
matrix uses one layout chosen from all its values, right-aligned cells,
zeros as "0"."""

from __future__ import annotations

import math
import sys

import numpy as np

from . import gridb
from .numbers import format_g
from ..numerics import FILE_FLOAT



def fmt_float(val) -> str:
    v = FILE_FLOAT(val)
    if abs(float(v)) >= 1.0e6 and math.isfinite(float(v)):
        return format_g(v, 9)
    return format_g(v)


def fmt_matrix(m: np.ndarray) -> str:
    """m as text, one row per line"""
    m = np.asarray(m, FILE_FLOAT)
    if m.size == 0:
        return '[matrix size: %dx%d]\n' % m.shape
    f = FILE_FLOAT
    v = m[np.isfinite(m)]
    big = (v >= f(100)) | (v <= f(-100))
    tiny = ((v > 0) & (v <= f(1e-4))) | ((v < 0) & (v >= f(-1e-4)))
    if (big | tiny).any():
        fmt, width = '%.4e', 13
    elif ((v >= f(10)) | (v <= f(-10))).any():
        fmt, width = '%.4f', 10
    else:
        fmt, width = '%.4f', 9
    out = []
    for row in m.tolist():
        for x in row:
            if x == 0:
                t = '0'
            elif x != x:
                t = 'nan'
            elif math.isinf(x):
                t = '-inf' if x < 0 else 'inf'
            else:
                t = fmt % x
            out.append(t.rjust(width))
        out.append('\n')
    return ''.join(out)


# Stream writers (return the text)

def text_float(keyword, val):
    return f'{keyword} = {fmt_float(val)}\n' if keyword else ''


def text_vec(keyword, vec):
    if not keyword:
        return ''
    return f'{keyword} = ' + ''.join(' ' + format_g(x) for x in
                                     np.asarray(vec, FILE_FLOAT)) + '\n'


def text_grid(keyword, lay):
    if not keyword:
        return ''
    return f'{keyword} =\n' + fmt_matrix(np.asarray(lay, FILE_FLOAT).T)


def text_volume(keyword, vol, ascolumn=False):
    s = f'{keyword} =\n' if keyword else ''
    vol = np.asarray(vol, FILE_FLOAT)
    if not ascolumn:
        s += ''.join(fmt_matrix(vol[:, :, iz].T) + '\n'
                     for iz in range(vol.shape[2]))
    else:
        s += ''.join(format_g(x) + '\n' for x in vol.ravel(order='F'))
    return s


def text_curve(keyword, cur):
    cur = np.asarray(cur, np.complex64)
    s = ''
    if keyword:
        s = f'{keyword} = '
        if cur.size > 1:
            s += '\n'
    s += ''.join(f'{format_g(c.real)} {format_g(c.imag)}\n' for c in cur)
    return s + '\n'


def text_string(keyword, st):
    s = f'{keyword} = ' if keyword else ''
    if st:
        s += f'"{st}"'
    return s + '\n'


def _append(filename, text):
    if not filename:
        sys.stdout.write(text)
        return True
    try:
        with open(filename, 'a', encoding='latin-1', newline='') as f:
            f.write(text)
        return True
    except OSError:
        return False


# File writers

def clear_file(filename) -> bool:
    if not filename:
        return False
    if gridb.is_gridb_path(filename):
        return gridb.gridb_clear(filename)
    try:
        open(filename, 'w').close()
        return True
    except OSError:
        return False


def write_float(filename, keyword, val):
    if gridb.is_gridb_path(filename):
        return gridb.write_number(filename, keyword, FILE_FLOAT(val))
    return _append(filename, text_float(keyword, val))


def write_vec(filename, keyword, vec):
    if gridb.is_gridb_path(filename):
        return gridb.write_vec(filename, keyword, vec)
    return _append(filename, text_vec(keyword, vec))


def write_grid(filename, keyword, lay):
    if gridb.is_gridb_path(filename):
        return gridb.write_grid(filename, keyword, lay)
    return _append(filename, text_grid(keyword, lay))


def write_volume(filename, keyword, vol, ascolumn=False):
    if gridb.is_gridb_path(filename):
        return gridb.write_volume(filename, keyword, vol, ascolumn)
    return _append(filename, text_volume(keyword, vol, ascolumn))


def write_curve(filename, keyword, cur):
    if gridb.is_gridb_path(filename):
        return gridb.write_curve(filename, keyword, cur)
    return _append(filename, text_curve(keyword, cur))


def write_string(filename, keyword, st):
    if gridb.is_gridb_path(filename):
        return gridb.write_string(filename, keyword, st)
    return _append(filename, text_string(keyword, st))
