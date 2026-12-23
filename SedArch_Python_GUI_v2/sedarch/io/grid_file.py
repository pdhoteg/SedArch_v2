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
"""Map files.

A .grid file holds one grid: an optional header (NX, NY, CELLSIDE, XORIGIN,
YORIGIN, ROTATION), then "NAME =" and NY rows of NX values, south row first,
values west to east. A map may also be a binary .gridb file holding one
grid (see gridb.py).
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field

import numpy as np

from ..errors import InputError
from .gridb import is_gridb_path
from .numbers import parse_int
from .records import read_records
from .text_grid import ends_in_line

_HEADER = ('NX', 'NY', 'CELLSIDE', 'XORIGIN', 'YORIGIN', 'ROTATION')


def has_extension(path: str, ext: str) -> bool:
    """Whether a path has the extension ext (".toml", ".grid"), any case"""
    return os.path.splitext(path)[1].lower() == ext


def is_grid_path(path: str) -> bool:
    """.grid (text) or .gridb (binary) file"""
    return has_extension(path, '.grid') or has_extension(path, '.gridb')


@dataclass
class GridFile:
    """Contents of a .grid file"""
    path: str = ''
    name: str = ''  # keyword of the grid (informative)
    values: np.ndarray = field(
        default_factory=lambda: np.zeros((0, 0)))  # (nx, ny)
    header: dict[str, str] = field(default_factory=dict)  # NX, CELLSIDE, ...

    @property
    def nx(self) -> int:
        return self.values.shape[0]

    @property
    def ny(self) -> int:
        return self.values.shape[1]


def read_grid_file(path: str, err=None) -> GridFile:
    """Read a .grid (or one-grid .gridb) file. Raises InputError; warnings
    go to err (the standard error output)."""
    g = GridFile(path)
    for record in read_records(path, np.float64):
        if g.values.size:
            raise InputError(f'{record.where}: a .grid file holds one grid '
                             '(found a second keyword)')
        if record.keyword in _HEADER:
            if record.kind != 'number':
                raise InputError(f'{record.where}: {record.keyword} must be '
                                 'a number')
            g.header[record.keyword] = np.format_float_positional(
                record.number(), trim='-')
            continue
        g.name = record.keyword
        g.values = record.map()
    if not g.values.size:
        raise InputError(f'{path}: no grid found')
    for key, n, what in (('NX', g.nx, 'values per row'),
                         ('NY', g.ny, 'rows')):
        if key in g.header and parse_int(g.header[key]) != n:
            raise InputError(f'{path}: header {key} = {g.header[key]} but '
                             f'the grid has {n} {what}')
    if not is_gridb_path(path) and ends_in_line(path):
        last = np.format_float_positional(g.values[-1, -1], trim='-')
        print(f"WARNING: '{path}' has no line end after its last number, "
              f'read as {last}; check that the file is complete',
              file=err or sys.stderr)
    return g
