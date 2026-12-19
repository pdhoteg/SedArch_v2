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

from ..errors import InputError
from .numbers import parse_int, parse_prefix


def has_extension(path: str, ext: str) -> bool:
    """Whether a path has the extension ext (".toml", ".grid"), any case"""
    return os.path.splitext(path)[1].lower() == ext


def is_grid_path(path: str) -> bool:
    """.grid (text) or .gridb (binary) file"""
    return has_extension(path, '.grid') or has_extension(path, '.gridb')


def _trim(s: str) -> str:
    return s.strip(' \t\r')


def _is_whole_number(s):
    n = parse_prefix(s)[1]
    return 0 < n == len(s)


class GridFile:
    """Contents of a .grid file"""

    def __init__(self, path=''):
        self.path = path
        self.name = ''  # Keyword before the values (informative)
        self.rows: list[str] = []  # Value rows as written, south first
        self.nx = 0
        self.ny = 0
        self.header: dict[str, str] = {}  # NX, NY, CELLSIDE, ...



def read_grid_file(path: str) -> GridFile:
    """Read a .grid (or one-grid .gridb) file. Raises InputError."""
    from .gridb import is_gridb_path, gridb_to_text, GridbError
    g = GridFile(path)
    if is_gridb_path(path):
        try:
            text = gridb_to_text(path)
        except GridbError as e:
            raise InputError(str(e))
        lines = text.split('\n')
        if lines and lines[-1] == '':
            lines.pop()
    else:
        try:
            with open(path, 'rb') as f:
                data = f.read().decode('latin-1')
        except OSError:
            raise InputError(f"unable to open grid file '{path}'")
        lines = data.split('\n')
        if lines and lines[-1] == '':
            lines.pop()
    data_seen = False
    hdr = ('NX', 'NY', 'CELLSIDE', 'XORIGIN', 'YORIGIN', 'ROTATION')
    for ln, s in enumerate(lines, 1):
        c = s.find('!')
        if c >= 0:
            s = s[:c]
        s = _trim(s)
        if not s:
            continue
        eq = s.find('=')
        if eq >= 0:
            if data_seen:
                raise InputError(f'{path}:{ln}: a .grid file holds one grid '
                                 '(found a second keyword)')
            key = _trim(s[:eq])
            val = _trim(s[eq + 1:])
            if key in hdr:
                if not val or not _is_whole_number(val):
                    raise InputError(f'{path}:{ln}: {key} must be a number')
                g.header[key] = val
                continue
            g.name = key
            data_seen = True
            if val:
                g.rows.append('  ' + val)
            continue
        if not data_seen:
            raise InputError(f'{path}:{ln}: values before the grid keyword '
                             '(e.g. BATHYMETRY =)')
        g.rows.append('  ' + s)
    if not data_seen or not g.rows:
        raise InputError(f'{path}: no grid found')
    g.ny = len(g.rows)
    for i, r in enumerate(g.rows):
        n = 0
        for tok in r.split():
            if not _is_whole_number(tok):
                raise InputError(f"{path}: row {i + 1}: '{tok}' is not a "
                                 'number')
            n += 1
        if i == 0:
            g.nx = n
        elif n != g.nx:
            raise InputError(f'{path}: row {i + 1} has {n} values, row 1 has '
                             f'{g.nx}')
    for k in ('NX', 'NY'):
        n = g.nx if k == 'NX' else g.ny
        if k in g.header and parse_int(g.header[k]) != n:
            raise InputError(f'{path}: header {k} = {g.header[k]} but the '
                             f'grid has {n} ' +
                             ('values per row' if k == 'NX' else 'rows'))
    return g
