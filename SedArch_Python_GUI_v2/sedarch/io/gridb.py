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
"""Binary map and result files (.gridb).

A .gridb file holds the same records as a text .grid file (records.py), with
the values as 32-bit floats. Layout (all numbers little-endian):
  header: 8 bytes "SEDGRIDB", uint32 version (1)
  records, each: uint8 kind, uint16 keyword length, keyword bytes, then
    kind 0 blank line: nothing
    kind 1 number: float32
    kind 2 vector: uint32 n, n float32
    kind 3 grid: uint32 nx, ny, then ny rows of nx float32
    kind 4 grids: uint8 ascolumn, uint32 nx, ny, nz, then nz grids
    kind 5 raw keyword data: uint32 nw, then nw times (nx, ny, nz, nz grids)
    kind 6 curve: uint32 n, n pairs (x, y) float32
    kind 7 string: uint32 length, bytes
    kind 8 strings: uint8 ascolumn, uint32 count, count times (len, bytes)
    kind 9 rows of numbers: uint32 nlines, nlines times (uint32 n, n f32)
    kind 10 text line: uint32 length, bytes
SedArch writes kinds 0 to 4 and 7; the others are read. Kinds 0, 9 and 10
hold the lines of a text file and are read like those: rows without a
keyword go on with the record before them. A curve is read as a map of two
columns (x and y), raw data as the stack of all its maps, strings as one
text with spaces between them.
"""

from __future__ import annotations

import os
import struct
from typing import Iterator

import numpy as np

from ..numerics import FILE_FLOAT
from . import text_grid
from .records import (BLANK, KEYWORD, ROW, TEXT, Record, RecordError, Token,
                      records_of)

MAGIC = b'SEDGRIDB'
VERSION = 1
FILE_START = MAGIC + struct.pack('<I', VERSION)
(BLANK_KIND, NUMBER, VECTOR, GRID, GRIDS, DATA, CURVE, STRING, STRINGS, ROWS,
 TEXT_LINE) = range(11)


class GridbError(RecordError):
    """A .gridb file that cannot be read"""


def is_gridb_path(path: str) -> bool:
    return path.lower().endswith('.gridb')


# Writing

def encode(record: Record) -> bytes:
    """The bytes of a record in a .gridb file"""
    if record.is_blank:
        return struct.pack('<BH', BLANK_KIND, 0)
    keyword = record.keyword.encode('latin-1', 'replace')

    def start(kind):
        return struct.pack('<BH', kind, len(keyword)) + keyword

    v = record.value
    if v is None or isinstance(v, str):
        text = (v or '').encode('latin-1', 'replace')
        return start(STRING) + struct.pack('<I', len(text)) + text
    data = np.asarray(v, '<f4').tobytes(order='F')
    if v.ndim == 0:
        return start(NUMBER) + data
    flag = b'\0' if v.ndim == 3 else b''  # not as one column
    return (start((VECTOR, GRID, GRIDS)[v.ndim - 1]) + flag +
            struct.pack(f'<{v.ndim}I', *v.shape) + data)


# Reading

class _Damaged(Exception):
    """A record that does not fit in the file"""


class _Bytes:
    """Reads the parts of the records from an open file"""

    def __init__(self, f, path):
        self.f = f
        self.path = path
        self.pos = 0
        self.size = os.fstat(f.fileno()).st_size

    def at_end(self) -> bool:
        return self.pos >= self.size

    def place(self, at) -> str:
        return f'{self.path} (byte {at})'

    def take(self, n) -> bytes:
        if n > self.size - self.pos:
            raise _Damaged
        data = self.f.read(n)
        if len(data) != n:
            raise _Damaged
        self.pos += n
        return data

    def unpack(self, form):
        form = '<' + form
        return struct.unpack(form, self.take(struct.calcsize(form)))

    def count(self) -> int:
        """A number of things that each take some bytes of the file"""
        n, = self.unpack('I')
        if n > self.size:
            raise _Damaged
        return n

    def floats(self, *shape) -> np.ndarray:
        """Values with the first index running fastest"""
        n = 1
        for size in shape:
            n *= size
        return np.frombuffer(self.take(4 * n), '<f4').reshape(shape,
                                                              order='F')

    def maps(self, *shape) -> np.ndarray:
        """A map or a stack of maps; one of no size has all sizes 0"""
        if 0 in shape:
            if any(shape):
                raise _Damaged
            return np.zeros(shape, '<f4')
        return self.floats(*shape)

    def text(self) -> str:
        return self.take(self.unpack('I')[0]).decode('latin-1')


def _raw_data(b: _Bytes) -> np.ndarray:
    blocks = [b.maps(*b.unpack('III')) for _ in range(b.count())]
    if len({v.shape[:2] for v in blocks}) > 1:
        raise _Damaged
    return np.concatenate(blocks, axis=2) if blocks else np.zeros(0)


def _parts(b: _Bytes) -> Iterator:
    """Tokens and complete records of the file, after its header"""
    while not b.at_end():
        at = b.pos
        try:
            kind, n = b.unpack('BH')
            keyword = b.take(n).decode('latin-1')
            if keyword and kind in (NUMBER, VECTOR, STRING, STRINGS, ROWS):
                yield Token(KEYWORD, at, keyword)
            if kind == BLANK_KIND:
                yield Token(BLANK, at)
            elif kind == NUMBER:
                yield Token(ROW, at, b.floats(1))
            elif kind == VECTOR:
                v = b.floats(b.count())
                if v.size:
                    yield Token(ROW, at, v)
            elif kind == ROWS:
                for _ in range(b.count()):
                    yield Token(ROW, at, b.floats(b.count()))
            elif kind == STRING:
                yield Token(TEXT, at, b.text())
            elif kind == STRINGS:
                b.take(1)
                for _ in range(b.count()):
                    yield Token(TEXT, at, b.text())
            elif kind == TEXT_LINE:
                yield from text_grid.tokens_of([(at, b.text())],
                                               b.place)
            elif kind in (GRID, GRIDS, DATA, CURVE):
                if kind == GRID:
                    v = b.maps(*b.unpack('II'))
                elif kind == GRIDS:
                    b.take(1)
                    v = b.maps(*b.unpack('III'))
                elif kind == DATA:
                    v = _raw_data(b)
                else:
                    v = b.floats(2, b.count())
                if not keyword:
                    raise _Damaged
                yield Record(keyword, v, b.place(at))
            else:
                raise _Damaged
        except _Damaged:
            raise GridbError(f'{b.place(at)}: damaged or cut-off .gridb '
                             'record') from None


def _check_header(b: _Bytes):
    path = b.path
    try:
        if b.take(len(MAGIC)) != MAGIC:
            raise _Damaged
    except _Damaged:
        raise GridbError(f"'{path}' is not a .gridb file") from None
    try:
        version, = b.unpack('I')
    except _Damaged:
        raise GridbError(f"'{path}' is cut off") from None
    if version != VERSION:
        raise GridbError(f"'{path}': .gridb version {version} is not "
                         f'supported (this program reads version {VERSION})')


def read_gridb(path: str, dtype=FILE_FLOAT) -> Iterator[Record]:
    """The records of a .gridb file. Raises RecordError."""
    try:
        with open(path, 'rb') as f:
            b = _Bytes(f, path)
            _check_header(b)
            for record in records_of(_parts(b), b.place, dtype):
                if record.has_numbers:
                    record.value = record.value.astype(dtype, copy=False)
                yield record
    except OSError as e:
        raise GridbError(f"cannot read '{path}': {e.strerror or e}") from e


def gridb_to_text(path: str) -> str:
    """The contents of a .gridb file as the text a .grid file holds, every
    value with 9 significant digits. Raises GridbError."""
    out = []
    for record in read_gridb(path):
        if record.keyword == 'TIME':
            out.append('\n')
        out.append(text_grid.record_text(record))
    return ''.join(out)
