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
"""Records: the contents of map and result files, text or binary.

A file is a sequence of records. A record has a keyword and one value: a
number, a list of numbers, a map (nx, ny), a stack of maps (nx, ny, nz) or
text. read_records(path) gives the records of a .grid or .gridb file one by
one, so the caller need not know the format; RecordWriter writes them.

The shape of a value is found when its record is read. The caller asks for
what it expects (record.map(), record.number(), ...) and gets it, or a
RecordError that names the file, the place in it and the keyword.

Both readers split a file into tokens (keyword, row of numbers, text, blank
line), which records_of() groups into records:
  - the rows after a keyword, up to a blank line, make a map, south row
    first, values west to east; one row alone is a number or a list;
  - blank lines separate the maps of a stack.
"""

from __future__ import annotations

import re
import sys
from typing import Callable, Iterable, Iterator, NamedTuple

import numpy as np

from ..errors import InputError
from ..numerics import FILE_FLOAT
from .numbers import parse_prefix

KEYWORD, ROW, TEXT, BLANK = 'keyword', 'row', 'text', 'blank'
_LARGEST = float(np.finfo(np.float32).max)
_DIGITS = re.compile(r'[-+.0-9eE\s]*')
_NO_VALUE = re.compile(r'(?:^|,)\s*(?:,|$)')
_IN_NUMBER = re.compile(r'[^\s,],[^\s,]')
_SPACE_BETWEEN = re.compile(r'[^\s,]\s+[^\s,]')


class RecordError(InputError):
    """A file that cannot be read, or a value of another shape than asked"""


class ResultWriteError(InputError):
    """A record that could not be written (disk full, no permission)"""


class Token(NamedTuple):
    kind: str
    at: int  # line number (text) or byte (binary)
    value: object = None  # keyword, text, or a row (string or array)


class Record:
    """A keyword and its value: an array (0 to 3 dimensions), text or None
    (nothing given). where: file and place it was read from"""

    __slots__ = ('keyword', 'value', 'where')

    def __init__(self, keyword: str, value=None, where: str = ''):
        self.keyword = keyword
        self.value = value if value is None or isinstance(value, str) \
            else np.asarray(value)
        self.where = where

    def __repr__(self):
        return f'Record({self.keyword!r}, {self.kind})'

    @property
    def is_blank(self) -> bool:
        """The blank line before a time step (written, never read)"""
        return not self.keyword and not self.has_numbers and not self.value

    @property
    def has_numbers(self) -> bool:
        return isinstance(self.value, np.ndarray) and self.value.size > 0

    @property
    def kind(self) -> str:
        if isinstance(self.value, str):
            return 'text'
        if not self.has_numbers:
            return 'empty'
        return ('number', 'list', 'map', 'stack')[self.value.ndim]

    def fail(self, message):
        raise RecordError((self.where + ': ' if self.where else '') +
                          f'{self.keyword}: {message}')

    def _numbers(self, wanted) -> np.ndarray:
        if not self.has_numbers:
            self.fail(f'{wanted} expected, ' +
                      ('found text' if self.kind == 'text' else
                       'no value found'))
        return self.value

    def _mismatch(self, wanted):
        size = ' x '.join(str(n) for n in self.value.shape)
        self.fail(f'{wanted} expected, found a {self.kind}' +
                  (f' of {size} values' if size else ''))

    def number(self):
        v = self._numbers('a number')
        if v.size != 1:
            self._mismatch('a number')
        return v.reshape(())[()]

    def vector(self) -> np.ndarray:
        """A list: one row or one column of numbers"""
        v = self._numbers('a list of numbers')
        if v.ndim > 2 or (v.ndim == 2 and min(v.shape) > 1):
            self._mismatch('a list of numbers')
        return v.reshape(-1)

    def map(self) -> np.ndarray:
        """(nx, ny); one row of numbers is a map with ny = 1"""
        v = self._numbers('a map')
        if v.ndim == 3:
            if v.shape[2] > 1:
                self._mismatch('one map (no blank line between its rows)')
            return v[:, :, 0]
        return v if v.ndim == 2 else v.reshape(-1, 1)

    def stack(self) -> np.ndarray:
        """(nx, ny, nz); one map is a stack with nz = 1"""
        v = self._numbers('a stack of maps')
        return v if v.ndim == 3 else self.map()[:, :, np.newaxis]

    def text(self) -> str:
        if self.has_numbers:
            self.fail('text in double quotes expected, found numbers')
        return self.value if isinstance(self.value, str) else ''


# The blank line before each time step
BLANK_LINE = Record('')


# Tokens to records

def _number(word):
    """The number a word is, None if it is none"""
    value, used = parse_prefix(word)
    return value if used == len(word) > 0 else None


def _split(row: str, fail) -> list:
    if ',' in row:
        if _NO_VALUE.search(row):
            fail('a value is missing before or after a comma')
        if _IN_NUMBER.search(row) and _SPACE_BETWEEN.search(row):
            fail('commas and spaces both separate the numbers; write decimals '
                 'with a point (1.5, not 1,5)')
        row = row.replace(',', ' ')
    return row.split()


def _convert(words: list) -> np.ndarray | None:
    """Plain decimal words in one go, None if one needs a closer look"""
    if not _DIGITS.fullmatch(' '.join(words)):
        return None
    try:
        return np.array(words, np.float64)
    except ValueError:
        return None


def _block_values(rows, fail) -> np.ndarray:
    """All numbers of the rows [(place, string or array), ...], one after
    the other; every row must be as long as the first"""
    cells = []
    for at, row in rows:
        c = _split(row, lambda m, at=at: fail(at, m)) \
            if isinstance(row, str) else row
        if len(c) == 0:
            fail(at, 'a row without numbers')
        cells.append(c)
    if all(isinstance(c, list) for c in cells):
        values = _convert([w for c in cells for w in c])
    else:
        values = None
    if values is None:  # arrays, nan or inf, or a word to point out
        out = []
        for (at, _), c in zip(rows, cells):
            if isinstance(c, list):
                numbers = [_number(w) for w in c]
                if None in numbers:
                    word = c[numbers.index(None)]
                    fail(at, f"'{word}' is not a number (text needs double "
                         'quotes)')
                c = np.array(numbers, np.float64)
            out.append(c)
        values = np.concatenate(out)
    with np.errstate(over='ignore'):
        big = np.isinf(values.astype(np.float32)).any()
    if big:
        for (at, _), c in zip(rows, cells):
            for w in c if isinstance(c, list) else []:
                if not np.abs(_number(w)) <= _LARGEST and \
                        any(x in '0123456789' for x in w):
                    fail(at, f"'{w}' is too large for a 32-bit float")
    for (at, _), c in zip(rows, cells):
        if len(c) != len(cells[0]):
            fail(at, f'this row has {len(c)} values, the first row of the '
                 f'block has {len(cells[0])}')
    return values


def _shape_block(maps, fail) -> np.ndarray:
    """The value of the rows of a keyword: maps holds one list of rows for
    each part between blank lines"""
    ny = len(maps[0])
    for part in maps[1:]:
        if len(part) != ny:
            fail(part[0][0], f'the map that starts here has {len(part)} '
                 f'row(s), the first of the stack {ny}')
    values = _block_values([row for part in maps for row in part], fail)
    nz = len(maps)
    nx = values.size // (ny * nz)
    if nz > 1:
        return values.reshape(nx, ny, nz, order='F')
    if ny > 1:
        return values.reshape(nx, ny, order='F')
    return values if nx > 1 else values.reshape(())


def records_of(tokens: Iterable, place: Callable[[int], str],
               dtype=FILE_FLOAT) -> Iterator[Record]:
    """Group tokens into records, with numbers as dtype; complete records
    among the tokens pass through. place(at) names a place in the file."""
    keyword = None  # the record under way
    start = 0
    maps: list[list] = []
    texts: list[str] = []
    new_map = True  # the next row starts a map

    def fail(at, message):
        raise RecordError(f'{place(at)}: ' +
                          (f'{keyword}: ' if keyword else '') + message)

    def finish():
        if keyword is None:
            return
        value = None
        if texts:
            value = ' '.join(texts)
        elif maps:
            value = _shape_block(maps, fail).astype(dtype)
        yield Record(keyword, value, place(start))

    for token in tokens:
        if isinstance(token, Record):
            yield from finish()
            keyword = None
            yield token
        elif token.kind == KEYWORD:
            yield from finish()
            keyword, start = token.value, token.at
            maps, texts, new_map = [], [], True
        elif token.kind == BLANK:
            new_map = True
        elif keyword is None:
            fail(token.at, 'a value without a keyword (KEYWORD = value)')
        elif token.kind == TEXT:
            if maps:
                fail(token.at, 'text among numbers')
            texts.append(token.value)
        else:
            if texts:
                fail(token.at, 'numbers among text')
            if new_map:
                maps.append([])
                new_map = False
            maps[-1].append((token.at, token.value))
    yield from finish()


# Files

def read_records(path: str, dtype=FILE_FLOAT) -> Iterator[Record]:
    """The records of a .grid or .gridb file, in file order, with numbers
    as dtype. Raises RecordError."""
    from . import gridb, text_grid
    if gridb.is_gridb_path(path):
        return gridb.read_gridb(path, dtype)
    return text_grid.read_text(path, dtype)


class RecordWriter:
    """Writes the records of one file: binary if path ends in .gridb, else
    text; '' is the standard output (text). Each record is added to the end
    of the file and is in it when write() returns."""

    def __init__(self, path: str = ''):
        self.path = path

    @property
    def _format(self):
        """The module of the file's format"""
        from . import gridb, text_grid
        return gridb if gridb.is_gridb_path(self.path) else text_grid

    def _put(self, data: bytes, mode: str):
        try:
            if self.path:
                with open(self.path, mode) as f:
                    f.write(data)
            else:
                sys.stdout.write(data.decode('latin-1'))
                sys.stdout.flush()
        except OSError as e:
            raise ResultWriteError(
                f"cannot write to '{self.path or 'standard output'}': "
                f'{e.strerror or e}') from e

    def start(self):
        """Begin a new file (an existing one is overwritten)"""
        if self.path:
            self._put(self._format.FILE_START, 'wb')

    def write(self, record: Record):
        """Add a record. Raises ResultWriteError."""
        self._put(self._format.encode(record), 'ab')
