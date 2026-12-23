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
"""Text map and result files (.grid).

    KEYWORD = value      a number, a list of numbers or "text"
    KEYWORD =            a map: one line per row, south row first
      1.0 2.0 3.0
      4.0 5.0 6.0

Numbers are separated by spaces, tabs or commas. ! starts a comment, except
inside double quotes. A blank line inside a block separates the maps of a
stack; a line that holds only a comment is skipped. Lines may end in the
Unix or the Windows way.
"""

from __future__ import annotations

import re
from typing import Iterable, Iterator

import numpy as np

from ..numerics import FILE_FLOAT
from .numbers import parse_prefix
from .records import (BLANK, KEYWORD, ROW, TEXT, Record, RecordError, Token,
                      records_of)

FILE_START = b''
_BOM = '\xef\xbb\xbf'  # mark some editors put before the first line
_BEFORE_COMMENT = re.compile(r'(?:[^"!]|"[^"]*")*')
_QUOTED = re.compile(r'"([^"]*)"')
_SEDIMENT = re.compile(r'SED[0-9]+')


# Reading

def tokens_of(lines: Iterable[tuple[int, str]], place) -> Iterator[Token]:
    """The tokens of numbered lines"""
    def fail(at, message):
        raise RecordError(f'{place(at)}: {message}')

    for at, line in lines:
        if not line or line.isspace():
            yield Token(BLANK, at)
            continue
        if '"' in line:
            used = _BEFORE_COMMENT.match(line).end()
            if used < len(line) and line[used] == '"':
                fail(at, 'a double quote is not closed')
            body = line[:used].strip()
        else:
            body = line.split('!', 1)[0].strip()
        if not body:
            continue
        equal, quote = body.find('='), body.find('"')
        if equal >= 0 and not 0 <= quote < equal:
            keyword = body[:equal].strip()
            if not keyword:
                fail(at, "no keyword before '='")
            first = keyword.split()[0]
            if parse_prefix(first)[1] == len(first):
                fail(at, f"'{keyword}' is not a keyword (numbers before "
                     "'=')")
            yield Token(KEYWORD, at, keyword)
            body = body[equal + 1:].strip()
            if not body:
                continue
        if '"' in body:
            if _QUOTED.sub('', body).strip(' \t,'):
                fail(at, 'only text in double quotes expected on this line')
            for text in _QUOTED.findall(body):
                yield Token(TEXT, at, text)
        else:
            yield Token(ROW, at, body)


def _numbered_lines(path) -> Iterator[tuple[int, str]]:
    try:
        with open(path, 'rb') as f:
            for number, raw in enumerate(f, 1):
                line = raw.decode('latin-1').rstrip('\r\n')
                if number == 1 and line.startswith(_BOM):
                    line = line[len(_BOM):]
                yield number, line
    except OSError as e:
        raise RecordError(f"cannot read '{path}': {e.strerror or e}") from e


def read_text(path: str, dtype=FILE_FLOAT) -> Iterator[Record]:
    """The records of a text file. Raises RecordError."""
    def place(line):
        return f'{path}:{line}'
    return records_of(tokens_of(_numbered_lines(path), place), place, dtype)


def ends_in_line(path: str) -> bool:
    """Whether the last line lacks its line end, as in a file cut off (its
    last number may then have lost digits)"""
    try:
        with open(path, 'rb') as f:
            if f.seek(0, 2) == 0:
                return False
            f.seek(-1, 2)
            return f.read(1) not in b'\r\n'
    except OSError:
        return False


# Writing

def number_format(keyword: str) -> str:
    """Sediment fractions have 3 decimals, other numbers 9 significant
    digits (every 32-bit value is recovered)"""
    if _SEDIMENT.fullmatch(keyword):
        return '%.3f'
    return '%.9g'


def map_lines(m: np.ndarray, form: str = '%.9g') -> str:
    """The rows of a map (nx, ny), south row first"""
    nx, ny = m.shape
    if not m.size:
        return ''
    return ((f' {form}' * nx + '\n') * ny) % tuple(m.ravel(order='F'))


def record_text(record: Record, form: str = '%.9g') -> str:
    """A record as lines of text, its maps in the number format form"""
    if record.is_blank:
        return '\n'
    start = record.keyword + ' ='
    if record.kind == 'text':
        s = re.sub(r'[\r\n]+', ' ', record.value).replace('"', "'")
        return f'{start} "{s}"\n'
    if not record.has_numbers:
        return start + '\n'
    v = record.value
    if v.ndim == 0:
        return f'{start} {"%.9g" % v}\n'
    if v.ndim == 1:
        return start + ' ' + ''.join(' %.9g' % x for x in v) + '\n'
    if v.ndim == 2:
        return start + '\n' + map_lines(v, form)
    return start + '\n' + ''.join(map_lines(v[:, :, k], form) + '\n'
                                  for k in range(v.shape[2]))


def encode(record: Record) -> bytes:
    """The bytes of a record in a text file"""
    return record_text(record, number_format(record.keyword)).encode(
        'latin-1', 'replace')
