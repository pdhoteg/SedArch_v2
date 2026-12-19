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
"""Binary grid files (.gridb).

A .gridb file holds the same keywords and values as a text .grid result
file, with the values as 32-bit floats. Layout (all numbers little-endian):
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
gridb_to_text() turns a .gridb file into the keyword text a .grid file
holds, every value with 9 significant digits.
"""

from __future__ import annotations

import math
import os
import struct

import numpy as np

from .numbers import parse_prefix
from .grid_data import rank_used_data
from ..numerics import FILE_COMPLEX, FILE_FLOAT

MAGIC = b'SEDGRIDB'
VERSION = 1
BLANK, NUMBER, VECTOR, GRID, GRIDS, DATA, CURVE, STRING, STRINGS, ROWS, \
    TEXT = range(11)


class GridbError(Exception):
    pass


def is_gridb_path(path: str) -> bool:
    return len(path) >= 6 and path[-6:].lower() == '.gridb'


def _u32(v):
    return struct.pack('<I', int(v))


def _floats(a):
    return np.asarray(a, '<f4').tobytes()


def _mat(m):
    m = np.asarray(m, FILE_FLOAT)
    return _u32(m.shape[0]) + _u32(m.shape[1]) + _floats(m.ravel(order='F'))


def _cube(v):
    v = np.asarray(v, FILE_FLOAT)
    return (_u32(v.shape[0]) + _u32(v.shape[1]) + _u32(v.shape[2]) +
            _floats(v.ravel(order='F')))


def _str(s):
    b = s.encode('latin-1')
    return _u32(len(b)) + b


def _record_start(kind, keyword):
    k = keyword.encode('latin-1')
    return struct.pack('<BH', kind, len(k)) + k


def _append_record(path, rec):
    try:
        empty = (not os.path.exists(path)) or os.path.getsize(path) <= 0
        with open(path, 'ab') as f:
            if empty:
                f.write(MAGIC + _u32(VERSION))
            f.write(rec)
        return True
    except OSError:
        return False


def gridb_clear(path) -> bool:
    try:
        with open(path, 'wb') as f:
            f.write(MAGIC + _u32(VERSION))
        return True
    except OSError:
        return False


def write_number(path, keyword, val):
    return _append_record(path, _record_start(NUMBER, keyword) +
                          _floats([val]))


def write_vec(path, keyword, vec):
    vec = np.asarray(vec, FILE_FLOAT)
    return _append_record(path, _record_start(VECTOR, keyword) +
                          _u32(vec.size) + _floats(vec))


def write_grid(path, keyword, lay):
    return _append_record(path, _record_start(GRID, keyword) + _mat(lay))


def write_volume(path, keyword, vol, ascolumn=False):
    return _append_record(path, _record_start(GRIDS, keyword) +
                          bytes([1 if ascolumn else 0]) + _cube(vol))


def write_data(path, keyword, mod):
    b = _record_start(DATA, keyword) + _u32(len(mod))
    for v in mod:
        b += _cube(v)
    return _append_record(path, b)


def write_curve(path, keyword, cur):
    cur = np.asarray(cur, FILE_COMPLEX)
    xy = np.empty(2 * cur.size, FILE_FLOAT)
    xy[0::2] = cur.real
    xy[1::2] = cur.imag
    return _append_record(path, _record_start(CURVE, keyword) +
                          _u32(cur.size) + _floats(xy))


def write_string(path, keyword, s):
    if not keyword and not s:
        return _append_record(path, _record_start(BLANK, ''))
    return _append_record(path, _record_start(STRING, keyword) + _str(s))


def write_strings(path, keyword, strs, ascolumn=False):
    b = _record_start(STRINGS, keyword) + bytes([1 if ascolumn else 0]) + \
        _u32(len(strs))
    for s in strs:
        b += _str(s)
    return _append_record(path, b)


def _num(f) -> str:
    f = float(f)
    if math.isnan(f):
        return 'nan'
    if math.isinf(f):
        return '-inf' if f < 0 else 'inf'
    return '%.9g' % f


def _rows(out, p, nr, nc):
    for c in range(nc):
        out.append(''.join(' ' + _num(p[c * nr + r]) for r in range(nr)))
        out.append('\n')


class _Buf:
    def __init__(self, d):
        self.d = d
        self.pos = 0

    def at_end(self):
        return self.pos >= len(self.d)

    def need(self, n):
        return n <= len(self.d) - self.pos

    def u8(self):
        if not self.need(1):
            raise GridbError
        v = self.d[self.pos]
        self.pos += 1
        return v

    def u16(self):
        if not self.need(2):
            raise GridbError
        v = struct.unpack_from('<H', self.d, self.pos)[0]
        self.pos += 2
        return v

    def u32(self):
        if not self.need(4):
            raise GridbError
        v = struct.unpack_from('<I', self.d, self.pos)[0]
        self.pos += 4
        return v

    def bytes(self, n):
        if not self.need(n):
            raise GridbError
        s = self.d[self.pos:self.pos + n]
        self.pos += n
        return s

    def floats(self, n):
        if n > (len(self.d) - self.pos) // 4:
            raise GridbError
        a = np.frombuffer(self.d, '<f4', n, self.pos).astype(FILE_FLOAT)
        self.pos += 4 * n
        return a

    def mat(self):
        nr, nc = self.u32(), self.u32()
        return nr, nc, self.floats(nr * nc)

    def cube(self):
        nr, nc, ns = self.u32(), self.u32(), self.u32()
        return nr, nc, ns, self.floats(nr * nc * ns)


def gridb_to_text(path) -> str:
    """Read a .gridb file and give its contents as keyword text"""
    try:
        with open(path, 'rb') as f:
            data = f.read()
    except OSError:
        raise GridbError(f"unable to open '{path}'")
    b = _Buf(data)
    try:
        magic = b.bytes(8)
        version = b.u32()
    except GridbError:
        magic, version = b'', 0
    if magic != MAGIC:
        raise GridbError(f"'{path}' is not a .gridb file")
    if version != VERSION:
        raise GridbError(f"'{path}': .gridb version {version} is not "
                         f'supported (this program reads version {VERSION})')
    os_ = []
    while not b.at_end():
        start = b.pos
        try:
            kind = b.u8()
            klen = b.u16()
            key = b.bytes(klen).decode('latin-1')
            lhs = key + ' = ' if key else ''
            if kind == BLANK:
                os_.append('\n')
            elif kind == NUMBER:
                f = b.floats(1)[0]
                if key:
                    os_.append(lhs + _num(f) + '\n')
            elif kind == VECTOR:
                n = b.u32()
                if n > len(data):
                    raise GridbError
                v = b.floats(n)
                if key:
                    os_.append(lhs + ''.join(' ' + _num(x) for x in v) + '\n')
            elif kind == GRID:
                nr, nc, p = b.mat()
                if key:
                    os_.append(key + ' =\n')
                    _rows(os_, p, nr, nc)
            elif kind == GRIDS:
                ascol = b.u8()
                nr, nc, ns, p = b.cube()
                if key:
                    os_.append(key + ' =\n')
                for s in range(ns):
                    sp = p[s * nr * nc:(s + 1) * nr * nc]
                    if ascol:
                        for i in range(nr * nc):
                            os_.append(_num(sp[i]) + '\n')
                    else:
                        _rows(os_, sp, nr, nc)
                        os_.append('\n')
            elif kind == DATA:
                nwr = b.u32()
                if nwr > len(data):
                    raise GridbError
                mod = []
                for _ in range(nwr):
                    nr, nc, ns, p = b.cube()
                    mod.append(p.reshape((nr, nc, ns), order='F'))
                os_.append(lhs)
                r, nx, ny, nz, nw = rank_used_data(mod)
                if r > 1:
                    os_.append('\n')
                for iw in range(nw):
                    v = mod[iw]
                    for iz in range(nz):
                        _rows(os_, v[:, :, iz].ravel(order='F'), v.shape[0],
                              v.shape[1])
                        os_.append('\n')
                    if iw != nw - 1:
                        os_.append('\n')
            elif kind == CURVE:
                n = b.u32()
                if n > len(data):
                    raise GridbError
                xy = b.floats(2 * n)
                if key:
                    os_.append(lhs)
                    if n > 1:
                        os_.append('\n')
                for i in range(n):
                    os_.append(_num(xy[2 * i]) + ' ' + _num(xy[2 * i + 1]) +
                               '\n')
                os_.append('\n')
            elif kind == STRING:
                s = b.bytes(b.u32()).decode('latin-1')
                os_.append(lhs + (f'"{s}"' if s else '') + '\n')
            elif kind == STRINGS:
                ascol = b.u8()
                n = b.u32()
                if n > len(data):
                    raise GridbError
                strs = [b.bytes(b.u32()).decode('latin-1') for _ in range(n)]
                os_.append(lhs)
                for s in strs:
                    os_.append(f'"{s}"' + ('\n' if ascol else ' '))
                os_.append('\n')
                if not ascol:
                    os_.append('\n')
            elif kind == ROWS:
                nl = b.u32()
                if nl > len(data):
                    raise GridbError
                if key:
                    os_.append(key + ' =\n')
                for _ in range(nl):
                    n = b.u32()
                    if n > len(data):
                        raise GridbError
                    v = b.floats(n)
                    os_.append(''.join(' ' + _num(x) for x in v) + '\n')
            elif kind == TEXT:
                os_.append(b.bytes(b.u32()).decode('latin-1') + '\n')
            else:
                raise GridbError
        except GridbError:
            raise GridbError(f"'{path}': damaged .gridb record at byte "
                             f'{start}')
    return ''.join(os_)


def _line_numbers(line):
    vals = []
    for w in line.split():
        d, n = parse_prefix(w)
        if n == 0 or n != len(w):
            return None
        vals.append(FILE_FLOAT(d))
    return vals or None


def gridb_from_text(text: str, path: str):
    """Write keyword text to a new .gridb file (number lines become float
    records, other lines are kept as text)"""
    if not gridb_clear(path):
        raise GridbError(f"unable to write '{path}'")
    out = bytearray()
    st = {'key': '', 'rows': [], 'in': False}

    def flush():
        if not st['in']:
            return
        out.extend(_record_start(ROWS, st['key']) + _u32(len(st['rows'])))
        for r in st['rows']:
            out.extend(_u32(len(r)) + _floats(r))
        st['rows'] = []
        st['key'] = ''
        st['in'] = False

    lines = text.split('\n')
    if lines and lines[-1] == '':
        lines.pop()
    for line in lines:
        if line.endswith('\r'):
            line = line[:-1]
        if not line.strip(' \t'):
            flush()
            out.extend(_record_start(BLANK, ''))
            continue
        vals = _line_numbers(line)
        if vals is not None:
            st['in'] = True
            st['rows'].append(vals)
            continue
        flush()
        k0 = len(line) - len(line.lstrip(' \t'))
        eq = line.find('=')
        key = ''
        if eq >= 0:
            key = line[k0:eq].rstrip(' \t')
            word = bool(key) and len(key) < 65536 and \
                (key[0].isascii() and (key[0].isalpha() or key[0] == '_'))
            for c in key:
                if not ((c.isascii() and c.isalnum()) or c in '_#'):
                    word = False
            if not word:
                key = ''
        if key:
            rest = line[eq + 1:]
            if not rest.strip(' \t'):
                st['in'] = True
                st['key'] = key
                continue
            vals = _line_numbers(rest)
            if vals is not None:
                if len(vals) == 1:
                    out.extend(_record_start(NUMBER, key) + _floats(vals))
                else:
                    out.extend(_record_start(VECTOR, key) + _u32(len(vals)) +
                               _floats(vals))
                continue
        out.extend(_record_start(TEXT, '') + _str(line))
    flush()
    with open(path, 'ab') as f:
        f.write(out)
