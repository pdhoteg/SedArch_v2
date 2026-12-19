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
"""Reading grid (keyword = value) files."""

from __future__ import annotations

import sys

import numpy as np

from .numbers import parse_prefix, is_number
from .surface_names import canonical_keyword
from ..numerics import FILE_FLOAT



def trim_comment(line: str) -> str:
    i = line.find('!')
    return line if i < 0 else line[:i]


def trim_lead(line: str) -> str:
    return line.lstrip(' \t\r')


def trim_trail(line: str) -> str:
    return line.rstrip(' \t\r')


def _split_lines(text: str):
    lines = text.split('\n')
    if lines and lines[-1] == '':
        lines.pop()
    return lines


def _has_equal(line: str) -> bool:
    qt = line.find('"')
    eq = line.find('=')
    if qt >= 0:
        # size_t: npos (no '=') is larger than any quote position
        return (qt > eq) if eq >= 0 else False
    return eq >= 0


class GridReader:
    def __init__(self, path, text=None):
        """Read the file path, or keyword text made in memory (path is then
        only used in messages). self.ok tells whether it could be read."""
        from .gridb import is_gridb_path, gridb_to_text, GridbError
        self._path = str(path)
        self.linenum = 0
        self.eof = True
        self.nexteof = True
        self.line = ''
        self.nextline = ''
        self.ok = True
        if text is None:
            if is_gridb_path(self._path):
                try:
                    text = gridb_to_text(self._path)
                except GridbError as e:
                    print(f'ERROR: {e}', file=sys.stderr)
                    self.ok = False
                    self._lines = []
                    self._pos = 0
                    return
            else:
                try:
                    with open(self._path, 'rb') as f:
                        text = f.read().decode('latin-1')
                except OSError:
                    print(f"ERROR: Attempting to open file '{self._path}'",
                          end='', file=sys.stderr)
                    self.ok = False
                    self._lines = []
                    self._pos = 0
                    return
        self._lines = _split_lines(text)
        self._pos = 0
        self.eof, self.line = self._read_line()
        if not self.eof:
            self.nexteof, self.nextline = self._read_line()

    def _read_line(self):
        """Next line, comments and white space stripped; lines holding only
        a comment are skipped. Returns (eof, line)."""
        line = ''
        found = False
        while self._pos < len(self._lines):
            line = self._lines[self._pos]
            self._pos += 1
            s = line.lstrip(' \t\r')
            if not s or s[0] != '!':
                found = True
                break
            line = ''
        line = trim_trail(trim_lead(trim_comment(line)))
        return (not found), line

    def reset(self):
        self._pos = 0
        self.linenum = 0
        self.eof, self.line = self._read_line()
        self.nexteof = True
        self.nextline = ''
        if not self.eof:
            self.nexteof, self.nextline = self._read_line()

    def file_name(self):
        return self._path

    def path(self):
        return self._path

    def get_line(self):
        """Next line (or remainder thereof); None at end of file"""
        if self.eof and not self.line:
            return None
        line = self.line
        self.line = self.nextline
        self.eof = self.nexteof
        self.nexteof, self.nextline = self._read_line()
        self.linenum += 1
        return line

    def next_is_number(self) -> bool:
        if self.line:
            s = self.line
        elif self.nextline:
            s = self.nextline
        else:
            return False
        w = s.split()
        return is_number(w[0] if w else '')

    def this_has_equal(self) -> bool:
        if self.eof:
            return False
        return _has_equal(self.line)

    def next_has_equal(self) -> bool:
        if self.eof or self.nexteof:
            return False
        return _has_equal(self.nextline)

    def advance_to_equal(self):
        """Advance past the next '='; return the (canonical) keyword or None"""
        while True:
            line = self.line
            ipos = line.find('=')
            if ipos >= 0:
                self.line = line[ipos + 1:]
                key = trim_trail(trim_lead(line[:ipos]))
                return canonical_keyword(key)
            if self.get_line() is None:
                return None

    def read_raw_data(self):
        """Read numbers into a GridData; None on error"""
        vecs = [[]]
        nblines = 0
        ix = iy = iz = iw = 0
        nx = ny = nz = nw = 1
        nxp = nyp = nzp = 0
        line = ''
        done = False
        err = sys.stderr
        while True:
            line = self.get_line()
            if line is None:
                line = ''
                break
            words = line.split()
            if not words:
                nblines += 1
            for word in words:
                val, n = parse_prefix(word)
                if n != len(word):  # A non number
                    self.linenum -= 1
                    done = True
                    nz = iz + 1
                    nw = iw + 1
                    if nzp > 0 and nzp != nz:
                        print('ERROR: (1) Irregular number of layers in a '
                              'group', file=err)
                        return None
                    if nyp > 0 and nyp != ny:
                        print('ERROR: (1) Irregular number of rows in a '
                              'layer', file=err)
                        return None
                    break
                if nblines != 0:
                    if nblines > 2:
                        print('ERROR: Too many embedded blank lines', file=err)
                        return None
                    if nblines == 2:
                        if iz > 0:
                            iw += 1
                            if nzp > 0 and nzp != nz:
                                print('ERROR: (2) Irregular number of layers '
                                      'in a group', file=err)
                                return None
                            nz = iz + 1
                            nzp = nz
                            iz = 0
                            if nyp > 0 and nyp != ny:
                                print('ERROR: (2) Irregular number of rows in '
                                      'a layer', file=err)
                                return None
                            nyp = ny
                            ny = iy + 1
                            iy = 0
                            vecs.append([])
                    elif nblines == 1:
                        if iy > 0:
                            iz += 1
                            if nyp > 0 and nyp != ny:
                                print('ERROR: (3) Irregular number of rows in '
                                      'a layer', file=err)
                                return None
                            nyp = ny
                            ny = iy + 1
                            iy = 0
                    nblines = 0
                vecs[-1].append(FILE_FLOAT(val))
                nx = ix + 1
                ix += 1
            if done:
                break
            if ix > 0:
                ny = iy + 1
                iy += 1
                if nxp > 0 and nxp != nx:
                    print('ERROR: Irregular number of elements in a row',
                          file=err)
                    return None
                nxp = nx
                ix = 0
            if (self.eof and not line) or self.this_has_equal():
                break
        if not line:
            nz = iz + 1
            nw = iw + 1
            if nzp > 0 and nzp != nz:
                print('ERROR: (0) Irregular number of layers in a group',
                      file=err)
                return None
            if nyp > 0 and nyp != ny:
                print('ERROR: (0) Irregular number of rows in a layer',
                      file=err)
                return None
        if nzp > 0 and nzp != nz:
            print('ERROR: (4) Irregular number of layers in a group', file=err)
            return None
        if nyp > 0 and nyp != ny:
            print('ERROR: (4) Irregular number of rows in a layer', file=err)
            return None
        mod = []
        for vec in vecs:
            if len(vec) != nx * ny * nz:
                break
            a = np.array(vec, FILE_FLOAT).reshape(nz, ny, nx)  # x fastest
            mod.append(np.ascontiguousarray(a.transpose(2, 1, 0)))
        return mod

    def read_raw_strings(self):
        """Read strings (quoted or words); None on error"""
        strs = []
        while True:
            line = self.get_line()
            if line is None:
                return strs
            word = ''  # Reset for every line
            while line:
                s = line.lstrip(' \t')
                if not s:
                    break
                if s[0] == '"':
                    s = s[1:]
                    j = s.find('"')
                    if j < 0:
                        print('ERROR: Unclosed quote', file=sys.stderr)
                        return None
                    word = s[:j]
                    line = s[j + 1:]
                else:
                    # An unquoted word is not stored: the word pushed is the
                    # previous quoted one of this line
                    js = [k for k in (s.find(' '), s.find('\t')) if k >= 0]
                    line = s[min(js):] if js else ''
                strs.append(word)
            if self.eof or self.nexteof or self.this_has_equal():
                return strs

    def read_next_key_val(self):
        """(keyword, model, strings) of the next keyword, or None"""
        kw = self.advance_to_equal()
        if kw is None:
            return None
        if self.next_is_number():
            return kw, self.read_raw_data(), []
        return kw, [], self.read_raw_strings()

