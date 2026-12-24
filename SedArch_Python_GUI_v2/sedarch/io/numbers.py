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
"""Numbers in the text formats: parsing and %g output.

A number is read the longest valid prefix of a token: decimal (1, -2.5,
3e4, .5), hexadecimal (0x1p3), inf or nan, after optional leading space.
"""

from __future__ import annotations

import math
import re

_DEC = re.compile(r'[ \t\n\v\f\r]*([+-]?)(?:'
                  r'(0[xX](?:[0-9a-fA-F]+\.?[0-9a-fA-F]*|\.[0-9a-fA-F]+)'
                  r'(?:[pP][+-]?[0-9]+)?)'
                  r'|((?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)'
                  r'|([iI][nN][fF](?:[iI][nN][iI][tT][yY])?)'
                  r'|([nN][aA][nN](?:\([0-9A-Za-z_]*\))?))')
_EXP_ONLY = re.compile(r'[eE][+-]?[0-9]+')


def parse_prefix(s: str):
    """(value, number of characters used) of the number s starts with;
    (0.0, 0) if none"""
    m = _DEC.match(s)
    if not m:
        return 0.0, 0
    sign = -1.0 if m.group(1) == '-' else 1.0
    if m.group(2):
        t = m.group(2)
        if 'p' not in t and 'P' not in t:
            t += 'p0'
        v = float.fromhex(t)
    elif m.group(3) is not None:
        v = float(m.group(3))
    elif m.group(4):
        v = math.inf
    else:
        v = math.nan
    return sign * v, m.end()


def parse_float(s: str) -> float:
    return parse_prefix(s)[0]


def parse_int(s: str) -> int:
    """The integer s starts with (0 if none)"""
    m = re.match(r'[ \t\n\v\f\r]*([+-]?[0-9]+)', s)
    return int(m.group(1)) if m else 0


def format_g(val, prec=6) -> str:
    """A float in the default %g format (6 digits)"""
    v = float(val)
    if math.isnan(v):
        return '-nan' if math.copysign(1.0, v) < 0 else 'nan'
    if math.isinf(v):
        return '-inf' if v < 0 else 'inf'
    return '%.*g' % (prec, v)


def is_number(s: str) -> bool:
    """Whether all of s is a number"""
    v, n = parse_prefix(s)
    return n == len(s)


def parse_real(s: str):
    """The number s starts with, as the engine's float type"""
    from ..numerics import REAL
    return REAL(parse_float(s))


def same_real(a: str, b: str) -> bool:
    """Whether two number texts give the same engine float"""
    return parse_real(a) == parse_real(b)
