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
"""Names of the surface (elevation) grids in grid files.

The first surface of a run is called BATHYMETRY; the surface written at the
end of each step is called SURFACE_<time>, with the time in ka: N for a
negative (past) time, P for a positive (future) time, p for the decimal
point, e.g. SURFACE_N45955, SURFACE_0, SURFACE_P12p5. The reader gives all
these names the one internal keyword SURFACE.
"""

from __future__ import annotations

import math

SURFACE_KEYWORD = 'SURFACE'
SURFACE_STDV_KEYWORD = 'SURFACE_STDV'
BATHYMETRY_NAME = 'BATHYMETRY'


def _time_tag(time) -> str:
    t = float(time)
    if t == 0.0 or math.isnan(t):
        return '0'
    mag = abs(t)
    intdigits = int(math.floor(math.log10(mag))) + 1 if mag >= 1.0 else 1
    decimals = 0 if intdigits >= 7 else 7 - intdigits
    s = '%.*f' % (decimals, mag)
    if '.' in s:
        s = s.rstrip('0')
        if s.endswith('.'):
            s = s[:-1]
    s = s.replace('.', 'p')
    if s == '0':
        return '0'
    return ('N' if t < 0.0 else 'P') + s


def surface_name(time) -> str:
    """Name of the surface at a time in ka, e.g. -45955 -> SURFACE_N45955"""
    return SURFACE_KEYWORD + '_' + _time_tag(time)


def layer_surface_name(ilay: int, time) -> str:
    """Name of the surface of layer ilay (0 = BATHYMETRY) at a time in ka"""
    return BATHYMETRY_NAME if ilay == 0 else surface_name(time)


def _is_time_tag(s: str) -> bool:
    if s == '0':
        return True
    if len(s) < 2 or s[0] not in 'NP':
        return False
    point = digit = False
    for i in range(1, len(s)):
        c = s[i]
        if '0' <= c <= '9':
            digit = True
        elif c == 'p' and not point and digit and i + 1 < len(s):
            point = True
        else:
            return False
    return digit


def is_surface_name(keyword: str) -> bool:
    if keyword in (BATHYMETRY_NAME, SURFACE_KEYWORD):
        return True
    prefix = SURFACE_KEYWORD + '_'
    return keyword.startswith(prefix) and _is_time_tag(keyword[len(prefix):])


def canonical_keyword(keyword: str) -> str:
    """Surface names become SURFACE, <surface name>_STDV becomes
    SURFACE_STDV, others unchanged"""
    if is_surface_name(keyword):
        return SURFACE_KEYWORD
    stdv = '_STDV'
    if len(keyword) > len(stdv) and keyword.endswith(stdv) and \
            is_surface_name(keyword[:-len(stdv)]):
        return SURFACE_STDV_KEYWORD
    return keyword
