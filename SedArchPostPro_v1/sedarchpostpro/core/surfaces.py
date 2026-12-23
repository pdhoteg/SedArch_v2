"""Names of the surface grids in result files.

The first surface is BATHYMETRY; the surface at the end of each step is
SURFACE_<time>, the time in ka written with N (past) or P (future) and p
for the decimal point: SURFACE_N45955, SURFACE_0, SURFACE_P12p5. Reading
gives all of them the keyword SURFACE, and <surface name>_STDV the keyword
SURFACE_STDV.
"""
from __future__ import annotations

import re

SURFACE_KEYWORD = 'SURFACE'
SURFACE_STDV_KEYWORD = 'SURFACE_STDV'
BATHYMETRY = 'BATHYMETRY'

_NAME = re.compile(r'(BATHYMETRY|SURFACE|SURFACE_(0|[NP]\d+(p\d+)?))$')


def surface_name(time) -> str:
    """SURFACE_<time>: 7 significant digits, trailing zeros dropped"""
    t = float(time)
    if t == 0 or t != t:
        return 'SURFACE_0'
    mag = abs(t)
    digits = len(str(int(mag))) if mag >= 1 else 1
    s = '%.*f' % (max(7 - digits, 0), mag)
    if '.' in s:
        s = s.rstrip('0').rstrip('.')
    if s == '0':
        return 'SURFACE_0'
    return 'SURFACE_' + ('N' if t < 0 else 'P') + s.replace('.', 'p')


def layer_surface_name(k: int, time) -> str:
    return BATHYMETRY if k == 0 else surface_name(time)


def canonical_keyword(key: str) -> str:
    if _NAME.match(key):
        return SURFACE_KEYWORD
    if key.endswith('_STDV') and _NAME.match(key[:-5]):
        return SURFACE_STDV_KEYWORD
    return key
