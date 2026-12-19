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
"""Operations on points in grid units.

A point is a numpy complex number (x + iy) of the engine's precision
(numerics.COMPLEX); operations work on its components in a fixed order.
"""

from __future__ import annotations

import math

from ..numerics import COMPLEX, REAL


def point(x, y) -> COMPLEX:
    return COMPLEX(complex(REAL(x), REAL(y)))


def _re(p):
    return REAL(p.real)


def _im(p):
    return REAL(p.imag)


def sub(p2, p1):
    """p2 - p1"""
    return point(_re(p2) - _re(p1), _im(p2) - _im(p1))


def add(p1, p2):
    return point(_re(p1) + _re(p2), _im(p1) + _im(p2))


def mul_scalar(p, f):
    f = REAL(f)
    return point(_re(p) * f, _im(p) * f)


def div_scalar(p, f):
    f = REAL(f)
    return point(_re(p) / f, _im(p) / f)


def dot_product(p1, p2):
    return _re(p1) * _re(p2) + _im(p1) * _im(p2)


def cross_product(p1, p2):
    return _re(p1) * _im(p2) - _im(p1) * _re(p2)


def dist_xy(p1, p2):
    return sub(p2, p1)


def dot_abs(p) -> float:
    x = float(_re(p))
    y = float(_im(p))
    return math.sqrt(x * x + y * y)


def dist2(p1, p2) -> float:
    dx = _re(p2) - _re(p1)
    dy = _im(p2) - _im(p1)
    return float(dx * dx + dy * dy)


def dist(p1, p2) -> float:
    return dot_abs(sub(p2, p1))


def unit_vec(p1, p2=None):
    if p2 is not None:
        p1 = sub(p2, p1)
    d = dot_abs(p1)
    return div_scalar(p1, REAL(d)) if d > 0.0 else p1


def projpt(s1, s2, px):
    d12 = sub(s2, s1)
    d1x = sub(px, s1)
    dlen2 = REAL(dist2(s1, s2))
    if dlen2 == 0:
        return REAL(0.0)
    return dot_product(d12, d1x) / dlen2


def distpt(s1, s2, px):
    d12 = sub(s2, s1)
    d1x = sub(px, s1)
    dlen = REAL(dist(s1, s2))
    if dlen == 0:
        return REAL(dist(s1, px))
    return cross_product(d12, d1x) / dlen


def distptseg(s1, s2, px):
    proj = projpt(s1, s2, px)
    if proj <= 0:
        return REAL(dist(s1, px))
    if proj >= 1:
        return REAL(dist(s2, px))
    return distpt(s1, s2, px)


def ang(p1, p2):
    d = sub(p2, p1)
    return REAL(math.atan2(float(_im(d)), float(_re(d))))


def angdif(p1, p2, q1=None, q2=None):
    if q1 is not None:
        return angdif(sub(p2, p1), sub(q2, q1))
    return REAL(math.atan2(float(cross_product(p1, p2)),
                          float(dot_product(p1, p2))))


def rotate(p, angle):
    """p rotated about the origin by angle (radians, counterclockwise)"""
    a = float(REAL(angle))
    sincos = point(REAL(math.sin(a)), REAL(math.cos(a)))
    return point(cross_product(p, sincos), dot_product(p, sincos))


def rotate_about(p1, p2, angle):
    """p2 rotated about p1"""
    return add(p1, rotate(sub(p2, p1), angle))
