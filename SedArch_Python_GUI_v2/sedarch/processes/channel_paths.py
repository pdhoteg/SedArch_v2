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
"""Channel path geometry: down-slope paths, shifting, resampling.

Points are complex numbers (see core/geometry.py), nodes are (ix, iy)
tuples.
"""

from __future__ import annotations

import math

import numpy as np

from ..core.geometry import (add, angdif, dist, dist2, distptseg, dot_abs,
                             mul_scalar, point, projpt, rotate, sub,
                             unit_vec, cross_product, div_scalar)
from ..core.grid_ops import (get_adjacent4, get_adjacent8, interpolate_grid,
                             slope_in_cell, slope_in_cell_center,
                             value_in_cell)
from ..numerics import COMPLEX, REAL, HUGE, round_half_away

_ZERO = REAL(0.0)
_ONE = REAL(1.0)
_HALF = REAL(0.5)
_TWO = REAL(2.0)
INT_MAX = 2147483647


def re(p):
    return REAL(p.real)


def im(p):
    return REAL(p.imag)


def same_point(a, b):
    return re(a) == re(b) and im(a) == im(b)


class NodeDist:
    __slots__ = ('ix', 'iy', 'd2')

    def __init__(self, ix=0, iy=0, d2=0.0):
        self.ix = ix
        self.iy = iy
        self.d2 = REAL(d2)

    def key(self):
        return (self.d2, self.iy, self.ix)


# Interpolation

def linear(t, p0, p1):
    t = REAL(t)
    return add(mul_scalar(p0, _ONE - t), mul_scalar(p1, t))


def bezier(t, p0, p1, p2, p3):
    t = REAL(t)
    u = _ONE - t
    a = mul_scalar(mul_scalar(mul_scalar(p0, u), u), u)
    b = mul_scalar(mul_scalar(mul_scalar(mul_scalar(p1, u), u), t), REAL(3.0))
    c = mul_scalar(mul_scalar(mul_scalar(mul_scalar(p2, u), t), t), REAL(3.0))
    d = mul_scalar(mul_scalar(mul_scalar(p3, t), t), t)
    return add(add(add(a, b), c), d)


def inter_bezier(t, b0, b1, b2, b3):
    dis = REAL(dist(b1, b2))
    factor = REAL(0.333333)
    q0 = unit_vec(add(unit_vec(b0, b1), unit_vec(b1, b2)))
    q3 = unit_vec(add(unit_vec(b1, b2), unit_vec(b2, b3)))
    r0 = add(b1, mul_scalar(mul_scalar(q0, dis), factor))
    r3 = sub(b2, mul_scalar(mul_scalar(q3, dis), factor))
    return bezier(t, b1, r0, r3, b2)


def path_length(path) -> float:
    total = 0.0
    for i in range(len(path) - 1):
        total += float(REAL(dist(path[i], path[i + 1])))
    return total


def resample_path(path, step, numrows=INT_MAX, numcols=INT_MAX,
                  dobezier=False):
    """Resample in place (path is a list); returns ok"""
    step = REAL(step)
    if step <= 0 or len(path) < 2:
        return False
    total = REAL(path_length(path))
    num = int(math.floor(float(total / step))) + 1
    step = total / REAL(num) * REAL(1.0001)

    priordot = sub(path[0], sub(path[1], path[0]))
    afterdot = add(path[-1], sub(path[-1], path[-2]))
    if len(path) >= 3:
        angrad = angdif(path[0], path[1], path[1], path[2])
        p1o = sub(path[2], path[1])
        p1o = rotate(p1o, REAL(-1.5) * angrad)
        priordot = sub(path[0], p1o)
        angrad = angdif(path[-1], path[-2], path[-2], path[-3])
        p1o = sub(path[-3], path[-2])
        p1o = rotate(p1o, REAL(-1.5) * angrad)
        afterdot = sub(path[-1], p1o)

    newpath = [path[0]]
    segment = _ZERO
    n = len(path)
    for i in range(n - 1):
        b1 = path[i]
        b2 = path[i + 1]
        dis = REAL(dist(b1, b2))
        segment = segment + dis
        remainder = segment
        b0 = priordot if i <= 0 else path[i - 1]
        b3 = afterdot if i >= n - 2 else path[i + 2]
        while remainder > step:
            remainder = remainder - step
            t = _ONE - remainder / dis
            if dobezier:
                newdot = inter_bezier(t, b0, b1, b2, b3)
            else:
                newdot = linear(t, b1, b2)
            if numcols != INT_MAX and (re(newdot) < 0 or
                                       re(newdot) > REAL(numcols - 1)):
                path[:] = newpath
                return False
            if numrows != INT_MAX and (im(newdot) < 0 or
                                       im(newdot) > REAL(numrows - 1)):
                path[:] = newpath
                return False
            newpath.append(newdot)
        segment = remainder
    newdot = path[-1]
    if (re(newdot) >= 0 and re(newdot) <= REAL(numcols - 1) and
            im(newdot) >= 0 and im(newdot) <= REAL(numrows - 1)):
        newpath.append(path[-1])
    path[:] = newpath
    return True


def smooth_path(path):
    factor = _HALF
    if len(path) < 3:
        return
    newpath = [path[0]]
    for i in range(1, len(path) - 1):
        b0 = path[i - 1]
        b1 = path[i]
        b2 = path[i + 1]
        frac = projpt(b0, b2, b1)
        if frac <= 0:
            dotproj = b0
        elif frac >= 1:
            dotproj = b2
        else:
            dotproj = linear(frac, b0, b2)
        newpath.append(linear(factor, b1, dotproj))
    newpath.append(path[-1])
    path[:] = newpath


def round_path(path):
    eps2 = REAL(0.00001) * _TWO
    for k, d in enumerate(path):
        x = re(d)
        y = im(d)
        rx = round_half_away(x)
        ry = round_half_away(y)
        if abs(rx - x) < eps2:
            x = rx
        if abs(ry - y) < eps2:
            y = ry
        path[k] = point(x, y)


def dist_to_path(path, ibeg, px):
    """(distance, segment)"""
    dismin = HUGE
    iseg = None
    for i in range(ibeg, len(path) - 1):
        dis = abs(distptseg(path[i], path[i + 1], px))
        if dis < dismin:
            dismin = dis
            iseg = i
    return dismin, iseg


_shift_icall = 0


def shift_path(path, top, deltxy, sealevel, dfact, afact, sfact,
               keeplast=False):
    global _shift_icall
    dist2_ = _ONE
    if len(path) < 2:
        return
    deltxy = REAL(deltxy)
    sealevel = REAL(sealevel)
    dfact = REAL(dfact)
    afact = REAL(afact)
    sfact = REAL(sfact)
    n = len(path)
    newpath = [point(0, 0)] * n
    newpath[0] = path[0]
    newpath[1] = path[1]
    csx, csy = slope_in_cell(top, re(path[0]), im(path[0]))
    cumslope = div_scalar(point(csx, csy), deltxy)

    pi = REAL(3.1415926)
    perturbation = REAL(0.2)
    arg = _TWO * pi * REAL(_shift_icall) / REAL(16.0)
    devinit = REAL(float(perturbation) * math.sin(float(arg)))
    cumcurv = devinit / dist2_
    cumsfact = REAL(0.9)

    belowsea = False
    ito = n - 1
    if keeplast:
        ito -= 1
    for i in range(1, ito):
        if i < n - 1:
            diff0 = sub(path[i], path[i - 1])
            diff1 = sub(path[i + 1], path[i])
            curv = cross_product(diff0, div_scalar(diff1, dist2_))
        else:
            curv = _ZERO
        cumcurv = cumcurv * dfact + curv * (_ONE - dfact)
        dshift = -cumcurv * afact
        if i < n - 1:
            diff = div_scalar(sub(path[i + 1], path[i - 1]), _TWO)
        else:
            diff = sub(path[i], path[i - 1])
        shift = mul_scalar(point(-im(diff), re(diff)), dshift)

        sx, sy = slope_in_cell(top, re(path[i]), im(path[i]))
        sx = sx / deltxy
        sy = sy / deltxy
        cumslope = add(mul_scalar(cumslope, cumsfact),
                       mul_scalar(point(sx, sy), _ONE - cumsfact))
        unitvec = unit_vec(cumslope)
        dis = REAL(dot_abs(cumslope)) * sfact
        mag = REAL(-math.log10(float(dis))) if dis > 0 else _ZERO
        if mag < 1:
            mag = _ONE
        weight = _HALF / mag
        newpath[i + 1] = add(mul_scalar(add(path[i + 1], shift),
                                        _ONE - weight),
                             mul_scalar(add(path[i], unitvec), weight))
        elevnew = value_in_cell(top, re(newpath[i + 1]),
                                im(newpath[i + 1]))
        if elevnew <= sealevel:
            belowsea = True
        elif belowsea:
            newpath[i + 1] = path[i + 1]
    if keeplast:
        newpath[-1] = path[-1]
    path[:] = newpath
    _shift_icall += 1


def avulse_path(path, width) -> int:
    """Cut the loops of a path: from each point i, the points between it
    and the first later point (from i + 2) closer than width are removed;
    the scan goes on at the same index in the shortened path, the first
    point there untested. Returns the number of points removed."""
    width = REAL(width)
    width2 = width * width
    num = 0
    if len(path) < 3:
        return 0
    arr = np.array(path, dtype=COMPLEX)
    x = arr.real.astype(REAL)
    y = arr.imag.astype(REAL)
    i = 0
    while i < len(path) - 2:
        dx = x - x[i]
        dy = y - y[i]
        close = (dx * dx + dy * dy) < width2
        n = len(path)
        j = i + 2
        while j < n:
            hit = np.flatnonzero(close[j:n])
            if not hit.size:
                break
            k = j + int(hit[0])
            del path[i + 1:k]
            cut = k - i - 1
            num += cut
            close = np.concatenate((close[:i + 1], close[k:]))
            x = np.concatenate((x[:i + 1], x[k:]))
            y = np.concatenate((y[:i + 1], y[k:]))
            n -= cut
            j = k + 2  # same index, now shorter; k + 1 is not tested
        i += 1
    return num


# Path in grid operations

def side_of_cell(icellx, jcelly, iside):
    iside = iside % 4
    if iside == 0:
        return point(icellx, jcelly), point(icellx + 1, jcelly)
    if iside == 1:
        return point(icellx + 1, jcelly), point(icellx + 1, jcelly + 1)
    if iside == 2:
        return point(icellx + 1, jcelly + 1), point(icellx, jcelly + 1)
    return point(icellx, jcelly + 1), point(icellx, jcelly)


def neighbor_node(icol, jrow, iside):
    iside = iside % 4
    if iside == 0:
        return icol, jrow - 1
    if iside == 1:
        return icol + 1, jrow
    if iside == 2:
        return icol, jrow + 1
    return icol - 1, jrow


def segments_cross(p1, p2, q1, q2):
    """(crosses, fracp, fracq, toleft)"""
    p12 = sub(p2, p1)
    q12 = sub(q2, q1)
    tails = sub(q1, p1)
    den = cross_product(p12, q12)
    toleft = bool(den > 0)
    if den == 0:
        return False, REAL(-1.0), REAL(-1.0), toleft
    deta = cross_product(tails, q12)
    detb = cross_product(tails, p12)
    fracp = deta / den
    fracq = detb / den
    pc = fracp >= 0 and fracp <= 1
    qc = fracq >= 0 and fracq <= 1
    return bool(pc and qc), fracp, fracq, toleft


def move_to_edge(dot, sx, sy):
    """(moved, dot)"""
    eps = REAL(0.00001)
    sx = REAL(sx)
    sy = REAL(sy)
    icell = int(math.floor(float(re(dot))))
    jcell = int(math.floor(float(im(dot))))
    if abs(sx) < eps and abs(sy) < eps:
        return False, dot
    q2 = add(dot, point(sx, sy))
    for iside in range(4):
        p1, p2 = side_of_cell(icell, jcell, iside)
        _, fracs, fracq, toleft = segments_cross(p1, p2, dot, q2)
        if not toleft and fracq > 0 and fracs >= 0 and fracs <= 1:
            d = add(p1, mul_scalar(sub(p2, p1), fracs))
            x = re(d)
            y = im(d)
            if math.floor(float(x)) < icell:
                x = REAL(icell)
            if math.floor(float(x)) > icell:
                x = REAL(icell) + _ONE - eps * _HALF
            if math.floor(float(y)) < jcell:
                y = REAL(jcell)
            if math.floor(float(y)) > jcell:
                y = REAL(jcell) + _ONE - eps * _HALF
            return True, point(x, y)
    return False, dot


def is_on_edge(dot):
    """(onedge, iwhich, iscorner)"""
    eps = REAL(0.001)
    x = re(dot)
    y = im(dot)
    icell = int(math.floor(float(x)))
    jcell = int(math.floor(float(y)))
    dx = x - REAL(icell)
    dy = y - REAL(jcell)
    ix = iy = 0
    if dx < eps:
        ix = -1
    elif dx > _ONE - eps:
        ix = 1
    if dy < eps:
        iy = -1
    elif dy > _ONE - eps:
        iy = 1
    iscorner = ix * iy != 0
    if iscorner:
        iwhich = (ix + 1) // 2
        if iy > 0:
            iwhich = 3 - iwhich
    else:
        if ix == 0:
            iwhich = iy + 1
        else:
            iwhich = 2 - ix
    return iwhich >= 0, iwhich, iscorner


def is_on_boundary(node, numrows, numcols):
    ix, iy = node
    return iy == 0 or iy == numrows - 1 or ix == 0 or ix == numcols - 1


def edge_beside(dot):
    """(ok, dot)"""
    eps = REAL(0.001)
    x = re(dot)
    y = im(dot)
    icell = int(math.floor(float(x)))
    jcell = int(math.floor(float(y)))
    dx = x - REAL(icell)
    dy = y - REAL(jcell)
    if dx < eps:
        x = REAL(icell) - eps
    elif dx > _ONE - eps:
        x = REAL(icell + 1)
    elif dy < eps:
        y = REAL(jcell) - eps
    elif dy > _ONE - eps:
        y = REAL(jcell + 1)
    else:
        return False, dot
    return True, point(x, y)


def next_corner(dot):
    """(ok, dot)"""
    eps = REAL(0.001)
    eps2 = REAL(2) * eps
    x = re(dot)
    y = im(dot)
    icell = int(math.floor(float(x)))
    jcell = int(math.floor(float(y)))
    dx = x - REAL(icell)
    dy = y - REAL(jcell)
    if dx <= eps2:
        if dy <= eps2:
            x = REAL(icell) - eps
        elif dy >= _ONE - eps2:
            y = REAL(jcell + 1)
    elif dx >= _ONE - eps2:
        if dy >= _ONE - eps2:
            x = REAL(icell + 1)
        elif dy <= eps2:
            y = REAL(jcell) - eps
    else:
        return False, dot
    return True, point(x, y)


def nearest_node(dot, numcols, numrows):
    """(icol, irow)"""
    irow = int(round_half_away(im(dot)))
    irow = min(max(irow, 0), numrows - 1)
    icol = int(round_half_away(re(dot)))
    icol = min(max(icol, 0), numcols - 1)
    return icol, irow


def is_node_hole(icol, irow, matrix, nstrict=4):
    f4 = get_adjacent4(matrix, icol, irow)
    zc = matrix[icol, irow]
    if zc <= f4[0] and zc <= f4[1] and zc <= f4[2] and zc <= f4[3]:
        ns = sum(1 for f in f4 if zc < f)
        if ns >= nstrict:
            return True
    return False


def inward_slope(dot, matrix):
    """(inward, sx, sy)"""
    x = re(dot)
    y = im(dot)
    icellx = int(math.floor(float(x)))
    jcelly = int(math.floor(float(y)))
    dx = x - REAL(icellx)
    dy = y - REAL(jcelly)
    sx, sy = slope_in_cell_center(matrix, icellx, jcelly)
    inx = (dx < _HALF and sx >= 0) or (dx >= _HALF and sx <= 0)
    iny = (dy < _HALF and sy >= 0) or (dy >= _HALF and sy <= 0)
    return bool(inx and iny), sx, sy


def _on_bound(dot, numcols, numrows):
    eps = REAL(0.00001)
    x = re(dot)
    y = im(dot)
    return bool(x < eps or x > REAL(numcols - 1) - eps or
                y < eps or y > REAL(numrows - 1) - eps)


def advance_down(z, dot, state):
    """Move downward, or indicate on edge or local min.
    state: dict with sxlast, sylast. Returns (moved, dot, onbound,
    localhole)."""
    numcols, numrows = z.shape
    onbound = _on_bound(dot, numcols, numrows)
    _, iwhich, iscorner = is_on_edge(dot)
    localhole = False
    if iscorner:
        icol, irow = nearest_node(dot, numcols, numrows)
        localhole = is_node_hole(icol, irow, z, 4)
    sx, sy = slope_in_cell(z, re(dot), im(dot))
    if sx == 0 and sy == 0:
        sx, sy = state['sxlast'], state['sylast']
    else:
        state['sxlast'], state['sylast'] = sx, sy

    if iscorner:
        icol, irow = nearest_node(dot, numcols, numrows)
        smax2 = REAL(-1.0)
        dotmax = point(0, 0)
        for _ in range(4):
            _, dot = next_corner(dot)
            x = re(dot)
            y = im(dot)
            if not (x >= 0 and x <= REAL(numcols - 1) and
                    y >= 0 and y <= REAL(numrows - 1)):
                continue
            inw, sxtry, sytry = inward_slope(dot, z)
            if not inw:
                continue
            slope2 = sxtry * sxtry + sytry * sytry
            if slope2 > smax2:
                smax2 = slope2
                sx = sxtry
                sy = sytry
                dotmax = dot
        if smax2 >= 0:
            if sx == 0 and sy == 0:
                sx, sy = state['sxlast'], state['sylast']
            else:
                state['sxlast'], state['sylast'] = sx, sy
            dot = dotmax
            moved, dot = move_to_edge(dot, sx, sy)
            if not moved:
                return False, dot, onbound, True
        else:
            f4 = get_adjacent4(z, icol, irow)
            smax = REAL(-1.0)
            inext, jnext = icol, irow
            imax = -1
            zc = z[icol, irow]
            for i in range(4):
                s = zc - f4[i]
                if s >= 0 and s > smax:
                    smax = s
                    imax = i
            if imax >= 0:
                if imax == 0:
                    inext -= 1
                elif imax == 1:
                    jnext -= 1
                elif imax == 2:
                    inext += 1
                else:
                    jnext += 1
                dot = point(inext, jnext)
    else:
        _, dot = edge_beside(dot)
        inw, sx, sy = inward_slope(dot, z)
        if sx == 0 and sy == 0:
            sx, sy = state['sxlast'], state['sylast']
        else:
            state['sxlast'], state['sylast'] = sx, sy
        if inw:
            moved, dot = move_to_edge(dot, sx, sy)
            if not moved:
                return False, dot, onbound, True
            return True, dot, onbound, localhole
        _, iwhich, iscorner = is_on_edge(dot)
        icell = min(numcols - 1, int(math.floor(float(re(dot)))))
        if icell < 0:
            icell = 0
        jcell = min(numrows - 1, int(math.floor(float(im(dot)))))
        if jcell < 0:
            jcell = 0
        p1, p2 = side_of_cell(icell, jcell, iwhich)
        icol, irow = nearest_node(p1, numcols, numrows)
        z1 = z[icol, irow]
        icol, irow = nearest_node(p2, numcols, numrows)
        z2 = z[icol, irow]
        dot = p1 if z1 < z2 else p2
        return True, dot, onbound, localhole

    onbound = _on_bound(dot, numcols, numrows)
    _, iwhich, iscorner = is_on_edge(dot)
    if iscorner:
        icol, irow = nearest_node(dot, numcols, numrows)
        localhole = is_node_hole(icol, irow, z, 0)
    if localhole or onbound:
        return False, dot, onbound, localhole
    return True, dot, onbound, localhole


def down_slope(z, source, sealevel):
    """Down-slope path from a source to the edge or a local minimum.
    Returns (ok, path, endedatlow)."""
    endedatlow = True
    eps = REAL(0.00001)
    numcols, numrows = z.shape
    path = [source]
    zval = interpolate_grid(z, re(source), im(source))
    ceiling = zval
    state = {'sxlast': REAL(2.0) * eps, 'sylast': _ZERO}
    sx, sy = slope_in_cell(z, re(source), im(source))
    if sx == 0 and sy == 0:
        sx, sy = state['sxlast'], state['sylast']
    else:
        state['sxlast'], state['sylast'] = sx, sy
    moved, dot = move_to_edge(source, sx, sy)
    if moved:
        path.append(dot)
        zval = interpolate_grid(z, re(dot), im(dot))
        if len(path) >= 3:
            ceiling = zval
    onbound = _on_bound(dot, numcols, numrows)
    _, iwhich, iscorner = is_on_edge(dot)
    localhole = False
    if iscorner:
        icol, irow = nearest_node(dot, numcols, numrows)
        localhole = is_node_hole(icol, irow, z)
    while not onbound and not localhole:
        if len(path) > (numrows + numcols) * 10:
            return False, path, endedatlow
        _, dot, onbound, localhole = advance_down(z, dot, state)
        if (same_point(path[-1], dot) or
                (len(path) > 1 and same_point(path[-2], dot))):
            localhole = True
            endedatlow = localhole and not onbound
            return False, path, endedatlow
        path.append(dot)
        zval = interpolate_grid(z, re(dot), im(dot))
        ceiling = zval
        onbound = _on_bound(dot, numcols, numrows)
        _, iwhich, iscorner = is_on_edge(dot)
        if iscorner:
            icol, irow = nearest_node(dot, numcols, numrows)
            localhole = is_node_hole(icol, irow, z)

        if localhole and not onbound:
            nodezpath = []  # (ix, iy) in order
            for d in path:
                icol, irow = nearest_node(d, numcols, numrows)
                if (icol, irow) not in nodezpath:
                    nodezpath.append((icol, irow))
            icol, irow = nearest_node(dot, numcols, numrows)
            f8 = get_adjacent8(z, icol, irow)
            offs = [(-1, 0), (0, -1), (1, 0), (0, 1), (-1, -1), (1, -1),
                    (1, 1), (-1, 1)]
            neighbors = [NodeDist(icol + o[0], irow + o[1], f8[k])
                         for k, o in enumerate(offs)]
            neighbors.sort(key=NodeDist.key)
            added = False
            for nd in neighbors:
                if (nd.iy == 0 or nd.iy == numrows - 1 or nd.ix == 0 or
                        nd.ix == numcols - 1):
                    continue
                if (nd.ix, nd.iy) in nodezpath:
                    continue
                elev = interpolate_grid(z, REAL(nd.ix), REAL(nd.iy))
                if elev > ceiling:
                    continue
                nodezpath.append((nd.ix, nd.iy))
                added = True
                break
            if added:
                localhole = False
            dot = point(nodezpath[-1][0], nodezpath[-1][1])
            if (same_point(path[-1], dot) or
                    (len(path) > 1 and same_point(path[-2], dot))):
                localhole = True
                endedatlow = localhole and not onbound
                return False, path, endedatlow
            path.append(dot)
            zval = interpolate_grid(z, re(dot), im(dot))
            ceiling = zval
    endedatlow = localhole and not onbound
    return True, path, endedatlow


def build_profile_nodes(z, nodepath):
    return np.array([z[ix, iy] for ix, iy in nodepath], REAL)


def path_to_node_path(path):
    nodepath = []
    if not path:
        return nodepath
    icur = int(round_half_away(re(path[0])))
    jcur = int(round_half_away(im(path[0])))
    nodepath.append((icur, jcur))
    irec = (2, 3, 0, 1)
    isidelast = -1
    ibeg = 0
    inext, jnext = icur, jcur
    while ibeg < len(path) - 2:
        dismin = _ONE
        isidemin = -1
        for iside in range(4):
            if isidelast >= 0 and irec[isidelast] == iside:
                continue
            inode, jnode = neighbor_node(icur, jcur, iside)
            px = point(inode, jnode)
            dis, iseg = dist_to_path(path, ibeg, px)
            if dis < dismin:
                dismin = dis
                ibeg = iseg
                isidemin = iside
                inext = inode
                jnext = jnode
        if dismin < 1 and isidemin >= 0:
            isidelast = isidemin
            icur, jcur = inext, jnext
            if (icur, jcur) in nodepath:
                break
            nodepath.append((icur, jcur))
        else:
            break
    return nodepath


def nodes_nearest_path(path, numrows, numcols, dist2max):
    """For each path point, the nodes nearest to it (within dist2max),
    sorted by (d2, row, column)"""
    ipath = [[] for _ in path]
    if not path:
        return ipath
    px = np.array([re(p) for p in path], REAL)
    py = np.array([im(p) for p in path], REAL)
    dist2max = REAL(dist2max)
    icols = np.arange(numcols, dtype=REAL)
    for irow in range(numrows):
        fy = REAL(irow)
        dy = (fy - py)[:, None]  # (npath, 1)
        dx = icols[None, :] - px[:, None]  # (npath, ncols)
        d2 = (dx * dx + dy * dy).astype(REAL)
        inear = np.argmin(d2, axis=0)
        dmin = d2[inear, np.arange(numcols)]
        for icol in np.nonzero(dmin < HUGE)[0]:
            v = dmin[icol]
            if v <= dist2max:
                ipath[int(inear[icol])].append(NodeDist(int(icol), irow, v))
    for lst in ipath:
        lst.sort(key=NodeDist.key)
    return ipath
