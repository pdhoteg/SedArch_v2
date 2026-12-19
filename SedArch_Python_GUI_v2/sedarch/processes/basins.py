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
"""Sub-basins: detection and filling with sediment.

Nodes are (ix, iy) tuples; node sets are visited in (iy, ix) order.
"""

from __future__ import annotations


import numpy as np

from ..core.geometry import point
from ..core.grid_ops import (get_adjacent_nodes4, interpolate_value,
                             slope_in_cell)
from ..core.sediment_column import SedColumn
from .channel_paths import advance_down, move_to_edge, nearest_node, same_point
from ..numerics import COMPLEX, HUGE, REAL



class SubBasin:
    __slots__ = ('idfm', 'isill', 'zsill', 'sillonboundary')

    def __init__(self):
        self.idfm = -1
        self.isill = (0, 0)
        self.zsill = REAL(0.0)
        self.sillonboundary = False


class SubBasins:
    def __init__(self):
        self.ibasmap = None  # int (nx, ny)
        self.baslist: list[SubBasin] = []


def _node_key(n):
    return (n[1], n[0])


def find_sub_basins(z, source) -> SubBasins:
    eps = REAL(0.00001)
    numcols, numrows = z.shape
    subbas = SubBasins()
    subbas.ibasmap = np.full(z.shape, -1, np.int64)
    dot = source
    ibas = 0
    ibasfm = 0
    ceil = HUGE
    while True:
        _, dot, onbound, localhole = move_dot_to_low(dot, z)
        if onbound:
            break
        icol, irow = nearest_node(dot, numcols, numrows)
        idotstart = (icol, irow)
        idotsill, ibascov = spread_up(idotstart, z, ceil, ibas, ibasfm,
                                      subbas.ibasmap)
        zminbasin = z[idotstart]
        zminbound = z[idotsill]

        bas = SubBasin()
        if ibascov >= 0 and zminbound > subbas.baslist[ibascov].zsill:
            bas.idfm = ibascov
        else:
            bas.idfm = -1
        bas.isill = idotsill
        bas.zsill = zminbound
        sx, sy = idotsill
        bas.sillonboundary = (sy == 0 or sy == numrows - 1 or sx == 0 or
                              sx == numcols - 1)
        if bas.sillonboundary:
            subbas.baslist.append(bas)
            break
        if len(subbas.baslist) > 50:
            break

        found = False
        for nd in get_adjacent_nodes4(idotsill):
            if z[nd] < zminbound and subbas.ibasmap[nd] < 0:
                found = True
                idotsill = nd
        if not found:
            subbas.baslist.append(bas)
            break

        if abs(zminbound - zminbasin) < eps:
            dot = point(idotsill[0], idotsill[1])
            ceil = HUGE
            continue

        dot = point(idotsill[0], idotsill[1])
        ceil = HUGE
        ibas += 1
        ibasfm = ibas
        subbas.baslist.append(bas)
    return subbas


def move_dot_to_low(dot, z):
    """(found, dot, onbound, localhole)"""
    eps = REAL(0.00001)
    numcols, numrows = z.shape
    state = {'sxlast': REAL(2.0) * eps, 'sylast': REAL(0.0)}
    sx, sy = slope_in_cell(z, dot.real, dot.imag)
    if sx == 0 and sy == 0:
        sx, sy = state['sxlast'], state['sylast']
    else:
        state['sxlast'], state['sylast'] = sx, sy
    dotprev = dot
    dotprevprev = dot
    _, dot = move_to_edge(dot, sx, sy)
    ok = True
    onbound = False
    localhole = False
    maxcount = (numrows + numcols) * 10
    icount = 0
    while ok and icount < maxcount:
        ok, dot, onbound, localhole = advance_down(z, dot, state)
        if same_point(dot, dotprev) or same_point(dot, dotprevprev):
            localhole = True
            break
        dotprevprev = dotprev
        dotprev = dot
        icount += 1
    return (not onbound), dot, onbound, localhole


def spread_up(idotstart, z, ceil, ibas, ibasfm, ibasmap):
    """(idotsill, ibascov); ibasmap is updated"""
    numcols, numrows = z.shape
    ibascov = -1
    frontline = set()
    add_to_frontline(ibasmap, ibasfm, ibas, frontline)
    frontline.add(idotstart)
    frontline_new = set()
    while frontline:
        for node in sorted(frontline, key=_node_key):
            ibastouched = node_up(node, z, ceil, ibas, ibasmap, frontline,
                                  frontline_new)
            if ibastouched >= 0:
                if ibascov < 0 or ibascov > ibastouched:
                    add_to_frontline(ibasmap, ibastouched, ibas,
                                     frontline_new)
                    ibascov = ibastouched
        frontline = frontline_new
        frontline_new = set()

    zminbound = HUGE
    idotsill = (0, 0)
    inb = ibasmap == ibas
    for iy in range(numrows):
        for ix in range(numcols):
            if not inb[ix, iy]:
                continue
            zc = z[ix, iy]
            if (ix == 0 or ix == numcols - 1 or iy == 0 or
                    iy == numrows - 1):
                isbound = True
            else:
                isbound = (
                    (ibasmap[ix - 1, iy] < 0 and z[ix - 1, iy] < zc) or
                    (ibasmap[ix, iy - 1] < 0 and z[ix, iy - 1] < zc) or
                    (ibasmap[ix + 1, iy] < 0 and z[ix + 1, iy] < zc) or
                    (ibasmap[ix, iy + 1] < 0 and z[ix, iy + 1] < zc))
            if not isbound:
                continue
            if zminbound > zc:
                zminbound = zc
                idotsill = (ix, iy)
            elif zminbound == zc:
                if 0 < ix < numcols - 1 and 0 < iy < numrows - 1:
                    idotsill = (ix, iy)
    unlabel_above(z, zminbound, ibas, ibasmap)
    return idotsill, ibascov


def node_up(node, z, ceil, ibas, ibasmap, frontline, frontline_new) -> int:
    """Returns the prior basin touched (-1 if none)"""
    numcols, numrows = z.shape
    ibastouched = -1
    zn = z[node]
    if zn >= ceil:
        return ibastouched
    if ibasmap[node] < 0:
        ibasmap[node] = ibas
    for nd in get_adjacent_nodes4(node):
        ix, iy = nd
        if iy < 0 or iy >= numrows or ix < 0 or ix >= numcols:
            continue
        if nd in frontline or nd in frontline_new:
            continue
        b = ibasmap[nd]
        if b >= 0:
            if b != ibas:
                ibastouched = int(b)
            continue
        if z[nd] > ceil:
            continue
        if z[nd] < zn:
            continue
        frontline_new.add(nd)
    return ibastouched


def unlabel_above(z, ceil, ibas, ibasmap):
    ibasmap[(z > ceil) & (ibasmap == ibas)] = -1


def add_to_frontline(ibasmap, ibasfm, ibasto, frontline):
    if ibasfm < 0 or ibasto < 0:
        return
    numcols, numrows = ibasmap.shape
    inrange = (ibasmap >= ibasfm) & (ibasmap <= ibasto)
    undefined = ibasmap < 0
    near = np.zeros(ibasmap.shape, bool)
    near[1:, :] |= inrange[:-1, :]
    near[:-1, :] |= inrange[1:, :]
    near[:, 1:] |= inrange[:, :-1]
    near[:, :-1] |= inrange[:, 1:]
    for ix, iy in zip(*np.nonzero(undefined & near)):
        frontline.add((int(ix), int(iy)))


def fill_sub_basins(z, columns, subbas, cellside, timeinc, sedin):
    if timeinc <= 0:
        return
    nsed = SedColumn.num_sediments()
    fac = REAL(3.1E10)
    timeinc = REAL(timeinc)
    cellside = REAL(cellside)
    volsedin = np.array([REAL(sedin[i]) * fac * timeinc for i in range(nsed)],
                        REAL)
    volsedtotal = SedColumn.sum(volsedin)
    numcols, numrows = z.shape
    ibmap = subbas.ibasmap
    for ibas, bas in enumerate(subbas.baslist):
        volume = find_volume(z, subbas, cellside, ibas)
        if volume < volsedtotal:
            level = bas.zsill
        else:
            curve = vol_curve(z, subbas, cellside, ibas)
            level = interpolate_value(curve, volsedtotal)
        for irow in range(numrows):
            for icol in range(numcols):
                b = ibmap[icol, irow]
                if b < 0:
                    continue
                if b == ibas or (b <= ibas and
                                 subbas.baslist[b].zsill < bas.zsill):
                    thick = level - z[icol, irow]
                    if thick <= 0:
                        continue
                    tr, _ = columns(icol, irow).deposit_thickness(
                        volsedin, thick, False)
                    z[icol, irow] = z[icol, irow] + tr
        if volume < volsedtotal:
            volsedtotal = volsedtotal - volume
        else:
            break


def _prior_flooded(subbas, ibas):
    zsill = subbas.baslist[ibas].zsill
    ibasfm = ibas
    while ibasfm > 0 and subbas.baslist[ibasfm - 1].zsill < zsill:
        ibasfm -= 1
    zsillprev = (-HUGE if ibasfm == ibas
                 else subbas.baslist[ibas - 1].zsill)
    return zsill, ibasfm, zsillprev


def find_volume(z, subbas, cellside, ibas):
    numcols, numrows = z.shape
    zsill, ibasfm, zsillprev = _prior_flooded(subbas, ibas)
    flooded = zsill - zsillprev
    volume = REAL(0.0)
    ibmap = subbas.ibasmap
    for irow in range(numrows):
        for icol in range(numcols):
            b = ibmap[icol, irow]
            if b == ibas:
                volume = volume + (zsill - z[icol, irow])
            elif ibasfm <= b < ibas:
                volume = volume + flooded
    cellside = REAL(cellside)
    return volume * (cellside * cellside)


def vol_curve(z, subbas, cellside, ibas):
    numcols, numrows = z.shape
    zsill, ibasfm, zsillprev = _prior_flooded(subbas, ibas)
    flooded = zsill - zsillprev
    depths = []
    ibmap = subbas.ibasmap
    for irow in range(numrows):
        for icol in range(numcols):
            b = ibmap[icol, irow]
            if b == ibas:
                depths.append(zsill - z[icol, irow])
            elif ibasfm <= b < ibas:
                depths.append(flooded)
    depths.sort(reverse=True)
    depmax = depths[0]
    depths = [depmax - d for d in depths]
    cellside = REAL(cellside)
    cellarea = cellside * cellside
    curve = [complex(0.0, float(zsill - depmax))]
    prev_vol = REAL(0.0)
    for i in range(1, len(depths)):
        vol = prev_vol + REAL(i) * (depths[i] - depths[i - 1]) * cellarea
        pair = complex(float(vol), float(zsill - depmax + depths[i]))
        prev_vol = vol
        if pair != curve[-1]:
            curve.append(pair)
    return np.array(curve, COMPLEX)
