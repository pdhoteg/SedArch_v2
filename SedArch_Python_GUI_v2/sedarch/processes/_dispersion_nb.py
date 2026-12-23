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
"""Compiled (numba) dispersion increments.

The same operations as dispersion_increment() and the SedColumn methods it
calls (erode with the extra top layer, remove, deposit_all, merge of the top
layer), in the same order, on the columns packed into one array:
sed[c, layer, is] with c = iy * nx + ix. Every value stays in the engine's
float type (numerics.REAL; no other literal or integer enters a float
expression), so the results are the same bit for bit.

Used by dispersion.py when numba is available; otherwise the plain Python
code runs.
"""

from __future__ import annotations

import numpy as np

from ..numerics import REAL
from numba import njit



@njit(cache=True)
def _sum(sed, nsed):
    total = REAL(0.0)
    for i in range(nsed):
        total = total + sed[i]
    return total


@njit(cache=True)
def _equiv_of(sed, trans, nsed):
    equiv = REAL(0.0)
    for i in range(nsed):
        equiv = equiv + sed[i] / trans[i]
    return equiv


@njit(cache=True)
def _normalize(sed, nsed):
    norm = sed.copy()
    total = _sum(sed, nsed)
    if total <= 0:
        return norm
    f = REAL(1.0) / total
    for i in range(nsed):
        norm[i] = norm[i] * f
    return norm


@njit(cache=True)
def _trans_mean(sed, trans, nsed):
    normfrac = _normalize(sed, nsed)
    fnum = REAL(1.0)
    fdenom = REAL(0.0)
    for i in range(nsed):
        fnum = fnum * trans[i]
        term = normfrac[i]
        for j in range(nsed):
            if j != i:
                term = term * trans[j]
        fdenom = fdenom + term
    if fnum == 0:
        return REAL(0.0)
    if fdenom <= 0:
        return REAL(0.0)
    return fnum / fdenom


@njit(cache=True)
def _class_sum(sed, k, g):
    s = REAL(0.0)
    for t in range(g):
        s = s + sed[k * g + t]
    return s


@njit(cache=True)
def _move_part(sedto, sedfm, k, g, part):
    moved = REAL(0.0)
    for t in range(g):
        i = k * g + t
        x = sedfm[i] * part
        sedfm[i] = sedfm[i] - x
        sedto[i] = sedto[i] + x
        moved = moved + x
    return moved


@njit(cache=True)
def _move_all(sedto, sedfm, k, g):
    moved = REAL(0.0)
    for t in range(g):
        i = k * g + t
        sedto[i] = sedto[i] + sedfm[i]
        moved = moved + sedfm[i]
        sedfm[i] = REAL(0.0)
    return moved


@njit(cache=True)
def _trans_mean_groups(sed, trans, nsed, g):
    nclass = nsed // g
    total = _sum(sed, nsed)
    fnum = REAL(1.0)
    fdenom = REAL(0.0)
    for k in range(nclass):
        fnum = fnum * trans[k * g]
        cs = _class_sum(sed, k, g)
        term = cs / total if total > 0 else cs
        for j in range(nclass):
            if j != k:
                term = term * trans[j * g]
        fdenom = fdenom + term
    if fnum == 0:
        return REAL(0.0)
    if fdenom <= 0:
        return REAL(0.0)
    return fnum / fdenom


@njit(cache=True)
def _remove_groups(top, load, equiv, trans, iord, g):
    transferred = REAL(0.0)
    ind = iord.shape[0]
    while ind != 0 and equiv > 0:
        ind -= 1
        k = iord[ind]
        tr = trans[k * g]
        have = _class_sum(top, k, g)
        if have / tr > equiv:
            transferred = transferred - _move_part(load, top, k, g,
                                                   equiv * tr / have)
            equiv = REAL(0.0)
            break
        equiv = equiv - have / tr
        transferred = transferred - _move_all(load, top, k, g)
    return transferred, equiv


@njit(cache=True)
def _remove(top, load, equiv, trans, iord, nsed):
    if iord.shape[0] < nsed:  # Provenance groups
        return _remove_groups(top, load, equiv, trans, iord,
                              nsed // iord.shape[0])
    transferred = REAL(0.0)
    ind = nsed
    while ind != 0 and equiv > 0:
        ind -= 1
        k = iord[ind]
        tr = trans[k]
        s = top[k]
        if s / tr > equiv:
            take = equiv * tr
            top[k] = s - take
            load[k] = load[k] + take
            transferred = transferred - take
            equiv = REAL(0.0)
            break
        equiv = equiv - s / tr
        load[k] = load[k] + s
        transferred = transferred - s
        top[k] = REAL(0.0)
    return transferred, equiv


@njit(cache=True)
def _is_empty(sed, nsed):
    for i in range(nsed):
        if sed[i] != 0:
            return False
    return True


@njit(cache=True)
def _erode(col, nlay, load, equiv, trans, iord, nsed, erodmax):
    """SedColumn.erode(load, equiv, True, erodmax); returns
    (transferred, lowest layer changed)"""
    one = REAL(1.0)
    layer = nlay - 1
    lowest = layer
    transferred, equiv = _remove(col[layer], load, equiv, trans, iord, nsed)
    if equiv == 0:
        return transferred, lowest
    while layer != 0:
        layer -= 1
        sed = col[layer]
        if layer > 0 and _is_empty(sed, nsed):
            continue
        lowest = layer
        eqthick = _equiv_of(sed, trans, nsed)
        thick = _sum(sed, nsed)
        if eqthick > equiv:
            if layer == 0:
                if iord.shape[0] < nsed:
                    transmean = _trans_mean_groups(sed, trans, nsed,
                                                   nsed // iord.shape[0])
                else:
                    transmean = _trans_mean(sed, trans, nsed)
                totalload = equiv * transmean
                if -(transferred - totalload) > erodmax:
                    totalload = erodmax + transferred
                transferred = transferred - totalload
                basefrac = _normalize(sed, nsed)
                for i in range(nsed):
                    load[i] = load[i] + basefrac[i] * totalload
            else:
                frac = equiv / eqthick
                if -(transferred - thick * frac) > erodmax and thick > 0:
                    frac = (erodmax + transferred) / thick
                transferred = transferred - thick * frac
                f1 = one - frac
                for i in range(nsed):
                    load[i] = load[i] + sed[i] * frac
                    sed[i] = sed[i] * f1
            break
        frac = one
        if -(transferred - thick) > erodmax and thick > 0:
            frac = (erodmax + transferred) / thick
        equiv = equiv - eqthick * frac
        for i in range(nsed):
            load[i] = load[i] + sed[i] * frac
        transferred = transferred - thick * frac
        f1 = one - frac
        for i in range(nsed):
            sed[i] = sed[i] * f1
    return transferred, lowest


@njit(cache=True)
def _delt4(top, ix, iy, nx, ny, out):
    zero = REAL(0.0)
    c = top[ix, iy]
    out[0] = zero if ix == 0 else top[ix - 1, iy] - c
    out[1] = zero if iy == 0 else top[ix, iy - 1] - c
    out[2] = zero if ix == nx - 1 else top[ix + 1, iy] - c
    out[3] = zero if iy == ny - 1 else top[ix, iy + 1] - c


@njit(cache=True)
def increment(topused, sed, nlay, lowest, coeffs, hascoeffs, coeff, trans,
              iord, erodmax, merge):
    """One dispersion increment; returns the new top. lowest[c] is lowered
    to the lowest layer changed in column c."""
    nx, ny = topused.shape
    nsed = sed.shape[2]
    zero = REAL(0.0)
    one = REAL(1.0)
    topnew = topused.copy()
    ixdif = (-1, 0, 1, 0)
    iydif = (0, -1, 0, 1)
    diff4 = np.zeros(4, REAL)
    equiv4 = np.zeros(4, REAL)
    load = np.zeros(nsed, REAL)

    # Inflow and outflow counts; nodes with outflows and no inflows
    numunin = np.zeros((nx, ny), np.int32)
    numunou = np.zeros((nx, ny), np.int32)
    cap = 4 * nx * ny + 4
    todo_x = np.empty(cap, np.int64)
    todo_y = np.empty(cap, np.int64)
    ntodo = 0
    for iy in range(ny):
        for ix in range(nx):
            _delt4(topused, ix, iy, nx, ny, diff4)
            nin = 0
            nou = 0
            for it in range(4):
                if diff4[it] < 0:
                    nou += 1
                elif diff4[it] > 0:
                    nin += 1
            numunin[ix, iy] = nin
            numunou[ix, iy] = nou
            if nou > 0 and nin == 0:
                todo_x[ntodo] = ix
                todo_y[ntodo] = iy
                ntodo += 1

    next_x = np.empty(cap, np.int64)
    next_y = np.empty(cap, np.int64)
    while ntodo > 0:
        if 4 * ntodo + 4 > next_x.shape[0]:
            next_x = np.empty(4 * ntodo + 4, np.int64)
            next_y = np.empty(4 * ntodo + 4, np.int64)
        nnext = 0
        for n in range(ntodo):
            ix = todo_x[n]
            iy = todo_y[n]
            coeff_center = coeffs[ix, iy] if hascoeffs else one
            _delt4(topused, ix, iy, nx, ny, diff4)
            for it in range(4):
                d = diff4[it]
                equiv4[it] = d * coeff * coeff_center if d < 0 else zero
            equivtot = equiv4[0] + equiv4[1] + equiv4[2] + equiv4[3]
            for i in range(nsed):
                load[i] = zero
            if equivtot < 0:
                c = iy * nx + ix
                tr, low = _erode(sed[c], nlay[c], load, -equivtot, trans,
                                 iord, nsed, erodmax)
                topnew[ix, iy] = topnew[ix, iy] + tr
                if low < lowest[c]:
                    lowest[c] = low
            for it in range(4):
                if diff4[it] >= 0:
                    continue
                iyto = iy + iydif[it]
                ixto = ix + ixdif[it]
                if iyto < 0 or iyto >= ny or ixto < 0 or ixto >= nx:
                    continue
                if equivtot < 0:
                    q = equiv4[it] / equivtot
                    ct = iyto * nx + ixto
                    top = sed[ct, nlay[ct] - 1]
                    transferred = zero
                    for i in range(nsed):
                        transferred = transferred + load[i] * q
                    for i in range(nsed):
                        top[i] = top[i] + load[i] * q
                    topnew[ixto, iyto] = topnew[ixto, iyto] + transferred
                if numunin[ixto, iyto] > 0:
                    numunin[ixto, iyto] -= 1
                if numunin[ixto, iyto] == 0 and numunou[ixto, iyto] > 0:
                    next_x[nnext] = ixto
                    next_y[nnext] = iyto
                    nnext += 1
            numunou[ix, iy] = 0
        todo_x, next_x = next_x, todo_x
        todo_y, next_y = next_y, todo_y
        ntodo = nnext

    if merge:
        for c in range(sed.shape[0]):
            n = nlay[c]
            if n <= 1:
                continue
            a = sed[c, n - 2]
            b = sed[c, n - 1]
            for i in range(nsed):
                a[i] = a[i] + b[i]
                b[i] = zero
            if n - 2 < lowest[c]:
                lowest[c] = n - 2
    return topnew
