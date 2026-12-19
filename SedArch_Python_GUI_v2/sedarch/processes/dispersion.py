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
"""Slope and wave dispersion of sediment (diffusion)."""

from __future__ import annotations

import math
import sys

import numpy as np

from ..core.grid_ops import (neighbour_differences, interpolate_value,
                             map_matrix_from_curve,
                             max_curve_val, max_element)
from ..core.sediment_column import SedColumn
from ..numerics import REAL

_ZERO = REAL(0.0)
_ONE = REAL(1.0)
_IXDIF = (-1, 0, 1, 0)
_IYDIF = (0, -1, 0, 1)

try:  # compiled increments (same results); plain Python without numba
    from . import _dispersion_nb as _nb
except ImportError:  # pragma: no cover
    _nb = None


class Increments:
    """Runs dispersion increments on a ColumnGrid.

    With numba the columns are packed into one array for the
    increments and the layers that changed are copied back by finish()."""

    def __init__(self, columns, coeffs_map):
        self.columns = columns
        self.packed = (_nb is not None and coeffs_map is not None and
                       coeffs_map.dtype == REAL and SedColumn.nsed > 0)
        if not self.packed:
            return
        cols = columns.cols
        n = len(cols)
        nlay = np.array([len(c.layers) for c in cols], np.int64)
        self.nlay = nlay
        self.sed = np.zeros((n, int(nlay.max()), SedColumn.nsed), REAL)
        for c, col in enumerate(cols):
            self.sed[c, :nlay[c]] = col.layers
        self.lowest = nlay - 1
        self.trans = np.ascontiguousarray(SedColumn.trans_, REAL)
        self.iord = np.array(SedColumn.iord_, np.int64)

    def step(self, topused, coeffs_map, coeff, merge=True):
        if not self.packed or topused.dtype != REAL or \
                coeffs_map.dtype != REAL:
            if self.packed:  # not expected: go back to the columns
                self.finish()
            return dispersion_increment(topused, self.columns, coeffs_map,
                                        coeff, merge)
        topnew = _nb.increment(topused, self.sed, self.nlay, self.lowest,
                               coeffs_map, coeffs_map.size > 0, REAL(coeff),
                               self.trans, self.iord, REAL(1.0e30), merge)
        _check_finite(topnew, topused)
        return topnew

    def finish(self):
        """Copy the changed layers back into the columns"""
        if not self.packed:
            return
        self.packed = False
        sed = self.sed
        for c, col in enumerate(self.columns.cols):
            layers = col.layers
            for k in range(int(self.lowest[c]), int(self.nlay[c])):
                layers[k][:] = sed[c, k]


def count_node_types(top):
    """(inflows, outflows, nodes with outflows and no inflows)"""
    nx, ny = top.shape
    numunin = np.zeros((nx, ny), np.int32)
    numunou = np.zeros((nx, ny), np.int32)
    nodes = []
    # Vectorised counts, same as count_in_out_flows per node
    c = top
    nin = np.zeros((nx, ny), np.int32)
    nou = np.zeros((nx, ny), np.int32)
    d = c[:-1, :] - c[1:, :]  # left neighbour - node, for nodes 1..nx-1
    nin[1:, :] += d > 0
    nou[1:, :] += d < 0
    d = c[:, :-1] - c[:, 1:]  # bottom neighbour - node
    nin[:, 1:] += d > 0
    nou[:, 1:] += d < 0
    d = c[1:, :] - c[:-1, :]  # right neighbour - node
    nin[:-1, :] += d > 0
    nou[:-1, :] += d < 0
    d = c[:, 1:] - c[:, :-1]  # top neighbour - node
    nin[:, :-1] += d > 0
    nou[:, :-1] += d < 0
    numunin[:] = nin
    numunou[:] = nou
    start = (nou > 0) & (nin == 0)
    for iy in range(ny):
        for ix in np.nonzero(start[:, iy])[0]:
            nodes.append((int(ix), iy))
    return numunin, numunou, nodes


# Explicit limit of the diffusion number of the five-point scheme
_EXPLICIT_LIMIT = 0.25


def _stable_increments(timeinc, max_coeff, cellside):
    """Increments that keep the explicit scheme stable for the largest
    dispersion coefficient: a diffusion number of at most 1/4 per increment
    (rounded up), at least 5"""
    with np.errstate(invalid='ignore', over='ignore'):
        n = np.ceil(REAL(4) * REAL(timeinc) * REAL(100.0) *
                    SedColumn.max_trans() * REAL(max_coeff) /
                    (REAL(cellside) * REAL(cellside)))
    if not n < 1.0e8:  # also a non-number
        return 100000000 if n > 0 else 5
    return max(int(n), 5)


def _increments(numinct, timeinc, max_coeff, cellside, st):
    """Increments with a largest diffusion number of an increment set by
    [stability] (never fewer than numinct, the scheme's own count)"""
    if st is None or not st.diffusion_number() > 0:
        return numinct
    r = float(timeinc) * 100.0 * float(SedColumn.max_trans()) * \
        float(max_coeff) / (float(cellside) * float(cellside))
    need = math.ceil(r / float(st.diffusion_number()))
    if need > numinct:
        return 100000000 if need > 1.0e8 else int(need)
    return numinct


def _count_reversals(before, after, st):
    """Ties between neighbours (along x and y) that one increment turned
    the other way round by more than 1 cm"""
    b = before.astype(np.float64)
    a = after.astype(np.float64)
    ties = reversed_ = 0
    worst = 0.0
    for d0, d1 in ((b[:-1, :] - b[1:, :], a[:-1, :] - a[1:, :]),
                   (b[:, :-1] - b[:, 1:], a[:, :-1] - a[:, 1:])):
        ties += d0.size
        turned = (d0 * d1 < 0) & (np.abs(d1) > 0.01)
        n = int(np.count_nonzero(turned))
        if n:
            reversed_ += n
            worst = max(worst, float(np.abs(d1[turned]).max()))
    st.reversals(ties, reversed_, worst)


def disperse_sediment(top, columns, cellside, timebeg, timeend,
                      sealevel_curve, groups, st=None) -> bool:
    """Move sediments by slope dispersion (top and columns in place) for
    the dispersion groups (config.DispersionGroup); st: the record of the
    explicit schemes (model/stability.py; None: not recorded)"""
    if all(g.factor == 0 for g in groups):
        return True
    timebeg = REAL(timebeg)
    timeend = REAL(timeend)
    cellside = REAL(cellside)
    timeinc = timeend - timebeg
    time = (timebeg + timeend) / REAL(2.0)
    sealev_start = interpolate_value(sealevel_curve, timebeg, 0.0)
    sealev_end = interpolate_value(sealevel_curve, timeend, 0.0)
    scoeff = REAL(100.0)

    max_disp_sum = _ZERO
    for g in groups:
        max_disp_level = max_curve_val(g.level_curve)
        if max_disp_level <= 0:
            max_disp_level = _ONE
        max_disp_map = _ONE
        if g.map is not None and max_element(g.map) > 0:
            max_disp_map = max_element(g.map)
        factor = REAL(g.factor) * interpolate_value(g.time_curve, time, 1.0)
        max_disp_sum = max_disp_sum + factor * max_disp_level * max_disp_map
    numinct = _increments(_stable_increments(timeinc, max_disp_sum,
                                             cellside),
                          timeinc, max_disp_sum, cellside, st)
    coeff = timeinc * scoeff / (cellside * cellside * REAL(numinct))

    columns.add_empty_layer()
    columns.add_empty_layer()

    def group_map(g, sealevelused):
        if len(g.level_curve):
            gm = (top - sealevelused).astype(REAL)
            map_matrix_from_curve(g.level_curve, gm)
        else:
            gm = np.ones(top.shape, REAL)
        if g.map is not None:
            gm *= g.map
        if len(g.time_curve):
            gm *= interpolate_value(g.time_curve, time, 1.0)
        gm *= REAL(g.factor)
        return gm

    # Coefficient maps of the groups that do not depend on the water depth
    fixed = [None if len(g.level_curve) else group_map(g, _ZERO)
             for g in groups]
    all_fixed = all(f is not None for f in fixed)

    topnew = top.copy()
    coeffs_map = None
    incs = None
    number = 0.0  # largest diffusion number of an increment
    fnum = REAL(numinct)
    for inct in range(numinct):
        sealevelused = sealev_start + (sealev_end - sealev_start) / fnum * \
            (REAL(inct) + REAL(0.5))
        if inct == 0 or not all_fixed:
            coeffs_map = np.zeros(top.shape, REAL)
            for g, f in zip(groups, fixed):
                coeffs_map += f if f is not None else group_map(g,
                                                                sealevelused)
        if incs is None:
            incs = Increments(columns, coeffs_map)
        if st is not None:
            if inct == 0 or not all_fixed:
                number = max(number, float(coeff) * float(coeffs_map.max()) *
                             float(SedColumn.max_trans()))
            before = topnew.copy()
        topnew = incs.step(topnew, coeffs_map, coeff)
        if st is not None:
            _count_reversals(before, topnew, st)
    if incs is not None:
        incs.finish()
    if st is not None:
        from ..model.stability import DISPERSION
        st.record(DISPERSION, numinct, number, _EXPLICIT_LIMIT, 0)

    if any(g.wave_base > 0 for g in groups):
        wave_base_pass(topnew, columns, cellside, sealev_end, timeinc,
                       groups)
        columns.merge_top_layer()
    columns.remove_top_layer()
    topnew -= top
    top += topnew
    return True


def _shore_distance(top, sea, cellside):
    """Distance (m) over the water from the nearest land cell (inf where
    no land is reached; 0 on land)"""
    import heapq
    nx, ny = top.shape
    wet = top < sea
    dist = np.where(wet, np.inf, 0.0)
    heap = []
    for ix, iy in zip(*np.nonzero(~wet)):
        heapq.heappush(heap, (0.0, int(ix), int(iy)))
    steps = [(dx, dy, math.hypot(dx, dy)) for dx in (-1, 0, 1)
             for dy in (-1, 0, 1) if dx or dy]
    while heap:
        d, ix, iy = heapq.heappop(heap)
        if d > dist[ix, iy]:
            continue
        for dx, dy, f in steps:
            jx, jy = ix + dx, iy + dy
            if 0 <= jx < nx and 0 <= jy < ny and wet[jx, jy]:
                dn = d + f * float(cellside)
                if dn < dist[jx, jy]:
                    dist[jx, jy] = dn
                    heapq.heappush(heap, (dn, jx, jy))
    return dist


def wave_base_pass(top, columns, cellside, sea, timeinc, groups):
    """Wave base of [[dispersion]] (top and columns in place): the sea
    floor shallower than the wave base is eroded down to it (at most
    wave_erosion_rate x step), and nothing is laid above it. The wave base
    is wave_base below sea level, reached shoreface_length from the
    shoreline along depth ~ distance^(2/3). The load goes down the steepest
    path over the sea floor and is laid where there is room below the wave
    base, or in the first hollow; it never goes onto land. Mass is kept."""
    wb = max(float(g.wave_base) for g in groups)
    rates = [float(g.wave_erosion_rate) for g in groups
             if g.wave_base > 0 and g.wave_erosion_rate > 0]
    cap = max(rates) * float(timeinc) if rates else 1.0e30
    length = max(float(g.shoreface_length) for g in groups)
    sea = float(sea)
    nx, ny = top.shape
    z0 = top.astype(np.float64)
    wet = z0 < sea
    if not wet.any():
        return
    depth = np.full((nx, ny), wb)
    if length > 0:
        d = _shore_distance(z0, sea, cellside)
        depth = wb * np.minimum(1.0, d / length) ** (2.0 / 3.0)
    ceiling = sea - depth
    nsed = SedColumn.nsed
    loads = np.zeros((nx, ny, nsed), REAL)
    cols = columns.cols
    cnx = columns.nx
    order = np.argsort(-z0, axis=None, kind='stable')
    for k in order:
        ix, iy = divmod(int(k), ny)
        if not wet[ix, iy]:
            continue
        col = cols[iy * cnx + ix]
        load = loads[ix, iy]
        excess = float(top[ix, iy]) - ceiling[ix, iy]
        if excess > 0:
            top[ix, iy] += col.erode(load, 1.0e30, False, min(excess, cap))
        room = ceiling[ix, iy] - float(top[ix, iy])
        total = float(SedColumn.sum(load))
        if total <= 0:
            continue
        if room > 0:
            laid, _ = col.deposit_thickness(load, min(room, total), False)
            top[ix, iy] += laid
            if float(SedColumn.sum(load)) <= 0:
                continue
        best, bx, by = z0[ix, iy], -1, -1
        for dx, dy in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            jx, jy = ix + dx, iy + dy
            if 0 <= jx < nx and 0 <= jy < ny and wet[jx, jy] and \
                    z0[jx, jy] < best:
                best, bx, by = z0[jx, jy], jx, jy
        if bx < 0:  # a hollow or the grid edge: lay it all here
            top[ix, iy] += col.deposit_all(load)
        else:
            loads[bx, by] += load
            load[:] = 0


def disperse_by_waves(top, columns, cellside, timebeg, timeend,
                      time_sealevel_curve, wave_sed_factor,
                      wave_erg_map, st=None) -> bool:
    """Move sediments according to wave energy (top and columns in place)"""
    timebeg = REAL(timebeg)
    timeend = REAL(timeend)
    cellside = REAL(cellside)
    wave_sed_factor = REAL(wave_sed_factor)
    timeinc = timeend - timebeg
    scoeff = REAL(100.0)
    emax = wave_erg_map.max() if wave_erg_map.size else REAL('nan')
    max_disp_sum = emax * wave_sed_factor
    numinct = _stable_increments(timeinc, max_disp_sum, cellside)
    if wave_erg_map.size:
        numinct = _increments(numinct, timeinc, max_disp_sum, cellside, st)
    coeff = timeinc * scoeff / (cellside * cellside * REAL(numinct))

    columns.add_empty_layer()
    columns.add_empty_layer()
    if not wave_erg_map.size:
        return False
    coeffs_map = wave_erg_map
    topnew = wave_erg_map.copy()
    c = coeff * wave_sed_factor
    incs = Increments(columns, coeffs_map)
    for _ in range(numinct):
        topnew = incs.step(topnew, coeffs_map, c)
    incs.finish()
    if st is not None:
        from ..model.stability import WAVE_DISPERSION
        st.record(WAVE_DISPERSION, numinct, float(coeff) *
                  float(wave_sed_factor) * float(emax) *
                  float(SedColumn.max_trans()), _EXPLICIT_LIMIT, 0)
    columns.remove_top_layer()
    topnew -= wave_erg_map
    top += topnew
    return True


def dispersion_increment(topused, columns, coeffs_map, coeff, merge=True):
    """One increment of sediment movement; returns the new top.

    Nodes are processed from the highest down: a node is processed once all
    its inflows are; it erodes what its outflows carry (in proportion to the
    level differences) and deposits it into the top layer of its lower
    neighbours."""
    nx, ny = topused.shape
    topnew = topused.copy()
    numunin, numunou, nodestodo = count_node_types(topused)
    nsed = SedColumn.nsed
    load = np.zeros(nsed, REAL)
    coeff = REAL(coeff)
    hascoeffs = coeffs_map is not None and coeffs_map.size > 0
    cols = columns.cols
    cnx = columns.nx
    rounds = 0
    while nodestodo:
        nodesnext = []
        for ix, iy in nodestodo:
            coeff_center = coeffs_map[ix, iy] if hascoeffs else _ONE
            diff4 = neighbour_differences(topused, ix, iy)
            equiv4 = [d * coeff * coeff_center if d < 0 else _ZERO
                      for d in diff4]
            equivtot = equiv4[0] + equiv4[1] + equiv4[2] + equiv4[3]
            load[:] = 0
            if equivtot < 0:
                topnew[ix, iy] += cols[iy * cnx + ix].erode(load, -equivtot,
                                                            True)
            for it in range(4):
                if diff4[it] >= 0:
                    continue
                iyto = iy + _IYDIF[it]
                ixto = ix + _IXDIF[it]
                if iyto < 0 or iyto >= ny or ixto < 0 or ixto >= nx:
                    continue
                if equivtot < 0:
                    partial = load * (equiv4[it] / equivtot)
                    topnew[ixto, iyto] += \
                        cols[iyto * cnx + ixto].deposit_all(partial)
                if numunin[ixto, iyto] > 0:
                    numunin[ixto, iyto] -= 1
                if numunin[ixto, iyto] == 0 and numunou[ixto, iyto] > 0:
                    nodesnext.append((ixto, iyto))
            numunou[ix, iy] = 0
        nodestodo = nodesnext
        rounds += 1

    _check_finite(topnew, topused)

    if merge:
        columns.merge_top_layer()
    return topnew


def _check_finite(topnew, topused):
    bad = ~np.isfinite(topnew)
    if bad.any():
        # First non-number in column-major order (x fastest)
        idx = np.argwhere(bad.T)[0]
        irow, icol = int(idx[0]), int(idx[1])
        print(f'WARNING: dispersion: top has a non-number at row {irow}, '
              f'column {icol}', file=sys.stderr)
        print('  Reduce dispersion factor', file=sys.stderr)
        topnew[icol, irow] = topused[icol, irow]
