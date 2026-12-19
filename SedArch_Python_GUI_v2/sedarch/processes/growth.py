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
"""In-situ growth of sediment (carbonates, aggradation)."""

from __future__ import annotations

import numpy as np

from .._jit import njit
from ..core.grid_ops import (interpolate_value, interpolate_values,
                             max_curve_rate, smooth5)
from ..core.packed import Packed
from ..core.sediment_column import SedColumn
from ..numerics import REAL

TURBIDITY_PASSES = 25  # smoothing of the turbidity: about 3.5 cells around


def grow_sediment(top, columns, timebeg, timeend, sealevel_curve, groups,
                  erg_map, turbidity_map=None, st=None, fuzzy=None) -> bool:
    """Grow or accumulate sediments in situ (top and columns in place) for
    the growth groups (config.GrowthGroup); erg_map is the wave energy
    (used by the energy curves) or an empty grid, turbidity_map the
    turbidity (used by the clarity curves) or None. The nodes are processed
    together; every node gets the same operations in the same
    order. st: the record of the explicit schemes (model/stability.py;
    None: not recorded). fuzzy: (sets, rules, cellside) of the
    [[fuzzy_rule]]s (processes/fuzzy.py) or None; a group with rules grows
    at the rate they give (times its factor, time curve and map) for the
    surface as growth starts in the step and the sea level in its middle,
    wherever it is under water."""
    timebeg = REAL(timebeg)
    timeend = REAL(timeend)
    timeinc = timeend - timebeg
    timeavg = (timebeg + timeend) / REAL(2.0)
    factors = [REAL(0) + REAL(g.factor) * timeinc *
               interpolate_value(g.time_curve, timeavg, 1.0) for g in groups]
    nsed = SedColumn.nsed
    nx, ny = top.shape
    numinct = 100
    need = 100.0  # increments wanted
    topmin = top.min()
    topmax = top.max()
    toprange = topmax - topmin
    if toprange > 0:
        ncells = max(nx, ny)
        searate = max_curve_rate(sealevel_curve)
        numinct = int(REAL(ncells) * searate * timeinc / toprange * REAL(2))
        need = np.floor(float(ncells) * float(searate) * float(timeinc) /
                          float(toprange) * 2)
    most = st.cap(1000) if st is not None else 1000
    numinct = min(max(numinct, 1), most)
    if st is not None:
        st.record(6, numinct, 0, 0, need)  # growth (model/stability.py)

    useerg = erg_map is not None and erg_map.shape == (nx, ny)
    useturb = turbidity_map is not None and turbidity_map.shape == (nx, ny)
    maps = [g.map if g.map is not None and g.map.shape == (nx, ny) else None
            for g in groups]
    ids = [int(REAL(g.sed_id) + REAL(0.5)) - 1 for g in groups]

    # Top layers of all columns (only growth changes them meanwhile)
    tops = np.empty((nx, ny, nsed), REAL)
    for iy in range(ny):
        for ix in range(nx):
            tops[ix, iy] = columns(ix, iy).layers[-1]

    ergfac = [interpolate_values(g.energy_curve, erg_map, 1.0)
              if useerg else None for g in groups]
    turbfac = [interpolate_values(g.clarity_curve, turbidity_map, 1.0)
               if useturb else None for g in groups]
    fuzzrate = {}
    if fuzzy is not None:
        from .fuzzy import infer, slope_degrees
        sets, rules, cellside = fuzzy
        sea_mid = float(interpolate_value(sealevel_curve, timeavg, 0.0))
        inputs = {'water_depth': sea_mid - np.asarray(top, float),
                  'slope': slope_degrees(top, cellside),
                  'wave_energy': (np.asarray(erg_map, float) if useerg
                                  else np.zeros((nx, ny))),
                  'clastic_rate': (np.asarray(turbidity_map, float)
                                   if useturb else np.zeros((nx, ny)))}
        for ig in range(len(groups)):
            rs = [(c, t) for gi, c, t in rules if gi == ig]
            if rs:
                fuzzrate[ig] = infer(sets, rs, inputs).astype(REAL)
    fnum = REAL(numinct)
    for inct in range(numinct):
        time = timebeg + timeinc / fnum * (REAL(inct) + REAL(0.5))
        sea = interpolate_value(sealevel_curve, time, 0.0)
        rel_level = top - sea
        load = np.zeros((nsed, nx, ny), REAL)
        for ig, g in enumerate(groups):
            load_group = np.full((nx, ny), factors[ig] / fnum, REAL)
            if ig in fuzzrate:
                load_group *= np.where(rel_level < 0, fuzzrate[ig],
                                       REAL(0)).astype(REAL)
                if maps[ig] is not None:
                    load_group *= maps[ig]
                load[ids[ig]] += load_group
                continue
            load_group *= interpolate_values(g.level_curve, rel_level, 1.0)
            if maps[ig] is not None:
                load_group *= maps[ig]
            if useerg:
                load_group *= ergfac[ig]
            if useturb:
                load_group *= turbfac[ig]
            load[ids[ig]] += load_group
        totalload = np.zeros((nx, ny), REAL)
        for is_ in range(nsed):
            totalload += load[is_]
        mask = totalload >= 0
        for is_ in range(nsed):
            tops[:, :, is_][mask] += load[is_][mask]
        top[mask] += totalload[mask]

    for iy in range(ny):
        for ix in range(nx):
            columns(ix, iy).layers[-1][:] = tops[ix, iy]
    return True


def growth_uses_clarity(groups, fuzzy_sets=None, fuzzy_rules=()) -> bool:
    """Whether any active group has a clarity curve, or a fuzzy rule reads
    the clastic rate"""
    if any(fuzzy_sets[n][0] == 'clastic_rate'
           for _, conds, _ in fuzzy_rules for n, _ in conds):
        return True
    return any(g.factor != 0 and g.clarity_curve is not None and
               len(g.clarity_curve) for g in groups)


@njit
def _clastic(sed, nlay, nsed, grown, nx, ny, thick):
    for iy in range(ny):
        for ix in range(nx):
            c = iy * nx + ix
            total = 0.0
            for layer in range(1, nlay[c]):
                for i in range(nsed):
                    if not grown[i]:
                        total += np.float64(sed[c, layer, i])
            thick[ix, iy] = total


def clastic_thickness(columns, groups, nx, ny):
    """Thickness (m) of the sediment that is not grown (no group's sed_id),
    above the basement, at each node"""
    nsed = SedColumn.nsed
    grown = np.zeros(nsed, np.bool_)
    ng = SedColumn.ngroup  # All copies of a grown class
    for g in groups:
        id1 = int(REAL(g.sed_id) + REAL(0.5)) - 1
        if 0 <= id1 < nsed:
            for t in range(ng):
                grown[id1 // ng * ng + t] = True
    p = Packed(columns)
    thick = np.zeros((nx, ny), REAL)
    _clastic(p.sed, p.nlay, nsed, grown, nx, ny, thick)
    return thick


def turbidity_map(columns, groups, top, sealevel, before, duration):
    """Turbidity (m/ka): the rate at which sediment that is not grown built
    up under water in the step, spread out by smoothing"""
    nx, ny = top.shape
    turb = clastic_thickness(columns, groups, nx, ny)
    duration = REAL(duration)
    if duration <= 0 or before is None or before.size != turb.size:
        return np.zeros((nx, ny), REAL)
    rate = ((turb - before) / duration).astype(REAL)
    turb = np.where((top < REAL(sealevel)) & (rate > 0), rate,
                    REAL(0.0)).astype(REAL)
    for _ in range(TURBIDITY_PASSES):
        turb = smooth5(turb)
    return turb
