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
"""Channel flow: erosion, deposition, rework of channel paths."""

from __future__ import annotations

import math
import sys

import numpy as np

from ..core.geometry import point
from ..core.grid_ops import interpolate_grid, interpolate_value, limit_bottom
from ..core.sediment_column import SedColumn
from .basins import fill_sub_basins, find_sub_basins
from .channel_paths import (avulse_path, build_profile_nodes, down_slope,
                            nodes_nearest_path, path_to_node_path,
                            resample_path, round_path, shift_path,
                            smooth_path)
from .dispersion import Increments
from .. import numerics as nm
from ..numerics import REAL

try:  # compiled profile iterations (same results); plain Python without
    from . import _channels_nb as _nb
except ImportError:  # pragma: no cover
    _nb = None

_ZERO = REAL(0.0)
_ONE = REAL(1.0)
_HALF = REAL(0.5)
_YEAR_S = REAL(3.1E10)  # Seconds in a ka
_PI = REAL(3.1415926)


def _table(t):
    a = np.asarray(t, REAL)
    return a if a.ndim == 2 else a.reshape(0, 0)


def _time_factor(group, timebeg):
    return interpolate_value(group.time_curve, timebeg, 1.0)


def simulate_channels(top, columns, cellside, timebeg, timeend,
                      sealevel_curve, groups, runs, err=sys.stderr):
    """Flow, erosion and deposition of the channel groups
    (config.ChannelGroup). runs[g] is the ChannelRun of group g (events of
    this step, channel paths and loads kept for rework)."""
    timebeg = REAL(timebeg)
    timeend = REAL(timeend)
    timeinc = timeend - timebeg
    sealev_start = interpolate_value(sealevel_curve, timebeg, 0.0)
    sealev_end = interpolate_value(sealevel_curve, timeend, 0.0)
    for ig, (g, r) in enumerate(zip(groups, runs)):
        ok = channel_group(top, columns, cellside, timeinc, sealev_start,
                           sealev_end, REAL(g.factor) * _time_factor(g, timebeg),
                           REAL(g.event_period), REAL(g.event_duration),
                           r.events, _table(g.sources), r.paths, r.loads, err)
        if not ok:
            print(f'ERROR: CHANNEL module: Error in group {ig + 1}', file=err)
            return False
    return True


def channel_group(top, columns, cellside, timeinc, sealev_start, sealev_end,
                  channel_factor, channel_event_period,
                  channel_event_duration, mult, sources, ipath, load_held,
                  err=sys.stderr):
    if mult <= 0:
        return True
    cellside = REAL(cellside)
    timeinc = REAL(timeinc)
    channel_factor = REAL(channel_factor)
    sealevavg = (REAL(sealev_start) + REAL(sealev_end)) * _HALF
    numcols, numrows = top.shape
    numsources = sources.shape[1]
    if numsources <= 0:
        print('ERROR: CHANNEL module: No sources found in group', file=err)

    niter = min(100, max(1, int(timeinc / REAL(5.0))))
    nsed = SedColumn.num_sediments()
    sourcepos = []
    flowin = []
    sedin = []
    for isrc in range(numsources):
        x = sources[0, isrc] / cellside
        y = sources[1, isrc] / cellside
        if x < 0 or x > REAL(numcols) or y < 0 or y > REAL(numrows):
            print(f'ERROR: Source {isrc} out of bounds!', file=err)
            return False
        sourcepos.append(point(x, y))
        flowin.append(sources[2, isrc])
        s = np.zeros(nsed, REAL)
        for is_ in range(nsed):
            if sources.shape[0] > is_ + 3:
                s[is_] = sources[is_ + 3, isrc] / REAL(niter)
        sedin.append(s)

    numchans = numsources * mult
    flowtime_sec = REAL(channel_event_duration)
    flowfact = _ONE
    if flowtime_sec <= 0:
        flowtime_sec = timeinc / REAL(mult) * _YEAR_S
    if flowtime_sec < REAL(1E4):
        flowfact = flowtime_sec / REAL(1E4)
        flowtime_sec = REAL(1E4)
    flowtime = flowtime_sec / _YEAR_S

    for _ in range(niter):
        paths = [[] for _ in range(numchans)]
        ipath[:] = [[] for _ in range(numchans)]
        for isrc in range(numsources):
            flow = flowin[isrc] * flowfact * channel_factor
            topused = top.copy()
            sealevused = REAL(-1E30)
            src = sourcepos[isrc]
            issrcabovesl = bool(
                interpolate_grid(top, src.real, src.imag) > sealevavg)
            issrcsteady = (channel_event_period == 0 and
                           channel_event_duration == 0)
            if issrcsteady:
                limit_bottom(topused, sealevavg, REAL(0.1))
            if issrcabovesl or issrcsteady:
                sealevused = sealevavg
            width = section_width(flow)

            subbas = find_sub_basins(top, src)
            filltime = flowtime - REAL(0.01)
            if filltime < 0:
                filltime = _ZERO
            fill_sub_basins(top, columns, subbas, cellside, filltime,
                            sedin[isrc])

            for imult in range(mult):
                ichan = isrc * mult + imult
                _, path, endedatlow = down_slope(topused, src, sealevused)
                round_path(path)
                smooth_path(path)
                resample_path(path, _ONE, numrows, numcols, False)
                dfact = _ONE - _ONE / (_ONE + width / cellside)
                afact = _ONE
                sfact = REAL(0.1) if issrcabovesl else REAL(0.01)
                factnshift = (_ONE if dfact < REAL(0.5)
                              else REAL(0.5) / (_ONE - dfact))
                numshift = int(factnshift * REAL(len(path)))
                for _ in range(numshift):
                    shift_path(path, topused, cellside, sealevavg, dfact,
                               afact, sfact, endedatlow)
                    avulse_path(path, width / cellside)
                    resample_path(path, _ONE, numrows, numcols, False)
                paths[ichan] = path
                ipath[ichan] = nodes_nearest_path(path, numrows, numcols,
                                                  REAL(100.0))
                advance_channel(top, columns, path, ipath[ichan], sealevused,
                                cellside, channel_factor, flowtime, flow,
                                sedin[isrc], issrcabovesl, issrcsteady)
    return True


def rework_channels(top, columns, cellside, timebeg, timeend, sealev_start,
                    sealev_end, groups, runs):
    """Take up the load of the channel paths of this step (rework)"""
    timebeg = REAL(timebeg)
    timeinc = REAL(timeend) - timebeg
    for g, r in zip(groups, runs):
        rework_channel_group(top, columns, cellside, timeinc,
                             _time_factor(g, timebeg), sealev_start,
                             sealev_end, REAL(g.rework_factor),
                             REAL(g.event_duration), r.events,
                             _table(g.sources), r.paths, r.loads)


def _flow_factor(timeinc, mult, channel_event_duration):
    flowtime_sec = REAL(channel_event_duration)
    flowfact = _ONE
    if flowtime_sec <= 0:
        flowtime_sec = REAL(timeinc) / REAL(mult) * _YEAR_S
    if flowtime_sec < REAL(1E4):
        flowfact = flowtime_sec / REAL(1E4)
    return flowfact


def _source_sealevel(top, sources, isrc, cellside, sealevel):
    if interpolate_grid(top, sources[0, isrc] / cellside,
                        sources[1, isrc] / cellside) > sealevel:
        return sealevel
    return REAL(-1E30)


def rework_channel_group(top, columns, cellside, timeinc, time_factor,
                         sealev_start, sealev_end, channel_rework_factor,
                         channel_event_duration, mult, sources, ipath, load):
    if mult <= 0:
        return
    channel_rework_factor = REAL(channel_rework_factor)
    if channel_rework_factor <= 0:
        return
    channel_rework_factor = channel_rework_factor * REAL(time_factor)
    cellside = REAL(cellside)
    sealevel = (REAL(sealev_start) + REAL(sealev_end)) * _HALF
    numsources = sources.shape[1]
    numchans = numsources * mult
    flowfact = _flow_factor(timeinc, mult, channel_event_duration)
    while len(load) < numchans:
        load.append(SedColumn())
    hundred = REAL(100.0)
    for isrc in range(numsources):
        flowin = flowfact * sources[2, isrc]
        width = section_width(flowin)
        depequiv = section_depth_equiv(width)
        wrel = width / cellside
        sealevelused = _source_sealevel(top, sources, isrc, cellside,
                                        sealevel)
        for imult in range(mult):
            ichan = isrc * mult + imult
            ip = ipath[ichan]
            lc = load[ichan]
            lc.assign(len(ip), 0.0)
            for i, idots in enumerate(ip):
                if not idots:
                    continue
                li = lc[i]
                for nd in idots:
                    seadepth = sealevelused - top[nd.ix, nd.iy]
                    if seadepth > depequiv:
                        continue
                    equiv = -section_depth(wrel, depequiv, nd.d2) / \
                        hundred * channel_rework_factor
                    if seadepth > 0:
                        equiv = equiv * ((depequiv - seadepth) / depequiv)
                    tr = columns(nd.ix, nd.iy).erode(li, -equiv, False)
                    top[nd.ix, nd.iy] = top[nd.ix, nd.iy] + tr


def refill_channels(top, columns, cellside, timebeg, timeend, sealev_start,
                    sealev_end, groups, runs):
    """Put back the load taken up by rework in the previous step"""
    timebeg = REAL(timebeg)
    timeinc = REAL(timeend) - timebeg
    for g, r in zip(groups, runs):
        refill_channel_group(top, columns, cellside, timeinc,
                             _time_factor(g, timebeg), sealev_start,
                             sealev_end, REAL(g.rework_factor),
                             REAL(g.event_duration), r.events,
                             _table(g.sources), r.paths, r.loads)


def refill_channel_group(top, columns, cellside, timeinc, time_factor,
                         sealev_start, sealev_end, channel_rework_factor,
                         channel_event_duration, mult, sources, ipath, load):
    if mult <= 0:
        return
    channel_rework_factor = REAL(channel_rework_factor)
    if channel_rework_factor <= 0:
        return
    channel_rework_factor = channel_rework_factor * REAL(time_factor)
    cellside = REAL(cellside)
    sealevel = (REAL(sealev_start) + REAL(sealev_end)) / REAL(2.0)
    numsources = sources.shape[1]
    flowfact = _flow_factor(timeinc, mult, channel_event_duration)
    hundred = REAL(100.0)
    for isrc in range(numsources):
        flowin = flowfact * sources[2, isrc]
        width = section_width(flowin)
        depequiv = section_depth_equiv(width)
        wrel = width / cellside
        sealevelused = _source_sealevel(top, sources, isrc, cellside,
                                        sealevel)
        for imult in range(mult):
            ichan = isrc * mult + imult
            lc = load[ichan]
            for i, idots in enumerate(ipath[ichan]):
                li = None
                for nd in idots:
                    seadepth = sealevelused - top[nd.ix, nd.iy]
                    if seadepth > depequiv:
                        continue
                    equiv = section_depth(wrel, depequiv, nd.d2) / \
                        hundred * channel_rework_factor
                    if seadepth > 0:
                        equiv = equiv * ((depequiv - seadepth) / depequiv)
                    if equiv == 0:
                        continue
                    if li is None:
                        li = lc[i]
                    tr, _ = columns(nd.ix, nd.iy).deposit(li, equiv)
                    top[nd.ix, nd.iy] = top[nd.ix, nd.iy] + tr


def section_depth(width, depth, x2):
    """Depth at squared distance x2 from the channel centre (negative
    down)"""
    width = REAL(width)
    x = np.sqrt(REAL(x2))
    if abs(x / width) < 1:
        return REAL(float(REAL(depth)) *
                   (math.cos(float(_PI * x / width)) + 1.0) / 2.0)
    return _ZERO


def section_width(flow):
    return np.sqrt(REAL(flow)) * REAL(10.0)


def section_depth_equiv(width):
    return REAL(width) / REAL(30.0)


def advance_channel(top, columns, path, ipath, sealevel, cellside,
                    channel_factor, timeinc, flowin, sedin, issrcabovesl,
                    issrcsteady):
    cellside = REAL(cellside)
    flowin = REAL(flowin)
    cellarea = cellside * cellside
    coefflinsec = REAL(math.pow(float(flowin), 1.2) * 0.5)
    coefflin = REAL(float(coefflinsec) * 3.1E10)
    coeff = coefflin / cellside

    factor = REAL(0.01)
    SedColumn.scale_trans(factor)
    width = section_width(flowin)
    timeinc_std = REAL(0.01)
    # IEEE division (no flow: coeff 0 gives inf)
    with np.errstate(divide='ignore'):
        deltat = REAL(np.divide(np.float64(0.5 * float(cellarea)),
                               np.float64(coeff)))
    niter = int(timeinc_std / deltat)
    if niter < 1:
        niter = 1

    nsed = SedColumn.num_sediments()
    load = np.zeros(nsed, REAL)
    loadtotal = _ZERO
    tsa = timeinc_std / cellarea
    for is_ in range(nsed):
        load[is_] = REAL(sedin[is_]) * _YEAR_S
        load[is_] = load[is_] * tsa
        loadtotal = loadtotal + load[is_]

    nodepath = path_to_node_path(path)
    profile = build_profile_nodes(top, nodepath)
    profnew = profile.copy()
    fact_joint = REAL(float(timeinc_std / REAL(niter) * coeff) * 0.5 /
                     float(cellarea))
    fj = float(fact_joint)
    first = loadtotal * timeinc_std / REAL(niter)
    if _nb is not None and profile.dtype == REAL:
        _nb.profile_iterations(profile, niter, REAL(first), fj * 0.5)
        niter = 0
    for _ in range(niter):
        profnew[0] = profnew[0] + first
        ytrans = (fj * 0.5 * (profile[:-1] - profile[1:]).astype(np.float64)
                  ).astype(REAL)
        profnew[1:] += ytrans
        profnew[:-1] -= ytrans
        profile = profnew.copy()

    totalnetit = _ZERO
    for i, (ix, iy) in enumerate(nodepath):
        totalnetit = totalnetit + (profile[i] - top[ix, iy])

    loaditer = load.copy()
    totalload = SedColumn.sum(load)
    if totalload > 0:
        f = totalnetit / totalload
        for is_ in range(nsed):
            loaditer[is_] = loaditer[is_] * f

    for i, (ix, iy) in enumerate(nodepath):
        hdiff = profile[i] - top[ix, iy]
        if hdiff < 0:
            columns(ix, iy).erode_thickness(loaditer, -hdiff)
        else:
            columns(ix, iy).deposit_thickness(loaditer, hdiff)
        top[ix, iy] = profile[i]

    scoeff = REAL(10000.0)
    timediff = timeinc_std * REAL(100.0)
    numinct = int(REAL(8) * timediff * scoeff * SedColumn.max_trans() /
                  (cellside * cellside)) + 1
    coeff = timediff * scoeff / (cellside * cellside * REAL(numinct))

    nx, ny = top.shape
    widthdif = width * REAL(5.0) / cellside
    distmin2 = np.full((nx, ny), REAL(1.0E30), REAL)
    reach = (int(math.ceil(float(widthdif))) if widthdif < REAL(nx + ny)
             else nx + ny)
    for idx, idy in nodepath:
        ixmin = max(0, idx - reach)
        ixmax = min(nx - 1, idx + reach)
        iymin = max(0, idy - reach)
        iymax = min(ny - 1, idy + reach)
        difx = (REAL(idx) - np.arange(ixmin, ixmax + 1, dtype=REAL))[:, None]
        dify = (REAL(idy) - np.arange(iymin, iymax + 1, dtype=REAL))[None, :]
        d2 = (difx * difx + dify * dify).astype(REAL)
        sub = distmin2[ixmin:ixmax + 1, iymin:iymax + 1]
        np.minimum(sub, d2, out=sub)
    coeffs_map = np.zeros((nx, ny), REAL)
    near = distmin2 < widthdif * widthdif
    if near.any():
        dm_ = np.sqrt(distmin2[near])
        ang = (dm_ * _PI / widthdif).astype(REAL)
        c = nm.cos(ang)
        coeffs_map[near] = ((c + 1.0) / 2.0).astype(REAL)

    topnew = top.copy()
    incs = Increments(columns, coeffs_map)
    for _ in range(numinct):
        topnew = incs.step(topnew, coeffs_map, coeff, False)
    incs.finish()
    top[...] = topnew
    SedColumn.scale_trans(_ONE / factor)
