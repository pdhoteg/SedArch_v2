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
"""Coastal high-energy events (tsunami or storm surge) in a run.

At each event time:
1. Flow over the land. The water surface stands shore_flow_depth above sea
   level at the shoreline and falls linearly to sea level at
   inundation_distance (distance over the land from the sea, along the grid,
   8 neighbours). Flow depth h = surface - ground; the flow reaches a land
   cell through wet cells only. Speed U = Froude sqrt(g h).
2. Source. The shoreface (sea cells no deeper than source_depth) loses
   source_thickness of its top sediment; the load is shared equally among
   the wet shore cells (land cells next to the sea).
3. Advection and settling (after Moore et al. 2007). The water over each
   wet cell at the height of the event came from the shore, along the
   shortest path, carrying the load at one concentration (load / volume of
   water on the land). Crossing a cell k over a length ds, class i loses
   the share 1 - exp(-w_i ds / (U_k h_k)) to the bed of k (w_i settling
   velocity); the rest settles on its own cell when the flow stops. So the
   sheet thins with the flow depth and fines landward, coarse classes
   close to the shore, and all the load is laid down.
The sheet goes into the top layer of the step.

Inland floods ([[highEnergyEvents.flood]]): the peak discharge enters at
(x, y) and is routed down the surface with the sheet-flow scheme (8
neighbours, depressions filled) for the flood duration; each cell erodes
or lays down sediment towards the capacity
    transport_factor * Q * S * duration / cell area   (m)
(Q discharge, S slope), fine classes go to the sea as a plume. Flow depth
and speed along the path come from Manning's equation in a channel of
channel_width (floods.manning_depth), the local slope at least 1e-4.

Maps of the step: HEE_DEPOSIT and HEE_EROSION (m, all events of the step),
HEE_FLOW_DEPTH and HEE_SPEED (largest of the events of the step).
"""

from __future__ import annotations

import heapq
import math
import sys

import numpy as np

from ..core.strata import lay_column, take_column, top_fractions_column
from ..io.records import Record
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes.base import Process, move_grid
from .floods import manning_depth
from .physics import G, SETTLING

MAPS = ('HEE_DEPOSIT', 'HEE_EROSION', 'HEE_FLOW_DEPTH', 'HEE_SPEED')
_NB = [(-1, 0, 1.0), (1, 0, 1.0), (0, -1, 1.0), (0, 1, 1.0),
       (-1, -1, math.sqrt(2)), (1, -1, math.sqrt(2)),
       (-1, 1, math.sqrt(2)), (1, 1, math.sqrt(2))]


def events_on(s) -> bool:
    return bool(s.on)


def settling_velocities(diameters_mm, s, ngroup):
    """Settling velocity (m/s) of every sediment entry (classes repeated
    for provenance groups)"""
    f = SETTLING[s.settling]
    d = np.asarray(diameters_mm, float) * 1e-3
    w = np.array([float(f(x, s.grain_density)) for x in d])
    return np.repeat(w, ngroup)


def flow_over_land(top, sea, s, cs, roughness=None):
    """Distance from the sea (m, inf where dry), flow depth (m), speed
    (m/s), the cell each wet cell is reached from (-1 for shore cells, as
    flat index ix + iy nx) and the wet cells in order of distance.

    flow_surface "linear": the water surface falls linearly from
    shore_flow_depth above sea level at the shore to runup_height at
    inundation_distance. "friction": it falls along the flow path by the
    Manning friction slope of the flow, Fr^2 g n^2 / h^(1/3) (n the land
    roughness, h the depth, speed Fr sqrt(g h)), until the depth is 0;
    the inundation and run-up are then results."""
    if getattr(s, 'flow_surface', 'linear') == 'friction':
        return _friction_flow(top, sea, s, cs, roughness)
    nx, ny = top.shape
    z = np.asarray(top, float)
    wet_sea = z < sea
    dist = np.full((nx, ny), np.inf)
    depth = np.zeros((nx, ny))
    parent = np.full((nx, ny), -1, np.int64)
    heap = []
    h0, r, hr = s.shore_flow_depth, s.inundation_distance, s.runup_height

    def depth_at(ix, iy, d):
        if d >= r:
            return 0.0
        return sea + h0 + (hr - h0) * d / r - z[ix, iy]

    for ix in range(nx):
        for iy in range(ny):
            if wet_sea[ix, iy]:
                continue
            for dx, dy, _ in _NB[:4]:
                jx, jy = ix + dx, iy + dy
                if 0 <= jx < nx and 0 <= jy < ny and wet_sea[jx, jy]:
                    d = 0.5 * cs
                    if depth_at(ix, iy, d) > 0:
                        dist[ix, iy] = d
                        heapq.heappush(heap, (d, ix, iy))
                    break
    order = []
    while heap:
        d, ix, iy = heapq.heappop(heap)
        if d > dist[ix, iy]:
            continue
        order.append((ix, iy))
        depth[ix, iy] = depth_at(ix, iy, d)
        for dx, dy, f in _NB:
            jx, jy = ix + dx, iy + dy
            if not (0 <= jx < nx and 0 <= jy < ny) or wet_sea[jx, jy]:
                continue
            dn = d + f * cs
            if dn < dist[jx, jy] and depth_at(jx, jy, dn) > 0:
                dist[jx, jy] = dn
                parent[jx, jy] = ix + iy * nx
                heapq.heappush(heap, (dn, jx, jy))
    speed = s.froude_number * np.sqrt(G * depth)
    return dist, depth, speed, parent, order


def _shore_cells(z, wet_sea):
    nx, ny = z.shape
    out = []
    for ix in range(nx):
        for iy in range(ny):
            if wet_sea[ix, iy]:
                continue
            for dx, dy, _ in _NB[:4]:
                jx, jy = ix + dx, iy + dy
                if 0 <= jx < nx and 0 <= jy < ny and wet_sea[jx, jy]:
                    out.append((ix, iy))
                    break
    return out


def _friction_flow(top, sea, s, cs, n):
    nx, ny = top.shape
    z = np.asarray(top, float)
    wet_sea = z < sea
    dist = np.full((nx, ny), np.inf)
    depth = np.zeros((nx, ny))
    eta = np.full((nx, ny), -np.inf)
    parent = np.full((nx, ny), -1, np.int64)
    k = s.froude_number ** 2 * G * n * n     # friction slope = k / h^(1/3)
    heap = []
    for ix, iy in _shore_cells(z, wet_sea):
        h = sea + s.shore_flow_depth - z[ix, iy]
        if h > 0:
            dist[ix, iy] = 0.5 * cs
            eta[ix, iy] = sea + s.shore_flow_depth
            heapq.heappush(heap, (0.5 * cs, ix, iy))
    order = []
    while heap:
        d, ix, iy = heapq.heappop(heap)
        if d > dist[ix, iy]:
            continue
        order.append((ix, iy))
        h = eta[ix, iy] - z[ix, iy]
        depth[ix, iy] = h
        for dx, dy, f in _NB:
            jx, jy = ix + dx, iy + dy
            if not (0 <= jx < nx and 0 <= jy < ny) or wet_sea[jx, jy]:
                continue
            dn = d + f * cs
            if dn >= dist[jx, jy]:
                continue
            # friction slope at the mean of the two depths (one step of
            # Heun's method; 0 depth at the far cell if it is dry there)
            e1 = eta[ix, iy] - k / h ** (1.0 / 3.0) * f * cs
            h1 = e1 - z[jx, jy]
            if h1 <= 0:
                continue
            e2 = eta[ix, iy] - k / (0.5 * (h + h1)) ** (1.0 / 3.0) * f * cs
            if e2 - z[jx, jy] <= 0:
                continue
            dist[jx, jy] = dn
            eta[jx, jy] = e2
            parent[jx, jy] = ix + iy * nx
            heapq.heappush(heap, (dn, jx, jy))
    speed = s.froude_number * np.sqrt(G * depth)
    return dist, depth, speed, parent, order


def fit_roughness(top, sea, s, cs):
    """Manning n of the land for which the "friction" flow reaches
    inundation_distance (furthest wet cell)"""
    def reach(n):
        dist = _friction_flow(top, sea, s, cs, n)[0]
        f = dist[np.isfinite(dist)]
        return float(f.max()) if f.size else 0.0
    lo, hi = 1e-4, 1.0
    if reach(lo) < s.inundation_distance:
        return lo
    for _ in range(40):
        mid = math.sqrt(lo * hi)
        if reach(mid) > s.inundation_distance:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def _capacity(h, u, diam, bed, bed_conc):
    """Sand the water over a cell can hold in suspension at its depth and
    speed: m of deposit per m of water depth, per class (Smith and McLean
    reference concentration, Jaffe and Gelfenbaum 2007 column)"""
    from .sandsheet import SheetSettings, shear_for_speed, suspension
    if h <= 1e-3 or u <= 0 or bed.sum() <= 0:
        return np.zeros(len(diam))
    st = SheetSettings(levels=200)
    us = shear_for_speed(u, h, diam, bed, st)
    return suspension(us, h, diam, bed, st).volume / bed_conc / h


def _bed_shares(strata, c):
    out = np.zeros(strata.nsed)
    top_fractions_column(strata.store[c], strata.count, strata.basement[c],
                         out)
    return out


def _take(strata, c, amount, got):
    """Bulk erosion of amount (m) of column c into got; rock of erodibility
    0 gives nothing"""
    take_column(strata.store[c], strata.count, strata.basement[c],
                float(amount), got,
                strata.hard is None or not strata.hard[c])


def run_event(top, strata, sea, s, cs, ws, erosion, deposit,
              diameters=None, roughness=None):
    """One event; strata and top (nx, ny) are changed.

    The water over each wet cell at the height of the event (depth x cell
    area) came from the shore along the path of the distance field, with
    the shoreface load at one concentration (load / water volume). On the
    way, in each cell k it crosses, class i loses the share
    1 - exp(-w_i ds / (U_k h_k)) to the bed of k; the rest settles on the
    cell itself when the flow stops. All the load is laid down.
    With land_erosion (diameters in m, one per sediment entry), a cell
    where the water arriving carries less sand than it can hold
    (_capacity) takes the difference from its bed into the water passing
    on inland and lays nothing; the load of its own water also goes on.
    Returns (eroded volume, laid volume) in m3 and the flow depth and speed
    maps."""
    nx, ny = top.shape
    nsed = strata.nsed
    area = cs * cs
    dist, depth, speed, parent, order = flow_over_land(top, sea, s, cs,
                                                       roughness)
    load = np.zeros(nsed)
    taken = []
    if order:
        for ix in range(nx):
            for iy in range(ny):
                if not (top[ix, iy] < sea and
                        sea - top[ix, iy] <= s.source_depth):
                    continue
                c = iy * nx + ix
                got = np.zeros(nsed, REAL)
                _take(strata, c, s.source_thickness, got)
                e = float(got.sum())
                if e > 0:
                    taken.append((ix, iy, got))
                    load += got
                    top[ix, iy] -= e
                    erosion[ix, iy] += e
    total = float(load.sum()) * area
    if total <= 0:
        return 0.0, 0.0, depth, speed
    water = np.array([depth[ix, iy] for ix, iy in order]) * area
    conc = load * area / water.sum()          # m3 of grains per m3 of water
    n = len(order)
    pos = {xy: k for k, xy in enumerate(order)}
    par = np.array([pos[(int(parent[ix, iy]) % nx,
                         int(parent[ix, iy]) // nx)]
                    if parent[ix, iy] >= 0 else -1 for ix, iy in order])
    ds = np.array([dist[ix, iy] - (dist[order[par[k]]] if par[k] >= 0
                                   else 0.0)
                   for k, (ix, iy) in enumerate(order)])
    # water that passes over each cell on its way further inland
    beyond = np.zeros(n)
    for k in range(n - 1, -1, -1):
        if par[k] >= 0:
            beyond[par[k]] += beyond[k] + water[k]
    if getattr(s, 'land_erosion', False):
        return _event_with_land_erosion(
            top, strata, sea, s, cs, ws, erosion, deposit, diameters,
            order,
            par, ds, water, beyond, conc, depth, speed, total)
    # share of each class still carried when the water reaches a cell
    keep = np.ones((n, nsed))
    passed = np.ones((n, nsed))
    for k in range(n):
        ix, iy = order[k]
        if par[k] >= 0:
            keep[k] = passed[par[k]]
        uh = max(speed[ix, iy] * depth[ix, iy], 1e-12)
        passed[k] = keep[k] * np.exp(-ws * ds[k] / uh)
    laid = 0.0
    for k in range(n):
        ix, iy = order[k]
        v = conc * (keep[k] * water[k] + (keep[k] - passed[k]) * beyond[k])
        c = iy * nx + ix
        th = (v / area).astype(REAL)
        got = lay_column(strata.store[c], strata.count, th)
        top[ix, iy] += got
        deposit[ix, iy] += got
        laid += got * area
    return total, laid, depth, speed


def _event_with_land_erosion(top, strata, sea, s, cs, ws, erosion,
                             deposit, diameters, order, par, ds, water,
                             beyond, conc, depth, speed, total):
    nx = top.shape[0]
    nsed = strata.nsed
    area = cs * cs
    n = len(order)
    bed_conc = 0.65
    cin = np.zeros((n, nsed))       # m of deposit per m3 of water, arriving
    out = np.zeros((n, nsed))       # leaving the cell for further inland
    laid = 0.0
    taken = 0.0
    for k in range(n):
        ix, iy = order[k]
        c = iy * nx + ix
        cin[k] = conc if par[k] < 0 else out[par[k]]
        h, u = depth[ix, iy], speed[ix, iy]
        through = water[k] + beyond[k]
        if beyond[k] > 0:
            cap = _capacity(h, u, diameters, _bed_shares(strata, c),
                            bed_conc)
            short = float((cap - cin[k]).clip(0).sum())
            if short > 0 and cin[k].sum() < cap.sum():
                got = np.zeros(nsed, REAL)
                _take(strata, c, short * through / area, got)
                e = float(got.sum())
                top[ix, iy] -= e
                erosion[ix, iy] += e
                taken += e * area
                # the cell's own water and what it took go on inland
                out[k] = (cin[k] * through + got * area) / beyond[k]
                continue
        uh = max(u * h, 1e-12)
        out[k] = cin[k] * np.exp(-ws * ds[k] / uh)
        v = cin[k] * water[k] + (cin[k] - out[k]) * beyond[k]
        th = (v / area).astype(REAL)
        got = lay_column(strata.store[c], strata.count, th)
        top[ix, iy] += got
        deposit[ix, iy] += got
        laid += got * area
    back, to_sea = _backwash(top, strata, s, cs, erosion, deposit,
                             diameters, order, par, water, beyond, depth,
                             sea)
    # taken from the shoreface and the land; laid on the land (net of what
    # the backwash took back to the sea)
    eroded = total + taken + back
    return eroded, eroded - to_sea, depth, speed


def _backwash(top, strata, s, cs, erosion, deposit, diameters, order,
              par, water, beyond, depth, sea):
    """The water on the land drains back to the sea along the flow paths.
    At the shore the return flow is critical (hydraulic control): from
    water standing shore_flow_depth above the shore, at half drawdown, it
    is 2/3 x 1/2 x shore_flow_depth deep and runs at sqrt(g h). Inland,
    the discharge falls with the share of the stored water landward of the
    cell, the depth is half the flood depth, the speed at most critical.
    Each cell, from the furthest inland to the shore, takes from its bed
    up to the sand the return flow can hold (_capacity) or lays what it
    holds above it; what reaches the shore is laid on the sea next to it.
    Returns (eroded, laid on the sea) in m3."""
    nx, ny = top.shape
    nsed = strata.nsed
    area = cs * cs
    n = len(order)
    total = float(water.sum())
    if total <= 0:
        return 0.0, 0.0
    pas = water + beyond                       # m3 of water draining past
    shore = [k for k in range(n) if par[k] < 0]
    hc = 2.0 / 3.0 * 0.5 * s.shore_flow_depth
    q_shore = math.sqrt(G * hc) * hc * cs * len(shore)   # m3/s, all shore
    load = np.zeros((n, nsed))
    eroded = 0.0
    to_sea = 0.0
    for k in range(n - 1, -1, -1):
        ix, iy = order[k]
        c = iy * nx + ix
        h = 0.5 * depth[ix, iy]
        u = 0.0
        if h > 1e-3:
            u = min(q_shore * pas[k] / total / (cs * h), math.sqrt(G * h))
        cap = _capacity(h, u, diameters, _bed_shares(strata, c),
                        0.65) * pas[k]          # m3 the return flow holds
        have = load[k]
        if have.sum() < cap.sum():
            got = np.zeros(nsed, REAL)
            _take(strata, c, (cap.sum() - have.sum()) / area, got)
            e = float(got.sum())
            top[ix, iy] -= e
            erosion[ix, iy] += e
            eroded += e * area
            have = have + got * area
        elif have.sum() > cap.sum():
            v = have * (1.0 - cap.sum() / have.sum())
            th = (v / area).astype(REAL)
            got = lay_column(strata.store[c], strata.count, th)
            top[ix, iy] += got
            deposit[ix, iy] += got
            have = have - v
        if par[k] >= 0:
            load[par[k]] += have
            continue
        # shore cell: lay the load on its sea neighbour
        for dx, dy, _ in _NB[:4]:
            jx, jy = ix + dx, iy + dy
            if 0 <= jx < nx and 0 <= jy < ny and top[jx, jy] < sea:
                cj = jy * nx + jx
                th = (have / area).astype(REAL)
                got = lay_column(strata.store[cj], strata.count, th)
                top[jx, jy] += got
                to_sea += got * area
                break
        else:
            th = (have / area).astype(REAL)
            got = lay_column(strata.store[c], strata.count, th)
            top[ix, iy] += got
            deposit[ix, iy] += got
    return eroded, to_sea


class CoastalEvents(Process):
    map_step = -1  # step whose events the HEE maps hold

    def move_columns(self, src, state):
        super().move_columns(src, state)
        for g in (state.hee_deposit, state.hee_erosion):
            if g.size:
                move_grid(g, src)
    name = 'high-energy events'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.count = 0
        self.eroded = 0.0
        self.laid = 0.0
        self.floods = 0
        self.flood_moved = 0.0
        self.flood_lost = 0.0
        self.flood_no_room = None  # m3 that found no room under the sea
        self.flood_to_sea = 0.0

    def describe(self):
        s = self.cfg.events
        g = format_g
        for i, f in enumerate(s.floods):
            when = (('times ' + ', '.join(g(t) for t in f.times) + ' ka')
                    if f.times else
                    f'every {g(f.recurrence)} ka from {g(f.first_event)} ka')
            self.say(f'  high-energy flood {i + 1}: {when}; '
                     f'{g(f.peak_discharge)} m3/s for {g(f.duration)} h at '
                     f'({g(f.x)}, {g(f.y)}) m; transport '
                     + (f'factor {g(f.transport_factor)}'
                        if f.transport == 'factor' else
                        'Engelund-Hansen, grain size '
                        + (f'{g(f.grain_size)} mm' if f.grain_size else
                           'd50 of the bed'))
                     + f'; channel {g(f.channel_width)} '
                     f'm, Manning n {g(f.roughness)}'
                     + ('; slope kept (no pits cut)' if f.keep_slope
                        else ''))
        if not s.coastal():
            return
        when = (('times ' + ', '.join(g(t) for t in s.event_times) + ' ka')
                if s.event_times else
                f'every {g(s.recurrence)} ka from {g(s.first_event)} ka')
        if s.flow_surface == 'wave':
            self.say(f'  high-energy events: {when}; computed as a wave '
                     f'(1D shallow water) entering at {g(s.source_depth)} m '
                     f'deep, height '
                     + (f'{g(s.wave_height)} m' if s.wave_height else
                        f'fitted to the inundation {g(s.inundation_distance)}'
                        f' m') + f', period {g(s.wave_period)} s'
                     + (f', {int(s.wave_count)} waves' if s.wave_count > 1
                        else '') + '; Manning n '
                     + (g(s.land_roughness) if s.land_roughness else '0.03')
                     + (f'; the beach to {g(s.beach_width)} m inland is '
                        'eroded' if s.beach_width and not s.land_erosion
                        else '')
                     + f'; sand taken and laid against the capacity of the '
                     f'flow; settling {s.settling}')
            return
        self.say(f'  high-energy events: {when}; shore flow depth '
                 f'{g(s.shore_flow_depth)} m, Froude {g(s.froude_number)}, '
                 f'inundation {g(s.inundation_distance)} m, run-up height '
                 f'{g(s.runup_height)} m; shoreface to '
                 f'{g(s.source_depth)} m loses {g(s.source_thickness)} m; '
                 f'settling {s.settling}'
                 + ('' if s.flow_surface == 'linear' else
                    '; water surface from friction, land roughness '
                    + (g(s.land_roughness) if s.land_roughness else
                       'fitted to the inundation'))
                 + ('; the flow erodes land below its capacity'
                    if s.land_erosion else ''))

    def run(self, t, s) -> bool:
        from ..model.processes import mean_sea_level
        cfg = self.cfg
        ev = cfg.events
        if not s.hee_deposit.size:
            for name in MAPS:
                setattr(s, name.lower(), np.zeros(s.top.shape, REAL))
            write_initial_maps(s)
        if t.step != self.map_step:  # the maps hold the whole step
            self.map_step = t.step
            for name in MAPS:
                getattr(s, name.lower())[...] = 0
        times = ev.times_between(float(t.begin), float(t.end)) \
            if ev.coastal() else []
        floods = [(tt, f) for f in ev.floods
                  for tt in f.times_between(float(t.begin), float(t.end))]
        if not times and not floods:
            return True
        sea = float(mean_sea_level(cfg.time.sealevel_curve, t.begin, t.end))
        cs = float(REAL(s.cellside))
        # s.diameters has one value per sediment (with [provenance] per copy)
        ws = settling_velocities(s.diameters, ev, 1)
        top = np.asarray(s.top, float).copy()
        ero = np.zeros(top.shape)
        dep = np.zeros(top.shape)
        hmax = np.zeros(top.shape)
        umax = np.zeros(top.shape)
        diam = np.asarray(s.diameters, float) * 1e-3
        for te in times:
            n = None
            if ev.flow_surface == 'wave':
                e, laid, h, u = self._wave_event(
                    te, top, s.strata, sea, cs, ws, diam, ero, dep)
                self.count += 1
                self.eroded += e
                self.laid += laid
                hmax = np.maximum(hmax, h)
                umax = np.maximum(umax, u)
                continue
            if ev.flow_surface == 'friction':
                n = ev.land_roughness or fit_roughness(top, sea, ev, cs)
                dist = _friction_flow(top, sea, ev, cs, n)[0]
                fin = np.isfinite(dist)
                i = np.unravel_index(np.argmax(np.where(fin, dist, -1)),
                                     dist.shape)
                self.say(f'  event at {format_g(te)} ka: land roughness '
                         f'{n:.4g}, flow reaches '
                         f'{dist[i] if fin.any() else 0:.0f} m, run-up '
                         f'{top[i] - sea if fin.any() else 0:.2f} m')
            e, laid, h, u = run_event(top, s.strata, sea, ev, cs, ws,
                                      ero, dep, diam, n)
            self.count += 1
            self.eroded += e
            self.laid += laid
            hmax = np.maximum(hmax, h)
            umax = np.maximum(umax, u)
        s.top[...] = top.astype(REAL)
        for _, f in sorted(floods, key=lambda x: x[0]):
            before = np.asarray(s.top, float).copy()
            if self.flood_no_room is None:
                self.flood_no_room = np.zeros(s.strata.nsed)
            h, u, lost, to_sea, factor = run_flood(
                s, f, sea, cfg.mixing_depth, self.flood_no_room)
            if f.transport == 'engelund_hansen':
                self.say(f'  flood at {format_g(_)} ka: Engelund-Hansen '
                         f'transport factor {factor:.4g}')
            d = np.asarray(s.top, float) - before
            dep += np.maximum(d, 0.0)
            ero += np.maximum(-d, 0.0)
            hmax = np.maximum(hmax, h)
            umax = np.maximum(umax, u)
            self.floods += 1
            self.flood_moved += float(np.maximum(-d, 0).sum()) * cs * cs
            self.flood_lost += lost
            self.flood_to_sea += to_sea
        s.hee_deposit += dep.astype(REAL)
        s.hee_erosion += ero.astype(REAL)
        s.hee_flow_depth[...] = np.maximum(s.hee_flow_depth,
                                           hmax.astype(REAL))
        s.hee_speed[...] = np.maximum(s.hee_speed, umax.astype(REAL))
        if not np.all(np.isfinite(s.top)):
            i = int(np.argmax(~np.isfinite(s.top.ravel(order='F'))))
            nx = s.top.shape[0]
            return self.not_number(t, 'surface', i % nx, i // nx)
        return True

    def _wave_event(self, te, top, strata, sea, cs, ws, diam, ero, dep):
        """One event as a wave (wave1d); returns (taken, laid on land) m3
        and the depth and speed maps"""
        from . import wave1d
        ev = self.cfg.events
        prof = wave1d.Profile(top, sea, ev.source_depth, cs, strata)
        if prof.n == 0:
            return 0.0, 0.0, np.zeros(top.shape), np.zeros(top.shape)
        if len(ev.shelf_depth):
            prof.extend(ev.shelf_distance, ev.shelf_depth)
        if getattr(self, '_wave_cap', None) is None and \
                ev.wave_capacity in ('engelund_hansen', 'pickup'):
            self._wave_cap = wave1d.Capacity([], [])
        if getattr(self, '_wave_cap', None) is None:
            shares = prof.shares.mean(axis=0)
            self._wave_cap = wave1d.Capacity(diam, shares)
        amp = ev.wave_height or getattr(self, '_wave_amp', 0.0)
        if not amp:
            amp = wave1d.fit_height(prof, ev, ws)
            self._wave_amp = amp
        net, lost, hm, um, reach, runup = wave1d.run_wave(
            prof, ev, amp, ws, self._wave_cap, diam=diam)
        before = dep.copy()
        width = float((prof.bin >= 0).sum()) / prof.n_model * cs  # coast
        taken, laid = wave1d.apply(prof, net, top, strata, ero, dep)
        on_land = float(((dep - before) * (top >= sea)).sum()) * cs * cs
        self.say(f'  event at {format_g(te)} ka: wave {amp:.3g} m, '
                 f'{format_g(ev.wave_period)} s; flow reaches {reach:.0f} '
                 f'm, {runup:.2f} m above sea level; took {taken:.0f} m3, '
                 f'laid {laid:.0f} m3 ({on_land:.0f} m3 on land), '
                 f'{lost * width:.0f} m3 to the deeper sea')
        return (taken, on_land, wave1d.to_cells(prof, hm, top.shape),
                wave1d.to_cells(prof, um, top.shape))

    def report_totals(self):
        if self.cfg.events.coastal():
            where = ('the shoreface and the land (inflow and backwash)'
                     if self.cfg.events.land_erosion else 'the shoreface')
            self.say(f'  high-energy events: {self.count} event(s) took '
                     f'{self.eroded:g} m3 from {where}, laid '
                     f'{self.laid:g} m3 on land')
        if self.cfg.events.floods:
            full = 0.0 if self.flood_no_room is None else \
                float(self.flood_no_room.sum())
            if full > 0:
                self.say(f'  high-energy floods: {full:g} m3 found no room '
                         'under the sea near where it came in and left the '
                         'model')
            self.say(f'  high-energy floods: {self.floods} flood(s) eroded '
                     f'{self.flood_moved:g} m3, brought '
                     f'{self.flood_to_sea:g} m3 to the sea and carried '
                     f'{self.flood_lost - full:g} m3 out over the grid edge')


# With keep_slope a flood is resolved in up to this many increments (each
# erodes or lays 0.25 m at most) and an increment never cuts a node below
# its receivers
FLOOD_INCREMENTS = 200000


def run_flood(s, f, sea, mixing_depth, no_room=None):
    """One inland flood on the state s (mixing_depth: mixing layer of the bed,
    m); returns the flow depth and speed
    maps (m, m/s), the volume carried out over the grid edge and the volume
    brought to the sea (m3)"""
    from ..processes.sheet_flow import move_by_overland_flow
    nx, ny = s.top.shape
    cs = float(REAL(s.cellside))
    ix = min(max(int(f.x // cs), 0), nx - 1)
    iy = min(max(int(f.y // cs), 0), ny - 1)
    src = np.zeros((nx, ny), REAL)
    src[ix, iy] = REAL(f.peak_discharge)
    seconds = f.duration * 3600.0
    factor = f.transport_factor
    if f.transport == 'engelund_hansen':
        factor = flood_factor(s, f, sea, ix, iy)
    # depth and speed of the peak flow: on the surface before the flood
    # cuts it (the discharge is that of the routing)
    z = np.asarray(s.top, float).copy()
    q, _, lost, to_sea = move_by_overland_flow(
        s.top, s.strata, s.cellside, REAL(0.0), REAL(seconds), REAL(sea),
        s.diameters, src, REAL(factor), REAL(f.plume_length),
        s.mobility, mixing_depth,
        st=None, most=FLOOD_INCREMENTS if f.keep_slope else None,
        keep_slope=f.keep_slope, no_room=no_room)
    slope = np.zeros((nx, ny))
    zp = np.pad(z, 1, mode='edge')
    for dx, dy, dd in _NB:
        zn = zp[1 + dx:1 + dx + nx, 1 + dy:1 + dy + ny]
        slope = np.maximum(slope, (z - zn) / (dd * cs))
    slope = np.maximum(slope, 1e-4)
    h = np.zeros((nx, ny))
    u = np.zeros((nx, ny))
    q = np.asarray(q, float)
    for jx, jy in zip(*np.nonzero((q > 0) & (z >= sea))):
        h[jx, jy], u[jx, jy] = manning_depth(
            q[jx, jy], f.channel_width, slope[jx, jy], f.roughness)
    return h, u, lost, to_sea, factor


def flood_factor(s, f, sea, ix, iy):
    """Transport factor of a flood from the Engelund and Hansen law: peak
    discharge, channel width and roughness, the mean slope of the
    steepest descent from the entry, and grain_size (or the d50 of the bed
    at the entry)"""
    from .floods import engelund_hansen_factor, median_diameter, path_slope
    nx = s.top.shape[0]
    z = np.asarray(s.top, float)
    sl = path_slope(z, sea, ix, iy, float(s.cellside))
    d = f.grain_size
    if d <= 0:
        sh = s.strata.by_class(_bed_shares(s.strata, iy * nx + ix))
        d = median_diameter(s.diameters, sh)
    return engelund_hansen_factor(f.peak_discharge, f.channel_width, sl,
                                  f.roughness, d * 1e-3)


def write_initial_maps(s):
    for name in MAPS:
        if name not in s.carried:
            s.writer.write(Record(name, np.zeros(s.top.shape, REAL)))
