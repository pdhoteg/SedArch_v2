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

from ..core.packed import Packed, col_deposit_all, col_erode_thickness
from ..io import grid_writer as gw
from ..io.numbers import format_g
from ..numerics import REAL
from ..processes.base import Process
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


def flow_over_land(top, sea, s, cs):
    """Distance from the sea (m, inf where dry), flow depth (m), speed
    (m/s), the cell each wet cell is reached from (-1 for shore cells, as
    flat index ix + iy nx) and the wet cells in order of distance"""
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


def run_event(top, sed, nlay, sea, s, cs, ws, erosion, deposit):
    """One event on packed columns (sed, nlay); top (nx, ny) is changed.

    The water over each wet cell at the height of the event (depth x cell
    area) came from the shore along the path of the distance field, with
    the shoreface load at one concentration (load / water volume). On the
    way, in each cell k it crosses, class i loses the share
    1 - exp(-w_i ds / (U_k h_k)) to the bed of k; the rest settles on the
    cell itself when the flow stops. All the load is laid down.
    Returns (eroded volume, laid volume) in m3 and the flow depth and speed
    maps."""
    nx, ny = top.shape
    nsed = sed.shape[2]
    area = cs * cs
    dist, depth, speed, parent, order = flow_over_land(top, sea, s, cs)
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
                n2, _ = col_erode_thickness(sed[c], nlay[c], got,
                                            REAL(s.source_thickness), nsed)
                nlay[c] = n2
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
        got = float(col_deposit_all(sed[c, nlay[c] - 1], th, nsed))
        top[ix, iy] += got
        deposit[ix, iy] += got
        laid += got * area
    return total, laid, depth, speed


class CoastalEvents(Process):
    name = 'high-energy events'

    def __init__(self, cfg, log=sys.stderr):
        super().__init__(cfg, log)
        self.count = 0
        self.eroded = 0.0
        self.laid = 0.0
        self.floods = 0
        self.flood_moved = 0.0
        self.flood_lost = 0.0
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
                     f'({g(f.x)}, {g(f.y)}) m; transport factor '
                     f'{g(f.transport_factor)}; channel {g(f.channel_width)} '
                     f'm, Manning n {g(f.roughness)}')
        if not s.coastal():
            return
        when = (('times ' + ', '.join(g(t) for t in s.event_times) + ' ka')
                if s.event_times else
                f'every {g(s.recurrence)} ka from {g(s.first_event)} ka')
        self.say(f'  high-energy events: {when}; shore flow depth '
                 f'{g(s.shore_flow_depth)} m, Froude {g(s.froude_number)}, '
                 f'inundation {g(s.inundation_distance)} m, run-up height '
                 f'{g(s.runup_height)} m; shoreface to '
                 f'{g(s.source_depth)} m loses {g(s.source_thickness)} m; '
                 f'settling {s.settling}')

    def run(self, t, s) -> bool:
        from ..core.sediment_column import SedColumn
        from ..model.processes import mean_sea_level
        cfg = self.cfg
        ev = cfg.events
        if not s.hee_deposit.size:
            for name in MAPS:
                setattr(s, name.lower(), np.zeros(s.top.shape, REAL))
            write_initial_maps(s)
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
        ws = settling_velocities(s.diameters, ev, SedColumn.ngroup)
        p = Packed(s.columns)
        top = np.asarray(s.top, float).copy()
        ero = np.zeros(top.shape)
        dep = np.zeros(top.shape)
        hmax = np.zeros(top.shape)
        umax = np.zeros(top.shape)
        for _ in times:
            e, laid, h, u = run_event(top, p.sed, p.nlay, sea, ev, cs, ws,
                                      ero, dep)
            self.count += 1
            self.eroded += e
            self.laid += laid
            hmax = np.maximum(hmax, h)
            umax = np.maximum(umax, u)
        p.unpack()
        s.top[...] = top.astype(REAL)
        for _, f in sorted(floods, key=lambda x: x[0]):
            before = np.asarray(s.top, float).copy()
            h, u, lost, to_sea = run_flood(s, f, sea)
            d = np.asarray(s.top, float) - before
            dep += np.maximum(d, 0.0)
            ero += np.maximum(-d, 0.0)
            hmax = np.maximum(hmax, h)
            umax = np.maximum(umax, u)
            self.floods += 1
            self.flood_moved += float(np.maximum(-d, 0).sum()) * cs * cs
            self.flood_lost += lost
            self.flood_to_sea += to_sea
        s.hee_deposit[...] = dep.astype(REAL)
        s.hee_erosion[...] = ero.astype(REAL)
        s.hee_flow_depth[...] = hmax.astype(REAL)
        s.hee_speed[...] = umax.astype(REAL)
        if not np.all(np.isfinite(s.top)):
            i = int(np.argmax(~np.isfinite(s.top.ravel(order='F'))))
            nx = s.top.shape[0]
            return self.not_number(t, 'surface', i % nx, i // nx)
        return True

    def report_totals(self):
        if self.cfg.events.coastal():
            self.say(f'  high-energy events: {self.count} event(s) took '
                     f'{self.eroded:g} m3 from the shoreface, laid '
                     f'{self.laid:g} m3 on land')
        if self.cfg.events.floods:
            self.say(f'  high-energy floods: {self.floods} flood(s) eroded '
                     f'{self.flood_moved:g} m3, brought '
                     f'{self.flood_to_sea:g} m3 to the sea and carried '
                     f'{self.flood_lost:g} m3 out over the grid edge')


def run_flood(s, f, sea):
    """One inland flood on the state s; returns the flow depth and speed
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
    q, _, lost, to_sea = move_by_overland_flow(
        s.top, s.columns, s.cellside, REAL(0.0), REAL(seconds), REAL(sea),
        s.diameters, src, REAL(f.transport_factor), REAL(f.plume_length),
        st=None)
    z = np.asarray(s.top, float)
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
    return h, u, lost, to_sea


def write_initial_maps(s):
    for name in MAPS:
        if name not in s.carried:
            gw.write_grid(s.output, name, np.zeros(s.top.shape, REAL))
