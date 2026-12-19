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
"""Depositional environment of every node in every step ([paleoEnvironment.
classes]): the ENV_CLASS map, kept with the layers for [[facies]] and the
wells.

At the end of each step every node gets one class from the surface, the
sea level, the deposit of the step and the maps of the step:

  0 none          land with no deposit in the step
  1 alluvial      land; the deposit of the step is mainly water-laid
  2 aeolian_dune  land; mainly wind-laid sand that can build dunes
  3 sand_sheet    land; wind-laid sand where dunes do not form
  4 loess         land; the wind-laid deposit is mainly dust
  5 lake          water not joined to the open sea
  6 lagoon        water joined to the open sea only across reef nodes
  7 shoreface     open water above the fair-weather wave base, mainly
                  clastic deposit (or none)
  8 reef          water; the reef builders' sediment is the largest part
                  of the deposit of the step
  9 inner_ramp    open water above the fair-weather wave base, mainly
                  carbonate deposit
 10 mid_ramp      between the fair-weather and the storm wave base
 11 outer_ramp    below the storm wave base, reached from the shallow
                  water or a reef over gentle sea floor
 12 slope         below the fair-weather wave base, sea floor steeper than
                  slope_angle
 13 basin         below the storm wave base, beyond a slope

Sources of the rules:
- Ramp zones (Burchette and Wright 1992, Table 1 and Fig. 1): inner ramp
  from the shoreline to the fair-weather wave base, mid ramp to the storm
  wave base, outer ramp below it. The depths of the two wave bases vary
  with the basin and its climate (their p. 4), so they are inputs with no
  default. A ramp slopes "commonly much less than 1 degree"; the slope of
  a rimmed shelf margin is "a degree or so to almost vertical" (Table 1),
  hence slope_angle = 1 degree by default. A basin lies beyond the slope
  of a distally steepened ramp; on a homoclinal ramp the outer ramp runs
  on (Read 1982, through Burchette and Wright 1992, p. 5).
- Aeolian dunes and sand sheets (Kocurek and Nielson 1986): dunes with slip
  faces form from sand with its mode at 0.1-0.3 mm; a second mode at
  0.3-0.65 mm gives zibars, a mode above 0.65 mm no bedforms (p. 796);
  a high water table and periodic flooding favour sand sheets (their
  factors 1 and 3). Here a node of wind-laid sand is a sand sheet when the
  mode of its sand is outside 0.1-0.3 mm, when its sand has a peak at
  0.3-0.65 mm, when its surface is within the thickness of the wind-laid
  deposit of the water table (sea level + water_table_height), or when
  water laid sediment there in the step (landformDynamics or highEnergy
  Events). Surface binding and vegetation (their factors 2 and 5) are not
  modelled.
- Loess: the wind-laid deposit is mainly dust (Pye 1995).

Water joins the open sea through the four neighbours; the open sea starts
at the wet nodes of the open_edges (all four by default; with none of them
wet, at the deepest wet node; open_edges = []: no open sea, all water is
lake); ground within AT_SEA_LEVEL (1 mm) of sea level is water (a
platform built up to sea level). Wind-swept land (wind-laid sediment, or a lag left by deflation) is
dune, sand sheet or loess unless water laid more there in the step. Carbonate sediment is that of the producers, the lime mud and the
[[growth]] groups; the reef builders are the producers with builds_reef.
"""

from __future__ import annotations

from collections import deque

import numpy as np

from ..core.sediment_column import SedColumn
from ..numerics import REAL

NAMES = ('none', 'alluvial', 'aeolian_dune', 'sand_sheet', 'loess', 'lake',
         'lagoon', 'shoreface', 'reef', 'inner_ramp', 'mid_ramp',
         'outer_ramp', 'slope', 'basin')
(NONE, ALLUVIAL, DUNE, SHEET, LOESS, LAKE, LAGOON, SHOREFACE, REEF, INNER,
 MID, OUTER, SLOPE, BASIN) = range(len(NAMES))

# ground within this of sea level (m) is under water: a platform built
# to sea level is intertidal, not land
AT_SEA_LEVEL = 1e-3
# a deposit of the step thinner than this (m) is round-off: no deposit
NO_DEPOSIT = 1e-9
EDGES = ('west', 'east', 'south', 'north')
DUNE_MODE = (0.1, 0.3)       # mm, Kocurek and Nielson 1986
COARSE_MODE = (0.3, 0.65)    # mm


def classes_on(es) -> bool:
    return es.on and es.classes is not None


def _class_mask(ids, nclass):
    m = np.zeros(nclass, np.bool_)
    for k in ids:
        if 1 <= k <= nclass:
            m[k - 1] = True
    return m


def sheet_by_grains(v, diam):
    """True if sand of volumes v (per grain class, in the order of diam, mm)
    cannot build dunes: its mode is outside 0.1-0.3 mm or it has a peak at
    0.3-0.65 mm (Kocurek and Nielson 1986)"""
    if not v.sum() > 0:
        return False
    order = np.argsort(diam)
    d = diam[order]
    x = v[order]
    mode = d[int(np.argmax(x))]
    eps = 1e-9
    if not DUNE_MODE[0] - eps <= mode <= DUNE_MODE[1] + eps:
        return True
    n = len(x)
    for i in range(n):
        if not (COARSE_MODE[0] + eps < d[i] <= COARSE_MODE[1] + eps) or \
                not x[i] > 0:
            continue
        left = x[i - 1] if i > 0 else 0.0
        right = x[i + 1] if i + 1 < n else 0.0
        if x[i] > left and x[i] > right:
            return True
    return False


def _flood(start, through, nx, ny):
    """Nodes reached from start (bool, nx x ny) through nodes where
    through is set (4 neighbours)"""
    seen = start & through
    q = deque(zip(*np.nonzero(seen)))
    while q:
        i, j = q.popleft()
        for a, b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
            if 0 <= a < nx and 0 <= b < ny and through[a, b] and \
                    not seen[a, b]:
                seen[a, b] = True
                q.append((a, b))
    return seen


def classify(top, sea, cs, dep, settings, aux):
    """Class of every node (int array nx x ny).

    top: surface at the end of the step; sea: sea level; cs: cell side (m);
    dep: deposit of the step per node and grain class (nx, ny, nclass, m);
    settings: the Classes; aux: dict with diam (mm per class), carbonate,
    reef (masks per class), dust_diameter (mm), water_table_height (m), and
    the maps of the step (nx x ny, absent: zero) wind_sand, wind_dust,
    wind_eroded, water_laid."""
    top = np.asarray(top, np.float64)
    nx, ny = top.shape
    W = float(sea) - top
    wet = W > -AT_SEA_LEVEL
    h = dep.sum(axis=2)
    carb = aux['carbonate']
    reefm = aux['reef']
    reef_part = dep[:, :, reefm].sum(axis=2)
    carb_part = dep[:, :, carb & ~reefm].sum(axis=2)
    clastic = np.maximum(h - reef_part - carb_part, 0.0)
    z = np.zeros((nx, ny))
    wind_sand = aux.get('wind_sand', z)
    wind_dust = aux.get('wind_dust', z)
    water_laid = aux.get('water_laid', z)
    out = np.zeros((nx, ny), np.int64)

    # Land
    wind_eroded = aux.get('wind_eroded', z)
    wind = wind_sand + wind_dust
    diam = aux['diam']
    sand = diam >= aux['dust_diameter'] - 1e-12
    table = float(sea) + aux['water_table_height']
    for i, j in zip(*np.nonzero(~wet)):
        if water_laid[i, j] > wind[i, j]:
            out[i, j] = ALLUVIAL
        elif h[i, j] > NO_DEPOSIT and (wind[i, j] > 0 or
                                       wind_eroded[i, j] > 0):
            # wind-laid sediment, or the lag of a deflated surface
            if wind_dust[i, j] > wind_sand[i, j]:
                out[i, j] = LOESS
                continue
            # the base of the wind-laid part of the net deposit of the
            # step at the water table (wind_sand is gross: slabs laid and
            # picked up again count more than once)
            sheet = (top[i, j] - table <= min(h[i, j], wind[i, j]) or
                     water_laid[i, j] > 0 or
                     sheet_by_grains(dep[i, j, sand], diam[sand]))
            out[i, j] = SHEET if sheet else DUNE
        elif h[i, j] > NO_DEPOSIT:
            out[i, j] = ALLUVIAL

    # Water: reefs, the open sea, lakes and lagoons
    reef = wet & (h > 0) & (reef_part > 0) & (reef_part >= carb_part) & \
        (reef_part >= clastic)
    edge = np.zeros((nx, ny), np.bool_)
    edges = settings.open_edges
    if 'west' in edges:
        edge[0, :] = True
    if 'east' in edges:
        edge[-1, :] = True
    if 'south' in edges:
        edge[:, 0] = True
    if 'north' in edges:
        edge[:, -1] = True
    seeds = wet & edge
    if not seeds.any() and wet.any() and len(edges):
        k = int(np.argmax(np.where(wet, W, -np.inf)))
        seeds = np.zeros((nx, ny), np.bool_)
        seeds.flat[k] = True
    joined = _flood(seeds, wet, nx, ny)
    open_ = _flood(seeds, wet & ~reef, nx, ny)
    out[wet & ~joined] = LAKE
    out[joined & ~open_ & ~reef] = LAGOON
    out[reef] = REEF

    fw = settings.fair_weather_wave_base
    sw = settings.storm_wave_base
    angle = np.degrees(np.arctan(_gradient(top, cs)))
    steep = angle >= settings.slope_angle
    shallow = open_ & (W <= fw)
    out[shallow & (clastic >= carb_part + reef_part)] = SHOREFACE
    out[shallow & (clastic < carb_part + reef_part)] = INNER
    deep = open_ & (W > fw)
    out[deep & steep] = SLOPE
    out[deep & ~steep & (W <= sw)] = MID
    # outer ramp: reached from the shallow water and the reefs over gentle
    # sea floor; basin: beyond a slope
    start = shallow | (reef & joined)
    reached = _flood(start, start | (open_ & ~steep), nx, ny)
    below = deep & ~steep & (W > sw)
    out[below & reached] = OUTER
    out[below & ~reached] = BASIN
    return out


def _gradient(top, cs):
    """Magnitude of the surface gradient (m/m), one-sided at the edges"""
    z = np.asarray(top, np.float64)
    gx = np.gradient(z, cs, axis=0) if z.shape[0] > 1 else np.zeros(z.shape)
    gy = np.gradient(z, cs, axis=1) if z.shape[1] > 1 else np.zeros(z.shape)
    return np.hypot(gx, gy)


class EnvClasses:
    """Environment class of every node in every step and of every layer"""

    def __init__(self):
        self.on = False
        self.nx = self.ny = 0
        self.codes = []   # per node (iy * nx + ix), per layer
        self.area = np.zeros(len(NAMES))   # node-steps of each class

    def setup(self, cfg, columns, diameters):
        es = cfg.environment
        self.on = classes_on(es)
        if not self.on:
            return
        self.settings = es.classes
        nclass = SedColumn.num_classes()
        self.nclass = nclass
        diam = np.asarray(diameters, np.float64)
        self.diam = diam if diam.size == nclass else np.zeros(nclass)
        carb_ids = [p.sediment for p in es.producers]
        if es.lime_mud_sediment:
            carb_ids.append(es.lime_mud_sediment)
        carb_ids += [int(g.sed_id) for g in cfg.growth]
        self.carbonate = _class_mask(carb_ids, nclass)
        self.reef = _class_mask([p.sediment for p in es.producers
                                 if p.builds_reef], nclass)
        self.dust_diameter = es.aeolian.dust_diameter if es.winds else 0.0
        self.water_table_height = (es.aeolian.water_table_height
                                   if es.winds else 0.0)
        self.nx, self.ny = columns.nx, columns.ny
        self.codes = [[0] * len(columns(ix, iy).layers)
                      for iy in range(self.ny) for ix in range(self.nx)]

    def describe(self, say):
        c = self.settings
        say(f'Environment classes: fair-weather wave base '
            f'{c.fair_weather_wave_base:g} m, storm wave base '
            f'{c.storm_wave_base:g} m, slope above {c.slope_angle:g} deg; '
            f'{int(self.reef.sum())} reef sediment(s), '
            f'{int(self.carbonate.sum())} carbonate sediment(s)')

    def names(self):
        return list(NAMES)

    def after_step(self, columns, top, sealevel, cellside, state):
        """Class every node at the end of a step, give the class to the
        layers added in the step (and drop those removed). Returns the
        ENV_CLASS map."""
        nx, ny = self.nx, self.ny
        g = SedColumn.ngroup
        nclass = self.nclass
        dep = np.zeros((nx, ny, nclass))
        added = []
        for iy in range(ny):
            for ix in range(nx):
                col = columns(ix, iy)
                codes = self.codes[iy * nx + ix]
                n, n0 = len(col.layers), len(codes)
                if n <= n0:
                    del codes[n:]
                    continue
                d = np.zeros(SedColumn.nsed, np.float64)
                for layer in range(n0, n):
                    d += col.layers[layer]
                dep[ix, iy] = d.reshape(nclass, g).sum(axis=1)
                added.append((ix, iy, n - n0))
        em = state.env_maps
        z = np.zeros((nx, ny))

        def m(key):
            x = em.get(key)
            return np.asarray(x, np.float64) if x is not None and \
                x.shape == (nx, ny) else z

        water = z.copy()
        for x in (state.ld_deposition, state.hee_deposit):
            if x.shape == (nx, ny):
                water = water + np.maximum(np.asarray(x, np.float64), 0.0)
        aux = {'diam': self.diam, 'carbonate': self.carbonate,
               'reef': self.reef, 'dust_diameter': self.dust_diameter,
               'water_table_height': self.water_table_height,
               'wind_sand': m('AEOLIAN_DEPOSITION'),
               'wind_dust': m('AEOLIAN_DUST'),
               'wind_eroded': m('AEOLIAN_EROSION'), 'water_laid': water}
        out = classify(top, sealevel, float(cellside), dep, self.settings,
                       aux)
        for ix, iy, k in added:
            self.codes[iy * nx + ix].extend([int(out[ix, iy])] * k)
        self.area += np.bincount(out.ravel(), minlength=len(NAMES))
        return out.astype(REAL)

    def gather(self, src):
        """Every node takes the layers of node src[iy * nx + ix]"""
        old = self.codes
        self.codes = [list(old[src[i]]) if i < len(src) else old[i]
                      for i in range(len(old))]

    def report(self, columns, cellside, say):
        """Volume of the final deposit in each class, and the share of the
        node-steps"""
        vol = np.zeros(len(NAMES))
        for c, col in enumerate(columns.cols):
            codes = self.codes[c]
            for layer in range(1, min(len(codes), len(col.layers))):
                vol[codes[layer]] += float(col.thick_at(layer))
        area = float(cellside) ** 2
        tv = vol.sum()
        ta = self.area.sum()
        say('\nEnvironment classes (deposit km3 and part; share of the '
            'node-steps):')
        for k, name in enumerate(NAMES):
            if vol[k] <= 0 and self.area[k] <= 0:
                continue
            say(f'  {k:2d} {name:<13} {vol[k] * area * 1e-9:10.4g} '
                f'{vol[k] / tv if tv > 0 else 0:6.3f} '
                f'{self.area[k] / ta if ta > 0 else 0:6.3f}')
