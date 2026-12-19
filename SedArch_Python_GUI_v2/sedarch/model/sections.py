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
"""Dip sections and points of [sequence]: shoreline and shelf-edge
trajectories, accommodation and sedimentation, Wheeler diagrams.

The measures follow Ding et al. (2019, Geosci. Model Dev. 12, 2571-2585):

- a section runs from (x0, y0), on the land side, to (x1, y1) and is
  sampled every cell side by bilinear interpolation of the node grid;
- the shoreline is where the surface, coming from the start of the
  section, last falls below sea level (linear between the samples);
- the shelf edge is the first sample basinward of the shoreline where the
  surface, smoothed by a Gaussian of `smoothing` cells, steepens by more
  than `shelf_break_angle` degrees from one sample to the next (Ding: a
  critical slope of 0.025 degrees);
- shoreline trajectory classes (Helland-Hansen and Hampson, 2009, as Ding
  uses them), from the shoreline move (+ basinward) and the change of sea
  level in the step: ARTC ascending regressive, DRTC descending
  regressive, TTC transgressive, DTTC descending transgressive (landward
  while sea level falls), STC stationary (a move under still_move);
- shelf-edge trajectory classes: ascending, descending, transgressive,
  stationary, from the move and the change of the shelf-edge elevation;
- dA, the accommodation made in the step (sea-level change less uplift),
  and dS, the net sediment of the step (change of the surface less
  uplift; negative: erosion), at the shoreline of the step before (Ding)
  and at the points; dA - dS is the change of water depth;
- the stacking class from dA - dS (Ding, Sect. 4.2.2): R
  (retrogradation) where dA - dS > 0; below 0, PA (progradation to
  aggradation) where it grew since the step before and APD (aggradation
  to progradation and degradation) where it fell;
- the deposit and the erosion along a section (m2: the area of net
  sediment, per unit width; Ding's volume per unit width);
- the Wheeler file: water depth at the end of the step and net sediment
  of the step at every sample.
"""

from __future__ import annotations

import math
import os

import numpy as np

ARTC, DRTC, TTC, DTTC, STC = 'ARTC', 'DRTC', 'TTC', 'DTTC', 'STC'


def section_samples(x0, y0, x1, y1, cellside):
    """Distances (m) and node coordinates (in cells) of the samples of a
    section, one per cell side and both ends"""
    length = math.hypot(x1 - x0, y1 - y0)
    n = int(math.floor(length / cellside + 1e-9)) + 1
    d = np.arange(n, dtype=np.float64) * cellside
    if length - d[-1] > 1e-6 * cellside:
        d = np.append(d, length)
    f = d / length
    gx = (x0 + f * (x1 - x0)) / cellside
    gy = (y0 + f * (y1 - y0)) / cellside
    return d, gx, gy


def bilinear(a, gx, gy):
    """Values of node grid a (nx, ny) at node coordinates (gx, gy) (clamped
    to the grid)"""
    nx, ny = a.shape
    a = a.astype(np.float64)
    gx = np.clip(gx, 0.0, nx - 1.0)
    gy = np.clip(gy, 0.0, ny - 1.0)
    ix = np.minimum(np.floor(gx).astype(np.int64), max(nx - 2, 0))
    iy = np.minimum(np.floor(gy).astype(np.int64), max(ny - 2, 0))
    fx = gx - ix
    fy = gy - iy
    jx = np.minimum(ix + 1, nx - 1)
    jy = np.minimum(iy + 1, ny - 1)
    return ((1 - fx) * (1 - fy) * a[ix, iy] + fx * (1 - fy) * a[jx, iy] +
            (1 - fx) * fy * a[ix, jy] + fx * fy * a[jx, jy])


def smooth(z, sigma):
    """Gaussian smoothing of a profile (sigma in samples; reflected ends)"""
    if sigma <= 0 or z.size < 2:
        return z.copy()
    r = int(4 * sigma + 0.5)
    k = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma) ** 2)
    k /= k.sum()
    p = np.pad(z, r, mode='symmetric')
    return np.convolve(p, k, mode='valid')


def shoreline(d, z, sea):
    """Distance of the shoreline along a profile (NaN: all land or all
    sea): the last fall of the surface below sea level"""
    land = z >= sea
    if land.all() or not land.any():
        return math.nan
    k = int(np.nonzero(land)[0][-1])
    if k == z.size - 1:
        return math.nan
    t = (z[k] - sea) / (z[k] - z[k + 1])
    return float(d[k] + t * (d[k + 1] - d[k]))


def shelf_edge(d, z, sea, sigma, angle):
    """(distance, elevation) of the shelf edge basinward of the shoreline,
    (NaN, NaN) if none"""
    s = shoreline(d, z, sea)
    if math.isnan(s):
        return math.nan, math.nan
    zs = smooth(z, sigma)
    dip = np.degrees(np.arctan(-np.diff(zs) / np.diff(d)))  # + down
    k0 = int(np.searchsorted(d, s, side='right'))  # first sea sample
    for j in range(max(k0, 1), dip.size):
        if dip[j] - dip[j - 1] > angle:
            return float(d[j]), float(zs[j])
    return math.nan, math.nan


def shore_class(move, dsea, still):
    if math.isnan(move):
        return ''
    if move > still:
        return ARTC if dsea > 0 else DRTC
    if move < -still:
        return TTC if dsea >= 0 else DTTC
    return STC


def edge_class(move, dz, still):
    if math.isnan(move):
        return ''
    if move > still:
        return 'ascending' if dz > 0 else 'descending'
    if move < -still:
        return 'transgressive'
    return 'stationary'


def stacking(amins, before):
    if math.isnan(amins):
        return ''
    if amins > 0:
        return 'R'
    if math.isnan(before):
        return ''
    return 'PA' if amins > before else 'APD'


def _g(v, f='.3f'):
    return '' if math.isnan(v) else format(v, f)


class Sections:
    """Sections and points of [sequence]; called by Sequence at the end of
    each step"""

    def __init__(self):
        self.sections = []
        self.points = []
        self.angle = 0.025
        self.sigma = 1.0
        self.still = 0.0
        self.cellside = 100.0
        self.files = {}  # kind -> path
        self.out = {}  # kind -> open file (not kept by a checkpoint)
        self.shore = []  # per section: shoreline at the end of the step
        self.edge = []  # per section: (distance, elevation)
        self.amins = []  # per section, then per point: dA - dS before
        self.pamins = []
        self.outside = []  # sections or points off the grid (for the log)

    def __getstate__(self):
        d = self.__dict__.copy()
        d['out'] = {}
        return d

    def setup(self, settings, files, cellside, still, shape):
        """files: kind ('section', 'point', 'wheeler') -> path as the run
        uses it ('' none)"""
        self.cellside = float(cellside)
        self.sections = [tuple(float(c) for c in s)
                         for s in settings.sections]
        self.points = [tuple(float(c) for c in p) for p in settings.points]
        self.angle = float(settings.shelf_break_angle)
        self.sigma = float(settings.smoothing)
        self.still = float(still)
        self.files = {k: v for k, v in files.items() if v}
        self.shore = [math.nan] * len(self.sections)
        self.edge = [(math.nan, math.nan)] * len(self.sections)
        self.amins = [math.nan] * len(self.sections)
        self.pamins = [math.nan] * len(self.points)
        nx, ny = shape
        xmax = (nx - 1) * self.cellside
        ymax = (ny - 1) * self.cellside

        def off(x, y):
            return x < 0 or y < 0 or x > xmax or y > ymax
        self.outside = [f'section {i + 1}'
                        for i, (a, b, c, d) in enumerate(self.sections)
                        if off(a, b) or off(c, d)]
        self.outside += [f'point {i + 1}'
                         for i, (a, b) in enumerate(self.points) if off(a, b)]

    def on(self) -> bool:
        return bool(self.sections or self.points)

    def describe(self, say):
        if not self.on():
            return
        line = (f'  {len(self.sections)} dip section(s), shelf edge where '
                f'the slope steepens by more than {self.angle:g} degrees '
                f'(smoothing {self.sigma:g} cells); {len(self.points)} '
                'point(s)')
        say(line)
        for kind in ('section', 'point', 'wheeler'):
            if kind in self.files:
                say(f"  {kind} table in '{self.files[kind]}'")
        if self.outside:
            say('WARNING: [sequence] ' + ', '.join(self.outside) +
                ' outside the grid: the values are those of the nearest '
                'edge')

    _HEAD = {
        'section': 'step,time_ka,section,sea_level_m,shoreline_m,'
                   'shoreline_move_m,shoreline_class,shelf_edge_m,'
                   'shelf_edge_z_m,shelf_edge_class,dA_m,dS_m,dA_minus_dS_m,'
                   'stacking,deposit_m2,erosion_m2',
        'point': 'step,time_ka,point,x_m,y_m,water_depth_m,dA_m,dS_m,'
                 'dA_minus_dS_m,stacking',
        'wheeler': 'step,time_ka,section,distance_m,water_depth_m,'
                   'sediment_m',
    }

    def open_files(self, first, rows_up_to, log) -> bool:
        for kind, path in self.files.items():
            keep = rows_up_to(path, first)
            parent = os.path.dirname(path)
            if parent:
                os.makedirs(parent, exist_ok=True)
            try:
                f = open(path, 'w', encoding='latin-1', newline='')
            except OSError:
                print(f"ERROR: [sequence] cannot write '{path}'", file=log)
                return False
            f.write(self._HEAD[kind] + '\n')
            for line in keep:
                f.write(line + '\n')
            self.out[kind] = f
        return True

    def end_step(self, istep, time, top0, top, up, sea0, sea):
        """up: uplift of the step (nx, ny)"""
        step = istep + 1
        time = float(time)
        sea0 = float(sea0)
        sea = float(sea)
        dsea = sea - sea0
        cs = self.cellside
        fs = self.out.get('section')
        fw = self.out.get('wheeler')
        for i, (x0, y0, x1, y1) in enumerate(self.sections):
            d, gx, gy = section_samples(x0, y0, x1, y1, cs)
            z0 = bilinear(top0, gx, gy)
            z1 = bilinear(top, gx, gy)
            u = bilinear(up, gx, gy)
            net = z1 - z0 - u
            # Shoreline and shelf edge, and their moves
            s = shoreline(d, z1, sea)
            move = s - self.shore[i]
            e, ez = shelf_edge(d, z1, sea, self.sigma, self.angle)
            emove = e - self.edge[i][0]
            # dA and dS at the shoreline of the step before
            da = ds = amins = math.nan
            if not math.isnan(self.shore[i]):
                f = self.shore[i] / d[-1]
                px = np.array([(x0 + f * (x1 - x0)) / cs])
                py = np.array([(y0 + f * (y1 - y0)) / cs])
                ub = float(bilinear(up, px, py)[0])
                da = dsea - ub
                ds = float(bilinear(top, px, py)[0] -
                           bilinear(top0, px, py)[0]) - ub
                amins = da - ds
            stack = stacking(amins, self.amins[i])
            # Areas of net sediment along the section (trapezoids)
            w = np.diff(d)
            dep = np.maximum(net, 0.0)
            ero = np.maximum(-net, 0.0)
            area_d = float(np.sum(0.5 * (dep[1:] + dep[:-1]) * w))
            area_e = float(np.sum(0.5 * (ero[1:] + ero[:-1]) * w))
            if fs is not None:
                fs.write(f'{step},{time:g},{i + 1},{sea:.3f},{_g(s, ".1f")},'
                         f'{_g(move, ".1f")},'
                         f'{shore_class(move, dsea, self.still)},'
                         f'{_g(e, ".1f")},{_g(ez)},'
                         f'{edge_class(emove, ez - self.edge[i][1], self.still)}'
                         f',{_g(da, ".4f")},{_g(ds, ".4f")},'
                         f'{_g(amins, ".4f")},{stack},{area_d:.1f},'
                         f'{area_e:.1f}\n')
            if fw is not None:
                wd = sea - z1
                fw.write(''.join(
                    f'{step},{time:g},{i + 1},{d[k]:.1f},{wd[k]:.3f},'
                    f'{net[k]:.4f}\n' for k in range(d.size)))
            self.shore[i] = s
            self.edge[i] = (e, ez)
            self.amins[i] = amins
        fp = self.out.get('point')
        for i, (x, y) in enumerate(self.points):
            px = np.array([x / cs])
            py = np.array([y / cs])
            ub = float(bilinear(up, px, py)[0])
            z1 = float(bilinear(top, px, py)[0])
            da = dsea - ub
            ds = z1 - float(bilinear(top0, px, py)[0]) - ub
            amins = da - ds
            stack = stacking(amins, self.pamins[i])
            if fp is not None:
                fp.write(f'{step},{time:g},{i + 1},{x:g},{y:g},'
                         f'{sea - z1:.3f},{da:.4f},{ds:.4f},{amins:.4f},'
                         f'{stack}\n')
            self.pamins[i] = amins
        for f in self.out.values():
            f.flush()
