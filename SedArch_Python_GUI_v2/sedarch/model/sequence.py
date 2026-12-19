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
"""Shoreline trajectory and systems tracts ([sequence]).

In each step the shoreline is the contour between the sea (nodes below sea
level joined to water at the grid edge; lakes count as land) and the land,
at the start of the step and at its end. The relative sea-level change at
the shoreline is the sea-level change less the mean uplift of the sea nodes
next to land; the shoreline move is the change of the land area over the
mean shoreline length (positive: the shoreline moved seaward). A step is

  FSST  falling stage (forced regression): relative sea level falls
  TST   transgression: the shoreline moves landward by more than still_move
  LST   lowstand (normal regression after a fall): seaward by more than
        still_move after a falling stage
  HST   highstand (normal regression): seaward by more than still_move
        after a transgression
and a still shoreline keeps the tract before. Key surfaces at the base of a
step where the tract changes: BSFR (basal surface of forced regression), SB
(sequence boundary), MRS (maximum regressive surface), MFS (maximum
flooding surface).

Each step writes ACCOMMODATION (sea-level change less uplift, m), A_TO_S
(accommodation over the deposit of the step, where it is 1 cm or more) and
SYSTEMS_TRACT (1 FSST, 2 LST, 3 TST, 4 HST where the step deposited 1 cm or
more; 0 elsewhere). With file, one CSV row per step; the log ends with the
deposit per tract and the key surfaces.
"""

from __future__ import annotations

import os

import numpy as np

from .._jit import njit
from ..config import SequenceSettings
from ..core.sediment_column import SedColumn
from ..io.numbers import format_g
from ..numerics import REAL
from .sections import Sections

NONE, FSST, LST, TST, HST = range(5)
_NAMES = ('-', 'FSST', 'LST', 'TST', 'HST')


def tract_name(t) -> str:
    return _NAMES[t] if 0 <= t < 5 else '-'


@njit
def _fill_sea(wet, nx, ny):
    """Sea nodes (i = iy nx + ix): wet nodes joined (4 neighbours) to wet
    nodes at the grid edge; all wet nodes if none is at the edge"""
    out = np.zeros(nx * ny, np.uint8)
    stack = np.empty(nx * ny, np.int64)
    top = 0
    for iy in range(ny):
        for ix in range(nx):
            i = iy * nx + ix
            if (ix == 0 or iy == 0 or ix == nx - 1 or iy == ny - 1) and \
                    wet[i] and not out[i]:
                out[i] = 1
                stack[top] = i
                top += 1
    if top == 0:
        return wet.copy()
    while top > 0:
        top -= 1
        i = stack[top]
        ix = i % nx
        iy = i // nx
        for k in range(4):
            jx = ix + (1 if k == 0 else -1 if k == 1 else 0)
            jy = iy + (1 if k == 2 else -1 if k == 3 else 0)
            if jx < 0 or jy < 0 or jx >= nx or jy >= ny:
                continue
            j = jy * nx + jx
            if wet[j] and not out[j]:
                out[j] = 1
                stack[top] = j
                top += 1
    return out


def sea_nodes(z, sea) -> np.ndarray:
    """Sea mask (nx, ny) of surface z (nx, ny) at sea level sea"""
    nx, ny = z.shape
    wet = (z < REAL(sea)).T.ravel().astype(np.uint8)
    return _fill_sea(wet, nx, ny).reshape(ny, nx).T.astype(bool)


def shore_length(z, sea, seamask) -> float:
    """Length (in cells) of the contour between the sea and the land
    (marching squares; lakes count as land), summed cell by cell (iy, then
    ix) in double precision"""
    nx, ny = z.shape
    if nx < 2 or ny < 2:
        return 0.0
    d = z.astype(np.float64) - float(REAL(sea))
    v = np.where(seamask, d, np.maximum(d, 1e-3))
    # Corners round each cell
    c = (v[:-1, :-1], v[1:, :-1], v[1:, 1:], v[:-1, 1:])
    px = (0.0, 1.0, 1.0, 0.0)
    py = (0.0, 0.0, 1.0, 1.0)
    shape = c[0].shape
    cx = np.zeros((4,) + shape)
    cy = np.zeros((4,) + shape)
    n = np.zeros(shape, np.int64)
    with np.errstate(divide='ignore', invalid='ignore'):
        for e in range(4):
            a, b = c[e], c[(e + 1) % 4]
            cross = (a < 0) != (b < 0)
            t = a / (a - b)
            x = px[e] + t * (px[(e + 1) % 4] - px[e])
            y = py[e] + t * (py[(e + 1) % 4] - py[e])
            for k in range(4):
                m = cross & (n == k)
                cx[k][m] = x[m]
                cy[k][m] = y[m]
            n += cross
    seg = np.zeros((2,) + shape)
    m = n >= 2
    seg[0][m] = np.hypot(cx[1] - cx[0], cy[1] - cy[0])[m]
    m = n >= 4
    seg[1][m] = np.hypot(cx[3] - cx[2], cy[3] - cy[2])[m]
    # In order: cell by cell (iy, then ix), the segments of a cell in turn
    flat = seg.transpose(2, 1, 0).ravel()
    return float(np.add.accumulate(flat)[-1]) if flat.size else 0.0


class Sequence:
    def __init__(self):
        self.settings = SequenceSettings()
        self.cellside = REAL(100)
        self.top0 = None
        self.uplift0 = None
        self.nlayers0 = None
        self.sea0 = REAL(0)
        self.time0 = 0.0
        self.prev = NONE
        self.last = NONE  # last FSST or TST
        self.steps = [0] * 5  # steps per tract (0: no shoreline)
        self.volume = [0.0] * 5  # deposit per tract (m3)
        self.surfaces = ''  # key surfaces with their times, for the log
        self.csv = None
        self.sections = Sections()  # dip sections and points

    def __getstate__(self):
        d = self.__dict__.copy()
        d['csv'] = None  # opened again by a restart
        return d

    def setup(self, settings: SequenceSettings, file, cellside,
              files=None, shape=(1, 1)):
        """file: settings.file as the run uses it; files: the section,
        point and wheeler files as the run uses them"""
        self.settings = SequenceSettings(settings.on, file,
                                         REAL(settings.still_move))
        self.cellside = REAL(cellside)
        if self.settings.still_move < 0:
            self.settings.still_move = REAL(REAL(0.5) * self.cellside)
        self.sections = Sections()
        if settings.on:
            self.sections.setup(settings, files or {}, cellside,
                                self.settings.still_move, shape)

    def on(self) -> bool:
        return self.settings.on

    def describe(self, say):
        s = self.settings
        if not s.on:
            return
        line = ('Sequence: shoreline trajectory and systems tracts, a '
                f'shoreline move under {format_g(s.still_move)} m counts as '
                'still')
        if s.file:
            line += f"; per step in '{s.file}'"
        say(line)
        self.sections.describe(say)

    def open_file(self, first, log) -> bool:
        """Open the CSV; a restart from step first keeps the rows up to
        it"""
        s = self.settings
        if s.on and not self.sections.open_files(first, _rows_up_to, log):
            return False
        if not s.on or not s.file:
            return True
        keep = _rows_up_to(s.file, first)
        parent = os.path.dirname(s.file)
        if parent:
            os.makedirs(parent, exist_ok=True)
        try:
            self.csv = open(s.file, 'w', encoding='latin-1', newline='')
        except OSError:
            print(f"ERROR: [sequence] cannot write '{s.file}'", file=log)
            return False
        self.csv.write('step,time_ka,sea_level_m,rel_sea_level_change_m,'
                       'land_area_km2,shoreline_length_km,shoreline_move_m,'
                       'tract,key_surface\n')
        for line in keep:
            self.csv.write(line + '\n')
        return True

    def begin_step(self, top, uplift, columns, sealevel, time):
        """Start of a step: the surface (with all uplift so far), the uplift
        since the start (may be empty), the columns, the sea level and the
        time (ka)"""
        self.time0 = float(time)
        self.nlayers0 = [len(c.layers) for c in columns.cols]
        self.top0 = top.copy()
        self.uplift0 = uplift.copy()
        self.sea0 = REAL(sealevel)

    def end_step(self, istep, time, top, uplift, columns, sealevel):
        """End of step istep (from 0): the same at the end; returns the
        maps ACCOMMODATION, A_TO_S and SYSTEMS_TRACT"""
        nx, ny = top.shape
        cs = float(self.cellside)
        area = cs * cs
        sealevel = REAL(sealevel)
        up = uplift.copy() if uplift.size else np.zeros((nx, ny), REAL)
        if self.uplift0.size:
            up = (up - self.uplift0).astype(REAL)
        dsea = REAL(sealevel - self.sea0)
        accommodation = (dsea - up).astype(REAL)

        # Shoreline at the start and at the end
        s0 = sea_nodes(self.top0, self.sea0)
        s1 = sea_nodes(top, sealevel)
        len0 = shore_length(self.top0, self.sea0, s0) * cs
        len1 = shore_length(top, sealevel, s1) * cs
        land0 = float(np.count_nonzero(~s0)) * area
        land1 = float(np.count_nonzero(~s1)) * area
        # Sea nodes with a land neighbour
        land = ~s0
        shore = np.zeros_like(s0)
        shore[:-1, :] |= land[1:, :]
        shore[1:, :] |= land[:-1, :]
        shore[:, :-1] |= land[:, 1:]
        shore[:, 1:] |= land[:, :-1]
        shore &= s0
        vals = up.T[shore.T].astype(np.float64)  # iy, then ix
        n = vals.size
        total = float(np.add.accumulate(vals)[-1]) if n else 0.0
        meanlen = 0.5 * (len0 + len1)
        have = n > 0 and meanlen > 0
        drsl = float(dsea) - total / n if have else 0.0
        move = (land1 - land0) / meanlen if have else 0.0

        t = NONE
        surface = ''
        still = float(self.settings.still_move)
        if have:
            if drsl < 0:
                t = FSST
            elif move < -still:
                t = TST
            elif move > still:
                t = LST if self.last == FSST else HST
            else:
                t = self.prev if self.prev != NONE else HST
            if t in (FSST, TST):
                self.last = t
            if self.prev != NONE and t != self.prev:
                if t == FSST:
                    surface = 'BSFR'
                elif self.prev == FSST:
                    surface = 'SB, MRS' if t == TST else 'SB'
                elif t == TST:
                    surface = 'MRS'
                elif self.prev == TST:
                    surface = 'MFS'
            self.prev = t

        if self.sections.on():
            self.sections.end_step(istep, time, self.top0, top, up,
                                   self.sea0, sealevel)

        # Deposit of the step, A/S and the tract where it is 1 cm or more
        a_to_s = np.zeros((nx, ny), REAL)
        tract = np.zeros((nx, ny), REAL)
        th = np.zeros(nx * ny)
        for i, c in enumerate(columns.cols):
            k = self.nlayers0[i]
            if k < len(c.layers):
                # Thickness of each layer as a float sum, then in double
                ts = [SedColumn.sum(x) for x in c.layers[k:]]
                h = 0.0
                for x in ts:
                    h += float(x)
                th[i] = h
        th = th.reshape(ny, nx).T
        vol = float(np.add.accumulate((th * area).T.ravel())[-1]) \
            if th.size else 0.0
        m = th >= 0.01
        a_to_s[m] = (accommodation[m].astype(np.float64) / th[m]).astype(REAL)
        tract[m] = REAL(t)
        self.steps[t] += 1
        self.volume[t] += vol
        if surface:
            self.surfaces += (('; ' if self.surfaces else '') +
                              f'{surface} at {self.time0:g} ka (base of step '
                              f'{istep + 1})')

        if self.csv is not None:
            time = float(time)
            if have:
                q = '"' if ',' in surface else ''
                self.csv.write(
                    f'{istep + 1},{time:g},{float(sealevel):.3f},{drsl:.3f},'
                    f'{land1 * 1e-6:.4f},{len1 * 1e-3:.3f},{move:.1f},'
                    f'{tract_name(t)},{q}{surface}{q}\n')
            else:
                self.csv.write(
                    f'{istep + 1},{time:g},{float(sealevel):.3f},,'
                    f'{land1 * 1e-6:.4f},{len1 * 1e-3:.3f},,-,\n')
            self.csv.flush()
        return accommodation, a_to_s, tract

    def report(self, say):
        """Table of the tracts and the key surfaces after the run"""
        if not self.settings.on:
            return
        say('Systems tracts (from the shoreline trajectory and the relative '
            'sea-level change at the shoreline in each step):')
        say('  tract    steps   deposit (km3)')
        for t in range(1, 5):
            say(f'  {tract_name(t):<6}{self.steps[t]:>8}'
                f'{self.volume[t] * 1e-9:16.4f}')
        if self.steps[0] > 0:
            say(f'  no shoreline in {self.steps[0]} step(s)')
        say(f'  key surfaces: {self.surfaces if self.surfaces else "none"}')


def _rows_up_to(path, first) -> list:
    """Rows (header left out) of a CSV file of steps whose step is first or
    less (a restart keeps them)"""
    keep = []
    if first <= 0:
        return keep
    try:
        with open(path, 'r', encoding='latin-1', newline='') as f:
            text = f.read()
    except OSError:
        return keep
    rows = text.split('\n')
    if rows and rows[-1] == '':
        rows.pop()
    for line in rows[1:]:
        if _atoi(line) <= first:
            keep.append(line)
    return keep


def _atoi(s) -> int:
    s = s.lstrip(' \t\n\v\f\r')
    i = 1 if s[:1] in ('+', '-') else 0
    j = i
    while j < len(s) and s[j].isdigit():
        j += 1
    if j == i:
        return 0
    return int(s[:j])
