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
"""The surfaces written so far (horizons), followed while the columns
compact and move, and while rivers work over the ground under them.

Compaction lowers a horizon with the sediment below it (HORIZON_SHIFT, the
lowering of each written surface). Lateral fault motion moves the columns
by whole cells: the horizons move with them, and HORIZON_DX, HORIZON_DY
hold how far (m) the column now at a node has come since its surface was
written. At the end of a run the volumes are written once, one slice per
surface; a run that continues from the result reads them back.
"""

from __future__ import annotations

import numpy as np

from ..io.records import Record
from ..numerics import REAL
from ..processes.compaction import ON_TOP, compact_columns


def move_with_columns(g, src, told, frame):
    """g[i] = g[src[i]] (flat index ix + iy nx); with frame, the value is
    kept in the frame of the tectonics told: + told[src[i]] - told[i]"""
    old = g.ravel(order='F').copy()
    if frame:
        t = told.ravel(order='F').astype(np.float64)
        new = (old[src].astype(np.float64) + t[src] - t).astype(g.dtype)
    else:
        new = old[src]
    g[...] = new.reshape(g.shape, order='F')


def _given(volume):
    return volume is not None and volume.ndim == 3 and volume.size > 0


class Horizons:
    carried = False  # an earlier result had horizon volumes
    rework = False  # rivers work over the ground (belt_to_depth)
    first = 0  # layers under the first surface written

    def __init__(self):
        self.compaction = False
        self.lateral = False
        self.fold_ = False
        self.surfaces = []   # each written surface, lowered and moved
        self.shifts = []     # lowering of each surface by compaction
        self.cut = []        # 1 where a surface was cut by erosion
        self.written = []    # the surfaces as written (lateral motion)
        self.offx = []       # distance (m) the columns moved, x
        self.offy = []
        self.step_start = np.zeros((0, 0), REAL)
        self.lowest = np.zeros((0, 0), REAL)

    def on(self) -> bool:
        return self.compaction or self.lateral or self.fold_ or \
            self.carried or self.rework

    def start(self, written, compaction, lateral, fold, top, before=None,
              rework=False, layers=0):
        """before: (shift, dx, dy) of the result continued from, volumes
        with one slice per surface written (empty: none); its lowering and
        motion go on in this run. rework: rivers work over the ground;
        layers: the layers under the last surface written"""
        self.rework = rework
        self.first = layers - (len(written) - 1)
        shift, dx, dy = before if before is not None else (None,) * 3
        self.compaction = compaction
        self.lateral = lateral or _given(dx)
        self.fold_ = fold
        self.carried = _given(shift)
        if not self.on():
            return
        self.surfaces = [np.array(g, REAL) for g in written]
        n = len(self.surfaces)
        self.shifts = [np.zeros(top.shape, REAL) for _ in range(n)]
        self.cut = [np.zeros(top.shape, np.uint8) for _ in range(n)]
        if self.carried:
            for k in range(min(n, shift.shape[2])):
                self.shifts[k] = np.array(shift[:, :, k], REAL)
            self._find_cut()
        if self.lateral:
            self.written = [np.array(g, REAL) for g in written]
            self.offx = [np.zeros(top.shape, REAL) for _ in range(n)]
            self.offy = [np.zeros(top.shape, REAL) for _ in range(n)]
            if _given(dx) and _given(dy):
                for k in range(min(n, dx.shape[2], dy.shape[2])):
                    self.offx[k] = np.array(dx[:, :, k], REAL)
                    self.offy[k] = np.array(dy[:, :, k], REAL)

    def _find_cut(self):
        """The surfaces an earlier run had cut by erosion (not lowered any
        more): those above a later surface where they lie now"""
        low = None
        for k in range(len(self.surfaces) - 1, -1, -1):
            at = self.surfaces[k].astype(np.float64) - self.shifts[k]
            if low is None:
                low = at
                continue
            self.cut[k] = (at > low + ON_TOP).astype(np.uint8)
            low = np.minimum(low, at)

    def begin_step(self, top):
        if not self.compaction:
            return
        self.step_start = top.copy()
        self.lowest = top.copy()

    def after_process(self, top):
        if self.compaction:
            self.lowest = np.minimum(self.lowest, top)

    def raise_(self, dz):
        if not self.compaction:
            return
        self.step_start = self.step_start + dz
        self.lowest = self.lowest + dz

    def compact(self, top, strata, compaction, tectonics):
        compact_columns(top, strata, self.step_start, self.lowest,
                        compaction.porosity, compaction.decay, self.surfaces,
                        tectonics, self.shifts, self.cut)

    def move(self, src, told, cellside, nx):
        n = told.size
        if self.step_start.size == n:
            move_with_columns(self.step_start, src, told, False)
        if self.lowest.size == n:
            move_with_columns(self.lowest, src, told, False)
        idx = np.arange(n)
        dx = (idx % nx - src % nx).astype(np.float64)
        dy = (idx // nx - src // nx).astype(np.float64)
        cs = float(cellside)
        for k in range(len(self.surfaces)):
            move_with_columns(self.surfaces[k], src, told, True)
            move_with_columns(self.shifts[k], src, told, False)
            c = self.cut[k].ravel(order='F').copy()
            self.cut[k][...] = c[src].reshape(self.cut[k].shape, order='F')
            for off, d in ((self.offx[k], dx), (self.offy[k], dy)):
                move_with_columns(off, src, told, False)
                f = off.ravel(order='F').astype(np.float64) + d * cs
                off[...] = f.astype(off.dtype).reshape(off.shape, order='F')

    def fold(self, top, down):
        """Folding: lower each horizon (not cut by erosion) by
        down(ix, iy, depth), depth its depth below top (both without the
        tectonics)"""
        nx, ny = top.shape
        for k in range(len(self.surfaces)):
            sk, hk, ck = self.surfaces[k], self.shifts[k], self.cut[k]
            for iy in range(ny):
                for ix in range(nx):
                    if ck[ix, iy]:
                        continue
                    depth = float(top[ix, iy]) - float(sk[ix, iy]) + \
                        float(hk[ix, iy])
                    if depth <= 0:
                        continue
                    hk[ix, iy] = REAL(float(hk[ix, iy]) +
                                      down(ix, iy, depth))

    def add(self, surface):
        if not self.on():
            return
        self.surfaces.append(np.array(surface, REAL))
        self.shifts.append(np.zeros(surface.shape, REAL))
        self.cut.append(np.zeros(surface.shape, np.uint8))
        if self.lateral:
            self.written.append(np.array(surface, REAL))
            self.offx.append(np.zeros(surface.shape, REAL))
            self.offy.append(np.zeros(surface.shape, REAL))

    def resettle(self, top, strata, split):
        """Where lateral motion shared or joined columns (split): their
        ground keeps its height, and every horizon lies on the layer written
        with it, as thick as the layers above are now"""
        changed = split.share != 1
        changed[split.joins[split.joins >= 0]] = True
        done = np.flatnonzero(changed)
        if not done.size or not self.on():
            return
        nx = top.shape[0]
        for i in range(0, done.size, 4096):  # many cells at once
            cells = done[i:i + 4096]
            at = cells % nx, cells // nx
            t = strata.store[cells, :strata.count].sum(axis=2,
                                                       dtype=np.float64)
            under = np.zeros((cells.size, strata.count + 1))
            under[:, :-1] = np.cumsum(t[:, ::-1], axis=1)[:, ::-1]
            ground = top[at].astype(np.float64)
            new = max(self.first + len(self.surfaces) - 1, 0)
            if self.step_start.size:  # under what this step laid down
                fall = ground - under[:, new] - self.step_start[at]
                self.step_start[at] += fall
                self.lowest[at] += fall
            for k in range(len(self.surfaces)):
                z = ground - under[:, max(self.first + k, 0)]
                self.shifts[k][at] = self.surfaces[k][at] - z
                self.cut[k][at] = 0

    def after_rework(self, surface, strata):
        """Where rivers worked over the ground in this step: every horizon
        lies on the layer written with it, as thick as the layers above are
        now. surface: that of the step, added last"""
        if strata.reworked is None or not self.on():
            return
        nx = surface.shape[0]
        done = np.flatnonzero(strata.reworked)
        lines = range(len(self.surfaces) - 1)
        for i in range(0, done.size, 4096):  # many cells at once
            cells = done[i:i + 4096]
            at = cells % nx, cells // nx
            t = strata.store[cells, :strata.count].sum(axis=2,
                                                       dtype=np.float64)
            under = np.zeros((cells.size, strata.count + 1))
            under[:, :-1] = np.cumsum(t[:, ::-1], axis=1)[:, ::-1]
            top = surface[at].astype(np.float64)
            for k in lines:
                z = top - under[:, max(self.first + k, 0)]
                x = self.surfaces[k][at].astype(np.float64) - z
                self.shifts[k][at] = np.where(x < 0, 0.0, x)

    def write(self, out):
        if not self.on() or not self.shifts:
            return
        if self.lateral:
            slices = [w - s + h for w, s, h in
                      zip(self.written, self.surfaces, self.shifts)]
        else:
            slices = self.shifts
        out.write(Record('HORIZON_SHIFT', np.stack(slices, axis=2)))
        if not self.lateral:
            return
        out.write(Record('HORIZON_DX', np.stack(self.offx, axis=2)))
        out.write(Record('HORIZON_DY', np.stack(self.offy, axis=2)))
