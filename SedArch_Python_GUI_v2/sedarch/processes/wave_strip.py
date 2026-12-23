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
"""The sea floor outside an open edge of the grid, for the movement of
sediment by waves.

Waves move sediment down the slope over an edge that lies in water where
they still reach the bed. How much leaves depends on the bed outside: there
the sediment comes to rest a little further on, where the waves become too
weak to move it. Outside such an edge the grid is therefore continued by a
strip of cells of the same size (additional cells outside the domain, LeVeque
2002, section 7, here with a bed of their own):

- the strip starts at the height of the edge cells and goes on seawards with
  the slope of the bed at the edge, the mean along the edge, where the bed
  falls that way, else level; cells on land go on level. Its layers are
  copies of those of the edge cells (ASSUMED);
- its cells take part in the movement like those of the grid, and they keep
  their bed from one step of the run to the next. (Made anew in each step
  the strip would take in too much or nothing, by the length of the step);
- what other processes do to an edge cell between two calls (deposits,
  erosion, subsidence) is done to the cells outside it as well (ASSUMED);
- it is as long as needed. A strip that slopes has FIRST cells at first and
  is made twice as long while the waves move sediment in its outer half, up
  to LONGEST times the cells that the grid has that way (all ASSUMED). At its
  outer end the bed is held (the edge rule "pinned" of
  processes/wave_shoreface.py). Where the waves still move that end the
  result depends on it, and the log says so;
- beside an edge that the coast crosses the strip goes on level. A level
  strip never comes to deep water, so another measure tells whether it is
  long enough: its outer end is the sea floor as it would be without the
  grid, and the strip is made twice as long when a row of cells in its outer
  half differs from the outermost by more than STILL on the mean, as then the
  changes inside the grid have come that far. It has SIDE cells at first
  (FIRST offshore) and up to LEVEL times those of the grid that way (all
  ASSUMED). What the sea floor is like beyond the sides, the rest of a delta
  that the edge cuts for example, the grid cannot know. The held outer end
  stands for a long coast there that gives and takes the same volume (no
  gradient of the transport across the end) and sinks with the edge cells: a
  source that does not run out. An end that is closed or takes the slope of
  the bed as constant misses a wider grid by more in the tests.

Only the grid is written to the result; what crosses its edge is counted as
what leaves it.

Reference
LeVeque (2002) Finite volume methods for hyperbolic problems, Cambridge.
"""

from __future__ import annotations

import numpy as np

from ..core.strata import Strata
from ..numerics import REAL

FIRST = 4  # Cells of a strip offshore at first (ASSUMED)
SIDE = 8  # Cells at first beside an edge that the coast crosses (ASSUMED)
LONGEST = 4  # Longest sloping strip, in lengths of the grid (ASSUMED)
LEVEL = 2  # Longest level strip, in lengths of the grid (ASSUMED)
STILL = 0.02  # m: a smaller change has not reached a cell (ASSUMED)


def _row(a, edge, n=0):
    """Row n from the edge (west, east, south, north) of a map: a view"""
    n = n if edge % 2 == 0 else -1 - n
    return a[n] if edge < 2 else a[:, n]


def slope_at(top, sea, edge):
    """Change of the bed per cell seawards at an edge: the mean of its cells
    under water, 0 where it does not fall, or so little that the longest
    strip would not end in water twice as deep (ASSUMED): that is level"""
    if top.shape[edge // 2] < 2:
        return 0.0
    out = _row(top, edge).astype(np.float64)
    here = out < sea
    if not here.any():
        return 0.0
    slope = min(float((out - _row(top, edge, 1))[here].mean()), 0.0)
    deep = sea - float(out[here].mean())
    return slope if -slope * LONGEST * top.shape[edge // 2] > deep else 0.0


class Outside:
    """The strips outside the grid between two calls: the number of cells
    west, east, south and north of it, the slopes they started with, and the
    bed and the layers of the cells outside"""

    def __init__(self, shape):
        self.shape = tuple(shape)
        self.wide = [0, 0, 0, 0]
        self.slope = [None] * 4
        self.far = [False] * 4  # Offshore; else a side edge, and level
        self.count = 0
        self.h = self.lay = None  # Of the cells outside, in one row
        self.was_top = self.was_sed = None  # Of the edge cells beside them

    def _frame(self):
        """(map of the cells outside, x and y of the cell of the grid nearest
        to each, the place of the grid)"""
        w, e, s, n = self.wide
        nx, ny = self.shape
        out = np.ones((w + nx + e, s + ny + n), np.bool_)
        at = slice(w, w + nx), slice(s, s + ny)
        out[at] = False
        ix, iy = np.nonzero(out)
        return out, np.clip(ix - w, 0, nx - 1), np.clip(iy - s, 0, ny - 1), at

    @staticmethod
    def _join(top, strata, shape, at, near):
        """An empty surface and Strata of the shape with the grid in its place
        and the basement of the nearest cell of the grid outside"""
        h = np.empty(shape, top.dtype)
        h[at] = top
        rock = strata.as_map(strata.basement)
        base = np.empty(shape + (strata.nsed,))
        base[at] = rock
        out, ix, iy = near
        base[out] = rock[ix, iy]
        s = Strata(*shape, np.ones(strata.nsed), strata.ncopy)
        s.as_map(s.basement)[...] = base
        s.reserve(strata.count)
        s.count = strata.count
        s.as_map(s.store)[at] = strata.as_map(strata.layers)
        return h, s

    def begin(self, top, strata):
        """The bed and the layers of the grid with the cells outside"""
        out, ix, iy, at = self._frame()
        h, s = self._join(top, strata, out.shape, at, (out, ix, iy))
        if not len(ix):
            return h, s
        lay, more = self.lay, strata.count - self.count
        if more > 0:
            lay = np.concatenate([lay, np.zeros((len(ix), more, s.nsed),
                                                REAL)], axis=1)
        elif more < 0:  # Layers were joined
            n = strata.count - 1
            lay = np.concatenate([lay[:, :n], lay[:, n:].sum(
                axis=1, keepdims=True)], axis=1)
        s.as_map(s.store)[out] = lay
        # As the edge cells changed since the last call
        sed = strata.deposit()[ix, iy] - self.was_sed
        rise = sed.sum(axis=1)
        here = np.zeros(out.shape)
        here[out] = np.maximum(-rise, 0.0)
        if here.any():
            s.take(here, False)
        if (rise > 0).any():
            good = np.maximum(sed, 0.0)
            total = good.sum(axis=1)
            load = s.new_load()
            load[out] = good * (np.maximum(rise, 0.0) / np.where(
                total > 0, total, 1.0))[:, None]
            s.lay(load)
        h[out] = self.h + (top[ix, iy].astype(np.float64) - self.was_top)
        return h, s

    def widen(self, h, s, sea, edge, cells):
        """The bed and the layers with more cells beyond an edge"""
        if self.slope[edge] is None:
            w, _, b, _ = self.wide
            self.slope[edge] = slope_at(
                h[w:w + self.shape[0], b:b + self.shape[1]], sea,
                edge) if self.far[edge] else 0.0
        axis = edge // 2
        shape = list(h.shape)
        shape[axis] += cells
        self.wide[edge] += int(cells)
        first = cells if edge % 2 == 0 else 0
        at = [slice(None)] * 2
        at[axis] = slice(first, first + h.shape[axis])
        out = np.ones(shape, np.bool_)
        out[tuple(at)] = False
        ij = list(np.nonzero(out))
        far = first - ij[axis] if edge % 2 == 0 else \
            ij[axis] - h.shape[axis] + 1
        ij[axis] = np.clip(ij[axis] - first, 0, h.shape[axis] - 1)
        new, more = self._join(h, s, tuple(shape), tuple(at), [out] + ij)
        end = h[tuple(ij)].astype(np.float64)
        new[out] = end + np.where(end < sea, far * self.slope[edge], 0.0)
        more.as_map(more.store)[out] = s.as_map(s.layers)[tuple(ij)]
        return new, more

    def end(self, h, s, top, strata):
        """Give the grid its part back and keep the cells outside"""
        out, ix, iy, at = self._frame()
        top[...] = h[at]
        strata.as_map(strata.layers)[...] = s.as_map(s.layers)[at]
        self.count = strata.count
        self.h = h[out]
        self.lay = s.as_map(s.layers)[out]
        self.was_top = top[ix, iy].astype(np.float64)
        self.was_sed = strata.deposit()[ix, iy]

    def box(self):
        """First and last + 1 cell of the grid on x and on y"""
        w, _, s, _ = self.wide
        return w, w + self.shape[0], s, s + self.shape[1]
