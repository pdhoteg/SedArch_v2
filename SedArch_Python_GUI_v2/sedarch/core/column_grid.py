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
"""Grid of sediment columns (the stratigraphy).

One SedColumn per grid node (ix, iy); all columns have the same number of
layers.
"""

from __future__ import annotations

import sys

import numpy as np

from ..io import gridb
from .sediment_column import SedColumn
from ..numerics import REAL

_BASEMENT_THICKNESS = REAL(1e30)


class ColumnGrid:
    def __init__(self):
        self.nx = 0
        self.ny = 0
        self.cols: list[SedColumn] = []  # Row by row (iy), ix fastest

    def __reduce__(self):
        # Saved (checkpoints) as the layer counts and one array of all
        # layers x sediments
        counts = np.array([len(c.layers) for c in self.cols], np.int64)
        rows = [layer for c in self.cols for layer in c.layers]
        a = np.array(rows, REAL) if rows else \
            np.zeros((0, SedColumn.nsed), REAL)
        return _grid_from, (self.nx, self.ny, counts, a)

    def num_cols(self):
        return self.nx

    def num_rows(self):
        return self.ny

    def __call__(self, ix, iy) -> SedColumn:
        return self.cols[iy * self.nx + ix]

    def _allocate(self, nx, ny):
        self.nx = nx
        self.ny = ny
        self.cols = [SedColumn() for _ in range(nx * ny)]

    def create_basement(self, nx, ny, fracs):
        """Basement of thickness 1E30 with fractions fracs at every node"""
        self._allocate(nx, ny)
        fr = np.asarray(fracs, REAL)
        total = REAL(0.0)
        for x in fr:
            total = total + x
        if total <= 0:
            return
        n = SedColumn.nsed
        base = (fr[:n] / total * _BASEMENT_THICKNESS).astype(REAL)
        for col in self.cols:
            col.layers[0][:] = base

    def create_basement_map(self, nx, ny, sed):
        """Basement of thickness 1E30 with fractions sed(ix, iy, is)"""
        self._allocate(nx, ny)
        n = SedColumn.nsed
        sed = np.asarray(sed, REAL)
        for iy in range(ny):
            for ix in range(nx):
                self(ix, iy).layers[0][:] = _BASEMENT_THICKNESS * sed[ix, iy, :n]

    def add_empty_layer(self):
        for col in self.cols:
            col.push_back()

    def remove_top_layer(self):
        for col in self.cols:
            col.remove_back()

    def add_layer_from_tops(self, oldtop, top, fracs):
        self.add_empty_layer()
        n = SedColumn.nsed
        oldtop = np.asarray(oldtop, REAL)
        top = np.asarray(top, REAL)
        fracs = np.asarray(fracs, REAL)
        for iy in range(self.ny):
            for ix in range(self.nx):
                self(ix, iy).new_top(oldtop[ix, iy], top[ix, iy],
                                     fracs[ix, iy, :n])

    def gather(self, src):
        """Column i becomes the column src[i] was"""
        old = self.cols
        self.cols = [old[j] for j in src]
        # a column taken twice must not share its layers
        seen = set()
        for i, j in enumerate(src):
            if j in seen:
                self.cols[i] = old[j].copy()
            seen.add(j)

    def merge_top_layer(self):
        for col in self.cols:
            if len(col.layers) <= 1:
                continue
            col.layers[-2] += col.layers[-1]
            col.layers[-1][:] = 0

    def top_fractions(self, ised) -> np.ndarray:
        """Grid (nx, ny) of the fraction of grain class ised in the topmost
        layer with thickness (with provenance: summed over the copies of
        the class)"""
        frac = np.zeros((self.nx, self.ny), REAL)
        g = SedColumn.ngroup
        for iy in range(self.ny):
            for ix in range(self.nx):
                col = self(ix, iy)
                if g == 1:
                    frac[ix, iy] = col.significant_top_frac(ised)
                    continue
                # significant_top_frac of each copy, the layer found once
                layer = len(col.layers)
                thick = None
                while layer != 0:
                    layer -= 1
                    th = col.thick_at(layer)
                    if not th <= 0:
                        thick = th
                        break
                sed = col.layers[layer] if thick is not None else None
                f = REAL(0.0)
                for t in range(g):
                    f = f + (sed[ised * g + t] / thick if sed is not None
                             else REAL(1.0) / REAL(SedColumn.nsed))
                frac[ix, iy] = f
        return frac

    def text_top_fractions(self, keyword, ised) -> str:
        out = [f'{keyword} = \n'] if keyword else []
        frac = self.top_fractions(ised)
        for iy in range(self.ny):
            out.append(''.join(' %5.3f' % float(frac[ix, iy])
                               for ix in range(self.nx)))
            out.append('\n')
        return ''.join(out)

    def write_sed(self, filename, keyword) -> bool:
        """Top fractions of all grain classes as keyword1, keyword2, ..."""
        n = SedColumn.num_classes()
        if gridb.is_gridb_path(filename):
            for is_ in range(n):
                if not gridb.write_grid(filename, f'{keyword}{is_ + 1}',
                                        self.top_fractions(is_)):
                    return False
            return True
        text = ''.join(self.text_top_fractions(f'{keyword}{is_ + 1}', is_)
                       for is_ in range(n))
        if not filename:
            sys.stdout.write(text)
            return True
        try:
            with open(filename, 'a', encoding='latin-1', newline='') as f:
                f.write(text)
            return True
        except OSError:
            return False


def _grid_from(nx, ny, counts, a):
    """A grid of columns from its layers (ColumnGrid.__reduce__)"""
    g = ColumnGrid()
    g.nx, g.ny = nx, ny
    g.cols = []
    k = 0
    for n in counts:
        c = SedColumn.__new__(SedColumn)
        c.layers = [row.copy() for row in a[k:k + n]]
        k += n
        g.cols.append(c)
    return g
