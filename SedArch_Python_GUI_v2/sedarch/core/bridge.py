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
"""Temporary bridge between the sediment layers (strata.py) and the processes
that are not yet moved to them: the turbidity currents of the channels and
their sub-basins. To be deleted with the last of them.

    with old_columns(state.strata, state.diameters) as columns:
        disperse_sediment(top, columns, ...)

Inside the block the process works on a copy of the layers. At the end of the
block the layers are copied back into the Strata, so the Strata must not be
used or changed inside it. If the block fails, the Strata stays as it was.
A layer that a process opens
for itself is joined to the top layer, which is the layer of the time step.
With write=False nothing is copied back (for a process that only reads).

mobility_in_use gives the mobility of each sediment until the transport laws
of the later stages bring their own.
"""

from __future__ import annotations

from contextlib import contextmanager

import numpy as np

from ..numerics import REAL
from .column_grid import _BASEMENT_THICKNESS, ColumnGrid
from .sediment_column import SedColumn


def mobility_in_use(diameters):
    """Mobility of each grain diameter (mm), double precision. Only the ratios
    between sediments have a meaning; the largest is that of the finest."""
    d = np.asarray(diameters, np.float64)
    if not (d > 0).all():
        raise ValueError('the grain diameters must be above 0')
    return np.where(d <= 1.0e4, 100.0 / d ** 0.30103, 62500.0 / d)


class _Column(SedColumn):
    """A column in which a layer emptied by erosion keeps its place"""

    __slots__ = ()

    def _fill_up(self, n):
        while len(self.layers) < n:
            self.push_back()

    def erode_all(self, thick):
        n = len(self.layers)
        super().erode_all(thick)
        self._fill_up(n)

    def erode_thickness(self, load, thickness):
        n = len(self.layers)
        left = super().erode_thickness(load, thickness)
        self._fill_up(n)
        return left


def _set_sediments(nsed, ncopy, diameters):
    d = np.asarray(diameters, REAL)
    if d.ndim != 1 or len(d) < nsed:
        raise ValueError(f'{d.size} diameters for {nsed} sediments')
    SedColumn.reset_sediments()
    SedColumn.set_group_size(ncopy)
    SedColumn.set_num_sediments(nsed)
    SedColumn.set_sed_trans_from_diam(d[:nsed])


def _copy_back(strata, cols, held):
    n = strata.count
    for c, col in enumerate(cols):
        layers = col.layers
        m = len(layers)
        base = layers[-1].base
        if m <= n + 1 and base is not None and \
                base.shape == (m, strata.nsed) and \
                all(x.base is base for x in layers):
            strata.store[c, :m - 1] = base[1:]  # All in one array, in order
        elif m >= n + 1 and all(x.base is held for x in layers[:n + 1]):
            strata.store[c, :n] = held[c, 1:]  # Changed in place, or not
        else:
            for j in range(1, min(m, n + 1)):
                strata.store[c, j - 1] = layers[j]
        strata.store[c, m - 1:n] = 0
        for j in range(n + 1, m):  # Layers the process opened itself
            strata.store[c, n - 1] += layers[j]


@contextmanager
def old_columns(strata, diameters, write=True):
    """The layers of strata as the older processes expect them. diameters
    (mm): one for each sediment (with provenance: for each copy)."""
    if strata.count < 1:
        raise ValueError('open a layer before a process runs')
    _set_sediments(strata.nsed, strata.ncopy, diameters)
    held = np.empty((strata.ncol, strata.count + 1, strata.nsed), REAL)
    held[:, 0] = strata.basement * np.float64(_BASEMENT_THICKNESS)
    held[:, 1:] = strata.layers
    columns = ColumnGrid()
    columns.nx, columns.ny = strata.nx, strata.ny
    for c in range(strata.ncol):
        col = _Column.__new__(_Column)
        col.layers = list(held[c])
        columns.cols.append(col)
    try:
        yield columns
        if write:
            _copy_back(strata, columns.cols, held)
    finally:
        columns.cols = []  # Of no use outside the block
